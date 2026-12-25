// Follows Optiland, optiland/wavefront/opd.py (`OPD`, reference geometry) and
// optiland/wavefront/strategy.py: translated, not copied.
//! Optical path difference and wavefront error.
//!
//! The OPD of a pupil ray is the optical path it accumulates, relative to the
//! chief ray, measured to a **reference sphere centred on the image point** and
//! passing through the exit pupil. That is the standard wavefront definition:
//! for a perfect system every ray reaches the sphere with the same optical path
//! and the OPD vanishes, whatever the image distance.
//!
//! Concretely, for each ray:
//!
//! ```text
//! OPD = −ΔOPL + n′·(t(ray) − R) − launch_offset
//! ΔOPL = OPL(ray) − OPL(chief)          (accumulated segment by segment)
//! launch_offset = n·L·(origin − origin_chief)      (object at infinity only)
//! ```
//!
//! where `t(ray)` is the distance from the ray's image-plane hit forward to the
//! sphere (solved exactly for the ray's own geometry, so tilt and defocus are
//! included) and `R` the sphere radius. This is Optiland's sign: positive OPD
//! means the ray's optical path to the reference sphere is shorter than the
//! chief ray's, which is the conventional sign of a wavefront error W(ρ) with
//! positive defocus, third-order spherical aberration and so on for a focal
//! system.
//!
//! # Why the difference is taken segment by segment
//!
//! `ΔOPL` is the difference of two totals, and both are large: a lens 100 mm long
//! accumulates an optical path of ~150 mm, and the OPD across its pupil is a few
//! hundred nanometres. Subtracting the two totals leaves the last eleven decimal
//! places of each term on the floor — a `f64` at 150 mm resolves 3e-14 mm per
//! rounding, and a seven-surface sum has seven of them — so the whole wavefront
//! is read against that noise floor. The wavefront therefore never forms the two
//! totals: [`TraceBuffers::trace_to_image_relative`] accumulates each ray's
//! segment *against the chief ray's segment on the same surface*, where both
//! lengths are computed by the same code for rays that differ by a fraction of a
//! millimetre, so the difference is exact to a rounding and the sum of the
//! differences keeps every digit. `ΔOPL` no longer depends on the absolute path
//! length at all: a system ten times longer reports the same wavefront.
//!
//! The second term is formed the same way. `t(ray) − R` is written as
//! `(along² − |Δ|²)/(t + R)` rather than as a subtraction of two numbers of order
//! `R`, so the sphere's radius cancels algebraically instead of numerically, and
//! in the plane case (`R → ∞`, a telecentric image space) it is
//! `−Δ·n̂ / cos θ`.
//!
//! `L` in the launch offset is the **launch** direction cosine of the ray — the
//! direction it left the object plane with, not the direction it arrives at the
//! image with. The offset is the incident phase `n·u·r` that the common launch
//! plane hides: an oblique beam's constant-phase surfaces are tilted with
//! respect to it, so without this term every off-axis field would show a
//! spurious linear tilt across the pupil.
//!
//! The sphere radius comes from the stop index alone
//! ([crate::paraxial::ParaxialSystem::exit_pupil_position]), so a stop that
//! carries no clear aperture still defines a reference. When the exit pupil is
//! at infinity — a telecentric image space, or an afocal system — the sphere's
//! limit is the plane through the image point normal to the chief ray's exit
//! direction and `R` is reported as [`f64::INFINITY`].
//!
//! Rays come from the launcher, so the OPD is defined for whatever aiming mode
//! produced them. Everything is in millimetres internally and reported in waves
//! of the trace wavelength.

use taffeta_core::types::{Vec2, Vec3};

use crate::aiming::{AimingMode, FieldLauncher, Launcher};
use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};
use crate::packet::{BundleRay, PacketProgram};
use crate::system::Conjugate;
use crate::trace::{BlockReason, SurfaceRecord, TraceBuffers, TraceSummary};

use super::sampling::{FanAxis, PupilPattern};

/// Fewest pupil rays worth a thread pool.
///
/// Below this a bundle is traced on one thread: a fan, a cross or a few rings,
/// where the pool's fork and join cost more than the rays it would spread out.
///
/// Measured on the Cooke triplet at 1.1 µs/ray, one thread against eight
/// (`the_parallel_threshold_of_an_opd_bundle`, `tests/analysis_speed.rs`): the
/// parallel column is ahead from **33 rays** already — 1.3× there, 2.5× at 61,
/// 2.8–3.1× at 127 — so the crossover is below the smallest bundle that test
/// builds. The threshold is set two rails above it anyway, at a bundle that
/// costs 70 µs serially: a host with a quarter of this one's cores, or a pool
/// still cold, does not clear 33 rays' worth of fork and join, and a parallel
/// trace wakes every worker, which the next serial stage pays for (measured:
/// the 37-term fit read 0.46–0.54 ms right after a parallel 721-ray trace
/// against 0.33–0.36 ms after a serial one, before it was cached).
pub(crate) const PARALLEL_RAYS: usize = 64;

/// Whether a bundle of `rays` rays is traced in parallel.
///
/// The parallel path computes **the same ray for the same sample** — one sample
/// per iteration, collected in pattern order — so every sample, and the RMS over
/// the samples, is bit-identical to the serial path's.
#[must_use]
pub(crate) fn would_trace_in_parallel(rays: usize) -> bool {
    rays >= PARALLEL_RAYS && rayon::current_num_threads() > 1
}

/// One sampled pupil ray and its OPD.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PupilSample {
    /// Normalized pupil coordinate.
    pub pupil: Pupil,
    /// Image-surface local `(x, y)` in mm, when the ray reached the image.
    pub image_point: Option<Vec2>,
    /// Optical path from the launch to the image, mm.
    pub opl_mm: f64,
    /// OPD against the chief ray, mm.
    pub opd_mm: Option<f64>,
    /// The same in waves of the trace wavelength.
    pub opd_waves: Option<f64>,
    /// Why the ray did not reach the image, if it did not.
    pub blocked: Option<BlockReason>,
}

/// A sampled wavefront: the OPD over the pupil.
#[derive(Debug, Clone, PartialEq)]
pub struct Wavefront {
    /// The field.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Radius of the reference sphere in mm, or [`f64::INFINITY`] when the
    /// exit pupil is at infinity and the reference surface is a plane (a
    /// telecentric image space, or an afocal system).
    pub reference_radius_mm: f64,
    /// The samples, in pattern order.
    pub samples: Vec<PupilSample>,
    /// RMS of the OPD about its mean, in waves.
    pub rms_waves: Option<f64>,
    /// Peak-to-valley OPD in waves.
    pub peak_to_valley_waves: Option<f64>,
}

impl Wavefront {
    /// Computes the wavefront over a pupil pattern.
    ///
    /// # Errors
    /// The aiming and trace errors of [`Launcher`], [`SeqError::NoStop`] when
    /// the system declares no aperture stop at all (the pupil, and so the
    /// reference, is then undefined), plus [`SeqError::Analysis`] when the chief
    /// ray itself is blocked (there is then no reference).
    pub fn compute(
        system: &crate::system::ResolvedSystem,
        field: Field,
        wavelength_nm: f64,
        pattern: PupilPattern,
        mode: AimingMode,
    ) -> Result<Self> {
        let launcher = Launcher::new(system, wavelength_nm)?.with_mode(mode);
        Self::compute_with(&launcher, field, pattern)
    }

    /// Computes the wavefront with a prepared launcher.
    ///
    /// The samples are independent, so a large bundle is traced across the
    /// thread pool (64 rays and up, a threshold measured by
    /// `analysis_speed.rs`) and collected in pattern order; a small
    /// one — a fan, a cross, a few rings — stays on one thread, where the pool's
    /// fork and join would cost more than the rays. Each sample is the same ray
    /// either way, and the RMS is a serial sum over the samples in pattern
    /// order, so the result does not depend on the number of threads.
    ///
    /// # Errors
    /// See [`Wavefront::compute`].
    pub fn compute_with(launcher: &Launcher<'_>, field: Field, pattern: PupilPattern) -> Result<Self> {
        let reference = Reference::build(launcher, field)?;
        let samples = reference.samples(launcher, field, &pattern.points())?;
        let values: Vec<f64> = samples.iter().filter_map(|s| s.opd_waves).collect();
        let rms_waves = rms_about_mean(&values);
        let peak_to_valley_waves = match (
            values.iter().copied().reduce(f64::min),
            values.iter().copied().reduce(f64::max),
        ) {
            (Some(lo), Some(hi)) => Some(hi - lo),
            _ => None,
        };
        Ok(Self {
            field,
            wavelength_nm: launcher.wavelength_nm(),
            reference_radius_mm: reference.radius_mm.unwrap_or(f64::INFINITY),
            samples,
            rms_waves,
            peak_to_valley_waves,
        })
    }

    /// The OPD values in waves, unblocked samples only.
    #[must_use]
    pub fn values_waves(&self) -> Vec<f64> {
        self.samples.iter().filter_map(|s| s.opd_waves).collect()
    }

    /// Number of rays that reached the image.
    #[must_use]
    pub fn used(&self) -> usize {
        self.samples.iter().filter(|s| s.opd_waves.is_some()).count()
    }
}

/// An OPD fan: the wavefront along one pupil axis.
#[derive(Debug, Clone, PartialEq)]
pub struct OpdFan {
    /// The field.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Which axis the fan follows.
    pub axis: FanAxis,
    /// `(pupil coordinate, OPD in waves)` for the unblocked samples.
    pub points: Vec<(f64, f64)>,
}

impl OpdFan {
    /// Computes an OPD fan with `samples` rays from `−1` to `+1`.
    ///
    /// # Errors
    /// See [`Wavefront::compute`].
    pub fn compute(launcher: &Launcher<'_>, field: Field, axis: FanAxis, samples: usize) -> Result<Self> {
        let reference = Reference::build(launcher, field)?;
        let mut points = Vec::with_capacity(samples);
        for sample in reference.samples(launcher, field, &PupilPattern::fan_points(axis, samples))? {
            if let Some(waves) = sample.opd_waves {
                let abscissa = match axis {
                    FanAxis::Tangential => sample.pupil.py,
                    FanAxis::Sagittal => sample.pupil.px,
                };
                points.push((abscissa, waves));
            }
        }
        Ok(Self {
            field,
            wavelength_nm: launcher.wavelength_nm(),
            axis,
            points,
        })
    }
}

/// The chief ray and the reference sphere it defines.
#[derive(Debug, Clone)]
struct Reference {
    /// Image point of the chief ray, global mm.
    image_point: taffeta_core::types::Vec3,
    /// Exit direction of the chief ray: the axis the exit pupil's place is
    /// measured along, and the normal of the plane reference surface.
    direction: taffeta_core::types::Vec3,
    /// Launch direction of the chief ray, i.e. the direction it left the object
    /// plane with. The launch offset is measured along this, not along
    /// [`Reference::direction`]: an oblique beam's constant-phase surface is
    /// tilted with respect to the launch plane.
    launch_direction: taffeta_core::types::Vec3,
    /// Chief ray's optical path, mm.
    opl_mm: f64,
    /// Launch origin of the chief ray, global mm.
    origin: taffeta_core::types::Vec3,
    /// Reference sphere radius in mm, or `None` when the exit pupil is at
    /// infinity and the reference surface is the plane through
    /// [`Reference::image_point`] normal to [`Reference::direction`].
    radius_mm: Option<f64>,
    /// Index of the image-space medium.
    n_image: f64,
    /// Object-space index (0 when there is no object-side offset term).
    n_object: f64,
    /// Whether the object is at infinity (the launch plane needs a wavefront
    /// offset).
    infinite: bool,
    /// Vacuum wavelength in mm.
    wavelength_mm: f64,
    /// The trace's per-surface indices, evaluated once for the whole bundle.
    indices: crate::trace::Indices,
    /// Index of the image surface in the stack, from the system: hoisted so the
    /// per-sample lookup does not rescan the rows.
    image_index: Option<usize>,
    /// Number of rows the trace must reach for the ray to count as complete.
    acting: usize,
    /// The chief ray's geometric segment to every surface, indexed by surface
    /// index, in mm.
    ///
    /// This is the reference each ray's own segment is subtracted from, so that
    /// the wavefront is a sum of differences of similar numbers rather than a
    /// difference of two sums of large ones — see the module note. A row the
    /// chief left no record at — a reference plane it ran past — is zero, and a
    /// ray that also ran past it adds nothing.
    segments_mm: Vec<f64>,
}

impl Reference {
    fn build(launcher: &Launcher<'_>, field: Field) -> Result<Self> {
        let indices = crate::trace::Indices::new(launcher.system(), launcher.wavelength_nm());
        let aim = launcher.aim(field, Pupil::on_axis())?;
        if launcher.unreachable_reason(&aim).is_some() {
            return Err(SeqError::Analysis(format!(
                "the chief ray for {field:?} is unreachable: no ray reaches the centre of the stop"
            )));
        }
        let result = crate::trace::trace_with(launcher.system(), &aim.ray, &indices)?;
        if result.blocked.is_some() || result.records.len() != launcher.system().len() {
            return Err(SeqError::Analysis(format!(
                "the chief ray for {field:?} is blocked; there is no wavefront reference"
            )));
        }
        let record = result
            .record_at_image(launcher.system())
            .ok_or_else(|| SeqError::Analysis("the chief ray reached no image surface".into()))?;
        // The reference sphere is centred on the image point and passes through
        // the exit pupil's centre, so its radius is that 3-D separation. The
        // pupil's *place* fixes it, and the place comes from the stop index
        // alone, so a stop with no clear aperture is no obstacle.
        let position_mm = launcher.paraxial().exit_pupil_position()?;
        let radius_mm = if position_mm.is_finite() {
            let vertex = launcher
                .system()
                .surfaces()
                .last()
                .map_or_else(taffeta_core::types::Vec3::zeros, |s| s.vertex());
            let pupil = vertex + record.direction * position_mm;
            Some((pupil - record.point).norm())
        } else {
            // Telecentric image space, or afocal: the sphere's limit is a plane.
            None
        };
        let n_image = record.n_after;
        let n_object = if matches!(launcher.system().conjugate(), Conjugate::Infinite) {
            launcher.paraxial().object_index()
        } else {
            0.0
        };
        // The chief's own segments, by surface index: the reference every sample
        // subtracts its own segment from.
        let mut segments_mm = vec![0.0; launcher.system().len()];
        for record in &result.records {
            if let Some(slot) = segments_mm.get_mut(record.index) {
                let medium = record
                    .index
                    .checked_sub(1)
                    .and_then(|before| launcher.system().surfaces().get(before))
                    .map(|before| &before.medium_after)
                    .filter(|medium| medium.gradient().is_some());
                *slot = match medium {
                    None => record.segment_mm,
                    // Along a bent path the index varies, so the reference is
                    // the optical path in units of the vertex index.
                    Some(medium) => record.opl_mm / medium.n(launcher.wavelength_nm()),
                };
            }
        }
        Ok(Self {
            image_point: record.point,
            direction: record.direction,
            launch_direction: aim.ray.direction,
            opl_mm: result.opl_mm,
            origin: aim.ray.origin,
            radius_mm,
            n_image,
            n_object,
            infinite: matches!(launcher.system().conjugate(), Conjugate::Infinite),
            wavelength_mm: launcher.wavelength_nm() * 1e-6,
            indices,
            image_index: launcher.system().image_index(),
            acting: launcher.system().len(),
            segments_mm,
        })
    }

    /// The samples of a whole pattern: across the thread pool for a large
    /// bundle, on this thread for a small one, in pattern order either way.
    fn samples(&self, launcher: &Launcher<'_>, field: Field, points: &[Pupil]) -> Result<Vec<PupilSample>> {
        let launches = launcher.for_field(field)?;
        if !launcher.scalar_bundles()
            && let Some(program) =
                PacketProgram::compile_with(launcher.system(), launcher.wavelength_nm(), &self.indices)
        {
            let mut samples = vec![
                PupilSample {
                    pupil: Pupil::on_axis(),
                    image_point: None,
                    opl_mm: 0.0,
                    opd_mm: None,
                    opd_waves: None,
                    blocked: None,
                };
                points.len()
            ];
            if would_trace_in_parallel(points.len()) {
                use rayon::prelude::*;
                const RAYS_PER_JOB: usize = 32;
                points
                    .par_chunks(RAYS_PER_JOB)
                    .zip(samples.par_chunks_mut(RAYS_PER_JOB))
                    .try_for_each(|(pupils, out)| self.packet_samples(&launches, &program, pupils, out))?;
            } else {
                self.packet_samples(&launches, &program, points, &mut samples)?;
            }
            return Ok(samples);
        }
        if would_trace_in_parallel(points.len()) {
            use rayon::prelude::*;
            points
                .par_iter()
                .map_init(
                    || TraceBuffers::with_capacity(self.acting),
                    |buffers, pupil| self.sample(&launches, buffers, *pupil),
                )
                .collect()
        } else {
            let mut buffers = TraceBuffers::with_capacity(self.acting);
            points
                .iter()
                .map(|pupil| self.sample(&launches, &mut buffers, *pupil))
                .collect()
        }
    }

    fn packet_samples(
        &self,
        launches: &FieldLauncher<'_, '_>,
        program: &PacketProgram<'_>,
        pupils: &[Pupil],
        samples: &mut [PupilSample],
    ) -> Result<()> {
        let mut buffers = TraceBuffers::default();
        let mut results = Vec::with_capacity(4);
        let launcher = launches.launcher();
        for (chunk, out) in pupils.chunks(4).zip(samples.chunks_mut(4)) {
            if launcher.mode() == AimingMode::Paraxial {
                let first = launches.launch(chunk[0])?;
                let mut rays = [first; 4];
                for (pupil, ray) in chunk.iter().zip(&mut rays).skip(1) {
                    *ray = launches.launch(*pupil)?;
                }
                results.clear();
                program.trace_packet(
                    &rays[..chunk.len()],
                    Some(&self.segments_mm),
                    &mut buffers,
                    &mut results,
                )?;
                for (((pupil, ray), BundleRay { summary, image }), sample) in
                    chunk.iter().zip(rays).zip(&results).zip(out)
                {
                    *sample = self.sample_from_trace(*pupil, ray.origin, *summary, image.as_ref());
                }
                continue;
            }
            let mut active_rays = Vec::with_capacity(chunk.len());
            let mut active_slots = [0usize; 4];
            for (slot, (&pupil, sample)) in chunk.iter().zip(out.iter_mut()).enumerate() {
                let aim = launches.aim(pupil)?;
                if let Some(reason) = launcher.unreachable_reason(&aim) {
                    *sample = unreachable_pupil_sample(pupil, reason);
                } else {
                    active_slots[active_rays.len()] = slot;
                    active_rays.push(aim.ray);
                }
            }
            if active_rays.is_empty() {
                continue;
            }
            results.clear();
            program.trace_packet(&active_rays, Some(&self.segments_mm), &mut buffers, &mut results)?;
            for (index, BundleRay { summary, image }) in results.iter().enumerate() {
                let slot = active_slots[index];
                out[slot] = self.sample_from_trace(chunk[slot], active_rays[index].origin, *summary, image.as_ref());
            }
        }
        Ok(())
    }

    fn sample(
        &self,
        launches: &FieldLauncher<'_, '_>,
        buffers: &mut TraceBuffers,
        pupil: Pupil,
    ) -> Result<PupilSample> {
        let system = launches.launcher().system();
        let aim = launches.aim(pupil)?;
        if let Some(reason) = launches.launcher().unreachable_reason(&aim) {
            return Ok(unreachable_pupil_sample(pupil, reason));
        }
        // The image surface's record alone: an OPD sample needs where the ray
        // landed and how much optical path it took, and nothing about the six
        // surfaces in between. The path is accumulated against the chief's own
        // segments, which is where the OPD's digits come from.
        let result = buffers.trace_to_image_relative(system, &aim.ray, &self.indices, &self.segments_mm)?;
        Ok(self.sample_from_trace(pupil, aim.ray.origin, result, self.image_record(buffers)))
    }

    fn sample_from_trace(
        &self,
        pupil: Pupil,
        launch_origin: Vec3,
        result: TraceSummary,
        record: Option<&SurfaceRecord>,
    ) -> PupilSample {
        // The absolute path, for the reporting field: the chief's total plus this
        // ray's difference from it.
        let mut sample = PupilSample {
            pupil,
            image_point: record.map(|r| Vec2::new(r.local.x, r.local.y)),
            opl_mm: self.opl_mm + result.opl_mm,
            opd_mm: None,
            opd_waves: None,
            blocked: result.blocked,
        };
        let Some(record) = record.filter(|_| sample.blocked.is_none() && result.reached == self.acting) else {
            return sample;
        };
        // Distance from the image-plane hit forward to the reference surface.
        // Sphere: t² − 2t(Δ·k) + |Δ|² − R² = 0, near root, and the *difference*
        // `t − R` is what the OPD needs, so it is formed as
        // `(along² − |Δ|²)/(t + R)`: the radius never meets a subtraction of two
        // numbers of its own size. Plane: the chief's exit direction is the
        // normal, so t = −(Δ·n)/(k·n) with Δ measured from the plane's pole at
        // the image point.
        let delta = record.point - self.image_point;
        let beyond_reference = match self.radius_mm {
            Some(radius) => {
                let along = delta.dot(&record.direction);
                let discriminant = along * along - delta.norm_squared() + radius * radius;
                if discriminant < 0.0 {
                    return sample;
                }
                // The root itself, `sqrt(along² − |Δ|² + R²)`, which is `R` plus
                // a small amount: `t = along + root`, and the difference the OPD
                // wants is `t − R = along + (root − R) = along + (root² − R²)/
                // (root + R)`, i.e. `along + (along² − |Δ|²)/(root + R)`. The
                // denominator is `root + R`, not `t + R`: the identity is
                // `root² − R²`, and `t` already carries the `along`.
                let root = discriminant.sqrt();
                let numerator = along * along - delta.norm_squared();
                along + numerator / (root + radius)
            }
            None => {
                let cosine = record.direction.dot(&self.direction);
                if cosine.abs() < 1e-12 {
                    return sample;
                }
                -delta.dot(&self.direction) / cosine
            }
        };
        // The incident phase across the launch plane, along the *launch*
        // direction: without it an oblique beam would show a spurious tilt.
        let offset = if self.infinite {
            self.n_object * self.launch_direction.dot(&(launch_origin - self.origin))
        } else {
            0.0
        };
        // Optiland's sign: chief-to-reference minus ray-to-reference, with the
        // launch phase restored on the ray's side. The chief's own path cancels
        // algebraically, which is the point: what is left is the ray's path
        // difference from the chief and the two reference-surface terms.
        let opd_mm = -result.opl_mm + self.n_image * beyond_reference - offset;
        sample.opd_mm = Some(opd_mm);
        sample.opd_waves = Some(opd_mm / self.wavelength_mm);
        sample
    }

    /// The image record in `buffers`, if the lean trace kept one.
    fn image_record<'b>(&self, buffers: &'b TraceBuffers) -> Option<&'b SurfaceRecord> {
        let image = self.image_index?;
        buffers.records().iter().find(|record| record.index == image)
    }
}

/// A wavefront sample whose pupil point no ray could reach.
fn unreachable_pupil_sample(pupil: Pupil, reason: BlockReason) -> PupilSample {
    PupilSample {
        pupil,
        image_point: None,
        opl_mm: 0.0,
        opd_mm: None,
        opd_waves: None,
        blocked: Some(reason),
    }
}

/// RMS of the values about their mean; `None` when there are none.
fn rms_about_mean(values: &[f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let variance = values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n;
    Some(variance.max(0.0).sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_rms_of_a_flat_wavefront_is_zero() {
        assert_eq!(rms_about_mean(&[2.0, 2.0, 2.0]), Some(0.0));
        assert_eq!(rms_about_mean(&[]), None);
    }

    #[test]
    fn a_two_point_wavefront_has_half_the_span() {
        let rms = rms_about_mean(&[1.0, -1.0]).unwrap_or_default();
        assert!((rms - 1.0).abs() < 1e-15);
    }

    #[test]
    fn a_sphere_distance_matches_the_sag() {
        // A ray offset by rho crossing a sphere of radius R sits R − rho²/2R
        // in front of the pole.
        let radius = 100.0_f64;
        let rho: f64 = 1.0;
        let along = 0.0_f64;
        let norm_squared = rho * rho;
        let discriminant = along * along - norm_squared + radius * radius;
        let t = along + discriminant.sqrt();
        assert!((t - (radius - rho * rho / (2.0 * radius))).abs() < 1e-3, "{t}");
    }
}
