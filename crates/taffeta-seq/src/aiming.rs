// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/aiming.rs (`trace_aimed_ray`,
// `RayAimingMode`, the damped Gauss-Newton loop) (MIT OR Apache-2.0).
//!
//! Launching rays: paraxial aiming and real-ray aiming at the stop.
//!
//! A pupil coordinate is a point on the **entrance pupil** paraxially and a
//! point on the **stop** for real-ray aiming. The difference matters in wide
//! fields and fast systems, where pupil aberration moves the real pupil away
//! from its paraxial image — OpticsLab launched from the estimated entrance
//! pupil, which is why its aimer could miss the physical stop.
//!
//! Both aimers vary two launch coordinates and leave the rest of the field
//! fixed:
//!
//! - object at infinity: the launch point moves on a plane in front of the
//!   system while the direction stays the field's;
//! - finite object: the ray starts at the field's object point and the
//!   *direction* is the pair being solved for.
//!
//! Changes from OpticsLab: the target is the real stop surface's local
//! coordinates (not the paraxial entrance pupil), the launch plane is derived
//! from the paraxial entrance pupil instead of the "maximum field" heuristic,
//! the polarization half is dropped (it belongs to the coatings area), and the
//! step control is a plain damped Gauss-Newton on `JᵀJ + λI`.
//!
//! # Two launch parameterisations
//!
//! The pair of unknowns is the launch plane's transverse offset for an object
//! at infinity and the object-space direction for a finite one — except in a
//! **telecentric object space**, where the entrance pupil is at infinity and a
//! pupil coordinate cannot be a point on it. There the launch is parameterised
//! by the stop itself: a pupil coordinate is the stop point it names, the pupil
//! radius is the stop's own, and the direction solved for is the one whose
//! *paraxial* trace crosses the stop plane at that point. A chief ray in such a
//! system therefore leaves the object parallel to the axis, to rounding, which
//! is what object-space telecentricity means. See [`Launcher::is_telecentric_object_space`].
//!
//! # Very wide fields
//!
//! The damped Gauss-Newton converges in one to four iterations from the
//! paraxial start for every ordinary system, but a fisheye-scale field breaks
//! that start outright: at 80° the paraxial pupil plane is metres away from
//! the real one, the launch misses the strongly curved front element
//! altogether, and a solver handed a ray that dies before the stop has nothing
//! to differentiate. [`Launcher::with_multi_start`] — on by default — keeps a
//! fallback list of starts for exactly that case, and
//! [`AimOutcome::path`] says which start produced the ray.
//!
//! # Vignetting
//!
//! Aiming ignores the clear apertures, so a pupil point that is vignetted in
//! front of the stop converges like any other, to a ray the trace then blocks.
//!
//! In a fisheye two rays can cross the same point of the stop, one of them outside a
//! rim. For the centre of the pupil, whose ray every wavefront needs, the fallback
//! starts then look for the one that passes. Other pupil points keep the first ray
//! found and may count as blocked: the search for every vignetted point is slow.

use taffeta_core::types::{Ray, Vec3};

use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};
use crate::paraxial::{ParaxialSystem, PupilSize};
use crate::stop_edge;
use crate::system::{Conjugate, ResolvedSystem};
use crate::trace::{self, BlockReason, TraceResult, TraceSummary};

/// How many halvings of the launch scale the multi-start fallback tries, per
/// sign and axis.
///
/// Eight is set by the wide-field failure it exists for: the paraxial start of
/// an 80° field is off by a fraction of a percent of the field's own slope, so
/// the ladder has to reach from half the slope down to a part in 256 — the two
/// ends of what a paraxial pupil can be wrong by, measured in the sizes the
/// field and the pupil set.
const FALLBACK_STEPS: u32 = 8;

/// The round-off of a hit on the stop, as a share of the largest coordinate it is
/// worked out from: a few units in the last place.
const ROUND_OFF: f64 = 16.0 * f64::EPSILON;

/// Largest stop residual, as a fraction of the stop semi-diameter, for which an
/// unconverged real aim still counts as having reached the requested pupil point.
///
/// Measured across 1,976 catalogue lenses (362,637 aims, hexapolar(3) at up to
/// 1.15x half-field): 327,256 converged within tolerance, 3,010 never reached
/// the stop, and all 32,371 unconverged aims with a stop hit had
/// `residual_mm / stop_radius >= 6.68e-6`, leaving an empty gap below `1e-6`.
const ACCEPTABLE_RESIDUAL_FRACTION: f64 = 1e-6;

/// How a pupil coordinate becomes a ray.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AimingMode {
    /// Aim at the paraxial entrance pupil; exact for the paraxial model, fast.
    #[default]
    Paraxial,
    /// Solve for the launch that hits the real stop at the requested point.
    RealIterative,
}

/// Which of the aimer's paths produced an [`AimOutcome`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AimPath {
    /// The paraxial launch: no iteration at all.
    Paraxial,
    /// The damped Gauss-Newton, started from the paraxial launch.
    Newton,
    /// The multi-start fallback: the damped Gauss-Newton started from entry
    /// `index` of [`Launcher::aim`]'s fallback list. The list is built from the
    /// field and the pupil, so the index is comparable between the rays of one
    /// field and not between fields.
    MultiStart {
        /// Position in the fallback list, from 0.
        index: usize,
    },
}

/// What real-ray aiming achieved for one ray.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AimOutcome {
    /// The ray to trace.
    pub ray: Ray,
    /// Distance in mm between the stop hit and the requested point; `None`
    /// when the stop was never reached. For a point on the edge of the stop it
    /// is counted from the point just inside that was aimed at.
    pub residual_mm: Option<f64>,
    /// Newton iterations the reported run used. A fallback run counts only its
    /// own iterations, not those of the starts before it.
    pub iterations: usize,
    /// Whether the residual is inside the tolerance.
    pub converged: bool,
    /// Which path reached this ray.
    pub path: AimPath,
}

impl AimOutcome {
    /// Whether this outcome came from a plain paraxial launch without
    /// iteration.
    #[must_use]
    pub fn is_paraxial(&self) -> bool {
        self.path == AimPath::Paraxial
    }

    /// Whether the multi-start fallback was needed to reach this ray.
    #[must_use]
    pub fn used_fallback(&self) -> bool {
        matches!(self.path, AimPath::MultiStart { .. })
    }
}

/// Builds launch rays for one system and wavelength.
///
/// The launcher caches the paraxial model (built once) and the entrance pupil,
/// so sampling a whole pupil is cheap.
#[derive(Debug, Clone)]
pub struct Launcher<'a> {
    system: &'a ResolvedSystem,
    paraxial: ParaxialSystem,
    wavelength_nm: f64,
    mode: AimingMode,
    entrance_pupil: Option<PupilSize>,
    /// Where the entrance pupil is, in mm in front of the first vertex
    /// (`PupilSize::position_mm`'s sign). Independent of the stop's clear
    /// aperture, so an EPD launch still puts the pupil in the right plane when
    /// the stop carries no aperture.
    pupil_position_mm: Option<f64>,
    pupil_radius_mm: Option<f64>,
    tolerance_mm: f64,
    max_iterations: usize,
    multi_start: bool,
    scalar_bundles: bool,
}

impl<'a> Launcher<'a> {
    /// Builds the launcher, computing the paraxial model at the wavelength.
    ///
    /// # Errors
    /// [`SeqError::NoSurfaces`] and the index errors of
    /// [`ParaxialSystem::new`].
    pub fn new(system: &'a ResolvedSystem, wavelength_nm: f64) -> Result<Self> {
        let paraxial = ParaxialSystem::new(system, wavelength_nm)?;
        let entrance_pupil = paraxial.entrance_pupil().ok();
        let pupil_position_mm = paraxial.entrance_pupil_position().ok();
        Ok(Self {
            system,
            paraxial,
            wavelength_nm,
            mode: AimingMode::default(),
            entrance_pupil,
            pupil_position_mm,
            pupil_radius_mm: None,
            tolerance_mm: 1e-9,
            max_iterations: 25,
            multi_start: true,
            scalar_bundles: false,
        })
    }

    /// Recompute the wavelength-dependent launch geometry with the same aiming settings.
    pub(crate) fn at_wavelength(&self, wavelength_nm: f64) -> Result<Self> {
        let mut launcher = Self::new(self.system, wavelength_nm)?;
        launcher.mode = self.mode;
        launcher.pupil_radius_mm = self.pupil_radius_mm;
        launcher.tolerance_mm = self.tolerance_mm;
        launcher.max_iterations = self.max_iterations;
        launcher.multi_start = self.multi_start;
        launcher.scalar_bundles = self.scalar_bundles;
        Ok(launcher)
    }

    /// Chooses the aiming mode.
    #[must_use]
    pub fn with_mode(mut self, mode: AimingMode) -> Self {
        self.mode = mode;
        self
    }

    /// Forces bundle analyses using this launcher to use the scalar tracer.
    #[must_use]
    pub fn with_scalar_bundles(mut self, enabled: bool) -> Self {
        self.scalar_bundles = enabled;
        self
    }

    pub(crate) fn scalar_bundles(&self) -> bool {
        self.scalar_bundles
    }

    /// Returns `Some(BlockReason::Unreachable { surface })` when a real-aimed
    /// outcome did not reach the requested pupil point on the stop.
    ///
    /// Paraxial aims and systems without a stop index always return `None`.
    /// An unconverged real aim whose stop residual is within
    /// [`ACCEPTABLE_RESIDUAL_FRACTION`] of the stop semi-diameter is still
    /// accepted so that a nearly converged ray is not dropped silently.
    #[must_use]
    pub fn unreachable_reason(&self, outcome: &AimOutcome) -> Option<BlockReason> {
        if outcome.converged || self.mode == AimingMode::Paraxial {
            return None;
        }
        let stop = self.stop_index()?;
        if let (Some(residual), Ok(stop_radius)) = (outcome.residual_mm, self.stop_radius())
            && residual <= ACCEPTABLE_RESIDUAL_FRACTION * stop_radius
        {
            return None;
        }
        Some(BlockReason::Unreachable { surface: stop })
    }

    pub(crate) fn trace_pupils(&self, field: Field, pupils: &[Pupil]) -> Result<Vec<crate::BundleRay>> {
        let launches = self.for_field(field)?;
        if self.mode == AimingMode::Paraxial {
            let rays = pupils
                .iter()
                .map(|&pupil| launches.launch(pupil))
                .collect::<Result<Vec<_>>>()?;
            let mut traces = Vec::new();
            crate::trace_bundle(
                self.system,
                &rays,
                crate::BundleOptions {
                    force_scalar: self.scalar_bundles,
                    reference: None,
                },
                &mut traces,
            )?;
            return Ok(traces);
        }
        let mut rays = Vec::with_capacity(pupils.len());
        let mut blocked = Vec::new();
        for (index, &pupil) in pupils.iter().enumerate() {
            let outcome = launches.aim(pupil)?;
            if let Some(reason) = self.unreachable_reason(&outcome) {
                blocked.push((index, outcome.ray, reason));
            } else {
                rays.push(outcome.ray);
            }
        }
        let mut traced = Vec::new();
        crate::trace_bundle(
            self.system,
            &rays,
            crate::BundleOptions {
                force_scalar: self.scalar_bundles,
                reference: None,
            },
            &mut traced,
        )?;
        if blocked.is_empty() {
            return Ok(traced);
        }
        let mut traces = Vec::with_capacity(pupils.len());
        let mut traced_iter = traced.into_iter();
        let mut blocked_iter = blocked.into_iter().peekable();
        for index in 0..pupils.len() {
            if let Some((_, ray, reason)) = blocked_iter.next_if(|&(b, _, _)| b == index) {
                traces.push(unreachable_bundle_ray(ray, reason));
            } else if let Some(hit) = traced_iter.next() {
                traces.push(hit);
            }
        }
        Ok(traces)
    }

    /// Overrides the entrance pupil radius in mm, e.g. to launch a pupil that
    /// the declared stop does not define (an explicit EPD).
    #[must_use]
    pub fn with_pupil_radius(mut self, radius_mm: f64) -> Self {
        self.pupil_radius_mm = Some(radius_mm);
        self
    }

    /// Sets the aiming tolerance in mm (default `1e-9`).
    #[must_use]
    pub fn with_tolerance(mut self, tolerance_mm: f64) -> Self {
        self.tolerance_mm = tolerance_mm;
        self
    }

    /// Sets the aiming iteration cap (default 25).
    #[must_use]
    pub fn with_max_iterations(mut self, iterations: usize) -> Self {
        self.max_iterations = iterations;
        self
    }

    /// Turns the multi-start fallback on or off (on by default).
    ///
    /// With it off, [`AimingMode::RealIterative`] is the plain damped
    /// Gauss-Newton from the paraxial launch, which is what every ordinary
    /// system needs and what a very wide field defeats. Off is for reproducing
    /// that failure.
    #[must_use]
    pub fn with_multi_start(mut self, enabled: bool) -> Self {
        self.multi_start = enabled;
        self
    }

    /// Whether the aimer falls back to a list of extra starts when the
    /// Gauss-Newton from the paraxial launch does not converge.
    #[must_use]
    pub fn multi_start(&self) -> bool {
        self.multi_start
    }

    /// The system being launched into.
    #[must_use]
    pub fn system(&self) -> &ResolvedSystem {
        self.system
    }

    /// The paraxial model at the wavelength.
    #[must_use]
    pub fn paraxial(&self) -> &ParaxialSystem {
        &self.paraxial
    }

    /// The trace wavelength in nm.
    #[must_use]
    pub fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// The aiming mode.
    #[must_use]
    pub fn mode(&self) -> AimingMode {
        self.mode
    }

    /// The paraxial entrance pupil, when the stop defines one (which needs a
    /// clear aperture for its size).
    #[must_use]
    pub fn entrance_pupil(&self) -> Option<PupilSize> {
        self.entrance_pupil
    }

    /// The axial position of the entrance pupil in mm, when a stop fixes one:
    /// the plane the launch puts a normalized pupil coordinate on.
    ///
    /// `+∞` (or `−∞`) for a telecentric object space, where that plane is at
    /// infinity; see [`Launcher::is_telecentric_object_space`].
    #[must_use]
    pub fn pupil_position_mm(&self) -> Option<f64> {
        self.pupil_position_mm
    }

    /// Whether the object space is telecentric, i.e. whether the entrance pupil
    /// is at infinity and the chief ray of every field leaves the object
    /// parallel to the axis.
    ///
    /// The launch is parameterised by the stop in that case: a pupil coordinate
    /// is the stop point it names, [`Launcher::pupil_radius`] is the stop's own
    /// semi-diameter, and the object-space direction is solved so that the
    /// paraxial trace crosses the stop plane there.
    #[must_use]
    pub fn is_telecentric_object_space(&self) -> bool {
        matches!(self.pupil_position_mm, Some(position) if !position.is_finite())
    }

    /// The pupil semi-diameter used to scale normalized coordinates, in mm.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] when no stop and no override define a pupil.
    pub fn pupil_radius(&self) -> Result<f64> {
        self.pupil_radius_mm.map_or_else(|| self.stop_pupil_radius(), Ok)
    }

    /// The pupil semi-diameter the stop defines, whatever the override says.
    fn stop_pupil_radius(&self) -> Result<f64> {
        match self.entrance_pupil {
            Some(pupil) if pupil.semi_diameter_mm > 0.0 => Ok(pupil.semi_diameter_mm),
            // A telecentric object space has no entrance pupil to measure, so
            // the stop — the thing the launch names — scales the coordinates.
            None if self.is_telecentric_object_space() => self.stop_radius(),
            _ => Err(SeqError::NoStop),
        }
    }

    /// The stop surface index, when the system declares one.
    #[must_use]
    pub fn stop_index(&self) -> Option<usize> {
        self.paraxial.stop_index()
    }

    /// The stop's clear semi-diameter in mm.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] / [`SeqError::StopWithoutAperture`].
    pub fn stop_radius(&self) -> Result<f64> {
        self.paraxial.stop_radius()
    }

    /// The plane from which infinite-conjugate rays are launched, in the first
    /// surface's frame, and the transverse offset per unit pupil coordinate.
    fn launch_geometry(&self) -> Result<LaunchGeometry> {
        let frame = *self.system.object_frame();
        let radius = self.pupil_radius()?;
        // Entrance pupil position in front of the first vertex, which the
        // stop's index fixes even when the stop has no clear aperture. A
        // telecentric object space (pupil at infinity) has no such plane, so
        // the launch names points on the stop itself instead.
        let telecentric = self.is_telecentric_object_space();
        let along = self.pupil_position_mm.filter(|d| d.is_finite()).unwrap_or(0.0);
        let z_pupil = if telecentric { self.stop_plane_z(&frame) } else { -along };
        // Never launch inside the system: a virtual pupil plane (behind the
        // first vertex) moves the launch plane out in front instead, and the
        // transverse offset is extrapolated along the ray.
        let margin = 1.0_f64.max(0.01 * along.abs());
        let z_launch = match self.system.conjugate() {
            Conjugate::Infinite => {
                let plane = z_pupil.min(-margin);
                // A concave front surface, such as a telescope's primary, has
                // its rim in front of its vertex. A ray launched behind the rim
                // would miss the surface.
                let rim = self.front_rim_z(&frame, radius);
                if rim <= plane { rim - margin } else { plane }
            }
            Conjugate::Finite { distance_mm } => -distance_mm,
        };
        Ok(LaunchGeometry {
            frame,
            radius,
            z_pupil,
            z_launch,
            margin,
            telecentric,
        })
    }

    /// The lowest z the rim of the first surface reaches in the launch frame, in
    /// mm. A surface without a clear aperture counts out to `radius`.
    fn front_rim_z(&self, frame: &taffeta_core::frame::Frame, radius: f64) -> f64 {
        let Some(first) = self.system.surfaces().first() else {
            return 0.0;
        };
        let reach = first.semi_diameter_mm().filter(|r| r.is_finite()).unwrap_or(radius);
        (0..8)
            .filter_map(|step| {
                let (sin, cos) = (f64::from(step) * std::f64::consts::FRAC_PI_4).sin_cos();
                let (x, y) = (reach * cos, reach * sin);
                let z = first.surface.geometry.sag(x, y)?;
                let global = first.frame().to_global_point(Vec3::new(x, y, z));
                Some(frame.to_local_point(global).z)
            })
            .fold(0.0, f64::min)
    }

    /// The z of the stop's vertex in the first surface's frame, in mm, or `0`
    /// without a stop.
    fn stop_plane_z(&self, frame: &taffeta_core::frame::Frame) -> f64 {
        let vertex = self
            .stop_index()
            .and_then(|stop| self.system.surfaces().get(stop))
            .map(|surface| surface.vertex());
        vertex.map_or(0.0, |point| frame.to_local_point(point).z)
    }

    /// The ray for a field and pupil coordinate, best effort.
    ///
    /// With [`AimingMode::Paraxial`] the ray is the exact paraxial one; with
    /// [`AimingMode::RealIterative`] it is the converged real-ray launch, or
    /// the best launch found when the stop cannot be reached.
    ///
    /// # Errors
    /// [`SeqError::FieldConjugateMismatch`] for a field that does not fit the
    /// conjugate, [`SeqError::NoStop`] when nothing defines the pupil radius,
    /// and [`SeqError::Core`] for a refused ray.
    pub fn launch(&self, field: Field, pupil: Pupil) -> Result<Ray> {
        Ok(self.aim(field, pupil)?.ray)
    }

    /// Aims a ray and reports how well it hit the stop.
    ///
    /// # Errors
    /// As [`Launcher::launch`].
    pub fn aim(&self, field: Field, pupil: Pupil) -> Result<AimOutcome> {
        self.for_field(field)?.aim(pupil)
    }

    /// This launcher with one field's launch geometry already worked out.
    ///
    /// [`Launcher::aim`] derives the object frame, the pupil radius and plane,
    /// the launch plane and the pupil position for every call, and a bundle
    /// analysis samples one field hundreds or thousands of times. None of that
    /// depends on the pupil coordinate, so caching it per field produces the
    /// same ray for the same bits and simply stops paying for it once per
    /// sample.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] when nothing defines the pupil radius, and
    /// [`SeqError::FieldConjugateMismatch`] for a field that does not fit the
    /// conjugate.
    pub fn for_field<'l>(&'l self, field: Field) -> Result<FieldLauncher<'l, 'a>> {
        Ok(FieldLauncher {
            launcher: self,
            field,
            geometry: self.launch_geometry()?,
        })
    }

    /// Launches and traces one ray.
    ///
    /// With [`AimingMode::RealIterative`], an unreachable pupil point returns a
    /// blocked [`TraceResult`] with [`BlockReason::Unreachable`] rather than
    /// tracing a substitute ray.
    ///
    /// # Errors
    /// As [`Launcher::launch`], plus the core errors of [`crate::trace::trace`].
    pub fn trace(&self, field: Field, pupil: Pupil) -> Result<TraceResult> {
        let outcome = self.aim(field, pupil)?;
        if let Some(reason) = self.unreachable_reason(&outcome) {
            return Ok(unreachable_trace(outcome.ray, reason));
        }
        trace::trace(self.system, &outcome.ray)
    }

    /// The paraxial launch for a field and pupil.
    fn paraxial_ray(&self, field: Field, pupil: Pupil, geometry: &LaunchGeometry) -> Result<Ray> {
        field.check_conjugate(self.system.conjugate())?;
        let offset = Vec3::new(pupil.px * geometry.radius, pupil.py * geometry.radius, 0.0);
        match self.system.conjugate() {
            Conjugate::Infinite => {
                let direction = field.direction().ok_or(SeqError::FieldConjugateMismatch {
                    field: field.name(),
                    conjugate: "infinite",
                })?;
                // Launch on the plane through `z_launch`, offset so that the
                // backward extension crosses the pupil point exactly.
                let dz = geometry.z_launch - geometry.z_pupil;
                let slope = Vec3::new(direction.x / direction.z, direction.y / direction.z, 0.0);
                let origin = offset + slope * dz + Vec3::new(0.0, 0.0, geometry.z_launch);
                let global = geometry
                    .frame
                    .to_global_ray(&Ray::new(origin, direction, self.wavelength_nm, 1.0)?)?;
                Ok(global)
            }
            Conjugate::Finite { distance_mm } => {
                let height = field.height_mm().ok_or(SeqError::FieldConjugateMismatch {
                    field: field.name(),
                    conjugate: "finite",
                })?;
                let origin = Vec3::new(height.x, height.y, -distance_mm);
                let target = offset + Vec3::new(0.0, 0.0, geometry.z_pupil);
                if geometry.telecentric {
                    // The pupil is at infinity, so the pupil plane above *is*
                    // the stop: solve for the object-space direction whose
                    // paraxial trace crosses it at the target. The chief ray
                    // then leaves the object parallel to the axis, which is
                    // what makes the launch telecentric rather than merely
                    // aimed at the first surface plane.
                    let stop = self.stop_index().ok_or(SeqError::NoStop)?;
                    let (ux, uy) = self
                        .paraxial
                        .launch_slope_at(stop, (height.x, height.y), (target.x, target.y))?;
                    let global = geometry.frame.to_global_ray(&Ray::new(
                        origin,
                        Vec3::new(ux, uy, 1.0),
                        self.wavelength_nm,
                        1.0,
                    )?)?;
                    return Ok(global);
                }
                let delta = target - origin;
                if delta.norm() < 1e-12 {
                    return Err(SeqError::Analysis(
                        "the object point coincides with the entrance pupil centre".into(),
                    ));
                }
                let global = geometry
                    .frame
                    .to_global_ray(&Ray::new(origin, delta, self.wavelength_nm, 1.0)?)?;
                Ok(global)
            }
        }
    }

    /// The residual `(dx, dy)` of a trial launch at the stop, or `None` when the
    /// stop is not reached.
    ///
    /// The clear apertures do not count here. A pupil point that is vignetted in
    /// front of the stop still has its own ray, and that is the ray to find: the
    /// trace that uses it blocks it. A search that stopped at the apertures would
    /// find no such ray and settle for another point's.
    fn residual(&self, ray: &Ray, stop: usize, target: (f64, f64)) -> Result<Option<(f64, f64)>> {
        let hit = trace::unclipped_hit(self.system, ray, stop)?;
        Ok(hit.map(|local| (local.x - target.0, local.y - target.1)))
    }

    /// Aims at the real stop hit of the requested pupil point: the damped
    /// Gauss-Newton from the paraxial launch, and the multi-start fallback
    /// behind it.
    fn iterate(&self, field: Field, pupil: Pupil, geometry: &LaunchGeometry, start: Ray) -> Result<AimOutcome> {
        let Some(stop) = self.stop_index() else {
            return Ok(AimOutcome {
                ray: start,
                residual_mm: None,
                iterations: 0,
                converged: false,
                path: AimPath::Newton,
            });
        };
        let stop_radius = self.stop_radius()?;
        let asked = (pupil.px * stop_radius, pupil.py * stop_radius);
        // On the edge of the stop, half the tolerance goes into aiming inside it and
        // less than half into the solve. The ray then passes in every tracer, and
        // still lands within the tolerance of the point asked for.
        let target = self.inside_stop(asked, (0.5 * self.tolerance_mm).max(self.round_off_mm(geometry)));
        let tolerance = if target == asked {
            self.tolerance_mm
        } else {
            0.4 * self.tolerance_mm
        };
        let finite = self.system.conjugate().distance_mm().is_finite();

        // The two parameters: the launch offset for an infinite object, the
        // direction's transverse components for a finite one.
        let build = |parameters: (f64, f64)| -> Result<Ray> {
            let mut local = geometry.frame.to_local_ray(&start)?;
            if finite {
                local.direction = Vec3::new(parameters.0, parameters.1, 1.0).normalize();
            } else {
                local.origin.x = parameters.0;
                local.origin.y = parameters.1;
            }
            Ok(geometry.frame.to_global_ray(&local)?)
        };
        let seed = launch_parameters(geometry, &start, finite);
        let limit = geometry.margin.min(geometry.radius.max(1e-3));

        let direct = self.newton(&build, seed, stop, target, limit, tolerance)?;
        let mut best = direct.into_outcome(AimPath::Newton);
        let chief = (pupil.px, pupil.py) == (0.0, 0.0);
        // Whether to stop at an outcome. The chief ray must also get to the stop.
        let settled = |outcome: &AimOutcome| -> Result<bool> {
            Ok(outcome.converged && (!chief || trace::trace(self.system, &outcome.ray)?.record(stop).is_some()))
        };
        if !self.multi_start || settled(&best)? {
            return Ok(best);
        }
        for (index, start_parameters) in self
            .fallback_starts(field, geometry, seed, target, stop_radius)
            .into_iter()
            .enumerate()
        {
            let run = self.newton(&build, start_parameters, stop, target, limit, tolerance)?;
            let outcome = run.into_outcome(AimPath::MultiStart { index });
            if settled(&outcome)? {
                return Ok(outcome);
            }
            if !best.converged && (outcome.converged || closer(&outcome, &best)) {
                best = outcome;
            }
        }
        Ok(best)
    }

    /// The launches the multi-start fallback tries, in order.
    ///
    /// Each is a pair of the same parameters the Gauss-Newton works in, so the
    /// fallback is the same solver from a different start. The list is built
    /// from the two sizes a paraxial pupil can be wrong by:
    ///
    /// - a ladder along the field's own meridional direction, from half of the
    ///   parameter's scale down to a part in `2^FALLBACK_STEPS`. A wide field's
    ///   pupil aberration grows with the field's tangent, so the correction a
    ///   start needs is a *fraction* of the field's parameter, and halving
    ///   walks that fraction down until a start reaches the stop at all — which
    ///   is what the Gauss-Newton needs to have anything to differentiate;
    /// - the two coarser halvings sideways, so a start that is off in the
    ///   sagittal direction is covered too;
    /// - the straight line at the target, which ignores the surfaces
    ///   altogether and is the better guess when a strongly curved front
    ///   element puts the paraxial pupil plane far from the real one.
    ///
    /// The scale the ladder starts from is the field's own parameter, floored
    /// by the pupil's, so an on-axis field still gets a pupil-sized ladder.
    fn fallback_starts(
        &self,
        field: Field,
        geometry: &LaunchGeometry,
        seed: (f64, f64),
        target: (f64, f64),
        stop_radius: f64,
    ) -> Vec<(f64, f64)> {
        let (meridional, sagittal) = self.launch_axes(field);
        let unit = self.parameter_scale(geometry, seed, stop_radius);
        let mut starts = Vec::with_capacity(2 * FALLBACK_STEPS as usize + 5);
        for halving in 1..=FALLBACK_STEPS {
            let step = unit * 2f64.powi(-(halving as i32));
            starts.push(offset_parameter(seed, meridional, step));
            starts.push(offset_parameter(seed, meridional, -step));
        }
        for halving in [3, 5] {
            let step = unit * 2f64.powi(-halving);
            starts.push(offset_parameter(seed, sagittal, step));
            starts.push(offset_parameter(seed, sagittal, -step));
        }
        if let Some(straight) = self.straight_line_start(field, geometry, target) {
            starts.push(straight);
        }
        starts
    }

    /// The meridional and sagittal unit directions of a field in the launch
    /// parameters.
    ///
    /// The launch parameters move with the transverse coordinates of the
    /// object-space geometry, so the field's own transverse direction is the
    /// meridional one: a field tilted in `y` moves the real pupil in `y`. An
    /// on-axis field has no direction of its own, so it takes `x`.
    fn launch_axes(&self, field: Field) -> ((f64, f64), (f64, f64)) {
        let transverse = match self.system.conjugate() {
            Conjugate::Finite { .. } => field.height_mm().map(|height| (height.x, height.y)),
            Conjugate::Infinite => field.direction().map(|direction| (direction.x, direction.y)),
        }
        .unwrap_or((0.0, 0.0));
        let magnitude = transverse.0.hypot(transverse.1);
        let meridional = if magnitude > 0.0 {
            (transverse.0 / magnitude, transverse.1 / magnitude)
        } else {
            (1.0, 0.0)
        };
        (meridional, (-meridional.1, meridional.0))
    }

    /// The scale of one launch parameter, in its own units: the field's own
    /// magnitude, floored by the pupil's.
    ///
    /// The pupil sizes it so that an on-axis field, whose parameter is nearly
    /// zero, still gets a ladder wide enough to move the ray across the stop.
    fn parameter_scale(&self, geometry: &LaunchGeometry, seed: (f64, f64), stop_radius: f64) -> f64 {
        let pupil = match self.system.conjugate() {
            Conjugate::Infinite => geometry.radius,
            Conjugate::Finite { distance_mm } => {
                let plane = self.stop_plane_z(&geometry.frame);
                let reach = (plane + distance_mm).abs().max(1e-12);
                stop_radius / reach
            }
        };
        seed.0.hypot(seed.1).max(pupil).max(1e-12)
    }

    /// The launch that would cross the target if no surface bent the ray: the
    /// straight line from the object point, or from the launch plane along the
    /// field's own direction, to the target point on the stop.
    fn straight_line_start(&self, field: Field, geometry: &LaunchGeometry, target: (f64, f64)) -> Option<(f64, f64)> {
        let z_stop = self.stop_plane_z(&geometry.frame);
        match self.system.conjugate() {
            Conjugate::Finite { distance_mm } => {
                let height = field.height_mm()?;
                let dz = z_stop + distance_mm;
                (dz.abs() > 1e-12).then(|| ((target.0 - height.x) / dz, (target.1 - height.y) / dz))
            }
            Conjugate::Infinite => {
                let direction = field.direction()?;
                let slope = (direction.x / direction.z, direction.y / direction.z);
                let travel = z_stop - geometry.z_launch;
                Some((target.0 - slope.0 * travel, target.1 - slope.1 * travel))
            }
        }
    }

    /// The point of the stop to aim at instead of `point`: itself, or a point
    /// `slack_mm` inside when it lies on the edge. See [`crate::stop_edge`].
    fn inside_stop(&self, point: (f64, f64), slack_mm: f64) -> (f64, f64) {
        self.stop_index()
            .and_then(|stop| self.system.surfaces().get(stop)?.surface.aperture.as_ref())
            .map_or(point, |aperture| stop_edge::inside_edge(aperture, point, slack_mm))
    }

    /// How far round-off can move the stop hit of a launch.
    fn round_off_mm(&self, geometry: &LaunchGeometry) -> f64 {
        let object = match self.system.conjugate() {
            Conjugate::Finite { distance_mm } => distance_mm.abs(),
            Conjugate::Infinite => 0.0,
        };
        let reach = [geometry.radius, geometry.z_pupil.abs(), geometry.z_launch.abs(), object];
        ROUND_OFF * reach.into_iter().fold(0.0, f64::max)
    }

    /// The pupil of a paraxial launch, kept inside the stop's edge by round-off.
    ///
    /// Aberration still carries the ray where it will. Only a launch that meets the
    /// stop where the paraxial model says, as with a stop in front, gains from it.
    fn paraxial_pupil(&self, pupil: Pupil, geometry: &LaunchGeometry) -> Pupil {
        let (Ok(stop), Ok(defined)) = (self.stop_radius(), self.stop_pupil_radius()) else {
            return pupil;
        };
        // One pupil unit on the stop, which an override of the pupil's radius scales.
        let radius = stop * (geometry.radius / defined);
        let point = (pupil.px * radius, pupil.py * radius);
        let aimed = self.inside_stop(point, self.round_off_mm(geometry));
        if aimed == point {
            pupil
        } else {
            Pupil::new(aimed.0 / radius, aimed.1 / radius)
        }
    }

    /// One damped Gauss-Newton run on the two launch coordinates, aiming at the
    /// real stop hit of the requested pupil point.
    fn newton(
        &self,
        build: &impl Fn((f64, f64)) -> Result<Ray>,
        start: (f64, f64),
        stop: usize,
        target: (f64, f64),
        limit: f64,
        tolerance_mm: f64,
    ) -> Result<NewtonRun> {
        let mut parameters = start;
        let mut best = (parameters, build(parameters)?, f64::INFINITY);
        let mut lambda = 1e-3_f64;
        let mut iterations = 0;
        let step = 1e-4_f64;

        for _ in 0..self.max_iterations {
            iterations += 1;
            let ray = build(parameters)?;
            let Some(residual) = self.residual(&ray, stop, target)? else {
                // The stop is not reached: back off toward the best launch.
                parameters = (0.5 * (parameters.0 + best.0.0), 0.5 * (parameters.1 + best.0.1));
                lambda *= 4.0;
                continue;
            };
            let error = residual.0.hypot(residual.1);
            if error < best.2 {
                best = (parameters, ray, error);
                lambda = (lambda * 0.5).max(1e-9);
            }
            if error < tolerance_mm {
                return Ok(NewtonRun {
                    ray,
                    residual_mm: Some(error),
                    iterations,
                    converged: true,
                });
            }
            // Numerical Jacobian: rows are the residual components, columns the
            // two parameters.
            let mut jacobian = [[0.0_f64; 2]; 2];
            for (column, shift) in [(0usize, (step, 0.0)), (1usize, (0.0, step))] {
                let perturbed = (parameters.0 + shift.0, parameters.1 + shift.1);
                let probe = build(perturbed)?;
                let Some(r) = self.residual(&probe, stop, target)? else {
                    jacobian[0][column] = f64::NAN;
                    continue;
                };
                jacobian[0][column] = (r.0 - residual.0) / step;
                jacobian[1][column] = (r.1 - residual.1) / step;
            }
            if jacobian.iter().flatten().any(|v| !v.is_finite()) {
                lambda *= 4.0;
                continue;
            }
            // Normal equations (JᵀJ + λI) δ = Jᵀ r.
            let a11 = jacobian[0][0] * jacobian[0][0] + jacobian[1][0] * jacobian[1][0] + lambda;
            let a12 = jacobian[0][0] * jacobian[0][1] + jacobian[1][0] * jacobian[1][1];
            let a22 = jacobian[0][1] * jacobian[0][1] + jacobian[1][1] * jacobian[1][1] + lambda;
            let b1 = jacobian[0][0] * residual.0 + jacobian[1][0] * residual.1;
            let b2 = jacobian[0][1] * residual.0 + jacobian[1][1] * residual.1;
            let determinant = a11 * a22 - a12 * a12;
            if determinant.abs() < 1e-18 {
                lambda *= 4.0;
                continue;
            }
            let delta1 = (a22 * b1 - a12 * b2) / determinant;
            let delta2 = (a11 * b2 - a12 * b1) / determinant;
            let length = (delta1 * delta1 + delta2 * delta2).sqrt();
            let scale = if length > limit { limit / length } else { 1.0 };
            parameters = (parameters.0 - delta1 * scale, parameters.1 - delta2 * scale);
        }

        let residual = self.residual(&best.1, stop, target)?;
        Ok(NewtonRun {
            ray: best.1,
            residual_mm: residual.map(|r| r.0.hypot(r.1)),
            iterations,
            converged: best.2 < tolerance_mm,
        })
    }
}

/// One field's launches, with the geometry they share already worked out.
///
/// Built by [`Launcher::for_field`]. Only the launch geometry is cached — the
/// system, the paraxial model, the mode and the tolerances are the launcher's,
/// borrowed — so a ray from here is the ray [`Launcher::aim`] would produce,
/// for one field's worth of setup instead of one pupil sample's.
#[derive(Debug, Clone, Copy)]
pub struct FieldLauncher<'l, 's> {
    launcher: &'l Launcher<'s>,
    field: Field,
    geometry: LaunchGeometry,
}

impl FieldLauncher<'_, '_> {
    /// The field these launches are for.
    #[must_use]
    pub fn field(&self) -> Field {
        self.field
    }

    /// The launcher they came from.
    #[must_use]
    pub fn launcher(&self) -> &Launcher<'_> {
        self.launcher
    }

    /// The ray for a pupil coordinate, best effort.
    ///
    /// # Errors
    /// As [`Launcher::launch`].
    pub fn launch(&self, pupil: Pupil) -> Result<Ray> {
        Ok(self.aim(pupil)?.ray)
    }

    /// Aims a ray and reports how well it hit the stop.
    ///
    /// # Errors
    /// As [`Launcher::launch`].
    pub fn aim(&self, pupil: Pupil) -> Result<AimOutcome> {
        let launcher = self.launcher;
        if launcher.mode == AimingMode::Paraxial {
            let ray = launcher.paraxial_ray(
                self.field,
                launcher.paraxial_pupil(pupil, &self.geometry),
                &self.geometry,
            )?;
            return Ok(AimOutcome {
                ray,
                residual_mm: None,
                iterations: 0,
                converged: true,
                path: AimPath::Paraxial,
            });
        }
        let ray = launcher.paraxial_ray(self.field, pupil, &self.geometry)?;
        launcher.iterate(self.field, pupil, &self.geometry, ray)
    }
}

/// What one damped Gauss-Newton run found.
#[derive(Debug, Clone, Copy)]
struct NewtonRun {
    ray: Ray,
    residual_mm: Option<f64>,
    iterations: usize,
    converged: bool,
}

impl NewtonRun {
    /// Labels the run with the path that started it.
    fn into_outcome(self, path: AimPath) -> AimOutcome {
        AimOutcome {
            ray: self.ray,
            residual_mm: self.residual_mm,
            iterations: self.iterations,
            converged: self.converged,
            path,
        }
    }
}

/// The two launch parameters of a ray: the launch point's transverse offset in
/// the first surface's frame for an infinite object, the object-space
/// direction's transverse components for a finite one.
fn launch_parameters(geometry: &LaunchGeometry, ray: &Ray, finite: bool) -> (f64, f64) {
    if finite {
        let local = geometry.frame.to_local_direction(ray.direction);
        (local.x / local.z, local.y / local.z)
    } else {
        let local = geometry.frame.to_local_point(ray.origin);
        (local.x, local.y)
    }
}

/// Moves a pair of launch parameters `step` along `direction`.
fn offset_parameter(seed: (f64, f64), direction: (f64, f64), step: f64) -> (f64, f64) {
    (seed.0 + step * direction.0, seed.1 + step * direction.1)
}

/// Whether `candidate` is the better miss than `current`: a launch that reaches
/// the stop beats one that does not, and a smaller residual beats a larger one.
fn closer(candidate: &AimOutcome, current: &AimOutcome) -> bool {
    match (candidate.residual_mm, current.residual_mm) {
        (Some(candidate), Some(current)) => candidate < current,
        (Some(_), None) => true,
        _ => false,
    }
}

/// Where and how wide the launch plane is, in the first surface's frame.
#[derive(Debug, Clone, Copy)]
struct LaunchGeometry {
    frame: taffeta_core::frame::Frame,
    radius: f64,
    z_pupil: f64,
    z_launch: f64,
    margin: f64,
    telecentric: bool,
}

fn unreachable_trace(ray: Ray, reason: BlockReason) -> TraceResult {
    TraceResult {
        start: ray,
        records: Vec::new(),
        blocked: Some(reason),
        total_internal_reflections: 0,
        exit: ray,
        opl_mm: 0.0,
        path_mm: 0.0,
        throughput: 0.0,
    }
}

fn unreachable_bundle_ray(ray: Ray, reason: BlockReason) -> crate::BundleRay {
    crate::BundleRay {
        summary: TraceSummary {
            blocked: Some(reason),
            total_internal_reflections: 0,
            exit: ray,
            opl_mm: 0.0,
            path_mm: 0.0,
            throughput: 0.0,
            reached: 0,
        },
        image: None,
    }
}
