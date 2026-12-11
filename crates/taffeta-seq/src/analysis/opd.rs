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
//! OPD = (offset from the object wavefront) + OPL(ray) − n'·t(ray) − [ OPL(chief) − n'·R ]
//! ```
//!
//! where `t(ray)` is the distance from the ray's image-plane hit back to the
//! sphere (solved exactly for the ray's own geometry, so tilt and defocus are
//! included) and `R` the sphere radius. Rays come from the launcher, so the OPD
//! is defined for whatever aiming mode produced them.
//!
//! Everything is in millimetres internally and reported in waves of the trace
//! wavelength.

use taffeta_core::types::Vec2;

use crate::aiming::{AimingMode, Launcher};
use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};
use crate::system::Conjugate;
use crate::trace::BlockReason;

use super::sampling::{FanAxis, PupilPattern};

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
    /// Radius of the reference sphere in mm.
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
    /// The aiming and trace errors of [`Launcher`], plus
    /// [`SeqError::Analysis`] when the chief ray itself is blocked (there is
    /// then no reference) or the exit pupil is unusable.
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
    /// # Errors
    /// See [`Wavefront::compute`].
    pub fn compute_with(
        launcher: &Launcher<'_>,
        field: Field,
        pattern: PupilPattern,
    ) -> Result<Self> {
        let reference = Reference::build(launcher, field)?;
        let mut samples = Vec::with_capacity(pattern.count());
        for pupil in pattern.points() {
            samples.push(reference.sample(launcher, field, pupil)?);
        }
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
            reference_radius_mm: reference.radius_mm,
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
    pub fn compute(
        launcher: &Launcher<'_>,
        field: Field,
        axis: FanAxis,
        samples: usize,
    ) -> Result<Self> {
        let reference = Reference::build(launcher, field)?;
        let mut points = Vec::with_capacity(samples);
        for pupil in PupilPattern::fan_points(axis, samples) {
            let sample = reference.sample(launcher, field, pupil)?;
            if let Some(waves) = sample.opd_waves {
                let abscissa = match axis {
                    FanAxis::Tangential => pupil.py,
                    FanAxis::Sagittal => pupil.px,
                };
                points.push((abscissa, waves));
            }
        }
        Ok(Self { field, wavelength_nm: launcher.wavelength_nm(), axis, points })
    }
}

/// The chief ray and the reference sphere it defines.
#[derive(Debug, Clone, Copy)]
struct Reference {
    /// Image point of the chief ray, global mm.
    image_point: taffeta_core::types::Vec3,
    /// Exit direction of the chief ray.
    direction: taffeta_core::types::Vec3,
    /// Chief ray's optical path, mm.
    opl_mm: f64,
    /// Launch origin of the chief ray, global mm.
    origin: taffeta_core::types::Vec3,
    /// Reference sphere radius, mm.
    radius_mm: f64,
    /// Index of the image-space medium.
    n_image: f64,
    /// Object-space index (0 when there is no object-side offset term).
    n_object: f64,
    /// Whether the object is at infinity (the launch plane needs a wavefront
    /// offset).
    infinite: bool,
    /// Vacuum wavelength in mm.
    wavelength_mm: f64,
}

impl Reference {
    fn build(launcher: &Launcher<'_>, field: Field) -> Result<Self> {
        let aim = launcher.aim(field, Pupil::on_axis())?;
        let result = crate::trace::trace(launcher.system(), &aim.ray)?;
        if result.blocked.is_some() || result.records.len() != launcher.system().len() {
            return Err(SeqError::Analysis(format!(
                "the chief ray for {:?} is blocked; there is no wavefront reference",
                field
            )));
        }
        let record = result
            .record_at_image(launcher.system())
            .ok_or_else(|| SeqError::Analysis("the chief ray reached no image surface".into()))?;
        let exit_pupil = launcher.paraxial().exit_pupil().ok();
        let radius_mm = exit_pupil
            .map(|p| p.position_mm.abs())
            .filter(|r| r.is_finite() && *r > 0.0)
            .unwrap_or(1e6);
        let n_image = record.n_after;
        let n_object = if matches!(launcher.system().conjugate(), Conjugate::Infinite) {
            launcher.paraxial().object_index()
        } else {
            0.0
        };
        Ok(Self {
            image_point: record.point,
            direction: record.direction,
            opl_mm: result.opl_mm,
            origin: aim.ray.origin,
            radius_mm,
            n_image,
            n_object,
            infinite: matches!(launcher.system().conjugate(), Conjugate::Infinite),
            wavelength_mm: launcher.wavelength_nm() * 1e-6,
        })
    }

    fn sample(&self, launcher: &Launcher<'_>, field: Field, pupil: Pupil) -> Result<PupilSample> {
        let aim = launcher.aim(field, pupil)?;
        let result = crate::trace::trace(launcher.system(), &aim.ray)?;
        let Some(record) = result.record_at_image(launcher.system()) else {
            return Ok(PupilSample {
                pupil,
                image_point: None,
                opl_mm: result.opl_mm,
                opd_mm: None,
                opd_waves: None,
                blocked: result.blocked,
            });
        };
        let blocked = result.blocked;
        let image_point = Vec2::new(record.local.x, record.local.y);
        if blocked.is_some() || result.records.len() != launcher.system().len() {
            return Ok(PupilSample {
                pupil,
                image_point: Some(image_point),
                opl_mm: result.opl_mm,
                opd_mm: None,
                opd_waves: None,
                blocked,
            });
        }
        // Exact distance from the image-plane hit back to the reference sphere
        // along the ray: t² − 2t(Δ·k) + |Δ|² − R² = 0, near root.
        let delta = record.point - self.image_point;
        let along = delta.dot(&record.direction);
        let discriminant = along * along - delta.norm_squared() + self.radius_mm * self.radius_mm;
        if discriminant < 0.0 {
            return Ok(PupilSample {
                pupil,
                image_point: Some(image_point),
                opl_mm: result.opl_mm,
                opd_mm: None,
                opd_waves: None,
                blocked: None,
            });
        }
        let distance_to_sphere = along + discriminant.sqrt();
        let offset = if self.infinite {
            self.n_object * self.direction.dot(&(aim.ray.origin - self.origin))
        } else {
            0.0
        };
        let chief_to_sphere = self.opl_mm - self.n_image * self.radius_mm;
        let opd_mm = offset + result.opl_mm - self.n_image * distance_to_sphere - chief_to_sphere;
        Ok(PupilSample {
            pupil,
            image_point: Some(image_point),
            opl_mm: result.opl_mm,
            opd_mm: Some(opd_mm),
            opd_waves: Some(opd_mm / self.wavelength_mm),
            blocked,
        })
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
