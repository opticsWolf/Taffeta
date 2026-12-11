// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/types.rs (MIT OR Apache-2.0).
//! Basic ray types. Lengths are in mm, wavelengths in nm.
//!
//! Pupil, field and bounce-history types from OpticsLab belong to the
//! sequential engine and live in `taffeta-seq`.

use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};

/// 3D vector in mm (positions) or unitless (directions).
pub type Vec3 = nalgebra::Vector3<f64>;
/// 2D vector.
pub type Vec2 = nalgebra::Vector2<f64>;

/// A geometric ray with a unit direction.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Ray {
    /// Origin in mm.
    pub origin: Vec3,
    /// Unit direction.
    pub direction: Vec3,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Carried power or weight (1.0 for a fresh ray).
    pub energy: f64,
}

impl Ray {
    /// Creates a ray, normalizing `direction`.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if any input is non-finite or the
    /// direction is (near) zero; [`Error::InvalidParameter`] if the wavelength
    /// is not positive or the energy is negative.
    #[inline]
    pub fn new(origin: Vec3, direction: Vec3, wavelength_nm: f64, energy: f64) -> Result<Self> {
        if !origin.iter().all(|v| v.is_finite()) || !direction.iter().all(|v| v.is_finite()) {
            return Err(Error::NumericalSingularity("ray origin or direction is non-finite".into()));
        }
        let norm = direction.norm();
        if norm < 1e-15 {
            return Err(Error::NumericalSingularity("ray direction has zero length".into()));
        }
        if !(wavelength_nm.is_finite() && wavelength_nm > 0.0) {
            return Err(Error::InvalidParameter(format!("wavelength must be positive, got {wavelength_nm} nm")));
        }
        if !(energy.is_finite() && energy >= 0.0) {
            return Err(Error::InvalidParameter(format!("energy must be non-negative, got {energy}")));
        }
        Ok(Self { origin, direction: direction / norm, wavelength_nm, energy })
    }

    /// Point at parameter `t` (mm along the ray).
    #[must_use]
    #[inline]
    pub fn at(&self, t: f64) -> Vec3 {
        self.origin + self.direction * t
    }

    /// Vacuum wavelength in mm.
    #[must_use]
    pub fn wavelength_mm(&self) -> f64 {
        self.wavelength_nm * 1e-6
    }
}

/// A ray-surface intersection.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Hit {
    /// Ray parameter of the hit in mm.
    pub t: f64,
    /// Hit point in mm.
    pub point: Vec3,
    /// Unit surface normal, oriented against the incident ray
    /// (`direction · normal <= 0`).
    pub normal: Vec3,
    /// Whether the ray arrived from the surface's front (-z local) side.
    pub front_face: bool,
}

/// Standard spectral lines, vacuum wavelengths in nm.
pub mod lines {
    /// Helium d line.
    pub const D: f64 = 587.5618;
    /// Mercury e line.
    pub const E: f64 = 546.0740;
    /// Hydrogen F line.
    pub const F: f64 = 486.1327;
    /// Hydrogen C line.
    pub const C: f64 = 656.2725;
    /// Mercury g line.
    pub const G: f64 = 435.8343;
    /// Mercury i line.
    pub const I: f64 = 365.0146;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_normalizes_direction() -> Result<()> {
        let r = Ray::new(Vec3::zeros(), Vec3::new(0.0, 3.0, 4.0), lines::D, 1.0)?;
        assert!((r.direction.norm() - 1.0).abs() < 1e-15);
        assert!((r.at(5.0) - Vec3::new(0.0, 3.0, 4.0)).norm() < 1e-12);
        Ok(())
    }

    #[test]
    fn new_rejects_bad_input() {
        assert!(Ray::new(Vec3::zeros(), Vec3::zeros(), 500.0, 1.0).is_err());
        assert!(Ray::new(Vec3::zeros(), Vec3::z(), 0.0, 1.0).is_err());
        assert!(Ray::new(Vec3::zeros(), Vec3::z(), 500.0, -1.0).is_err());
        assert!(Ray::new(Vec3::new(f64::NAN, 0.0, 0.0), Vec3::z(), 500.0, 1.0).is_err());
    }
}
