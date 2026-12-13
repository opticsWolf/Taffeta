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
            return Err(Error::NumericalSingularity(
                "ray origin or direction is non-finite".into(),
            ));
        }
        let norm = direction.norm();
        if norm < 1e-15 {
            return Err(Error::NumericalSingularity("ray direction has zero length".into()));
        }
        if !(wavelength_nm.is_finite() && wavelength_nm > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "wavelength must be positive, got {wavelength_nm} nm"
            )));
        }
        if !(energy.is_finite() && energy >= 0.0) {
            return Err(Error::InvalidParameter(format!(
                "energy must be non-negative, got {energy}"
            )));
        }
        Ok(Self {
            origin,
            direction: direction / norm,
            wavelength_nm,
            energy,
        })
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

    /// The smallest ray parameter at which a point of this ray is numerically
    /// distinguishable from its origin, in mm.
    ///
    /// This is the floor a non-sequential search needs instead of a fixed
    /// epsilon, to keep a ray from re-hitting the surface it has just left. The
    /// rounding of a coordinate depends on the coordinate's magnitude, not on the
    /// units of the search: at 1 mm a `f64` resolves 2.2e-16 mm, at 1e4 mm it
    /// resolves 2.2e-12 mm, so a fixed 1e-9 mm floor both skips real hits across
    /// a thin gap and fails to separate a genuine re-hit from rounding a long way
    /// from the origin.
    ///
    /// The bound is [`SELF_HIT_ULPS`] ulps of the largest coordinate of the
    /// origin, divided by the length of the direction: a point at parameter `t`
    /// moves each coordinate by `t·dᵢ`, so it has to move the largest one by
    /// [`SELF_HIT_ULPS`] ulps before it is a different point. Zero for a
    /// non-finite origin, or for a zero direction.
    ///
    /// A ray's origin is where the previous surface was hit, so the answer scales
    /// with the only thing that matters — how well the scene's own coordinates
    /// are resolved there.
    #[must_use]
    #[inline]
    pub fn origin_resolution(&self) -> f64 {
        let largest = self.origin.iter().fold(0.0_f64, |largest, v| largest.max(v.abs()));
        let direction = self.direction.norm();
        if !(largest > 0.0 && largest.is_finite() && direction > 0.0 && direction.is_finite()) {
            return 0.0;
        }
        SELF_HIT_ULPS * largest * f64::EPSILON / direction
    }
}

/// How many ulps of a ray's own coordinates count as a different point.
///
/// A hit point is not a fresh number: it was built as `origin + t·direction`
/// (one rounding per coordinate), taken from the surface's local frame into the
/// world (a 3-term dot product per coordinate, two or three roundings), carried
/// as the next ray's origin, and localized again by the next surface (two or
/// three more roundings). Each stage is at most one ulp of the coordinate's
/// magnitude, so five to seven ulps is what the round trip can cost in the worst
/// case; eight covers that with one ulp to spare, and is still small enough not
/// to skip a gap: 8 ulps of a 100 mm coordinate is 1.8e-13 mm, and 8 ulps of a
/// 10 m coordinate is 1.8e-11 mm.
pub const SELF_HIT_ULPS: f64 = 8.0;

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

    #[test]
    fn the_origin_resolution_scales_with_the_coordinate_magnitude() -> Result<()> {
        // At 100 mm a coordinate resolves 1.4e-14 mm, so eight ulps is 1.1e-13.
        let near = Ray::new(Vec3::new(100.0, 0.0, 0.0), Vec3::z(), 550.0, 1.0)?;
        assert!((near.origin_resolution() - 8.0 * 100.0 * f64::EPSILON).abs() < 1e-20);
        // A hundred times further out, a hundred times coarser: this is the
        // number a fixed epsilon gets wrong.
        let far = Ray::new(Vec3::new(1e6, 0.0, 0.0), Vec3::z(), 550.0, 1.0)?;
        assert!(far.origin_resolution() > 1e-9, "{}", far.origin_resolution());
        // A direction shorter than the normalization scale scales the bound up,
        // because the same coordinate change then takes a longer parameter.
        let skew = Ray {
            direction: Vec3::new(0.0, 0.0, 2.0),
            ..near
        };
        assert!((skew.origin_resolution() - near.origin_resolution() * 0.5).abs() < 1e-20);
        // The origin at the coordinate origin has no rounding to respect.
        let centred = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        assert_eq!(centred.origin_resolution(), 0.0);
        Ok(())
    }
}
