//! Conical surfaces: the axicon, with a sharp or a rounded tip.
//!
//! ```text
//! sharp tip:    z = m·r
//! rounded tip:  z = c·r² / (1 + √(1 − (1+k)c²r²)),
//!               c = sign(m)/R_tip,  k = −1 − 1/m²
//! ```
//!
//! The rounded form is the hyperboloid whose vertex radius is the tip radius
//! and whose asymptotic slope is `m`: real axicons are polished to it, and it
//! is an ordinary conic everywhere, including on the axis.
//!
//! A sharp tip has no surface normal at `r = 0`. A ray landing there exactly
//! takes the axial normal, so the axial ray of a centred system passes
//! straight through; every other ray sees the cone.

use nalgebra::Matrix3;

use super::{Conic, Geometry, Shape, make_hit, shape_operator_from_derivatives};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray, Vec3};

/// Radii below this (mm) are at the tip.
const TIP_RADIUS: f64 = 1e-12;

/// A cone about the axis, with an optional hyperbolic rounding of the tip.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Axicon {
    /// Slope `dz/dr` of the cone, the tangent of its base angle. Positive
    /// slopes put the rim at larger `z` than the tip.
    pub slope: f64,
    /// Radius of curvature of the tip in mm; 0 for a sharp tip.
    pub tip_radius_mm: f64,
}

impl Axicon {
    /// An axicon from its slope and tip radius (0 for a sharp tip).
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if the slope is zero or non-finite, or the
    /// tip radius is negative or non-finite.
    pub fn new(slope: f64, tip_radius_mm: f64) -> Result<Self> {
        if !slope.is_finite() || slope == 0.0 {
            return Err(Error::InvalidSurface(format!(
                "axicon slope must be finite and non-zero, got {slope}"
            )));
        }
        if !tip_radius_mm.is_finite() || tip_radius_mm < 0.0 {
            return Err(Error::InvalidSurface(format!(
                "axicon tip radius must be finite and not negative, got {tip_radius_mm} mm"
            )));
        }
        Ok(Self { slope, tip_radius_mm })
    }

    /// A sharp axicon from the base angle in degrees between the cone and the
    /// plane perpendicular to the axis.
    ///
    /// # Errors
    /// See [`Axicon::new`].
    pub fn from_base_angle_deg(angle_deg: f64) -> Result<Self> {
        if angle_deg.is_nan() || angle_deg.abs() >= 90.0 {
            return Err(Error::InvalidSurface(format!(
                "axicon base angle must lie between −90° and 90°, got {angle_deg}°"
            )));
        }
        Self::new(angle_deg.to_radians().tan(), 0.0)
    }

    /// The hyperboloid of a rounded tip, or `None` for a sharp one.
    fn rounded(&self) -> Option<Conic> {
        if self.tip_radius_mm == 0.0 {
            return None;
        }
        Conic::from_curvature(
            self.slope.signum() / self.tip_radius_mm,
            -1.0 - 1.0 / (self.slope * self.slope),
        )
        .ok()
    }

    /// The hit at ray parameter `t` on the sharp cone, if that root is on the
    /// real nappe rather than its mirror image through the tip.
    fn sharp_hit(&self, ray: &Ray, t: f64) -> Option<Hit> {
        if !t.is_finite() {
            return None;
        }
        let point = ray.at(t);
        let on_cone = self.sag(point.x, point.y)?;
        // The mirrored nappe is off by 2·|z|; the real one by round-off.
        let tolerance = 1e-9 * (1.0 + point.norm() + t.abs() * f64::EPSILON * 1e9);
        if (point.z - on_cone).abs() > tolerance {
            return None;
        }
        Some(make_hit(ray, t, point, self.normal(&point)?))
    }
}

impl Geometry for Axicon {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        match self.rounded() {
            Some(conic) => conic.sag(x, y),
            None => {
                let z = self.slope * x.hypot(y);
                z.is_finite().then_some(z)
            }
        }
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        if let Some(conic) = self.rounded() {
            return conic.sag_gradient(x, y);
        }
        let r = x.hypot(y);
        if !r.is_finite() {
            return None;
        }
        if r < TIP_RADIUS {
            return Some((0.0, 0.0));
        }
        Some((self.slope * x / r, self.slope * y / r))
    }

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        if let Some(conic) = self.rounded() {
            return conic.shape_operator(p);
        }
        let (x, y) = (p.x, p.y);
        let r = x.hypot(y);
        if !(r.is_finite() && r >= TIP_RADIUS) {
            // The curvature around the axis is 1/r: unbounded at the tip.
            return None;
        }
        let k = self.slope / (r * r * r);
        Some(shape_operator_from_derivatives(
            self.slope * x / r,
            self.slope * y / r,
            k * y * y,
            -k * x * y,
            k * x * x,
        ))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        if let Some(conic) = self.rounded() {
            return conic.intersect(ray, t_min, aperture);
        }
        // z² = m²(x² + y²) along the ray: a·t² + 2b·t + c = 0.
        let (o, d) = (ray.origin, ray.direction);
        let m2 = self.slope * self.slope;
        let a = d.z * d.z - m2 * (d.x * d.x + d.y * d.y);
        let b = o.z * d.z - m2 * (o.x * d.x + o.y * d.y);
        let c = o.z * o.z - m2 * (o.x * o.x + o.y * o.y);
        let discriminant = b * b - a * c;
        // A ray through the tip is a double root; round-off must not lose it.
        let floor = 16.0 * f64::EPSILON * (b * b + (a * c).abs());
        if discriminant.is_nan() || discriminant < -floor {
            return None;
        }
        let root = discriminant.max(0.0).sqrt();
        // The stable pair: one root from the sum that does not cancel, the
        // other from the product of the roots.
        let sum = -(b + root.copysign(b));
        let hits = [
            (a != 0.0).then(|| self.sharp_hit(ray, sum / a)).flatten(),
            (sum != 0.0).then(|| self.sharp_hit(ray, c / sum)).flatten(),
        ];
        let forward = |hit: &Hit| hit.t >= t_min;
        let clear = |hit: &Hit| aperture.is_none_or(|ap| ap.contains(hit.point.x, hit.point.y));
        let nearest = |a: &Hit, b: &Hit| a.t.total_cmp(&b.t);
        let found = || hits.iter().flatten().copied();
        found()
            .filter(|h| forward(h) && clear(h))
            .min_by(nearest)
            .or_else(|| found().filter(forward).min_by(nearest))
            .or_else(|| found().min_by(|a, b| a.point.norm().total_cmp(&b.point.norm())))
    }

    fn paraxial_curvature(&self) -> f64 {
        // A sharp cone deflects every ray by the same angle and has no power.
        self.rounded().map_or(0.0, |conic| conic.curvature)
    }

    fn is_rotationally_symmetric(&self) -> bool {
        true
    }

    fn shape(&self) -> Option<Shape> {
        Some(Shape::Axicon(*self))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::lines;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn ray(o: [f64; 3], d: [f64; 3]) -> Result<Ray> {
        Ray::new(Vec3::from(o), Vec3::from(d), lines::D, 1.0)
    }

    #[test]
    fn the_sharp_cone_is_hit_on_its_real_nappe() -> TestResult {
        for slope in [0.2, -0.2] {
            let g = Axicon::new(slope, 0.0)?;
            let hit = g
                .intersect(&ray([3.0, 4.0, -20.0], [0.01, -0.02, 1.0])?, 1e-9, None)
                .ok_or("hit")?;
            let expected = slope * hit.point.x.hypot(hit.point.y);
            assert!((hit.point.z - expected).abs() < 1e-12);
            assert!(hit.t > 0.0 && hit.front_face);
        }
        Ok(())
    }

    #[test]
    fn the_axial_ray_meets_the_tip() -> TestResult {
        let g = Axicon::from_base_angle_deg(5.0)?;
        let hit = g
            .intersect(&ray([0.0, 0.0, -7.0], [0.0, 0.0, 1.0])?, 1e-9, None)
            .ok_or("hit")?;
        assert!((hit.t - 7.0).abs() < 1e-12);
        assert!((hit.normal - Vec3::new(0.0, 0.0, -1.0)).norm() < 1e-15);
        assert_eq!(g.paraxial_curvature(), 0.0);
        Ok(())
    }

    #[test]
    fn a_rounded_tip_approaches_the_cone() -> TestResult {
        let g = Axicon::new(0.1, 0.5)?;
        let (slope, _) = g.sag_gradient(1000.0, 0.0).ok_or("gradient")?;
        assert!((slope - 0.1).abs() < 1e-6);
        assert!((g.paraxial_curvature() - 2.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn invalid_axicons_are_refused() {
        assert!(Axicon::new(0.0, 0.0).is_err());
        assert!(Axicon::new(f64::NAN, 0.0).is_err());
        assert!(Axicon::new(0.1, -1.0).is_err());
        assert!(Axicon::from_base_angle_deg(90.0).is_err());
    }
}
