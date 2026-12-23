//! The acylindrical roof profile of a Powell (line‑generator) lens.
//!
//! ```text
//! z = conic_x(x) − slope·|y|
//! ```
//!
//! A conic meridian along `x` (the focusing meridian) plus a roof along `y`:
//! two plane faces meeting at the ridge `y = 0`, each face dropping `slope`
//! millimetres per millimetre from the ridge. A ray crossing either face is
//! deflected by the roof angle whatever its height, so a diverging beam is
//! split into two overlapping fans — the Powell effect. The ridge is a crease:
//! the sag gradient in `y` jumps there, and the vertex curvature in `y` is
//! not defined; paraxially the roof is a constant‑angle deflector with no
//! `y` power, which is what [`Geometry::paraxial_curvatures`] reports
//! (`(cx, 0)`).

use super::{Geometry, Shape, make_hit, newton};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray};

/// A cylindrical conic meridian (`x`) meeting a roof along `y`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AcylindricalRoof {
    /// Curvature along the `x` meridian, `cx = 1/Rx`, in 1/mm.
    pub cx: f64,
    /// Conic constant along the `x` meridian.
    pub kx: f64,
    /// Roof slope `dz/d|y| ≥ 0`: how fast the surface falls from the ridge
    /// per millimetre of `|y|`. 1.0 is a 45° roof face.
    pub slope: f64,
}

impl AcylindricalRoof {
    /// A roof profile from the `x` curvature (1/mm), its conic constant and
    /// the roof slope.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if an input is non-finite or the slope is
    /// negative.
    pub fn from_curvature(cx: f64, kx: f64, slope: f64) -> Result<Self> {
        if ![cx, kx, slope].iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidSurface(format!(
                "acylindrical roof parameters ({cx}, {kx}, {slope}) must be finite"
            )));
        }
        if slope < 0.0 {
            return Err(Error::InvalidSurface(format!(
                "acylindrical roof slope must be non-negative, got {slope}"
            )));
        }
        Ok(Self { cx, kx, slope })
    }

    /// The `x`‑meridian conic sag at `x`.
    fn conic_x_sag(&self, x: f64) -> Option<f64> {
        let sheet = 1.0 - (1.0 + self.kx) * self.cx * self.cx * x * x;
        if sheet.is_nan() || sheet < 0.0 {
            return None;
        }
        Some(self.cx * x * x / (1.0 + sheet.sqrt()))
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.cx, self.kx).ok()
    }
}

impl Geometry for AcylindricalRoof {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::AcylindricalRoof(*self))
    }

    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        Some(self.conic_x_sag(x)? - self.slope * y.abs())
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let sheet = 1.0 - (1.0 + self.kx) * self.cx * self.cx * x * x;
        if sheet.is_nan() || sheet <= 0.0 {
            return None;
        }
        let s = sheet.sqrt();
        // d/dx [C·x²/(1+s)], s = √(1−(1+k)C²x²); reduces to C·x/s at k = 0.
        let dz_dx =
            2.0 * self.cx * x / (1.0 + s) + (1.0 + self.kx) * self.cx.powi(3) * x.powi(3) / (s * (1.0 + s).powi(2));
        let dz_dy = if y > 0.0 {
            -self.slope
        } else if y < 0.0 {
            self.slope
        } else {
            0.0
        };
        Some((dz_dx, dz_dy))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        self.cx
    }

    fn paraxial_curvatures(&self) -> (f64, f64) {
        (self.cx, 0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Vec3, lines};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    #[test]
    fn sag_is_conic_in_x_and_roof_in_y() -> TestResult {
        let g = AcylindricalRoof::from_curvature(1.0 / 40.0, 0.0, 1.0)?;
        // Ridge: roof term vanishes at y=0.
        let at_ridge = g.sag(0.0, 0.0).unwrap_or(f64::NAN);
        assert!(at_ridge.abs() < 1e-15, "{at_ridge}");
        // Sphere sag in x at x=4: (cx x²)/(1+√(1−cx²x²)), cx=0.025.
        let cx: f64 = 1.0 / 40.0;
        let hand = (cx * 16.0) / (1.0 + (1.0 - cx * cx * 16.0).sqrt());
        assert!((g.sag(4.0, 0.0).unwrap_or(f64::NAN) - hand).abs() < 1e-12);
        // Roof falls 1 mm per mm of |y|, symmetric.
        assert!((g.sag(0.0, 3.0).unwrap_or(f64::NAN) + 3.0).abs() < 1e-12);
        assert!((g.sag(0.0, -3.0).unwrap_or(f64::NAN) + 3.0).abs() < 1e-12);
        // Gradient flips sign across the ridge.
        let (_, dy_pos) = g.sag_gradient(0.0, 1.0).unwrap_or((f64::NAN, f64::NAN));
        let (_, dy_neg) = g.sag_gradient(0.0, -1.0).unwrap_or((f64::NAN, f64::NAN));
        assert_eq!((dy_pos, dy_neg), (-1.0, 1.0));
        Ok(())
    }

    #[test]
    fn a_ray_splits_at_the_roof() -> TestResult {
        // A ray in glass travelling +z at y=+2 meets the y>0 face and is
        // deflected by refraction there (checked through Surface in the
        // taffeta tests; here the geometry hit itself).
        let g = AcylindricalRoof::from_curvature(0.0, 0.0, 1.0)?;
        let ray = Ray::new(Vec3::new(0.0, 2.0, -5.0), Vec3::z(), lines::D, 1.0)?;
        let Some(hit) = g.intersect(&ray, 0.0, None) else {
            panic!("the roof face is hit");
        };
        assert!((hit.point.y - 2.0).abs() < 1e-9, "{}", hit.point);
        assert!((hit.point.z + 2.0).abs() < 1e-9, "z = −slope·|y| = −2: {}", hit.point);
        Ok(())
    }
}
