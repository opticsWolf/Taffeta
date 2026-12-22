// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/surface/biconic.rs (MIT OR Apache-2.0).
// Newton stopping follows Optiland, optiland/geometries/newton_raphson.py:
// translated, not copied.
//! Biconic and toroidal surfaces.
//!
//! ```text
//! biconic:  z = (cx·x² + cy·y²) / (1 + √(1 − (1+kx)cx²x² − (1+ky)cy²y²))
//! toroid:   z = Rx − sign(Rx)·√((Rx − zy(y))² − x²),
//!           zy(y) = cy·y² / (1 + √(1 − (1+ky)cy²y²))
//! ```
//!
//! The biconic is the generalisation of the conic to independent `x` and `y`
//! meridians; the toroid sweeps its base curve about an axis parallel to `y`.
//!
//! Changes from OpticsLab:
//! - The vertex sits at the local origin and there is no semi-diameter: the
//!   frame places the surface and the aperture clips it, so the
//!   `r > 1.5·semi` rejection and `RayVignetted` error are gone.
//! - `from_radii` rejects a zero radius instead of silently turning that
//!   meridian into a plane, and accepts an infinite one, as
//!   [`Conic::from_radius`](super::Conic::from_radius) does.
//! - The domain test is `1 − (1+kx)cx²x² − (1+ky)cy²y² >= 0` on the sag and
//!   `> 0` on the gradient, instead of a `1e-12` slack that accepted points
//!   just outside the sheet.
//! - The analytic gradient is kept (it was already analytic here) and takes
//!   the singular limit at the turning point as `None`.
//! - Intersection is the shared [`newton`] routine. A biconic is not a conic,
//!   so the mean-curvature sphere seeds it; the fixed 35-step loop that
//!   started on the vertex plane is gone.

use nalgebra::Matrix3;
use serde::{Deserialize, Serialize};

use super::{Geometry, make_hit, newton, shape_operator_from_derivatives};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray, Vec3};

/// A surface with independent `x` and `y` conic meridians.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Biconic {
    /// Curvature along the `x` meridian, `cx = 1/Rx`, in 1/mm.
    pub cx: f64,
    /// Conic constant along the `x` meridian.
    pub kx: f64,
    /// Curvature along the `y` meridian, `cy = 1/Ry`, in 1/mm.
    pub cy: f64,
    /// Conic constant along the `y` meridian.
    pub ky: f64,
}

impl Biconic {
    /// Biconic from curvatures in 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if an input is non-finite.
    pub fn from_curvature(cx: f64, kx: f64, cy: f64, ky: f64) -> Result<Self> {
        if ![cx, kx, cy, ky].iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidSurface(format!(
                "biconic parameters ({cx}, {kx}, {cy}, {ky}) must be finite"
            )));
        }
        Ok(Self { cx, kx, cy, ky })
    }

    /// Biconic from radii of curvature in mm (`f64::INFINITY` for a flat
    /// meridian).
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if a radius is zero, or an input is NaN or the
    /// conic constants are infinite.
    pub fn from_radii(rx_mm: f64, kx: f64, ry_mm: f64, ky: f64) -> Result<Self> {
        let cx = curvature_from_radius(rx_mm, "x")?;
        let cy = curvature_from_radius(ry_mm, "y")?;
        Self::from_curvature(cx, kx, cy, ky)
    }

    /// `Rx = 1/cx` in mm (infinite for a flat meridian).
    #[must_use]
    pub fn radius_x(&self) -> f64 {
        inverse_or_infinite(self.cx)
    }

    /// `Ry = 1/cy` in mm (infinite for a flat meridian).
    #[must_use]
    pub fn radius_y(&self) -> f64 {
        inverse_or_infinite(self.cy)
    }

    /// `1 − (1+kx)cx²x² − (1+ky)cy²y²`, non-negative on the sag sheet.
    fn sheet(&self, x: f64, y: f64) -> f64 {
        1.0 - (1.0 + self.kx) * self.cx * self.cx * x * x - (1.0 + self.ky) * self.cy * self.cy * y * y
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(0.5 * (self.cx + self.cy), 0.0).ok()
    }
}

impl Geometry for Biconic {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let sheet = self.sheet(x, y);
        if sheet.is_nan() || sheet < 0.0 {
            return None;
        }
        Some((self.cx * x * x + self.cy * y * y) / (1.0 + sheet.sqrt()))
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let sheet = self.sheet(x, y);
        // At the turning point the square root is in the denominator.
        if sheet.is_nan() || sheet <= 0.0 {
            return None;
        }
        let s = sheet.sqrt();
        let one_plus_s = 1.0 + s;
        // z = N/(1+s), so dz = N_x/(1+s) − N·s_x/(1+s)² with
        // s_x = −(1+kx)cx²x/s.
        let num = self.cx * x * x + self.cy * y * y;
        let weight = num / (s * one_plus_s * one_plus_s);
        let zx = 2.0 * self.cx * x / one_plus_s + weight * (1.0 + self.kx) * self.cx * self.cx * x;
        let zy = 2.0 * self.cy * y / one_plus_s + weight * (1.0 + self.ky) * self.cy * self.cy * y;
        Some((zx, zy))
    }

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        let (x, y) = (p.x, p.y);
        let sheet = self.sheet(x, y);
        if sheet.is_nan() || sheet <= 0.0 {
            return None;
        }
        let s = sheet.sqrt();
        let d = 1.0 + s;
        let ax = (1.0 + self.kx) * self.cx * self.cx;
        let ay = (1.0 + self.ky) * self.cy * self.cy;
        let num = self.cx * x * x + self.cy * y * y;
        let inv_sd2 = 1.0 / (s * d * d);
        let w = num * inv_sd2;
        let coeff_x = 2.0 * self.cx / d + w * ax;
        let coeff_y = 2.0 * self.cy / d + w * ay;
        let zx = coeff_x * x;
        let zy = coeff_y * y;

        let factor = w * (1.0 + 3.0 * s) / (sheet * d);
        let wx = 2.0 * self.cx * x * inv_sd2 + factor * ax * x;
        let wy = 2.0 * self.cy * y * inv_sd2 + factor * ay * y;

        let zxx = coeff_x + x * (2.0 * self.cx * ax * x * inv_sd2 + ax * wx);
        let zxy = x * (2.0 * self.cx * ay * y * inv_sd2 + ax * wy);
        let zyy = coeff_y + y * (2.0 * self.cy * ay * y * inv_sd2 + ay * wy);

        Some(shape_operator_from_derivatives(zx, zy, zxx, zxy, zyy))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        0.5 * (self.cx + self.cy)
    }

    fn paraxial_curvatures(&self) -> (f64, f64) {
        (self.cx, self.cy)
    }

    fn biconic(&self) -> Option<Biconic> {
        Some(*self)
    }

    fn is_rotationally_symmetric(&self) -> bool {
        self.cx == self.cy && self.kx == self.ky
    }
}

/// The surface swept by a base conic in the `y`–`z` plane about an axis
/// parallel to `y` at `z = Rx`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Toroidal {
    /// Radius of the rotation in mm; the reciprocal is the `x`-meridian
    /// curvature.
    pub rx_mm: f64,
    /// Curvature of the base curve in the `y`–`z` plane, in 1/mm.
    pub cy: f64,
    /// Conic constant of the base curve.
    pub ky: f64,
}

impl Toroidal {
    /// Toroid from the rotation radius in mm and the base-curve curvature in
    /// 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if the radius is zero or an input is
    /// non-finite.
    pub fn from_curvature(rx_mm: f64, cy: f64, ky: f64) -> Result<Self> {
        if !rx_mm.is_finite() || rx_mm.abs() < 1e-12 {
            return Err(Error::InvalidSurface(format!(
                "toroid rotation radius {rx_mm} mm must be finite and non-zero"
            )));
        }
        if !cy.is_finite() || !ky.is_finite() {
            return Err(Error::InvalidSurface(
                "toroid base-curve parameters must be finite".into(),
            ));
        }
        Ok(Self { rx_mm, cy, ky })
    }

    /// Toroid from the rotation radius and the base-curve radius, in mm
    /// (`f64::INFINITY` for a flat base curve).
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if either radius is zero or an input is
    /// non-finite.
    pub fn from_radii(rx_mm: f64, ry_mm: f64, ky: f64) -> Result<Self> {
        Self::from_curvature(rx_mm, curvature_from_radius(ry_mm, "base")?, ky)
    }

    /// `Ry = 1/cy` in mm (infinite for a flat base curve).
    #[must_use]
    pub fn radius_y(&self) -> f64 {
        inverse_or_infinite(self.cy)
    }

    /// `+1` for a convex-to-−z rotation, `−1` otherwise.
    fn sign(&self) -> f64 {
        if self.rx_mm >= 0.0 { 1.0 } else { -1.0 }
    }

    /// Base-curve sag `zy(y)`.
    fn base_sag(&self, y: f64) -> Option<f64> {
        let sheet = 1.0 - (1.0 + self.ky) * self.cy * self.cy * y * y;
        if sheet.is_nan() || sheet < 0.0 {
            return None;
        }
        Some(self.cy * y * y / (1.0 + sheet.sqrt()))
    }

    /// Base-curve sag `zy(y)` and slope `dzy/dy`.
    fn base_curve(&self, y: f64) -> Option<(f64, f64)> {
        let sheet = 1.0 - (1.0 + self.ky) * self.cy * self.cy * y * y;
        if sheet.is_nan() || sheet <= 0.0 {
            return None;
        }
        let s = sheet.sqrt();
        Some((self.cy * y * y / (1.0 + s), self.cy * y / s))
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(0.5 * (1.0 / self.rx_mm + self.cy), 0.0).ok()
    }
}

impl Geometry for Toroidal {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let zy = self.base_sag(y)?;
        let term = self.rx_mm - zy;
        let radicand = term * term - x * x;
        if radicand.is_nan() || radicand < 0.0 {
            return None;
        }
        Some(self.rx_mm - self.sign() * radicand.sqrt())
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let (zy, dzy) = self.base_curve(y)?;
        let term = self.rx_mm - zy;
        let radicand = term * term - x * x;
        if radicand.is_nan() || radicand <= 0.0 {
            return None;
        }
        let s = radicand.sqrt();
        let sign = self.sign();
        Some((sign * x / s, sign * term * dzy / s))
    }

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        let (x, y) = (p.x, p.y);
        let base_sheet = 1.0 - (1.0 + self.ky) * self.cy * self.cy * y * y;
        if base_sheet.is_nan() || base_sheet <= 0.0 {
            return None;
        }
        let bs = base_sheet.sqrt();
        let zy = self.cy * y * y / (1.0 + bs);
        let dzy = self.cy * y / bs;
        let d2zy = self.cy / (base_sheet * bs);

        let term = self.rx_mm - zy;
        let radicand = term * term - x * x;
        if radicand.is_nan() || radicand <= 0.0 {
            return None;
        }
        let s = radicand.sqrt();
        let inv_s = 1.0 / s;
        let inv_s3 = inv_s / radicand;
        let sign = self.sign();

        let zx = sign * x * inv_s;
        let zy_grad = sign * term * dzy * inv_s;
        let zxx = sign * term * term * inv_s3;
        let zxy = sign * x * term * dzy * inv_s3;
        let zyy = sign * (term * d2zy * inv_s + dzy * dzy * x * x * inv_s3);

        Some(shape_operator_from_derivatives(zx, zy_grad, zxx, zxy, zyy))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        0.5 * (1.0 / self.rx_mm + self.cy)
    }

    fn paraxial_curvatures(&self) -> (f64, f64) {
        (1.0 / self.rx_mm, self.cy)
    }
}

/// `1/R`, with an infinite radius giving a flat (zero-curvature) surface.
fn curvature_from_radius(radius_mm: f64, axis: &str) -> Result<f64> {
    if radius_mm.is_nan() || radius_mm.abs() < 1e-15 {
        return Err(Error::InvalidSurface(format!(
            "the {axis} radius must be finite and non-zero, got {radius_mm} mm"
        )));
    }
    Ok(if radius_mm.is_infinite() { 0.0 } else { 1.0 / radius_mm })
}

fn inverse_or_infinite(curvature: f64) -> f64 {
    if curvature == 0.0 {
        f64::INFINITY
    } else {
        1.0 / curvature
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Vec3, lines};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn ray(o: [f64; 3], d: [f64; 3]) -> Result<Ray> {
        Ray::new(Vec3::from(o), Vec3::from(d), lines::D, 1.0)
    }

    /// Central difference of a sag, in mm per mm.
    fn finite_difference<G: Geometry>(g: &G, x: f64, y: f64) -> (f64, f64) {
        let h = 1e-4;
        let dx = (g.sag(x + h, y).unwrap_or(f64::NAN) - g.sag(x - h, y).unwrap_or(f64::NAN)) / (2.0 * h);
        let dy = (g.sag(x, y + h).unwrap_or(f64::NAN) - g.sag(x, y - h).unwrap_or(f64::NAN)) / (2.0 * h);
        (dx, dy)
    }

    #[test]
    fn symmetric_biconic_matches_the_sphere() -> TestResult {
        let c = 1.0 / 50.0;
        let g = Biconic::from_curvature(c, 0.0, c, 0.0)?;
        for x in [0.0, 3.0, 7.5] {
            for y in [0.0, 4.0, 8.0] {
                let sag = g.sag(x, y).ok_or("sag")?;
                let r = (x * x + y * y).sqrt();
                let sphere = c * r * r / (1.0 + (1.0 - c * c * r * r).sqrt());
                assert!((sag - sphere).abs() < 1e-12, "biconic must match the sphere sag");
            }
        }
        assert!(g.is_rotationally_symmetric());
        assert!((g.paraxial_curvature() - c).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn biconic_gradient_matches_finite_differences() -> TestResult {
        let g = Biconic::from_curvature(1.0 / 60.0, -0.8, 1.0 / 40.0, 0.2)?;
        for (x, y) in [(5.0, 4.0), (0.0, 0.0), (-6.0, 2.5)] {
            let (ax, ay) = g.sag_gradient(x, y).ok_or("gradient")?;
            let (nx, ny) = finite_difference(&g, x, y);
            assert!((ax - nx).abs() < 1e-9, "dz/dx {ax} vs {nx} at ({x}, {y})");
            assert!((ay - ny).abs() < 1e-9, "dz/dy {ay} vs {ny} at ({x}, {y})");
            let z = g.sag(x, y).ok_or("sag")?;
            let n = g.normal(&Vec3::new(x, y, z)).ok_or("normal")?;
            assert!((n.norm() - 1.0).abs() < 1e-12);
            assert!(n.z < 0.0);
        }
        Ok(())
    }

    #[test]
    fn biconic_ray_intersection_is_symmetric() -> TestResult {
        let c = 1.0 / 100.0;
        let g = Biconic::from_curvature(c, 0.0, c, 0.0)?;
        let r = ray([10.0, 0.0, -50.0], [0.0, 0.0, 1.0])?;
        let h = g.intersect(&r, 1e-9, None).ok_or("no hit")?;
        let expected = g.sag(10.0, 0.0).ok_or("sag")?;
        assert!((h.point.x - 10.0).abs() < 1e-9);
        assert!(h.point.y.abs() < 1e-9);
        assert!((h.point.z - expected).abs() < 1e-9);
        assert!((h.t - (50.0 + expected)).abs() < 1e-9);
        assert!(h.front_face);
        Ok(())
    }

    #[test]
    fn astigmatic_biconic_converges_from_the_mean_sphere() -> TestResult {
        // Flat in x, steep in y: the mean-curvature sphere is a poor seed, so
        // the iteration has to walk to the real root.
        let g = Biconic::from_curvature(0.0, 0.0, 1.0 / 40.0, 0.0)?;
        let h = g
            .intersect(&ray([0.0, 10.0, -30.0], [0.0, 0.0, 1.0])?, 1e-9, None)
            .ok_or("no hit")?;
        assert!((h.point.y - 10.0).abs() < 1e-12);
        assert!((h.point.z - g.sag(0.0, 10.0).ok_or("sag")?).abs() < 1e-10);
        assert!((h.normal.norm() - 1.0).abs() < 1e-12 && h.front_face);
        Ok(())
    }

    #[test]
    fn symmetric_biconic_matches_the_conic_intersection() -> TestResult {
        let conic = super::super::Conic::from_radius(70.0, -1.4)?;
        let g = Biconic::from_curvature(
            conic.curvature,
            conic.conic_constant,
            conic.curvature,
            conic.conic_constant,
        )?;
        for (o, d) in [
            ([2.0, 3.0, -30.0], [0.01, 0.0, 1.0]),
            ([0.0, 0.0, -15.0], [0.0, 0.0, 1.0]),
        ] {
            let r = ray(o, d)?;
            let expected = conic.intersect(&r, 1e-9, None).ok_or("no conic hit")?;
            let h = g.intersect(&r, 1e-9, None).ok_or("no hit")?;
            assert!((h.point - expected.point).norm() < 1e-10);
        }
        Ok(())
    }

    #[test]
    fn toroid_gradient_matches_finite_differences() -> TestResult {
        let g = Toroidal::from_curvature(100.0, 1.0 / 50.0, -0.5)?;
        for (x, y) in [(4.0, 6.0), (0.0, 0.0), (-7.0, 2.0)] {
            let (ax, ay) = g.sag_gradient(x, y).ok_or("gradient")?;
            let (nx, ny) = finite_difference(&g, x, y);
            assert!((ax - nx).abs() < 1e-9, "dz/dx {ax} vs {nx} at ({x}, {y})");
            assert!((ay - ny).abs() < 1e-9, "dz/dy {ay} vs {ny} at ({x}, {y})");
            let z = g.sag(x, y).ok_or("sag")?;
            let n = g.normal(&Vec3::new(x, y, z)).ok_or("normal")?;
            assert!((n.norm() - 1.0).abs() < 1e-12);
            assert!(n.z < 0.0);
        }
        Ok(())
    }

    #[test]
    fn toroid_axes_follow_the_base_curves() -> TestResult {
        // Flat base curve: a circular arc of radius rx in the x–z plane.
        let arc = Toroidal::from_curvature(100.0, 0.0, 0.0)?;
        let x = 10.0;
        assert!((arc.sag(x, 0.0).ok_or("sag")? - (100.0 - (10_000.0_f64 - x * x).sqrt())).abs() < 1e-12);
        // On the y axis the toroid is the base conic.
        let base = Toroidal::from_curvature(100.0, 1.0 / 50.0, -0.5)?;
        let y = 7.0;
        let zy = base.base_sag(y).ok_or("sag")?;
        assert!((base.sag(0.0, y).ok_or("sag")? - zy).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn toroid_ray_intersection() -> TestResult {
        let g = Toroidal::from_curvature(120.0, 1.0 / 60.0, 0.0)?;
        let r = ray([5.0, 5.0, -40.0], [0.0, 0.0, 1.0])?;
        let h = g.intersect(&r, 1e-9, None).ok_or("no hit")?;
        let expected = g.sag(5.0, 5.0).ok_or("sag")?;
        assert!((h.point.x - 5.0).abs() < 1e-9);
        assert!((h.point.y - 5.0).abs() < 1e-9);
        assert!((h.point.z - expected).abs() < 1e-9);
        assert!((h.t - (40.0 + expected)).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn domain_and_validation() -> TestResult {
        // Beyond the turning point r = 1/c the sag is undefined; the old 1e-12
        // slack accepted points outside the sheet.
        let g = Biconic::from_curvature(0.05, 0.0, 0.05, 0.0)?;
        assert!(g.sag(19.0, 0.0).is_some());
        assert!(g.sag(21.0, 0.0).is_none() && g.sag_gradient(21.0, 0.0).is_none());
        assert!(Biconic::from_curvature(f64::NAN, 0.0, 0.0, 0.0).is_err());
        assert!(Biconic::from_radii(0.0, 0.0, 50.0, 0.0).is_err());
        let flat = Biconic::from_radii(f64::INFINITY, 0.0, f64::INFINITY, 0.0)?;
        assert!(flat.radius_x().is_infinite() && flat.sag(3.0, 4.0) == Some(0.0));
        assert!(Toroidal::from_curvature(0.0, 0.0, 0.0).is_err());
        assert!(Toroidal::from_radii(100.0, 0.0, 0.0).is_err());
        assert!(Toroidal::from_curvature(100.0, f64::NAN, 0.0).is_err());
        let toroid = Toroidal::from_radii(120.0, 60.0, 0.0)?;
        assert!((toroid.radius_y() - 60.0).abs() < 1e-12 && !toroid.is_rotationally_symmetric());
        assert!((toroid.paraxial_curvature() - 0.5 * (1.0 / 120.0 + 1.0 / 60.0)).abs() < 1e-15);
        Ok(())
    }
}
