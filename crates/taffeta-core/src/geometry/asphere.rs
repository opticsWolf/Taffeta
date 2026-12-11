// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/surface/asphere.rs (MIT OR Apache-2.0).
// Newton stopping follows Optiland, optiland/geometries/newton_raphson.py,
// and the paraxial curvature follows optiland/geometries/even_asphere.py
// (`paraxial_radius`): translated, not copied.
//! Even and odd aspheres: a conic base plus a power series in `r`.
//!
//! ```text
//! z(r) = c·r² / (1 + √(1 − (1+k)c²r²)) + Σ A_2i r^2i + Σ B_j r^(2j−1)
//! ```
//!
//! with `r² = x² + y²`. The even coefficients `A_2, A_4, …` start at `r²`; the
//! odd coefficients `B_1, B_3, …` start at `r`.
//!
//! Changes from OpticsLab:
//! - One type instead of `EvenAsphere`/`OddAsphere`: the odd terms are the even
//!   ones plus a second series, and the surface composition owns everything
//!   else.
//! - The vertex sits at the local origin and there is no semi-diameter: the
//!   frame places the surface and the aperture clips it. The `r > 1.5·semi`
//!   rejection and `RayVignetted` error from `intersect_ray` are gone with it.
//! - `sag_gradient` is analytic in Cartesian coordinates, so it stays defined
//!   at the vertex. The `r < 1e-14 → (dz_dr, 0)` branch of
//!   `OddAsphere::normal`, which pointed the vertex normal along an arbitrary
//!   direction, is replaced by `None` at a cone point (see below).
//! - Intersection is the shared [`newton`] routine seeded on the exact conic
//!   root instead of a fixed 25-step loop on the vertex plane.

use serde::{Deserialize, Serialize};

use super::{Geometry, make_hit, newton};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray};

/// Radii below this (mm) are at the vertex.
const VERTEX_RADIUS: f64 = 1e-12;

/// A conic base with even and odd polynomial deformation terms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Asphere {
    /// Vertex curvature `c = 1/R` in 1/mm (0 for a flat base).
    pub curvature: f64,
    /// Conic constant `k` of the base, with [`Conic`](super::Conic)'s
    /// convention.
    pub conic_constant: f64,
    /// Even coefficients `[A_2, A_4, …]` in 1/mm^(2i−1).
    pub even_coefficients: Vec<f64>,
    /// Odd coefficients `[B_1, B_3, …]` in 1/mm^(2j−2); empty for an even
    /// asphere.
    pub odd_coefficients: Vec<f64>,
}

impl Asphere {
    /// Even asphere from a vertex curvature in 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if an input is non-finite.
    pub fn from_curvature(
        curvature: f64,
        conic_constant: f64,
        even_coefficients: Vec<f64>,
    ) -> Result<Self> {
        validate(curvature, conic_constant, &even_coefficients, &[])?;
        Ok(Self { curvature, conic_constant, even_coefficients, odd_coefficients: Vec::new() })
    }

    /// Even asphere from a radius of curvature in mm
    /// (`f64::INFINITY` for a flat base).
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if the radius is zero or an input is
    /// non-finite.
    pub fn from_radius(
        radius_mm: f64,
        conic_constant: f64,
        even_coefficients: Vec<f64>,
    ) -> Result<Self> {
        let base = super::Conic::from_radius(radius_mm, conic_constant)?;
        Self::from_curvature(base.curvature, conic_constant, even_coefficients)
    }

    /// Adds the odd coefficients `[B_1, B_3, …]`, giving an odd asphere.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if a coefficient is non-finite.
    pub fn with_odd_terms(mut self, odd_coefficients: Vec<f64>) -> Result<Self> {
        validate(self.curvature, self.conic_constant, &self.even_coefficients, &odd_coefficients)?;
        self.odd_coefficients = odd_coefficients;
        Ok(self)
    }

    /// Radius of the base in mm (infinite for a flat base).
    #[must_use]
    pub fn radius(&self) -> f64 {
        if self.curvature == 0.0 { f64::INFINITY } else { 1.0 / self.curvature }
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.curvature, self.conic_constant).ok()
    }
}

fn validate(curvature: f64, conic_constant: f64, even: &[f64], odd: &[f64]) -> Result<()> {
    if !curvature.is_finite() || !conic_constant.is_finite() {
        return Err(Error::InvalidSurface(format!(
            "asphere curvature {curvature} and conic constant {conic_constant} must be finite"
        )));
    }
    if !even.iter().chain(odd).all(|c| c.is_finite()) {
        return Err(Error::InvalidSurface("asphere coefficients must be finite".into()));
    }
    Ok(())
}

impl Geometry for Asphere {
    fn base_conic(&self) -> Option<super::Conic> {
        Some(super::Conic {
            curvature: self.curvature,
            conic_constant: self.conic_constant,
        })
    }

    fn radial_coefficients(&self) -> (&[f64], &[f64]) {
        (&self.even_coefficients, &self.odd_coefficients)
    }

    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let r2 = x * x + y * y;
        if !r2.is_finite() {
            return None;
        }
        let base = self.base_conic()?.sag(x, y)?;
        let mut even = 0.0;
        let mut power = r2;
        for &a in &self.even_coefficients {
            even += a * power;
            power *= r2;
        }
        let mut odd = 0.0;
        let mut power = r2.sqrt();
        for &b in &self.odd_coefficients {
            odd += b * power;
            power *= r2;
        }
        Some(base + even + odd)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let r2 = x * x + y * y;
        if !r2.is_finite() {
            return None;
        }
        let (mut zx, mut zy) = self.base_conic()?.sag_gradient(x, y)?;

        // d/dx A_2i (x²+y²)^i = 2i·A_2i·(x²+y²)^(i−1)·x: no division by r, so
        // the gradient is exact at the vertex.
        let mut power = 1.0;
        for (i, &a) in self.even_coefficients.iter().enumerate() {
            let n = 2.0 * (i + 1) as f64;
            zx += n * a * power * x;
            zy += n * a * power * y;
            power *= r2;
        }

        let r = r2.sqrt();
        let first = self.odd_coefficients.first().copied().unwrap_or(0.0);
        if first != 0.0 {
            // B_1·r is a cone: its slope has no limit at the vertex, so the
            // surface is not a differentiable graph there.
            if r < VERTEX_RADIUS {
                return None;
            }
            zx += first * x / r;
            zy += first * y / r;
        }
        // d/dx B_j (x²+y²)^((2j−1)/2) = (2j−1)·B_j·x·(x²+y²)^(j−1).
        let mut power = r;
        for (j, &b) in self.odd_coefficients.iter().enumerate().skip(1) {
            let n = (2 * j + 1) as f64;
            zx += n * b * power * x;
            zy += n * b * power * y;
            power *= r2;
        }
        Some((zx, zy))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        self.curvature + 2.0 * self.even_coefficients.first().copied().unwrap_or(0.0)
    }

    fn is_rotationally_symmetric(&self) -> bool {
        true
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

    fn hit(g: &Asphere, r: &Ray) -> core::result::Result<Hit, &'static str> {
        g.intersect(r, 1e-9, None).ok_or("no hit")
    }

    /// Central difference of the sag, in mm per mm.
    fn finite_difference(g: &Asphere, x: f64, y: f64) -> (f64, f64) {
        let h = 1e-4;
        let dx = (g.sag(x + h, y).unwrap_or(f64::NAN) - g.sag(x - h, y).unwrap_or(f64::NAN))
            / (2.0 * h);
        let dy = (g.sag(x, y + h).unwrap_or(f64::NAN) - g.sag(x, y - h).unwrap_or(f64::NAN))
            / (2.0 * h);
        (dx, dy)
    }

    #[test]
    fn zero_coefficients_match_the_conic_sag() -> TestResult {
        let g = Asphere::from_radius(50.0, -0.5, vec![])?;
        let c = g.curvature;
        let k = g.conic_constant;
        for r in [0.0, 2.5, 5.0, 10.0, 15.0] {
            let sag = g.sag(r, 0.0).ok_or("sag")?;
            let analytic = c * r * r / (1.0 + (1.0 - (1.0 + k) * c * c * r * r).sqrt());
            assert!((sag - analytic).abs() < 1e-12, "sag {sag} vs {analytic} at r = {r}");
        }
        Ok(())
    }

    #[test]
    fn normal_is_unit_length_and_faces_minus_z() -> TestResult {
        let g = Asphere::from_curvature(1.0 / 40.0, -1.0, vec![0.0, 1.2e-6, -3.5e-10])?;
        for x in [-10.0, -5.0, 0.0, 3.2, 8.5] {
            for y in [-8.0, 0.0, 4.1, 9.0] {
                let z = g.sag(x, y).ok_or("sag")?;
                let n = g.normal(&Vec3::new(x, y, z)).ok_or("normal")?;
                assert!((n.norm() - 1.0).abs() < 1e-12, "|n| = {} at ({x}, {y})", n.norm());
                assert!(n.z < 0.0, "normal must face −z, got z = {}", n.z);
            }
        }
        Ok(())
    }

    #[test]
    fn ray_intersection_lands_on_the_sag() -> TestResult {
        let g = Asphere::from_curvature(1.0 / 100.0, 0.0, vec![0.0, 1e-7])?;
        let r = ray([5.0, 0.0, -10.0], [0.0, 0.0, 1.0])?;
        let h = hit(&g, &r)?;
        assert!(h.t > 0.0);
        assert!((h.point.z - g.sag(5.0, 0.0).ok_or("sag")?).abs() < 1e-9);
        assert!(h.front_face);
        Ok(())
    }

    #[test]
    fn odd_asphere_sag_and_normal() -> TestResult {
        let g = Asphere::from_curvature(0.02, 0.0, vec![0.0, 1e-6])?
            .with_odd_terms(vec![1e-5])?;
        assert!(g.sag(5.0, 0.0).ok_or("sag")? > 0.0);
        let (gx, gy) = g.sag_gradient(3.0, 4.0).ok_or("gradient")?;
        assert!(gx.is_finite() && gy.is_finite());
        let z = g.sag(3.0, 4.0).ok_or("sag")?;
        let normal = g.normal(&Vec3::new(3.0, 4.0, z)).ok_or("normal")?;
        assert!((normal.norm() - 1.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn sag_gradient_matches_central_difference() -> TestResult {
        let even = Asphere::from_radius(80.0, -0.6, vec![1e-5, -2e-8, 3e-11])?;
        let odd = Asphere::from_radius(60.0, 0.3, vec![4e-6])?.with_odd_terms(vec![2e-6, -1e-9])?;
        // The odd asphere's B_1·r term is a cone point at the vertex, where no
        // gradient exists; start just off it.
        let even_points = [(0.0, 0.0), (2.0, -3.0), (7.5, 4.0), (-11.0, 0.5), (0.0, 13.0)];
        let odd_points = [(2.0, -3.0), (7.5, 4.0), (-11.0, 0.5), (0.0, 13.0)];
        for (g, points) in [(even, &even_points[..]), (odd, &odd_points[..])] {
            for &(x, y) in points {
                let (ax, ay) = g.sag_gradient(x, y).ok_or("gradient")?;
                let (nx, ny) = finite_difference(&g, x, y);
                assert!((ax - nx).abs() < 1e-9, "dz/dx {ax} vs {nx} at ({x}, {y})");
                assert!((ay - ny).abs() < 1e-9, "dz/dy {ay} vs {ny} at ({x}, {y})");
            }
        }
        Ok(())
    }

    #[test]
    fn cone_vertex_has_no_gradient() -> TestResult {
        let cone = Asphere::from_curvature(0.0, 0.0, vec![])?.with_odd_terms(vec![0.1])?;
        assert!(cone.sag_gradient(0.0, 0.0).is_none());
        assert!(cone.sag_gradient(1e-6, 0.0).is_some());
        // Without the B_1 term the vertex is an ordinary differentiable point.
        let smooth = Asphere::from_curvature(0.0, 0.0, vec![])?.with_odd_terms(vec![0.0, 0.1])?;
        assert_eq!(smooth.sag_gradient(0.0, 0.0), Some((0.0, 0.0)));
        Ok(())
    }

    #[test]
    fn zero_coefficients_match_the_conic_intersection() -> TestResult {
        let conic = super::super::Conic::from_radius(70.0, -1.4)?;
        let g = Asphere::from_radius(70.0, -1.4, vec![])?;
        for (o, d) in [
            ([2.0, 3.0, -30.0], [0.01, 0.0, 1.0]),
            ([-6.0, 1.0, -20.0], [0.05, -0.02, 0.998_498_873_3]),
            ([0.0, 0.0, -15.0], [0.0, 0.0, 1.0]),
        ] {
            let r = ray(o, d)?;
            let expected = conic.intersect(&r, 1e-9, None).ok_or("no conic hit")?;
            let h = hit(&g, &r)?;
            assert!((h.point - expected.point).norm() < 1e-10, "δ = {}", (h.point - expected.point).norm());
            assert!((h.t - expected.t).abs() < 1e-10);
        }
        Ok(())
    }

    #[test]
    fn paraxial_curvature_includes_the_r_squared_term() -> TestResult {
        let g = Asphere::from_radius(100.0, 0.0, vec![1e-4])?;
        assert!((g.paraxial_curvature() - (0.01 + 2e-4)).abs() < 1e-15);
        assert!((g.radius() - 100.0).abs() < 1e-12);
        assert!(g.is_rotationally_symmetric());
        assert!(Asphere::from_radius(0.0, 0.0, vec![]).is_err());
        assert!(Asphere::from_curvature(0.0, 0.0, vec![f64::NAN]).is_err());
        assert!(Asphere::from_curvature(0.0, 0.0, vec![])?.with_odd_terms(vec![f64::INFINITY]).is_err());
        Ok(())
    }

    #[test]
    fn missing_ray_and_backward_fallback() -> TestResult {
        let g = Asphere::from_radius(10.0, 0.0, vec![])?;
        assert!(g.intersect(&ray([0.0, 400.0, -5.0], [0.0, 0.0, 1.0])?, 1e-9, None).is_none());
        // A ray heading away from the surface still finds the virtual vertex
        // root, as the trait's fallback promises.
        let back = g.intersect(&ray([0.0, 0.0, -10.0], [0.0, 0.0, -1.0])?, 1e-9, None);
        assert!(back.is_some_and(|h| h.t < 0.0 && !h.front_face));
        Ok(())
    }
}
