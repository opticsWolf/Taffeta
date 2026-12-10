// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/surface/forbes.rs (MIT OR Apache-2.0).
// References: G. W. Forbes, "Shape specification for axially symmetric aspheric
// surfaces", Opt. Express 15, 5218 (2007); "Robust and flexible
// characterization of axisymmetric aspheres", Opt. Express 18, 19700 (2010).
//! Forbes orthogonal aspheres: `Q_con` and `Q_bfs`.
//!
//! Both shapes are a base surface plus the departure `u(1−u)·Σ a_m Q_m(u)`
//! over `u = (r/r_max)²`, which vanishes with its first two derivatives at
//! `r = 0` and at `r = r_max`.
//!
//! Changes from OpticsLab:
//! - The vertex sits at the local origin and there is no semi-diameter: the
//!   frame places the surface and the aperture clips it.
//! - `sag` is `None` outside `r_max`. The source clamped `u` to `[0, 1]`, so a
//!   ray beyond `1.25·r_max` got a flat extension of the rim sag instead of a
//!   miss.
//! - The gradient is analytic: `z = z_base(r) + u(1−u)Σa_mQ_m(u)` is
//!   differentiated through the three-term recurrence of the `Q_m`, replacing
//!   the `1e-7` finite difference in `normal` (manifest step 9).
//! - Intersection is the shared [`newton`] routine, seeded on the exact base
//!   conic.
//!
//! Kept as in the source: `Q_bfs` here is a best-fit sphere (`k = 0`) plus the
//! same `Q_con` basis. Forbes' 2010 `Q_bfs` basis and its slope-orthogonality
//! are not implemented (manifest §3.9 defers the full `Q2D` forms as well).

use serde::{Deserialize, Serialize};

use super::{Geometry, make_hit, newton};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray};

/// Curvatures below this are treated as flat.
const FLAT: f64 = 1e-15;
/// Radii below this (mm) are at the vertex.
const VERTEX_RADIUS: f64 = 1e-12;

/// `Q_m^con(u)` and `dQ_m/du` from the forward recurrence of the source.
fn q_con(m: usize, u: f64) -> (f64, f64) {
    if m == 0 {
        return (1.0, 0.0);
    }
    let q1 = (13.0 - 16.0 * u) / 19.0_f64.sqrt();
    let d1 = -16.0 / 19.0_f64.sqrt();
    if m == 1 {
        return (q1, d1);
    }
    let (mut q_prev1, mut dq_prev1) = (q1, d1);
    let (mut q_prev2, mut dq_prev2) = (1.0, 0.0);
    for k in 2..=m {
        let kf = k as f64;
        let c_k = 2.0 * (kf - 1.0) / (2.0 * kf + 1.0);
        let d_k = (1.0 - 2.0 * u) * (2.0 * kf - 1.0) / kf;
        let dd_k = -2.0 * (2.0 * kf - 1.0) / kf;
        let q = d_k * q_prev1 - c_k * q_prev2;
        let dq = dd_k * q_prev1 + d_k * dq_prev1 - c_k * dq_prev2;
        q_prev2 = q_prev1;
        dq_prev2 = dq_prev1;
        q_prev1 = q;
        dq_prev1 = dq;
    }
    (q_prev1, dq_prev1)
}

/// Conic sag at `r`, and its radial slope where that slope is finite.
fn conic_sag_slope(curvature: f64, conic_constant: f64, r: f64) -> Option<(f64, Option<f64>)> {
    if curvature.abs() < FLAT {
        return Some((0.0, Some(0.0)));
    }
    let r2 = r * r;
    let sheet = 1.0 - (1.0 + conic_constant) * curvature * curvature * r2;
    if sheet.is_nan() || sheet < 0.0 {
        return None;
    }
    let s = sheet.sqrt();
    let slope = if sheet > 0.0 { Some(curvature * r / s) } else { None };
    Some((curvature * r2 / (1.0 + s), slope))
}

/// `u(1−u)Σ a_m Q_m(u)` and its derivative with respect to `r`.
fn departure(r_max_mm: f64, coefficients: &[f64], r: f64) -> Option<(f64, f64)> {
    let u = (r / r_max_mm) * (r / r_max_mm);
    if u.is_nan() || u > 1.0 {
        return None;
    }
    let (mut sum, mut sum_slope) = (0.0, 0.0);
    for (m, &a) in coefficients.iter().enumerate() {
        let (q, dq) = q_con(m, u);
        sum += a * q;
        sum_slope += a * dq;
    }
    let one_minus_u = 1.0 - u;
    let slope_in_u = (1.0 - 2.0 * u) * sum + u * one_minus_u * sum_slope;
    let du_dr = 2.0 * r / (r_max_mm * r_max_mm);
    Some((u * one_minus_u * sum, slope_in_u * du_dr))
}

fn validate(curvature: f64, r_max_mm: f64, coefficients: &[f64]) -> Result<()> {
    if !curvature.is_finite() {
        return Err(Error::InvalidSurface(format!("curvature {curvature} must be finite")));
    }
    if !r_max_mm.is_finite() || r_max_mm <= 0.0 {
        return Err(Error::InvalidSurface(format!(
            "the Forbes normalization radius must be positive, got {r_max_mm} mm"
        )));
    }
    if !coefficients.iter().all(|c| c.is_finite()) {
        return Err(Error::InvalidSurface("Forbes coefficients must be finite".into()));
    }
    Ok(())
}

/// A conic base plus `Q_con` departure terms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ForbesQcon {
    /// Base conic curvature `c = 1/R` in 1/mm (0 for a flat base).
    pub curvature: f64,
    /// Base conic constant.
    pub conic_constant: f64,
    /// Normalization radius `r_max` in mm.
    pub r_max_mm: f64,
    /// Departure coefficients `a_m`, `m = 0…`.
    pub coefficients: Vec<f64>,
}

impl ForbesQcon {
    /// `Q_con` asphere from a vertex curvature in 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if an input is non-finite or `r_max` is not
    /// positive.
    pub fn from_curvature(
        curvature: f64,
        conic_constant: f64,
        r_max_mm: f64,
        coefficients: Vec<f64>,
    ) -> Result<Self> {
        if !conic_constant.is_finite() {
            return Err(Error::InvalidSurface("the Forbes conic constant must be finite".into()));
        }
        validate(curvature, r_max_mm, &coefficients)?;
        Ok(Self { curvature, conic_constant, r_max_mm, coefficients })
    }

    /// `Q_con` asphere from a radius of curvature in mm
    /// (`f64::INFINITY` for a flat base).
    ///
    /// # Errors
    /// See [`ForbesQcon::from_curvature`], and
    /// [`Error::InvalidSurface`] if the radius is zero.
    pub fn from_radius(
        radius_mm: f64,
        conic_constant: f64,
        r_max_mm: f64,
        coefficients: Vec<f64>,
    ) -> Result<Self> {
        let base = super::Conic::from_radius(radius_mm, conic_constant)?;
        Self::from_curvature(base.curvature, conic_constant, r_max_mm, coefficients)
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.curvature, self.conic_constant).ok()
    }

    fn parts(&self, r: f64) -> Option<(f64, Option<f64>)> {
        let (base, slope) = conic_sag_slope(self.curvature, self.conic_constant, r)?;
        let (departure, departure_slope) = departure(self.r_max_mm, &self.coefficients, r)?;
        Some((base + departure, slope.map(|s| s + departure_slope)))
    }
}

impl Geometry for ForbesQcon {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let r = (x * x + y * y).sqrt();
        if !r.is_finite() {
            return None;
        }
        Some(self.parts(r)?.0)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let r = (x * x + y * y).sqrt();
        if !r.is_finite() {
            return None;
        }
        let slope = self.parts(r)?.1?;
        if r < VERTEX_RADIUS {
            return Some((0.0, 0.0));
        }
        Some((slope * x / r, slope * y / r))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        self.curvature
    }

    fn is_rotationally_symmetric(&self) -> bool {
        true
    }
}

/// A best-fit sphere plus `Q_con` departure terms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ForbesQbfs {
    /// Best-fit-sphere curvature `c = 1/R` in 1/mm (0 for a flat base).
    pub curvature: f64,
    /// Normalization radius `r_max` in mm.
    pub r_max_mm: f64,
    /// Departure coefficients `b_m`, `m = 0…`.
    pub coefficients: Vec<f64>,
}

impl ForbesQbfs {
    /// `Q_bfs` asphere from a vertex curvature in 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if an input is non-finite or `r_max` is not
    /// positive.
    pub fn from_curvature(curvature: f64, r_max_mm: f64, coefficients: Vec<f64>) -> Result<Self> {
        validate(curvature, r_max_mm, &coefficients)?;
        Ok(Self { curvature, r_max_mm, coefficients })
    }

    /// `Q_bfs` asphere from a radius of curvature in mm
    /// (`f64::INFINITY` for a flat base).
    ///
    /// # Errors
    /// See [`ForbesQbfs::from_curvature`], and
    /// [`Error::InvalidSurface`] if the radius is zero.
    pub fn from_radius(radius_mm: f64, r_max_mm: f64, coefficients: Vec<f64>) -> Result<Self> {
        let base = super::Conic::from_radius(radius_mm, 0.0)?;
        Self::from_curvature(base.curvature, r_max_mm, coefficients)
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.curvature, 0.0).ok()
    }

    fn parts(&self, r: f64) -> Option<(f64, Option<f64>)> {
        let (base, slope) = conic_sag_slope(self.curvature, 0.0, r)?;
        let (departure, departure_slope) = departure(self.r_max_mm, &self.coefficients, r)?;
        Some((base + departure, slope.map(|s| s + departure_slope)))
    }
}

impl Geometry for ForbesQbfs {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let r = (x * x + y * y).sqrt();
        if !r.is_finite() {
            return None;
        }
        Some(self.parts(r)?.0)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let r = (x * x + y * y).sqrt();
        if !r.is_finite() {
            return None;
        }
        let slope = self.parts(r)?.1?;
        if r < VERTEX_RADIUS {
            return Some((0.0, 0.0));
        }
        Some((slope * x / r, slope * y / r))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        self.curvature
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

    fn finite_difference<G: Geometry>(g: &G, x: f64, y: f64) -> (f64, f64) {
        let h = 1e-5;
        let dx = (g.sag(x + h, y).unwrap_or(f64::NAN) - g.sag(x - h, y).unwrap_or(f64::NAN))
            / (2.0 * h);
        let dy = (g.sag(x, y + h).unwrap_or(f64::NAN) - g.sag(x, y - h).unwrap_or(f64::NAN))
            / (2.0 * h);
        (dx, dy)
    }

    #[test]
    fn q_con_derivative_matches_its_own_recurrence() {
        for u in [0.0, 0.25, 0.6, 1.0] {
            for m in 0..6 {
                let h = 1e-6;
                let slope = (q_con(m, u + h).0 - q_con(m, u - h).0) / (2.0 * h);
                let (_, analytic) = q_con(m, u);
                assert!((analytic - slope).abs() < 1e-7, "Q_{m}'({u}) = {analytic} vs {slope}");
            }
        }
        // The explicit first two terms agree with the recurrence's seeds.
        assert!((q_con(1, 0.0).0 - 13.0 / 19.0_f64.sqrt()).abs() < 1e-15);
        assert!((q_con(1, 1.0).0 + 3.0 / 19.0_f64.sqrt()).abs() < 1e-15);
    }

    #[test]
    fn q_con_zero_departure_matches_the_parabola() -> TestResult {
        let g = ForbesQcon::from_curvature(1.0 / 50.0, -1.0, 20.0, vec![])?;
        for r in [0.0, 5.0, 10.0, 15.0] {
            let parabola = 0.5 * g.curvature * r * r;
            assert!((g.sag(r, 0.0).ok_or("sag")? - parabola).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn q_con_gradient_matches_central_difference() -> TestResult {
        let g = ForbesQcon::from_radius(80.0, 0.0, 25.0, vec![1e-3, -5e-4, 2e-4])?;
        // The vertex, where the gradient is 0, and points inside r_max.
        for (x, y) in [(0.0, 0.0), (3.0, 4.0), (-9.0, 7.0), (12.0, 0.0)] {
            let (ax, ay) = g.sag_gradient(x, y).ok_or("gradient")?;
            let (nx, ny) = finite_difference(&g, x, y);
            assert!((ax - nx).abs() < 1e-9, "dz/dx {ax} vs {nx} at ({x}, {y})");
            assert!((ay - ny).abs() < 1e-9, "dz/dy {ay} vs {ny} at ({x}, {y})");
        }
        let z = g.sag(8.0, 6.0).ok_or("sag")?;
        let n = g.normal(&Vec3::new(8.0, 6.0, z)).ok_or("normal")?;
        assert!((n.norm() - 1.0).abs() < 1e-12);
        assert!(n.z < 0.0 && g.is_rotationally_symmetric());
        Ok(())
    }

    #[test]
    fn q_bfs_zero_departure_matches_the_sphere() -> TestResult {
        let g = ForbesQbfs::from_curvature(1.0 / 60.0, 25.0, vec![])?;
        for r in [0.0, 4.0, 10.0, 18.0] {
            let c = g.curvature;
            let sphere = c * r * r / (1.0 + (1.0 - c * c * r * r).sqrt());
            assert!((g.sag(r, 0.0).ok_or("sag")? - sphere).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn q_bfs_gradient_matches_central_difference() -> TestResult {
        let g = ForbesQbfs::from_curvature(1.0 / 120.0, 30.0, vec![2e-4, 1e-4, -3e-5])?;
        for (x, y) in [(0.0, 0.0), (5.0, -2.0), (-14.0, 9.0), (0.0, 20.0)] {
            let (ax, ay) = g.sag_gradient(x, y).ok_or("gradient")?;
            let (nx, ny) = finite_difference(&g, x, y);
            assert!((ax - nx).abs() < 1e-9, "dz/dx {ax} vs {nx} at ({x}, {y})");
            assert!((ay - ny).abs() < 1e-9, "dz/dy {ay} vs {ny} at ({x}, {y})");
        }
        Ok(())
    }

    #[test]
    fn departure_vanishes_at_the_rim_and_the_domain_ends_there() -> TestResult {
        let g = ForbesQcon::from_curvature(0.0, 0.0, 10.0, vec![1e-3, 2e-4])?;
        // The departure is u(1−u)Σa_mQ_m(u): zero at r = r_max.
        assert!(g.sag(10.0, 0.0).ok_or("sag")?.abs() < 1e-15);
        assert!(g.sag(12.0, 0.0).is_none());
        assert!(g.sag_gradient(12.0, 0.0).is_none());
        assert!(g.sag(0.0, 0.0).ok_or("sag")?.abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn ray_intersections_and_validation() -> TestResult {
        let qcon = ForbesQcon::from_curvature(1.0 / 100.0, 0.0, 20.0, vec![1e-4])?;
        let r = ray([4.0, 0.0, -15.0], [0.0, 0.0, 1.0])?;
        let h = qcon.intersect(&r, 1e-9, None).ok_or("no hit")?;
        assert!((h.point.z - qcon.sag(4.0, 0.0).ok_or("sag")?).abs() < 1e-10);
        assert!(h.front_face);

        let qbfs = ForbesQbfs::from_curvature(1.0 / 150.0, 25.0, vec![-2e-4])?;
        let h = qbfs.intersect(&ray([6.0, 3.0, -20.0], [0.0, 0.0, 1.0])?, 1e-9, None).ok_or("no hit")?;
        assert!((h.point.z - qbfs.sag(6.0, 3.0).ok_or("sag")?).abs() < 1e-10);

        assert!(ForbesQcon::from_curvature(0.0, 0.0, 0.0, vec![]).is_err());
        assert!(ForbesQcon::from_curvature(0.0, f64::NAN, 10.0, vec![]).is_err());
        assert!(ForbesQcon::from_curvature(0.0, 0.0, 10.0, vec![f64::NAN]).is_err());
        assert!(ForbesQcon::from_radius(0.0, 0.0, 10.0, vec![]).is_err());
        assert!(ForbesQbfs::from_curvature(0.0, -1.0, vec![]).is_err());
        assert!(ForbesQbfs::from_radius(0.0, 10.0, vec![]).is_err());
        Ok(())
    }
}
