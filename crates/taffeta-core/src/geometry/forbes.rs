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

use nalgebra::Matrix3;
use serde::{Deserialize, Serialize};

use super::{Geometry, Shape, bounds, make_hit, newton, shape_operator_from_derivatives};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray, Vec3};

/// Curvatures below this are treated as flat.
const FLAT: f64 = 1e-15;
/// Radii below this (mm) are at the vertex.
const VERTEX_RADIUS: f64 = 1e-12;

/// `Q_m^con(u)` and `dQ_m/du` for one `m`, from the forward recurrence of the
/// source. The reference form for the tests, which check [`q_series`] against
/// it term by term; the evaluation itself walks the recurrence once.
#[cfg(test)]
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

/// `Σ a_m Q_m(u)` and `Σ a_m dQ_m/du` in one walk of the recurrence.
///
/// The source summed term by term and restarted the recurrence at `Q_0` for
/// every `m`, which is `O(m²)`; carrying the two previous `Q`s costs one
/// multiply-add pair per coefficient. Same operations in the same order, so the
/// values are bit for bit those of the restarted form.
fn q_series(coefficients: &[f64], u: f64) -> (f64, f64) {
    let sqrt_19 = 19.0_f64.sqrt();
    let (mut q_prev2, mut dq_prev2) = (1.0, 0.0);
    let (mut q_prev1, mut dq_prev1) = ((13.0 - 16.0 * u) / sqrt_19, -16.0 / sqrt_19);
    let (mut sum, mut sum_slope) = (0.0, 0.0);
    for (m, &a) in coefficients.iter().enumerate() {
        let (q, dq) = match m {
            0 => (q_prev2, dq_prev2),
            1 => (q_prev1, dq_prev1),
            _ => {
                let kf = m as f64;
                let c_k = 2.0 * (kf - 1.0) / (2.0 * kf + 1.0);
                let d_k = (1.0 - 2.0 * u) * (2.0 * kf - 1.0) / kf;
                let dd_k = -2.0 * (2.0 * kf - 1.0) / kf;
                let q = d_k * q_prev1 - c_k * q_prev2;
                let dq = dd_k * q_prev1 + d_k * dq_prev1 - c_k * dq_prev2;
                q_prev2 = q_prev1;
                dq_prev2 = dq_prev1;
                q_prev1 = q;
                dq_prev1 = dq;
                (q, dq)
            }
        };
        sum += a * q;
        sum_slope += a * dq;
    }
    (sum, sum_slope)
}

/// `Σ a_m Q_m(u)`, `Σ a_m dQ_m/du`, and `Σ a_m d²Q_m/du²` in one walk of the
/// recurrence.
fn q_series_with_second(coefficients: &[f64], u: f64) -> (f64, f64, f64) {
    let sqrt_19 = 19.0_f64.sqrt();
    let (mut q_prev2, mut dq_prev2, mut d2q_prev2) = (1.0, 0.0, 0.0);
    let (mut q_prev1, mut dq_prev1, mut d2q_prev1) = ((13.0 - 16.0 * u) / sqrt_19, -16.0 / sqrt_19, 0.0);
    let (mut sum, mut sum_slope, mut sum_second) = (0.0, 0.0, 0.0);
    for (m, &a) in coefficients.iter().enumerate() {
        let (q, dq, d2q) = match m {
            0 => (q_prev2, dq_prev2, d2q_prev2),
            1 => (q_prev1, dq_prev1, d2q_prev1),
            _ => {
                let kf = m as f64;
                let c_k = 2.0 * (kf - 1.0) / (2.0 * kf + 1.0);
                let d_k = (1.0 - 2.0 * u) * (2.0 * kf - 1.0) / kf;
                let dd_k = -2.0 * (2.0 * kf - 1.0) / kf;
                let q = d_k * q_prev1 - c_k * q_prev2;
                let dq = dd_k * q_prev1 + d_k * dq_prev1 - c_k * dq_prev2;
                let d2q = 2.0 * dd_k * dq_prev1 + d_k * d2q_prev1 - c_k * d2q_prev2;
                q_prev2 = q_prev1;
                dq_prev2 = dq_prev1;
                d2q_prev2 = d2q_prev1;
                q_prev1 = q;
                dq_prev1 = dq;
                d2q_prev1 = d2q;
                (q, dq, d2q)
            }
        };
        sum += a * q;
        sum_slope += a * dq;
        sum_second += a * d2q;
    }
    (sum, sum_slope, sum_second)
}

/// Exact shape operator for a Forbes surface (base conic + `u(1-u) Σ a_m Q_m(u)`).
fn forbes_shape_operator(
    curvature: f64,
    conic_constant: f64,
    r_max_mm: f64,
    coefficients: &[f64],
    p: &Vec3,
) -> Option<Matrix3<f64>> {
    let (x, y) = (p.x, p.y);
    let r2 = x * x + y * y;
    if !r2.is_finite() {
        return None;
    }
    let inv_rmax2 = 1.0 / (r_max_mm * r_max_mm);
    let u = r2 * inv_rmax2;
    if u.is_nan() || u > 1.0 {
        return None;
    }
    let base = super::Conic::from_curvature(curvature, conic_constant).ok()?;
    let (mut zx, mut zy) = base.sag_gradient(x, y)?;
    let (mut zxx, mut zxy, mut zyy) = base.sag_hessian(x, y)?;

    let (s, sp, spp) = q_series_with_second(coefficients, u);
    let one_minus_u = 1.0 - u;
    let fp = (1.0 - 2.0 * u) * s + u * one_minus_u * sp;
    let fpp = -2.0 * s + 2.0 * (1.0 - 2.0 * u) * sp + u * one_minus_u * spp;

    let two_fp = 2.0 * inv_rmax2 * fp;
    let four_fpp = 4.0 * inv_rmax2 * inv_rmax2 * fpp;
    zx += two_fp * x;
    zy += two_fp * y;
    zxx += two_fp + four_fpp * x * x;
    zxy += four_fpp * x * y;
    zyy += two_fp + four_fpp * y * y;

    Some(shape_operator_from_derivatives(zx, zy, zxx, zxy, zyy))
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
    let (sum, sum_slope) = q_series(coefficients, u);
    let one_minus_u = 1.0 - u;
    let slope_in_u = (1.0 - 2.0 * u) * sum + u * one_minus_u * sum_slope;
    let du_dr = 2.0 * r / (r_max_mm * r_max_mm);
    Some((u * one_minus_u * sum, slope_in_u * du_dr))
}

/// `Σ |a_m|·max|Q_m|` over `u ∈ [0, 1]`, an upper bound on `|Σ a_m Q_m(u)|`.
///
/// The recurrence's own magnitudes bound them: `|Q_1| = |13−16u|/√19 ≤ 13/√19`
/// and `|d_k| = |1−2u|(2k−1)/k ≤ (2k−1)/k` on `[0, 1]`.
fn q_bound(coefficients: &[f64]) -> f64 {
    let sqrt_19 = 19.0_f64.sqrt();
    let (mut previous2, mut previous1) = (1.0_f64, 13.0 / sqrt_19);
    let mut bound = 0.0;
    for (m, &a) in coefficients.iter().enumerate() {
        let magnitude = match m {
            0 => previous2,
            1 => previous1,
            _ => {
                let kf = m as f64;
                let c_k = 2.0 * (kf - 1.0) / (2.0 * kf + 1.0);
                let d_k = (2.0 * kf - 1.0) / kf;
                let next = d_k * previous1 + c_k * previous2;
                previous2 = previous1;
                previous1 = next;
                next
            }
        };
        bound += a.abs() * magnitude;
    }
    bound
}

/// The `z`-slab of a Forbes surface: the base conic over the disc it is defined
/// on, plus `u(1−u)Σa_mQ_m(u)` bounded by [`q_bound`] (its own factor peaks at
/// `u = 1/2`, where `u(1−u) = 1/4`).
fn departure_slab(curvature: f64, conic_constant: f64, r_max_mm: f64, coefficients: &[f64]) -> Option<bounds::SagSlab> {
    // The shape is defined over `r <= r_max`, which a base conic's own sheet may
    // cut short (or not: a paraboloid or hyperboloid base is still monotone over
    // the finite disc, so it is bounded there even though its sheet never ends).
    let radius = match bounds::conic_sheet_slab(curvature, conic_constant) {
        Some((_, _, sheet)) => sheet.min(r_max_mm),
        None => r_max_mm,
    };
    // `z_base` is monotone in `r`, so its extremes over the disc are the vertex
    // and the rim.
    let (rim, _) = conic_sag_slope(curvature, conic_constant, radius)?;
    let departure = 0.25 * q_bound(coefficients);
    Some(bounds::SagSlab::new(
        rim.min(0.0) - departure,
        rim.max(0.0) + departure,
        radius,
    ))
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
    pub fn from_curvature(curvature: f64, conic_constant: f64, r_max_mm: f64, coefficients: Vec<f64>) -> Result<Self> {
        if !conic_constant.is_finite() {
            return Err(Error::InvalidSurface("the Forbes conic constant must be finite".into()));
        }
        validate(curvature, r_max_mm, &coefficients)?;
        Ok(Self {
            curvature,
            conic_constant,
            r_max_mm,
            coefficients,
        })
    }

    /// `Q_con` asphere from a radius of curvature in mm
    /// (`f64::INFINITY` for a flat base).
    ///
    /// # Errors
    /// See [`ForbesQcon::from_curvature`], and
    /// [`Error::InvalidSurface`] if the radius is zero.
    pub fn from_radius(radius_mm: f64, conic_constant: f64, r_max_mm: f64, coefficients: Vec<f64>) -> Result<Self> {
        let base = super::Conic::from_radius(radius_mm, conic_constant)?;
        Self::from_curvature(base.curvature, conic_constant, r_max_mm, coefficients)
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.curvature, self.conic_constant).ok()
    }

    /// A `z`-slab containing every sag over the disc `r <= r_max` the departure
    /// is defined on. See [`Asphere::domain_slab`](super::Asphere).
    fn domain_slab(&self) -> Option<bounds::SagSlab> {
        departure_slab(self.curvature, self.conic_constant, self.r_max_mm, &self.coefficients)
    }

    fn parts(&self, r: f64) -> Option<(f64, Option<f64>)> {
        let (base, slope) = conic_sag_slope(self.curvature, self.conic_constant, r)?;
        let (departure, departure_slope) = departure(self.r_max_mm, &self.coefficients, r)?;
        Some((base + departure, slope.map(|s| s + departure_slope)))
    }
}

impl ForbesQcon {
    /// The intersection behind both `Geometry` doors: the miss test over
    /// `region`, then the Newton solve.
    fn solve(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>, region: bounds::Region) -> Option<Hit> {
        if bounds::misses(ray, t_min, self.domain_slab(), aperture, region) {
            return None;
        }
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }
}

impl Geometry for ForbesQcon {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::ForbesQcon(self.clone()))
    }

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

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        forbes_shape_operator(
            self.curvature,
            self.conic_constant,
            self.r_max_mm,
            &self.coefficients,
            p,
        )
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.solve(ray, t_min, aperture, bounds::Region::Domain)
    }

    fn intersect_in_aperture(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.solve(ray, t_min, aperture, bounds::Region::Aperture)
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
        Ok(Self {
            curvature,
            r_max_mm,
            coefficients,
        })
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

    /// A `z`-slab containing every sag over the disc `r <= r_max`. See
    /// [`Asphere::domain_slab`](super::Asphere).
    fn domain_slab(&self) -> Option<bounds::SagSlab> {
        departure_slab(self.curvature, 0.0, self.r_max_mm, &self.coefficients)
    }

    fn parts(&self, r: f64) -> Option<(f64, Option<f64>)> {
        let (base, slope) = conic_sag_slope(self.curvature, 0.0, r)?;
        let (departure, departure_slope) = departure(self.r_max_mm, &self.coefficients, r)?;
        Some((base + departure, slope.map(|s| s + departure_slope)))
    }
}

impl ForbesQbfs {
    /// The intersection behind both `Geometry` doors: the miss test over
    /// `region`, then the Newton solve.
    fn solve(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>, region: bounds::Region) -> Option<Hit> {
        if bounds::misses(ray, t_min, self.domain_slab(), aperture, region) {
            return None;
        }
        let seed = newton::seed(ray, t_min, aperture, self.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }
}

impl Geometry for ForbesQbfs {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::ForbesQbfs(self.clone()))
    }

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

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        forbes_shape_operator(self.curvature, 0.0, self.r_max_mm, &self.coefficients, p)
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.solve(ray, t_min, aperture, bounds::Region::Domain)
    }

    fn intersect_in_aperture(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.solve(ray, t_min, aperture, bounds::Region::Aperture)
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
    use super::super::test_support::{Rng, Worst, check_slab};
    use super::*;
    use crate::types::{Vec3, lines};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn ray(o: [f64; 3], d: [f64; 3]) -> Result<Ray> {
        Ray::new(Vec3::from(o), Vec3::from(d), lines::D, 1.0)
    }

    fn finite_difference<G: Geometry>(g: &G, x: f64, y: f64) -> (f64, f64) {
        let h = 1e-5;
        let dx = (g.sag(x + h, y).unwrap_or(f64::NAN) - g.sag(x - h, y).unwrap_or(f64::NAN)) / (2.0 * h);
        let dy = (g.sag(x, y + h).unwrap_or(f64::NAN) - g.sag(x, y - h).unwrap_or(f64::NAN)) / (2.0 * h);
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

    /// The pre-Phase-I departure, verbatim: the recurrence restarted for every
    /// `m`.
    fn term_by_term_departure(r_max_mm: f64, coefficients: &[f64], r: f64) -> Option<(f64, f64)> {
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

    #[test]
    fn the_single_recurrence_walk_matches_the_restarted_one() {
        let mut rng = Rng::new(0x0f_b1a5);
        let (mut value, mut slope) = (Worst::above(1e-6), Worst::above(1e-6));
        for _ in 0..100 {
            let r_max = rng.range(5.0, 40.0);
            let coefficients: Vec<f64> = (0..(1.0 + rng.unit() * 12.0) as usize)
                .map(|m| rng.coefficient(-(3 + m as i32)))
                .collect();
            for _ in 0..20 {
                let r = rng.range(0.0, r_max);
                let new = departure(r_max, &coefficients, r);
                let old = term_by_term_departure(r_max, &coefficients, r);
                let (Some((new_value, new_slope)), Some((old_value, old_slope))) = (new, old) else {
                    continue;
                };
                // The same multiply-adds in the same order: bit for bit.
                assert_eq!(new_value.to_bits(), old_value.to_bits(), "value at r = {r}");
                assert_eq!(new_slope.to_bits(), old_slope.to_bits(), "slope at r = {r}");
                value.record(new_value, old_value);
                slope.record(new_slope, old_slope);
            }
        }
        assert!(value.compared > 1_000, "{value:?}");
        println!("forbes departure: {value:?} bit for bit, slope {slope:?}");
    }

    /// What the single recurrence walk buys over the restarted one.
    ///
    /// `#[ignore]`d: run in release with `--ignored --nocapture
    /// --test-threads=1`.
    #[test]
    #[ignore = "cost measurement, run in release with --ignored --nocapture"]
    fn the_cost_of_the_single_walk() -> TestResult {
        let runs = 21;
        let batch = 5_000;
        // A twelve-term Forbes surface, the top of the range a design uses.
        let coefficients: Vec<f64> = (0..12_i32).map(|m| 1e-3 / 3f64.powi(m)).collect();
        let r_max = 20.0;
        let mut rng = Rng::new(0xfeed);
        let radii: Vec<f64> = (0..batch).map(|_| rng.range(0.0, r_max)).collect();
        let mut single = Vec::new();
        let mut restarted = Vec::new();
        for _ in 0..runs {
            let start = std::time::Instant::now();
            for &r in &radii {
                std::hint::black_box(departure(r_max, &coefficients, r));
            }
            single.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);
            let start = std::time::Instant::now();
            for &r in &radii {
                std::hint::black_box(term_by_term_departure(r_max, &coefficients, r));
            }
            restarted.push(start.elapsed().as_secs_f64() * 1e9 / batch as f64);
        }
        single.sort_by(f64::total_cmp);
        restarted.sort_by(f64::total_cmp);
        let (one, many) = (single[runs / 2], restarted[runs / 2]);
        println!("forbes departure, 12 coefficients, {batch} radii per run, {runs} runs, ns/call:");
        println!(
            "  one walk of the recurrence {one:8.2}   ({:.2}–{:.2})",
            single[0],
            single[runs - 1]
        );
        println!(
            "  a restart per term         {many:8.2}   ({:.2}–{:.2})",
            restarted[0],
            restarted[runs - 1]
        );
        println!("  saved                      {:8.2}   ({:.1}×)", many - one, many / one);
        assert!(one < many, "the single walk must be cheaper");
        Ok(())
    }

    #[test]
    fn the_departure_bound_bounds_the_departure() {
        let mut rng = Rng::new(0x1234_5678);
        for _ in 0..200 {
            let r_max = rng.range(5.0, 40.0);
            let coefficients: Vec<f64> = (0..(1.0 + rng.unit() * 12.0) as usize)
                .map(|m| rng.coefficient(-(2 + m as i32)))
                .collect();
            let bound = 0.25 * q_bound(&coefficients);
            for _ in 0..40 {
                let r = rng.range(0.0, r_max);
                let Some((value, _)) = departure(r_max, &coefficients, r) else {
                    panic!("r = {r} is inside r_max");
                };
                assert!(
                    value.abs() <= bound * (1.0 + 1e-12),
                    "departure {value} at r = {r} exceeds its bound {bound}"
                );
            }
        }
    }

    #[test]
    fn the_slab_covers_every_sag() -> TestResult {
        let mut rng = Rng::new(0xf0be5);
        let (mut checked, mut bounded) = (0_usize, 0_usize);
        for _ in 0..10 {
            let radius = rng.range(20.0, 300.0) * if rng.signed() < 0.0 { -1.0 } else { 1.0 };
            let r_max = rng.range(5.0, 40.0);
            let coefficients: Vec<f64> = (0..3_i32).map(|m| rng.coefficient(-(3 + m))).collect();
            let conic = ForbesQcon::from_radius(radius, rng.range(-2.0, 0.5), r_max, coefficients.clone())?;
            let Some(slab) = conic.domain_slab() else { continue };
            bounded += 1;
            checked += check_slab(&slab, |x, y| conic.sag(x, y));
            let bfs = ForbesQbfs::from_radius(radius, r_max, coefficients)?;
            let Some(slab) = bfs.domain_slab() else { continue };
            bounded += 1;
            checked += check_slab(&slab, |x, y| bfs.sag(x, y));
        }
        assert_eq!(bounded, 20, "a Forbes surface is bounded over its own r_max");
        assert!(checked > 100_000, "only {checked} sag points were checked");
        println!("forbes slab: {checked} sag points inside the bound over {bounded} shapes");
        Ok(())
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
        let h = qbfs
            .intersect(&ray([6.0, 3.0, -20.0], [0.0, 0.0, 1.0])?, 1e-9, None)
            .ok_or("no hit")?;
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
