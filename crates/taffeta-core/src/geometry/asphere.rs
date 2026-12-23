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

use nalgebra::Matrix3;
use serde::{Deserialize, Serialize};

use super::{Geometry, Shape, bounds, horner, make_hit, newton, shape_operator_from_derivatives};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray, Vec3};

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
    pub fn from_curvature(curvature: f64, conic_constant: f64, even_coefficients: Vec<f64>) -> Result<Self> {
        validate(curvature, conic_constant, &even_coefficients, &[])?;
        Ok(Self {
            curvature,
            conic_constant,
            even_coefficients,
            odd_coefficients: Vec::new(),
        })
    }

    /// Even asphere from a radius of curvature in mm
    /// (`f64::INFINITY` for a flat base).
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if the radius is zero or an input is
    /// non-finite.
    pub fn from_radius(radius_mm: f64, conic_constant: f64, even_coefficients: Vec<f64>) -> Result<Self> {
        let base = super::Conic::from_radius(radius_mm, conic_constant)?;
        Self::from_curvature(base.curvature, conic_constant, even_coefficients)
    }

    /// Adds the odd coefficients `[B_1, B_3, …]`, giving an odd asphere.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if a coefficient is non-finite.
    pub fn with_odd_terms(mut self, odd_coefficients: Vec<f64>) -> Result<Self> {
        validate(
            self.curvature,
            self.conic_constant,
            &self.even_coefficients,
            &odd_coefficients,
        )?;
        self.odd_coefficients = odd_coefficients;
        Ok(self)
    }

    /// Radius of the base in mm (infinite for a flat base).
    #[must_use]
    pub fn radius(&self) -> f64 {
        if self.curvature == 0.0 {
            f64::INFINITY
        } else {
            1.0 / self.curvature
        }
    }

    /// Whether the built-in asphere solver would try its Newton iteration.
    ///
    /// A positive answer does not imply an intersection. Batch solvers use
    /// this same domain check before refining a conic seed.
    #[must_use]
    pub fn may_intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> bool {
        !bounds::misses(ray, t_min, self.domain_slab(), aperture, bounds::Region::Domain)
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.curvature, self.conic_constant).ok()
    }

    /// A `z`-slab that contains every sag of the shape, over the disc its own
    /// base conic is defined on.
    ///
    /// The conic bounds the base ([`bounds::conic_sheet_slab`]); the even and
    /// odd series are then bounded by their coefficients' magnitudes at the rim.
    /// `None` when the base sheet is unbounded and a term is non-zero.
    fn domain_slab(&self) -> Option<bounds::SagSlab> {
        let (low, high, radius) = bounds::conic_sheet_slab(self.curvature, self.conic_constant)?;
        let spare = self.even_coefficients.iter().all(|&a| a == 0.0) && self.odd_coefficients.is_empty();
        if !radius.is_finite() {
            // The whole plane: the base is flat and only departure-free is
            // bounded.
            return spare.then(|| bounds::SagSlab::new(low, high, radius));
        }
        let r2 = radius * radius;
        let departure = r2 * bounds::abs_series(&self.even_coefficients, r2)
            + if self.odd_coefficients.is_empty() {
                0.0
            } else {
                radius * bounds::abs_series(&self.odd_coefficients, r2)
            };
        Some(bounds::SagSlab::new(low - departure, high + departure, radius))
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

impl Asphere {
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

impl Geometry for Asphere {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::Asphere(self.clone()))
    }

    fn radial_profile(&self) -> Option<super::RadialProfile<'_>> {
        Some(super::RadialProfile::Asphere(self))
    }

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
        // The even series is r²·(A_2 + A_4·r² + A_6·r⁴ + …) and the odd one is
        // r·(B_1 + B_3·r² + B_5·r⁴ + …): both are Horner walks in r², the odd
        // one scaled by r. See [`horner`](super::horner) for the rounding this
        // moves and the `mul_add` policy.
        let even = r2 * horner::eval(&self.even_coefficients, r2);
        let odd = if self.odd_coefficients.is_empty() {
            0.0
        } else {
            r2.sqrt() * horner::eval(&self.odd_coefficients, r2)
        };
        Some(base + even + odd)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let r2 = x * x + y * y;
        if !r2.is_finite() {
            return None;
        }
        let (mut zx, mut zy) = self.base_conic()?.sag_gradient(x, y)?;

        // d/dx A_2i (x²+y²)^i = 2i·A_2i·(x²+y²)^(i−1)·x: no division by r, so
        // the gradient is exact at the vertex. The sum without the x and y
        // factors is one Horner walk in r², shared by both axes.
        let even = 2.0 * horner::weighted(&self.even_coefficients, r2);
        zx += even * x;
        zy += even * y;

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
        // d/dx B_j (x²+y²)^((2j+1)/2) = (2j+1)·B_j·r·(x²+y²)^(j−1)·x.
        let mut odd = 0.0;
        for (j, &b) in self.odd_coefficients.iter().enumerate().skip(1).rev() {
            odd = horner::step(odd, r2, (2 * j + 1) as f64 * b);
        }
        zx += odd * r * x;
        zy += odd * r * y;
        Some((zx, zy))
    }

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        let (x, y) = (p.x, p.y);
        let r2 = x * x + y * y;
        if !r2.is_finite() {
            return None;
        }
        let base = self.base_conic()?;
        let (mut zx, mut zy) = base.sag_gradient(x, y)?;
        let (mut zxx, mut zxy, mut zyy) = base.sag_hessian(x, y)?;

        // Even terms: f(r²) = Σ_{i>=1} A_{2i} (r²)^i.
        // f'(r²) = Σ i A_{2i} (r²)^{i-1}, f''(r²) = Σ i(i-1) A_{2i} (r²)^{i-2}.
        let fp = horner::weighted(&self.even_coefficients, r2);
        let mut fpp = 0.0;
        for (idx, &a) in self.even_coefficients.iter().enumerate().skip(1).rev() {
            let i = (idx + 1) as f64;
            fpp = horner::step(fpp, r2, i * (i - 1.0) * a);
        }
        let two_fp = 2.0 * fp;
        let four_fpp = 4.0 * fpp;
        zx += two_fp * x;
        zy += two_fp * y;
        zxx += two_fp + four_fpp * x * x;
        zxy += four_fpp * x * y;
        zyy += two_fp + four_fpp * y * y;

        // Odd terms: g(r) = Σ_{j>=0} B_{2j+1} r^{2j+1}.
        if !self.odd_coefficients.is_empty() {
            let r = r2.sqrt();
            let first = self.odd_coefficients[0];
            if first != 0.0 && r < VERTEX_RADIUS {
                return None;
            }
            if r >= VERTEX_RADIUS {
                let inv_r = 1.0 / r;
                let mut u_sum = 0.0;
                let mut v_sum = 0.0;
                // p = 2j + 1: u_p = p * b * r^{p-2}, v_p = p*(p-2) * b * r^{p-4}.
                let mut r_pow = inv_r; // r^{-1} for j = 0 (p - 2 = -1)
                let inv_r2 = inv_r * inv_r;
                for (j, &b) in self.odd_coefficients.iter().enumerate() {
                    let p_f = (2 * j + 1) as f64;
                    let u_p = p_f * b * r_pow;
                    let v_p = u_p * (p_f - 2.0) * inv_r2;
                    u_sum += u_p;
                    v_sum += v_p;
                    r_pow *= r2;
                }
                zx += u_sum * x;
                zy += u_sum * y;
                zxx += u_sum + v_sum * x * x;
                zxy += v_sum * x * y;
                zyy += u_sum + v_sum * y * y;
            }
        }

        Some(shape_operator_from_derivatives(zx, zy, zxx, zxy, zyy))
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.solve(ray, t_min, aperture, bounds::Region::Domain)
    }

    fn intersect_in_aperture(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.solve(ray, t_min, aperture, bounds::Region::Aperture)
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
    use super::super::test_support::{Rng, Worst, check_slab};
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
        let dx = (g.sag(x + h, y).unwrap_or(f64::NAN) - g.sag(x - h, y).unwrap_or(f64::NAN)) / (2.0 * h);
        let dy = (g.sag(x, y + h).unwrap_or(f64::NAN) - g.sag(x, y - h).unwrap_or(f64::NAN)) / (2.0 * h);
        (dx, dy)
    }

    /// The pre-Phase-I sag, verbatim: the reference the Horner walk must match.
    fn term_by_term_sag(g: &Asphere, x: f64, y: f64) -> Option<f64> {
        let r2 = x * x + y * y;
        if !r2.is_finite() {
            return None;
        }
        let base = g.base_conic()?.sag(x, y)?;
        let mut even = 0.0;
        let mut power = r2;
        for &a in &g.even_coefficients {
            even += a * power;
            power *= r2;
        }
        let mut odd = 0.0;
        let mut power = r2.sqrt();
        for &b in &g.odd_coefficients {
            odd += b * power;
            power *= r2;
        }
        Some(base + even + odd)
    }

    /// The pre-Phase-I gradient, verbatim.
    fn term_by_term_gradient(g: &Asphere, x: f64, y: f64) -> Option<(f64, f64)> {
        let r2 = x * x + y * y;
        if !r2.is_finite() {
            return None;
        }
        let (mut zx, mut zy) = g.base_conic()?.sag_gradient(x, y)?;
        let mut power = 1.0;
        for (i, &a) in g.even_coefficients.iter().enumerate() {
            let n = 2.0 * (i + 1) as f64;
            zx += n * a * power * x;
            zy += n * a * power * y;
            power *= r2;
        }
        let r = r2.sqrt();
        let first = g.odd_coefficients.first().copied().unwrap_or(0.0);
        if first != 0.0 {
            if r < VERTEX_RADIUS {
                return None;
            }
            zx += first * x / r;
            zy += first * y / r;
        }
        let mut power = r;
        for (j, &b) in g.odd_coefficients.iter().enumerate().skip(1) {
            let n = (2 * j + 1) as f64;
            zx += n * b * power * x;
            zy += n * b * power * y;
            power *= r2;
        }
        Some((zx, zy))
    }

    #[test]
    fn horner_matches_the_term_by_term_form() -> TestResult {
        let mut rng = Rng::new(0x0dd_0dd);
        // A sag below a micron and a slope below 0.01 are held to an absolute
        // bound: their terms are of order a millimetre and 0.2, so a value that
        // has cancelled to that size cannot carry 1e-12 relative to itself.
        let (mut sag, mut gradient) = (Worst::above(1e-3), Worst::above(1e-2));
        for _ in 0..200 {
            let radius = rng.range(20.0, 500.0) * if rng.signed() < 0.0 { -1.0 } else { 1.0 };
            let conic = rng.range(-3.0, 1.0);
            let even: Vec<f64> = (0..(rng.unit() * 5.0) as usize)
                .map(|i| rng.coefficient(-(4 + 2 * i as i32)))
                .collect();
            let odd: Vec<f64> = (0..(rng.unit() * 4.0) as usize)
                .map(|i| rng.coefficient(-(5 + 2 * i as i32)))
                .collect();
            let g = Asphere::from_radius(radius, conic, even)?.with_odd_terms(odd)?;
            for _ in 0..20 {
                // Inside the base conic's sheet, and off the cone point.
                let x = rng.signed() * radius.abs() * 0.8;
                let y = rng.signed() * radius.abs() * 0.8;
                let (Some(new), Some(old)) = (g.sag(x, y), term_by_term_sag(&g, x, y)) else {
                    continue;
                };
                assert!(sag.record(new, old) <= 1e-12, "sag at ({x}, {y}): {new} vs {old}");
                let (Some((nx, ny)), Some((ox, oy))) = (g.sag_gradient(x, y), term_by_term_gradient(&g, x, y)) else {
                    continue;
                };
                assert!(gradient.record(nx, ox) <= 1e-12, "dz/dx at ({x}, {y}): {nx} vs {ox}");
                assert!(gradient.record(ny, oy) <= 1e-12, "dz/dy at ({x}, {y}): {ny} vs {oy}");
            }
        }
        assert!(
            sag.compared > 1_000 && gradient.compared > 1_000,
            "{sag:?} {gradient:?}"
        );
        println!("asphere horner: {sag:?}, gradient {gradient:?}");
        Ok(())
    }

    #[test]
    fn the_slab_covers_every_sag() -> TestResult {
        let mut rng = Rng::new(0x51ab);
        let mut checked = 0_usize;
        let mut bounded = 0_usize;
        for _ in 0..10 {
            let radius = rng.range(15.0, 200.0) * if rng.signed() < 0.0 { -1.0 } else { 1.0 };
            let g = Asphere::from_radius(
                radius,
                rng.range(-0.9, 1.0),
                vec![rng.coefficient(-5), rng.coefficient(-8), rng.coefficient(-11)],
            )?
            .with_odd_terms(vec![rng.coefficient(-6), rng.coefficient(-11)])?;
            let Some(slab) = g.domain_slab() else { continue };
            bounded += 1;
            checked += check_slab(&slab, |x, y| g.sag(x, y));
            // The ray test may reject only a ray the slab does not reach, so a
            // line through the slab must be kept.
            let ray = ray([0.0, 0.0, slab.low - 5.0], [0.0, 0.0, 1.0])?;
            assert!(bounds::reaches(&ray, 1e-9, &slab));
        }
        assert_eq!(bounded, 10, "a bounded base sheet must always give a slab");
        assert!(checked > 100_000, "only {checked} sag points were checked");
        println!("asphere slab: {checked} sag points inside the bound over {bounded} shapes");
        Ok(())
    }

    #[test]
    fn an_unbounded_sheet_has_no_slab() -> TestResult {
        // A paraboloid or hyperboloid base grows without bound in r, and a flat
        // base with a departure grows with the polynomial: no bound, no cull.
        assert!(Asphere::from_radius(90.0, -1.0, vec![1e-6])?.domain_slab().is_none());
        assert!(Asphere::from_radius(70.0, -2.5, vec![])?.domain_slab().is_none());
        assert!(Asphere::from_curvature(0.0, 0.0, vec![1e-8])?.domain_slab().is_none());
        // A bare plane is one value over the whole plane, which is a bound.
        let plane = Asphere::from_radius(f64::INFINITY, 0.0, vec![])?.domain_slab();
        let plane = plane.ok_or("a plane has a slab")?;
        assert!(plane.radius_mm.is_infinite());
        assert!(plane.low <= 0.0 && plane.high >= 0.0);
        Ok(())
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
        let g = Asphere::from_curvature(0.02, 0.0, vec![0.0, 1e-6])?.with_odd_terms(vec![1e-5])?;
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
            assert!(
                (h.point - expected.point).norm() < 1e-10,
                "δ = {}",
                (h.point - expected.point).norm()
            );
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
        assert!(
            Asphere::from_curvature(0.0, 0.0, vec![])?
                .with_odd_terms(vec![f64::INFINITY])
                .is_err()
        );
        Ok(())
    }

    #[test]
    fn missing_ray_and_backward_fallback() -> TestResult {
        let g = Asphere::from_radius(10.0, 0.0, vec![])?;
        assert!(
            g.intersect(&ray([0.0, 400.0, -5.0], [0.0, 0.0, 1.0])?, 1e-9, None)
                .is_none()
        );
        // A ray heading away from the surface still finds the virtual vertex
        // root, as the trait's fallback promises.
        let back = g.intersect(&ray([0.0, 0.0, -10.0], [0.0, 0.0, -1.0])?, 1e-9, None);
        assert!(back.is_some_and(|h| h.t < 0.0 && !h.front_face));
        Ok(())
    }
}
