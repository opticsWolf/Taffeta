// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/surface/polynomial.rs (MIT OR Apache-2.0).
// The Noll index mapping and the analytic Zernike gradient follow Optiland,
// optiland/geometries/zernike.py and optiland/zernike/noll.py: translated,
// not copied.
//! XY polynomial and Zernike freeforms over a conic base.
//!
//! ```text
//! XY:      z(x, y) = z_conic(r) + Σ A_ij x^i y^j
//! Zernike: z(x, y) = z_conic(r) + Σ C_j Z_j(ρ, θ),  ρ = r / r_norm
//! ```
//!
//! The Zernike terms use Noll's sequential indices (`j >= 1`) and Noll's
//! normalization, `√(n+1)` for `m = 0` and `√(2n+2)` otherwise, which is the
//! "standard" (ANSI/Zemax "Zernike Standard Coefficients") normalization with
//! Noll rather than OSA/ANSI ordering. Noll's ordering is the one OpticsLab
//! documents, and it is the ordering of `optiland/zernike/noll.py`.
//!
//! Changes from OpticsLab:
//! - The vertex sits at the local origin and there is no semi-diameter: the
//!   frame places the surface and the aperture clips it.
//! - The Noll table is computed rather than hard-coded for `j <= 11`, and the
//!   mapping follows Noll's table: the source swapped the cosine and sine
//!   terms from `j = 7` on (`j = 7` is coma along `x`, not along `y`) and
//!   evaluated every term above `j = 11` to zero. Higher orders, and the
//!   cosine/sine choice that depends on the parity of `j`, now follow Noll.
//! - The Zernike gradient is analytic (manifest step 9) instead of the
//!   `1e-7` central difference in the source, which returns a sag at
//!   `x + 1e-7` even where the surface ends and is only first-order accurate.
//!   The limit at the vertex, where the polar form is singular, is the exact
//!   tilt contribution of the `|m| = 1` terms.
//! - Both shapes intersect through the shared [`newton`] routine, seeded on
//!   the base conic.

use serde::{Deserialize, Serialize};

use super::{Geometry, make_hit, newton};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray};

/// Radii below this (mm) are at the vertex, where the polar form is singular.
const VERTEX_RADIUS: f64 = 1e-12;

/// One term `A_ij x^i y^j` of an XY polynomial.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct XyTerm {
    /// Power of `x`.
    pub x_power: u32,
    /// Power of `y`.
    pub y_power: u32,
    /// Coefficient `A_ij` in 1/mm^(i+j−1).
    pub coefficient: f64,
}

impl XyTerm {
    /// A term `A_ij x^i y^j`.
    #[must_use]
    pub const fn new(x_power: u32, y_power: u32, coefficient: f64) -> Self {
        Self { x_power, y_power, coefficient }
    }
}

/// A conic base plus general bivariate polynomial terms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct XyPolynomial {
    /// Vertex curvature `c = 1/R` of the base in 1/mm (0 for a flat base).
    pub curvature: f64,
    /// Conic constant of the base.
    pub conic_constant: f64,
    /// Polynomial terms `A_ij x^i y^j`.
    pub terms: Vec<XyTerm>,
}

impl XyPolynomial {
    /// XY polynomial from a vertex curvature in 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if an input is non-finite.
    pub fn from_curvature(curvature: f64, conic_constant: f64, terms: Vec<XyTerm>) -> Result<Self> {
        if !curvature.is_finite() || !conic_constant.is_finite() {
            return Err(Error::InvalidSurface(
                "the XY polynomial curvature and conic constant must be finite".into(),
            ));
        }
        if !terms.iter().all(|t| t.coefficient.is_finite()) {
            return Err(Error::InvalidSurface("XY polynomial coefficients must be finite".into()));
        }
        Ok(Self { curvature, conic_constant, terms })
    }

    /// XY polynomial from a radius of curvature in mm
    /// (`f64::INFINITY` for a flat base).
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if the radius is zero, or an input is
    /// non-finite.
    pub fn from_radius(radius_mm: f64, conic_constant: f64, terms: Vec<XyTerm>) -> Result<Self> {
        let base = super::Conic::from_radius(radius_mm, conic_constant)?;
        Self::from_curvature(base.curvature, conic_constant, terms)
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

impl Geometry for XyPolynomial {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let base = self.base_conic()?.sag(x, y)?;
        let mut poly = 0.0;
        for term in &self.terms {
            poly += term.coefficient * x.powi(term.x_power as i32) * y.powi(term.y_power as i32);
        }
        Some(base + poly)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let (mut zx, mut zy) = self.base_conic()?.sag_gradient(x, y)?;
        for term in &self.terms {
            if term.x_power > 0 {
                zx += term.coefficient
                    * f64::from(term.x_power)
                    * x.powi(term.x_power as i32 - 1)
                    * y.powi(term.y_power as i32);
            }
            if term.y_power > 0 {
                zy += term.coefficient
                    * f64::from(term.y_power)
                    * x.powi(term.x_power as i32)
                    * y.powi(term.y_power as i32 - 1);
            }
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
        self.curvature
    }
}

/// A conic base plus Noll-indexed Zernike terms over a circular pupil.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Zernike {
    /// Vertex curvature `c = 1/R` of the base in 1/mm (0 for a flat base).
    pub curvature: f64,
    /// Conic constant of the base.
    pub conic_constant: f64,
    /// Pupil normalization radius `r_norm` in mm.
    pub norm_radius_mm: f64,
    /// `(Noll index j, coefficient C_j)` in mm; `j` is 1-based.
    pub coefficients: Vec<(usize, f64)>,
}

impl Zernike {
    /// Zernike surface from a vertex curvature in 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if an input is non-finite, the normalization
    /// radius is not positive, or a Noll index is zero.
    pub fn from_curvature(
        curvature: f64,
        conic_constant: f64,
        norm_radius_mm: f64,
        coefficients: Vec<(usize, f64)>,
    ) -> Result<Self> {
        if !curvature.is_finite() || !conic_constant.is_finite() {
            return Err(Error::InvalidSurface(
                "the Zernike curvature and conic constant must be finite".into(),
            ));
        }
        if !norm_radius_mm.is_finite() || norm_radius_mm <= 0.0 {
            return Err(Error::InvalidSurface(format!(
                "the Zernike normalization radius must be positive, got {norm_radius_mm} mm"
            )));
        }
        if !coefficients.iter().all(|&(_, c)| c.is_finite()) {
            return Err(Error::InvalidSurface("Zernike coefficients must be finite".into()));
        }
        if coefficients.iter().any(|&(j, _)| j == 0) {
            return Err(Error::InvalidSurface(
                "Zernike Noll indices are 1-based; got 0".into(),
            ));
        }
        Ok(Self { curvature, conic_constant, norm_radius_mm, coefficients })
    }

    /// Zernike surface from a radius of curvature in mm
    /// (`f64::INFINITY` for a flat base).
    ///
    /// # Errors
    /// See [`Zernike::from_curvature`], and
    /// [`Error::InvalidSurface`] if the radius is zero.
    pub fn from_radius(
        radius_mm: f64,
        conic_constant: f64,
        norm_radius_mm: f64,
        coefficients: Vec<(usize, f64)>,
    ) -> Result<Self> {
        let base = super::Conic::from_radius(radius_mm, conic_constant)?;
        Self::from_curvature(base.curvature, conic_constant, norm_radius_mm, coefficients)
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.curvature, self.conic_constant).ok()
    }

    /// Zernike part of the surface: `(z, ∂z/∂x, ∂z/∂y)` in mm.
    fn zernike_part(&self, x: f64, y: f64) -> (f64, f64, f64) {
        let rn = self.norm_radius_mm;
        let r2 = x * x + y * y;
        let r = r2.sqrt();
        let rho = r / rn;
        let theta = y.atan2(x);
        let (mut z, mut zx, mut zy) = (0.0, 0.0, 0.0);
        for &(j, c) in &self.coefficients {
            let Some((n, m)) = noll_to_nm(j) else { continue };
            let m_abs = m.unsigned_abs();
            let (radial, slope) = radial(n, m_abs, rho);
            let norm = normalization(n, m_abs);
            let (sine, cosine) = (f64::from(m_abs) * theta).sin_cos();
            let angular = if m >= 0 { cosine } else { sine };
            z += c * norm * radial * angular;

            if r > VERTEX_RADIUS {
                if m_abs == 0 {
                    let k = c * norm * slope / (r * rn);
                    zx += k * x;
                    zy += k * y;
                } else {
                    // d/d(mθ) of cos is −sin and of sin is cos.
                    let angular_slope = if m >= 0 { -sine } else { cosine };
                    let radial_factor = c * norm * slope * angular / (r * rn);
                    let angular_factor = c * norm * radial * f64::from(m_abs) * angular_slope / r2;
                    zx += radial_factor * x - angular_factor * y;
                    zy += radial_factor * y + angular_factor * x;
                }
            } else if m_abs == 1 {
                // The polar gradient is singular at ρ = 0, but the limit is
                // finite: |m| = 1 terms are tilts, along x for the cosine and
                // along y for the sine.
                let k = c * norm * slope / rn;
                if m > 0 {
                    zx += k;
                } else {
                    zy += k;
                }
            }
        }
        (z, zx, zy)
    }
}

impl Geometry for Zernike {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let base = self.base_conic()?.sag(x, y)?;
        Some(base + self.zernike_part(x, y).0)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let (mut zx, mut zy) = self.base_conic()?.sag_gradient(x, y)?;
        let (_, zernike_x, zernike_y) = self.zernike_part(x, y);
        zx += zernike_x;
        zy += zernike_y;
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
        self.curvature
    }
}

/// Radial and azimuthal orders `(n, m)` of the 1-based Noll index `j`.
///
/// Within radial order `n` the azimuthal orders increase as `0, 2, 2, 4, 4, …`
/// for even `n` and `1, 1, 3, 3, …` for odd `n`; even `j` is the cosine term
/// and odd `j` the sine term, so `j = 7` is coma along `x` and `j = 8` along
/// `y` (Noll 1976).
#[must_use]
pub fn noll_to_nm(j: usize) -> Option<(u32, i32)> {
    if j == 0 {
        return None;
    }
    let mut n = 0;
    while j > (n + 1) * (n + 2) / 2 {
        n += 1;
    }
    let position = j - n * (n + 1) / 2;
    let m_abs = if n % 2 == 0 { 2 * (position / 2) } else { 2 * ((position - 1) / 2) + 1 };
    let m = i32::try_from(m_abs).ok()?;
    Some((u32::try_from(n).ok()?, if j.is_multiple_of(2) { m } else { -m }))
}

/// Noll normalization: `√(n+1)` for `m = 0`, `√(2n+2)` otherwise.
fn normalization(n: u32, m_abs: u32) -> f64 {
    if m_abs == 0 { f64::from(n + 1).sqrt() } else { f64::from(2 * n + 2).sqrt() }
}

fn factorial(n: i32) -> f64 {
    (1..=n).fold(1.0, |acc, k| acc * f64::from(k))
}

/// `R_n^|m|(ρ)` and `dR/dρ`.
///
/// `R_n^m(ρ) = Σ_k (−1)^k (n−k)! / (k! ((n+m)/2 − k)! ((n−m)/2 − k)!) ρ^(n−2k)`.
fn radial(n: u32, m_abs: u32, rho: f64) -> (f64, f64) {
    let (n, m) = (i32::try_from(n).unwrap_or(i32::MAX), i32::try_from(m_abs).unwrap_or(i32::MAX));
    let mut value = 0.0;
    let mut slope = 0.0;
    for k in 0..=(n - m) / 2 {
        let coefficient = (-1.0_f64).powi(k) * factorial(n - k)
            / (factorial(k) * factorial((n + m) / 2 - k) * factorial((n - m) / 2 - k));
        let power = n - 2 * k;
        value += coefficient * rho.powi(power);
        if power >= 1 {
            slope += coefficient * f64::from(power) * rho.powi(power - 1);
        }
    }
    (value, slope)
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
    fn xy_polynomial_evaluation() -> TestResult {
        let g = XyPolynomial::from_curvature(
            0.0,
            0.0,
            vec![XyTerm::new(2, 0, 1e-4), XyTerm::new(0, 2, 1e-4)],
        )?;
        assert!((g.sag(5.0, 5.0).ok_or("sag")? - 5e-3).abs() < 1e-15);
        let n = g.normal(&Vec3::new(5.0, 5.0, 5e-3)).ok_or("normal")?;
        assert!((n.norm() - 1.0).abs() < 1e-12);
        assert!(n.z < 0.0);
        Ok(())
    }

    #[test]
    fn xy_polynomial_gradient_matches_central_difference() -> TestResult {
        let g = XyPolynomial::from_radius(
            120.0,
            -0.4,
            vec![
                XyTerm::new(4, 0, 2e-7),
                XyTerm::new(2, 2, -1e-7),
                XyTerm::new(1, 3, 3e-6),
                XyTerm::new(0, 5, 5e-9),
            ],
        )?;
        for (x, y) in [(0.0, 0.0), (3.0, -2.0), (-8.0, 6.5), (1.5, 9.0)] {
            let (ax, ay) = g.sag_gradient(x, y).ok_or("gradient")?;
            let (nx, ny) = finite_difference(&g, x, y);
            assert!((ax - nx).abs() < 1e-9, "dz/dx {ax} vs {nx} at ({x}, {y})");
            assert!((ay - ny).abs() < 1e-9, "dz/dy {ay} vs {ny} at ({x}, {y})");
        }
        Ok(())
    }

    #[test]
    fn xy_polynomial_ray_intersection() -> TestResult {
        let g = XyPolynomial::from_radius(100.0, 0.0, vec![XyTerm::new(2, 0, 1e-5)])?;
        let r = ray([5.0, 0.0, -10.0], [0.0, 0.0, 1.0])?;
        let h = g.intersect(&r, 1e-9, None).ok_or("no hit")?;
        assert!(h.t > 0.0);
        assert!((h.point.z - g.sag(5.0, 0.0).ok_or("sag")?).abs() < 1e-9);
        assert!(h.front_face);
        Ok(())
    }

    #[test]
    fn zernike_defocus_and_spherical() -> TestResult {
        let g = Zernike::from_curvature(0.0, 0.0, 10.0, vec![(4, 1e-3), (11, 2e-4)])?;
        assert!(g.sag(0.0, 0.0).ok_or("sag")?.is_finite());
        let n = g.normal(&Vec3::new(3.0, 4.0, g.sag(3.0, 4.0).ok_or("sag")?)).ok_or("normal")?;
        assert!((n.norm() - 1.0).abs() < 1e-12);
        assert!(n.z < 0.0);
        // Defocus is √3(2ρ² − 1) and primary spherical √5(6ρ⁴ − 6ρ² + 1).
        let expected = 1e-3 * 3.0_f64.sqrt() * (2.0 * 0.25 - 1.0)
            + 2e-4 * 5.0_f64.sqrt() * (6.0 * 0.0625 - 6.0 * 0.25 + 1.0);
        assert!((g.sag(5.0, 0.0).ok_or("sag")? - expected).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn noll_indices_follow_noll_1976() {
        let expected = [
            (0, 0),
            (1, 1),
            (1, -1),
            (2, 0),
            (2, -2),
            (2, 2),
            (3, -1),
            (3, 1),
            (3, -3),
            (3, 3),
            (4, 0),
            (4, 2),
            (4, -2),
            (4, 4),
            (4, -4),
            (5, 1),
            (5, -1),
            (5, 3),
            (5, -3),
            (5, 5),
            (5, -5),
            (6, 0),
        ];
        for (index, &(n, m)) in expected.iter().enumerate() {
            assert_eq!(noll_to_nm(index + 1), Some((n, m)), "j = {}", index + 1);
        }
        assert_eq!(noll_to_nm(0), None);
    }

    #[test]
    fn radial_polynomials_match_closed_forms() {
        // R_n^m from the standard tables.
        let p: f64 = 0.37;
        let cases = [
            (radial(2, 0, p).0, 2.0 * p * p - 1.0),
            (radial(3, 1, p).0, 3.0 * p * p * p - 2.0 * p),
            (radial(4, 0, p).0, 6.0 * p.powi(4) - 6.0 * p * p + 1.0),
            (radial(4, 2, p).0, 4.0 * p.powi(4) - 3.0 * p * p),
            (radial(5, 1, p).0, 10.0 * p.powi(5) - 12.0 * p * p * p + 3.0 * p),
            (radial(5, 3, p).0, 5.0 * p.powi(5) - 4.0 * p * p * p),
            (radial(6, 6, p).0, p.powi(6)),
        ];
        for (computed, expected) in cases {
            assert!((computed - expected).abs() < 1e-14, "{computed} vs {expected}");
        }
    }

    #[test]
    fn zernike_gradient_matches_central_difference() -> TestResult {
        // Piston, tilt, defocus, both astigmatisms, both comas, trefoil,
        // primary spherical and a term above j = 11 that the source zeroed.
        let g = Zernike::from_curvature(
            0.0,
            0.0,
            12.0,
            vec![
                (1, 3e-4),
                (2, 2e-4),
                (3, -1e-4),
                (4, 5e-4),
                (5, 2e-5),
                (6, -3e-5),
                (7, 1e-6),
                (8, 2e-6),
                (9, 4e-7),
                (10, -6e-7),
                (11, 8e-5),
                (16, 3e-6),
            ],
        )?;
        // The vertex is included: its limit is the tilt contribution.
        for (x, y) in [(0.0, 0.0), (0.5, 0.0), (2.0, -3.0), (6.0, 6.0), (-4.0, 9.5)] {
            let (ax, ay) = g.sag_gradient(x, y).ok_or("gradient")?;
            let (nx, ny) = finite_difference(&g, x, y);
            assert!((ax - nx).abs() < 1e-9, "dz/dx {ax} vs {nx} at ({x}, {y})");
            assert!((ay - ny).abs() < 1e-9, "dz/dy {ay} vs {ny} at ({x}, {y})");
        }
        Ok(())
    }

    #[test]
    fn zernike_vertex_gradient_is_the_tilt() -> TestResult {
        // Z_2 = 2ρcosθ = 2x/r_norm: a pure tilt, gradient (2/r_norm, 0)
        // everywhere including the singular polar point at the origin.
        let g = Zernike::from_curvature(0.0, 0.0, 10.0, vec![(2, 1.0)])?;
        assert!((g.sag_gradient(0.0, 0.0).ok_or("gradient")?.0 - 0.2).abs() < 1e-15);
        assert!((g.sag_gradient(4.0, 3.0).ok_or("gradient")?.0 - 0.2).abs() < 1e-15);
        assert!(g.sag_gradient(4.0, 3.0).ok_or("gradient")?.1.abs() < 1e-15);
        // Z_3 = 2ρsinθ = 2y/r_norm tilts the other way.
        let t = Zernike::from_curvature(0.0, 0.0, 10.0, vec![(3, 1.0)])?;
        assert!((t.sag_gradient(0.0, 0.0).ok_or("gradient")?.1 - 0.2).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn zernike_ray_intersection_and_domain() -> TestResult {
        let g = Zernike::from_radius(100.0, 0.0, 10.0, vec![(4, 2e-3), (11, 1e-4)])?;
        let r = ray([4.0, 2.0, -20.0], [0.0, 0.0, 1.0])?;
        let h = g.intersect(&r, 1e-9, None).ok_or("no hit")?;
        assert!((h.point.z - g.sag(4.0, 2.0).ok_or("sag")?).abs() < 1e-10);
        assert!((h.point.x - 4.0).abs() < 1e-12 && (h.point.y - 2.0).abs() < 1e-12);
        assert!((h.normal.norm() - 1.0).abs() < 1e-12);
        // Validation.
        assert!(Zernike::from_curvature(0.0, 0.0, 0.0, vec![]).is_err());
        assert!(Zernike::from_curvature(0.0, 0.0, 10.0, vec![(0, 1.0)]).is_err());
        assert!(Zernike::from_curvature(0.0, 0.0, 10.0, vec![(4, f64::NAN)]).is_err());
        assert!(Zernike::from_radius(0.0, 0.0, 10.0, vec![]).is_err());
        assert!(XyPolynomial::from_curvature(f64::NAN, 0.0, vec![]).is_err());
        assert!(XyPolynomial::from_curvature(0.0, 0.0, vec![XyTerm::new(2, 0, f64::INFINITY)]).is_err());
        Ok(())
    }
}
