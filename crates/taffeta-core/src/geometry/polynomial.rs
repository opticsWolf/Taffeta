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

use nalgebra::Matrix3;
use serde::{Deserialize, Serialize};

use super::{Geometry, Shape, bounds, make_hit, newton, shape_operator_from_derivatives};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray, Vec3};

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
        Self {
            x_power,
            y_power,
            coefficient,
        }
    }
}

/// The largest power [`Powers`] keeps; higher ones fall back to `powi`.
const MAX_CACHED_POWER: u32 = 16;

/// Powers of `x` and `y`, filled once per evaluation.
///
/// An XY polynomial's terms repeat the same few powers (`x²`, `x⁴`, `x²y²`), so
/// one pass to the largest power in the term list replaces a runtime `powi`
/// call per axis per term with a multiply and an array read. A degree above
/// [`MAX_CACHED_POWER`] — far outside any freeform a design carries — falls
/// back to `powi` so arbitrary orders stay correct.
struct Powers {
    x: f64,
    y: f64,
    xs: [f64; MAX_CACHED_POWER as usize + 1],
    ys: [f64; MAX_CACHED_POWER as usize + 1],
}

impl Powers {
    fn for_terms(terms: &[XyTerm], x: f64, y: f64) -> Self {
        let mut max_x = 0;
        let mut max_y = 0;
        for term in terms {
            max_x = max_x.max(term.x_power);
            max_y = max_y.max(term.y_power);
        }
        let mut powers = Self {
            x,
            y,
            xs: [1.0; MAX_CACHED_POWER as usize + 1],
            ys: [1.0; MAX_CACHED_POWER as usize + 1],
        };
        for power in 1..=max_x.min(MAX_CACHED_POWER) {
            powers.xs[power as usize] = powers.xs[power as usize - 1] * x;
        }
        for power in 1..=max_y.min(MAX_CACHED_POWER) {
            powers.ys[power as usize] = powers.ys[power as usize - 1] * y;
        }
        powers
    }

    #[inline]
    fn x(&self, power: u32) -> f64 {
        self.xs
            .get(power as usize)
            .copied()
            .unwrap_or_else(|| self.x.powi(power as i32))
    }

    #[inline]
    fn y(&self, power: u32) -> f64 {
        self.ys
            .get(power as usize)
            .copied()
            .unwrap_or_else(|| self.y.powi(power as i32))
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
            return Err(Error::InvalidSurface(
                "XY polynomial coefficients must be finite".into(),
            ));
        }
        Ok(Self {
            curvature,
            conic_constant,
            terms,
        })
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
        if self.curvature == 0.0 {
            f64::INFINITY
        } else {
            1.0 / self.curvature
        }
    }

    fn base_conic(&self) -> Option<super::Conic> {
        super::Conic::from_curvature(self.curvature, self.conic_constant).ok()
    }

    /// A `z`-slab containing every sag over the disc the base conic is defined
    /// on. See [`Asphere::domain_slab`](super::Asphere).
    fn domain_slab(&self) -> Option<bounds::SagSlab> {
        let (low, high, radius) = bounds::conic_sheet_slab(self.curvature, self.conic_constant)?;
        if self.terms.is_empty() {
            return Some(bounds::SagSlab::new(low, high, radius));
        }
        if !radius.is_finite() {
            return None;
        }
        let departure = abs_terms(&self.terms, radius);
        Some(bounds::SagSlab::new(low - departure, high + departure, radius))
    }
}

/// `Σ |A_ij|·R^(i+j)`: the largest value the polynomial's terms can reach on
/// the disc of radius `R`.
fn abs_terms(terms: &[XyTerm], radius: f64) -> f64 {
    let mut bound = 0.0;
    let mut powers = [1.0_f64; MAX_CACHED_POWER as usize + 1];
    for power in 1..=MAX_CACHED_POWER {
        powers[power as usize] = powers[power as usize - 1] * radius;
    }
    for term in terms {
        let degree = term.x_power + term.y_power;
        let power = match powers.get(degree as usize) {
            Some(&power) => power,
            None => radius.powi(i32::try_from(degree).unwrap_or(i32::MAX)),
        };
        bound += term.coefficient.abs() * power;
    }
    bound
}

impl XyPolynomial {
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

impl Geometry for XyPolynomial {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::XyPolynomial(self.clone()))
    }

    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let base = self.base_conic()?.sag(x, y)?;
        let mut poly = 0.0;
        let powers = Powers::for_terms(&self.terms, x, y);
        for term in &self.terms {
            poly += term.coefficient * powers.x(term.x_power) * powers.y(term.y_power);
        }
        Some(base + poly)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let (mut zx, mut zy) = self.base_conic()?.sag_gradient(x, y)?;
        let powers = Powers::for_terms(&self.terms, x, y);
        for term in &self.terms {
            let c = term.coefficient;
            if term.x_power > 0 {
                zx += c * f64::from(term.x_power) * powers.x(term.x_power - 1) * powers.y(term.y_power);
            }
            if term.y_power > 0 {
                zy += c * f64::from(term.y_power) * powers.x(term.x_power) * powers.y(term.y_power - 1);
            }
        }
        Some((zx, zy))
    }

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        let (x, y) = (p.x, p.y);
        let base = self.base_conic()?;
        let (mut zx, mut zy) = base.sag_gradient(x, y)?;
        let (mut zxx, mut zxy, mut zyy) = base.sag_hessian(x, y)?;
        let powers = Powers::for_terms(&self.terms, x, y);
        for term in &self.terms {
            let c = term.coefficient;
            let ix = term.x_power;
            let iy = term.y_power;
            if ix > 0 {
                zx += c * f64::from(ix) * powers.x(ix - 1) * powers.y(iy);
                if ix > 1 {
                    zxx += c * f64::from(ix) * f64::from(ix - 1) * powers.x(ix - 2) * powers.y(iy);
                }
            }
            if iy > 0 {
                zy += c * f64::from(iy) * powers.x(ix) * powers.y(iy - 1);
                if iy > 1 {
                    zyy += c * f64::from(iy) * f64::from(iy - 1) * powers.x(ix) * powers.y(iy - 2);
                }
            }
            if ix > 0 && iy > 0 {
                zxy += c * f64::from(ix) * f64::from(iy) * powers.x(ix - 1) * powers.y(iy - 1);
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
        let (cx, cy) = self.paraxial_curvatures();
        0.5 * (cx + cy)
    }

    /// The base curvature plus the `x²` and `y²` terms. A cross term `xy`
    /// turns the meridians and has no place in this pair.
    fn paraxial_curvatures(&self) -> (f64, f64) {
        let quadratic = |x_power, y_power| -> f64 {
            self.terms
                .iter()
                .filter(|t| t.x_power == x_power && t.y_power == y_power)
                .map(|t| 2.0 * t.coefficient)
                .sum()
        };
        (self.curvature + quadratic(2, 0), self.curvature + quadratic(0, 2))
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
    /// A pure Zernike departure: zero curvature and conic constant, for use
    /// with [`SagDelta`](super::SagDelta) or as an added sag term.
    ///
    /// # Errors
    /// See [`Zernike::from_curvature`].
    pub fn delta(norm_radius_mm: f64, coefficients: Vec<(usize, f64)>) -> Result<Self> {
        Self::from_curvature(0.0, 0.0, norm_radius_mm, coefficients)
    }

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
            return Err(Error::InvalidSurface("Zernike Noll indices are 1-based; got 0".into()));
        }
        Ok(Self {
            curvature,
            conic_constant,
            norm_radius_mm,
            coefficients,
        })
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

    /// A `z`-slab containing every sag over the disc the base conic is defined
    /// on. See [`Asphere::domain_slab`](super::Asphere).
    ///
    /// A Zernike term is `C_j·N·R_n^|m|(ρ)·cos|sin(mθ)`, so it is bounded by
    /// `|C_j|·N·Σ_k|c_k|·ρ^(n−2k)` at `ρ = R/r_norm`.
    fn domain_slab(&self) -> Option<bounds::SagSlab> {
        let (low, high, radius) = bounds::conic_sheet_slab(self.curvature, self.conic_constant)?;
        if self.coefficients.is_empty() {
            return Some(bounds::SagSlab::new(low, high, radius));
        }
        if !radius.is_finite() {
            return None;
        }
        let rho = radius / self.norm_radius_mm;
        let mut departure = 0.0;
        for &(j, c) in &self.coefficients {
            let Some((n, m)) = noll_to_nm(j) else { continue };
            let m_abs = m.unsigned_abs();
            departure += c.abs() * normalization(n, m_abs) * radial_bound(n, m_abs, rho);
        }
        Some(bounds::SagSlab::new(low - departure, high + departure, radius))
    }

    /// Zernike part of the surface: `(z, ∂z/∂x, ∂z/∂y)` in mm.
    pub(super) fn zernike_part(&self, x: f64, y: f64) -> (f64, f64, f64) {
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

impl Zernike {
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

impl Geometry for Zernike {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::Zernike(self.clone()))
    }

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
        self.solve(ray, t_min, aperture, bounds::Region::Domain)
    }

    fn intersect_in_aperture(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.solve(ray, t_min, aperture, bounds::Region::Aperture)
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
    let m_abs = if n % 2 == 0 {
        2 * (position / 2)
    } else {
        2 * ((position - 1) / 2) + 1
    };
    let m = i32::try_from(m_abs).ok()?;
    Some((u32::try_from(n).ok()?, if j.is_multiple_of(2) { m } else { -m }))
}

/// The Noll index and the factor that turn a Zernike Fringe coefficient into
/// the normalised Noll one: `A_noll = A_fringe · factor`.
///
/// Fringe terms 1 to 36 run by `(n + |m|)/2`, within it by falling `|m|`, the
/// cosine before the sine; term 37 is the extra `(n, m) = (12, 0)`. Fringe
/// polynomials have unit amplitude at the edge, Noll's have unit variance.
/// `None` for 0 and above 37.
#[must_use]
pub fn fringe_to_noll(term: usize) -> Option<(usize, f64)> {
    let (n, m_abs, sine) = match term {
        0 | 38.. => return None,
        37 => (12, 0, false),
        _ => {
            let block = (term - 1).isqrt();
            let position = term - 1 - block * block;
            let m_abs = block - position / 2;
            (2 * block - m_abs, m_abs, position % 2 == 1)
        }
    };
    let first = n * (n + 1) / 2 + 1;
    let m = i32::try_from(m_abs).ok()?;
    let m = if sine { -m } else { m };
    let noll = (first..=first + n)
        .find(|&j| noll_to_nm(j).is_some_and(|(_, found)| if m_abs == 0 { found == 0 } else { found == m }))?;
    let scale = normalization(u32::try_from(n).ok()?, u32::try_from(m_abs).ok()?);
    Some((noll, 1.0 / scale))
}

/// Noll normalization: `√(n+1)` for `m = 0`, `√(2n+2)` otherwise.
fn normalization(n: u32, m_abs: u32) -> f64 {
    if m_abs == 0 {
        f64::from(n + 1).sqrt()
    } else {
        f64::from(2 * n + 2).sqrt()
    }
}

/// `C(n, k)` in f64: an integer, exact for the radial orders a Zernike surface
/// uses (`C(n, k) < 2^53`).
fn binomial(n: u32, k: u32) -> f64 {
    let k = k.min(n.saturating_sub(k));
    let mut acc = 1.0;
    for i in 0..k {
        acc = acc * f64::from(n - i) / f64::from(i + 1);
    }
    acc
}

/// `Σ_k |c_k|·|ρ|^(n−2k)`, an upper bound on `|R_n^|m|(ρ)|`.
///
/// The coefficient magnitudes come from the same ratio as [`radial`]; every
/// term is taken positive, so the sum bounds the polynomial for any `ρ`.
fn radial_bound(n: u32, m_abs: u32, rho: f64) -> f64 {
    if m_abs > n || !(n - m_abs).is_multiple_of(2) {
        return 0.0;
    }
    let s = (n - m_abs) / 2;
    let (mut coefficient, mut bound) = (binomial(n, s), 0.0);
    for k in 0..=s {
        bound += coefficient * rho.abs().powi(i32::try_from(n - 2 * k).unwrap_or(i32::MAX));
        if k < s {
            let a = f64::from(s + m_abs - k);
            let b = f64::from(s - k);
            coefficient = coefficient * a * b / (f64::from(n - k) * f64::from(k + 1));
        }
    }
    bound
}

/// `R_n^|m|(ρ)` and `dR/dρ`.
///
/// `R_n^m(ρ) = Σ_k (−1)^k (n−k)! / (k! ((n+m)/2 − k)! ((n−m)/2 − k)!) ρ^(n−2k)`
/// is `ρ^m·Q(ρ²)` with `Q(u) = Σ_k c_k u^(s−k)`, `s = (n−m)/2`, so it is a
/// Horner walk in `u = ρ²` — value and derivative in one pass — instead of a
/// `powi` per term with three `factorial` calls. The coefficients follow from
/// `c_0 = C(n, s)` and the ratio
/// `c_{k+1} = −c_k·((n+m)/2 − k)·((n−m)/2 − k) / ((n−k)(k+1))`.
fn radial(n: u32, m_abs: u32, rho: f64) -> (f64, f64) {
    if m_abs > n || !(n - m_abs).is_multiple_of(2) {
        return (0.0, 0.0);
    }
    let s = (n - m_abs) / 2;
    let u = rho * rho;
    let mut coefficient = binomial(n, s);
    let (mut value, mut slope_in_u) = (0.0, 0.0);
    for k in 0..=s {
        // Simultaneous Horner: the old accumulated value is the derivative's
        // next coefficient.
        slope_in_u = slope_in_u * u + value;
        value = value * u + coefficient;
        if k < s {
            let a = f64::from(s + m_abs - k);
            let b = f64::from(s - k);
            coefficient = -coefficient * a * b / (f64::from(n - k) * f64::from(k + 1));
        }
    }
    // ρ^m and ρ^(m−1), for the m ≥ 1 factors below.
    let (mut rho_m, mut rho_m_less_one) = (1.0, 1.0);
    for _ in 0..m_abs {
        rho_m_less_one = rho_m;
        rho_m *= rho;
    }
    let slope = if m_abs == 0 {
        // d/dρ R_n^0 = 2ρ·Q'(ρ²).
        2.0 * rho * slope_in_u
    } else {
        // d/dρ ρ^m Q(ρ²) = ρ^(m−1)·(m·Q + 2ρ²·Q').
        rho_m_less_one * (f64::from(m_abs) * value + 2.0 * u * slope_in_u)
    };
    (rho_m * value, slope)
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

    /// The pre-Phase-I XY sum, verbatim: `powi` per term.
    fn term_by_term_poly(terms: &[XyTerm], x: f64, y: f64) -> f64 {
        let mut poly = 0.0;
        for term in terms {
            poly += term.coefficient * x.powi(term.x_power as i32) * y.powi(term.y_power as i32);
        }
        poly
    }

    /// The pre-Phase-I radial polynomial: a `powi` per term and three
    /// `factorial` calls, with the slope by the power rule.
    fn term_by_term_radial(n: u32, m_abs: u32, rho: f64) -> (f64, f64) {
        let (n, m) = (n as i32, m_abs as i32);
        let factorial = |n: i32| (1..=n).fold(1.0, |acc, k| acc * f64::from(k));
        let (mut value, mut slope) = (0.0, 0.0);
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

    #[test]
    fn the_cached_powers_match_the_pow_i_form() -> TestResult {
        let mut rng = Rng::new(0xc0_ffee);
        let (mut sag, mut gradient) = (Worst::above(1e-3), Worst::above(1e-2));
        for _ in 0..100 {
            let radius = rng.range(20.0, 400.0) * if rng.signed() < 0.0 { -1.0 } else { 1.0 };
            let terms: Vec<XyTerm> = (0..(1.0 + rng.unit() * 8.0) as usize)
                .map(|_| {
                    let i = (rng.unit() * 7.0) as u32;
                    let j = (rng.unit() * f64::from(7 - i)) as u32;
                    XyTerm::new(i, j, rng.coefficient(-(4 + (i + j) as i32)))
                })
                .collect();
            let g = XyPolynomial::from_radius(radius, rng.range(-1.5, 0.5), terms.clone())?;
            for _ in 0..20 {
                let x = rng.signed() * radius.abs() * 0.7;
                let y = rng.signed() * radius.abs() * 0.7;
                let (Some(new), Some((zx, zy))) = (g.sag(x, y), g.sag_gradient(x, y)) else {
                    continue;
                };
                // The same base conic on both sides; only the terms differ.
                let base = g.base_conic().and_then(|base| base.sag(x, y));
                let Some(base) = base else { continue };
                let reference = base + term_by_term_poly(&terms, x, y);
                assert!(
                    sag.record(new, reference) <= 1e-12,
                    "sag at ({x}, {y}): {new} vs {reference}"
                );
                // The gradient's polynomial part, against the powi form.
                let (bx, by) = g.base_conic().and_then(|b| b.sag_gradient(x, y)).unwrap_or((0.0, 0.0));
                let mut rx = 0.0;
                let mut ry = 0.0;
                for term in &terms {
                    if term.x_power > 0 {
                        rx += term.coefficient
                            * f64::from(term.x_power)
                            * x.powi(term.x_power as i32 - 1)
                            * y.powi(term.y_power as i32);
                    }
                    if term.y_power > 0 {
                        ry += term.coefficient
                            * f64::from(term.y_power)
                            * x.powi(term.x_power as i32)
                            * y.powi(term.y_power as i32 - 1);
                    }
                }
                assert!(gradient.record(zx, bx + rx) <= 1e-12, "dz/dx at ({x}, {y})");
                assert!(gradient.record(zy, by + ry) <= 1e-12, "dz/dy at ({x}, {y})");
            }
        }
        assert!(sag.compared > 1_000, "{sag:?}");
        println!("xy polynomial cached powers: {sag:?}, gradient {gradient:?}");
        Ok(())
    }

    #[test]
    fn the_radial_horner_matches_the_factorial_form() {
        let mut rng = Rng::new(0xfeed_1234);
        let (mut relative_worst, mut delta_worst, mut compared) = (0.0_f64, 0.0_f64, 0_usize);
        for n in 0..=14_u32 {
            for m_abs in 0..=n {
                // Zernike polynomials exist only where n and |m| share parity.
                if !(n - m_abs).is_multiple_of(2) {
                    assert_eq!(radial(n, m_abs, 0.7), (0.0, 0.0));
                    continue;
                }
                // `R_n^m`'s coefficients reach `C(n, s)`, so a value that cancels
                // below that is only defined to about `eps·C(n, s)` and is
                // compared against the coefficient scale instead of itself.
                let scale = binomial(n, (n - m_abs) / 2);
                for _ in 0..8 {
                    let rho = rng.range(0.0, 1.4);
                    let (new, new_slope) = radial(n, m_abs, rho);
                    let (old, old_slope) = term_by_term_radial(n, m_abs, rho);
                    for (a, b, kind) in [(new, old, "value"), (new_slope, old_slope, "slope")] {
                        let delta = (a - b).abs();
                        let reference = a.abs().max(b.abs()).max(scale);
                        assert!(
                            delta <= 1e-12 * reference,
                            "R_{n}^{m_abs}({rho}) {kind}: {a} vs {b}, delta {delta:e}"
                        );
                        relative_worst = relative_worst.max(delta / reference);
                        delta_worst = delta_worst.max(delta);
                        compared += 1;
                    }
                }
            }
        }
        assert!(compared > 400, "only {compared} values were compared");
        println!(
            "zernike radial horner: {compared} values, worst {relative_worst:.3e} relative to the              coefficient scale, {delta_worst:.3e} absolute"
        );
    }

    #[test]
    fn the_radial_bound_bounds_the_radial_polynomial() {
        let mut rng = Rng::new(0xabc_def);
        for n in 0..=12_u32 {
            for m_abs in 0..=n {
                if !(n - m_abs).is_multiple_of(2) {
                    assert_eq!(radial_bound(n, m_abs, 0.7), 0.0);
                    continue;
                }
                for _ in 0..20 {
                    let rho = rng.range(-1.5, 1.5);
                    let bound = radial_bound(n, m_abs, rho);
                    let (value, _) = radial(n, m_abs, rho);
                    assert!(
                        value.abs() <= bound * (1.0 + 1e-12),
                        "|R_{n}^{m_abs}({rho})| = {} > {bound}",
                        value.abs()
                    );
                }
            }
        }
    }

    #[test]
    fn the_slabs_cover_every_sag() -> TestResult {
        let mut rng = Rng::new(0x7ab1);
        let (mut checked, mut bounded) = (0_usize, 0_usize);
        for _ in 0..8 {
            let radius = rng.range(20.0, 200.0) * if rng.signed() < 0.0 { -1.0 } else { 1.0 };
            let conic = rng.range(-0.9, 1.0);
            let terms: Vec<XyTerm> = (0..4)
                .map(|_| {
                    let i = (rng.unit() * 5.0) as u32;
                    let j = (rng.unit() * f64::from(5 - i)) as u32;
                    XyTerm::new(i, j, rng.coefficient(-(4 + (i + j) as i32)))
                })
                .collect();
            let g = XyPolynomial::from_radius(radius, conic, terms)?;
            let Some(slab) = g.domain_slab() else { continue };
            bounded += 1;
            checked += check_slab(&slab, |x, y| g.sag(x, y));

            let zernike = Zernike::from_radius(
                radius,
                conic,
                rng.range(5.0, 20.0),
                vec![
                    (4, rng.coefficient(-3)),
                    (11, rng.coefficient(-4)),
                    (22, rng.coefficient(-5)),
                ],
            )?;
            let Some(slab) = zernike.domain_slab() else { continue };
            bounded += 1;
            checked += check_slab(&slab, |x, y| zernike.sag(x, y));
        }
        assert_eq!(bounded, 16, "a bounded base sheet must always give a slab");
        assert!(checked > 100_000, "only {checked} sag points were checked");
        println!("polynomial slab: {checked} sag points inside the bound over {bounded} shapes");
        Ok(())
    }

    #[test]
    fn a_flat_base_with_terms_has_no_slab() -> TestResult {
        let g = XyPolynomial::from_curvature(0.0, 0.0, vec![XyTerm::new(4, 0, 1e-8)])?;
        assert!(g.domain_slab().is_none());
        let z = Zernike::from_curvature(0.0, 0.0, 10.0, vec![(4, 1e-3)])?;
        assert!(z.domain_slab().is_none());
        // Bare planes are one value everywhere.
        assert!(XyPolynomial::from_curvature(0.0, 0.0, vec![])?.domain_slab().is_some());
        assert!(Zernike::from_curvature(0.0, 0.0, 10.0, vec![])?.domain_slab().is_some());
        Ok(())
    }

    #[test]
    fn xy_polynomial_evaluation() -> TestResult {
        let g = XyPolynomial::from_curvature(0.0, 0.0, vec![XyTerm::new(2, 0, 1e-4), XyTerm::new(0, 2, 1e-4)])?;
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
        let n = g
            .normal(&Vec3::new(3.0, 4.0, g.sag(3.0, 4.0).ok_or("sag")?))
            .ok_or("normal")?;
        assert!((n.norm() - 1.0).abs() < 1e-12);
        assert!(n.z < 0.0);
        // Defocus is √3(2ρ² − 1) and primary spherical √5(6ρ⁴ − 6ρ² + 1).
        let expected =
            1e-3 * 3.0_f64.sqrt() * (2.0 * 0.25 - 1.0) + 2e-4 * 5.0_f64.sqrt() * (6.0 * 0.0625 - 6.0 * 0.25 + 1.0);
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
