// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/dispersion.rs (MIT OR Apache-2.0).
//! Tabulated optical data: `n` and `k` samples with an explicit out-of-range
//! policy.
//!
//! Wavelengths are in nm throughout. A table is built from measured points
//! ([`SampleTable`]) and interpolated linearly or with a natural cubic spline;
//! [`Table`] is a [navette](navette::materials::Dispersion) model over a table
//! of `n` plus an optional table of `k`, and [`Absorbing`] attaches an
//! extinction table to a formula.
//!
//! The linear interpolation is navette's clamped table kernel
//! ([`table_nk`]), the same arithmetic a
//! thin-film solve uses for a measured layer. navette has no cubic spline, so
//! [`Interpolation::Cubic`] is Taffeta's own spline through the same samples.
//!
//! Changes from tpt:
//! - The out-of-range behaviour is a parameter ([`OutOfRange`]) instead of an
//!   undocumented clamp: a caller can ask for the endpoints, a linear
//!   extension, or an undefined index that
//!   [`Material::nk_checked`]
//!   reports. navette's kernel clamps and says nothing, so the policy is
//!   applied to its result rather than inside it.
//! - One [`SampleTable`] serves `n`, `k` and the extinction attached to a
//!   formula, instead of a separate `Tabulated` and `TabulatedLinear`.
//! - Wavelengths are nm, not metres, so callers do not carry powers of ten.

use std::sync::Arc;

use navette::materials::Dispersion;
use navette::materials::table::table_nk;
use ndarray::{Array1, ArrayView1};
use taffeta_core::fresnel::Index;
use taffeta_core::material::{Material, MaterialLibrary};

use crate::adapter::NavetteMaterial;

/// How a table interpolates between its samples.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Interpolation {
    /// A straight line between adjacent samples: monotone, never overshoots.
    #[default]
    Linear,
    /// A natural cubic spline: smoother, and closer to an analytic curve that
    /// was sampled coarsely.
    Cubic,
}

/// What a table does when asked for a wavelength outside its samples.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum OutOfRange {
    /// Refuse: the index is undefined, so the model returns NaN and
    /// [`Material::nk_checked`]
    /// reports the wavelength. The default, because a measured table says
    /// nothing about the wavelengths it does not cover.
    #[default]
    Error,
    /// Hold the nearest sample: the endpoint values.
    Clamp,
    /// Continue linearly from the nearest end segment.
    ///
    /// Extrapolation is linear even under [`Interpolation::Cubic`]: a natural
    /// cubic's end interval turns over and diverges quickly.
    Extrapolate,
}

/// Why a table was rejected.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum TableError {
    /// Fewer than two points: nothing to interpolate.
    #[error("a table needs at least two points")]
    TooFewPoints,
    /// Two points share a wavelength, so the interpolant is undefined there.
    #[error("two table points share a wavelength")]
    DuplicateWavelength,
    /// A wavelength, `n` or `k` is NaN or infinite.
    #[error("a table point has a non-finite wavelength, n or k")]
    NonFinite,
}

/// One interpolated sample series: `(wavelength nm, value)`.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleTable {
    xs: Vec<f64>,
    ys: Vec<f64>,
    interp: Interpolation,
    policy: OutOfRange,
    cubic: Vec<[f64; 4]>,
}

impl SampleTable {
    /// Build from `(wavelength nm, value)` points, sorted internally.
    ///
    /// # Errors
    /// [`TableError::TooFewPoints`] for fewer than two points,
    /// [`TableError::NonFinite`] for NaN or infinite input, and
    /// [`TableError::DuplicateWavelength`] when two points share a
    /// wavelength.
    pub fn from_points(points: &[(f64, f64)], interp: Interpolation, policy: OutOfRange) -> Result<Self, TableError> {
        if points.len() < 2 {
            return Err(TableError::TooFewPoints);
        }
        if points.iter().any(|(x, y)| !(x.is_finite() && y.is_finite())) {
            return Err(TableError::NonFinite);
        }
        let mut points = points.to_vec();
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        if points.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err(TableError::DuplicateWavelength);
        }
        let xs: Vec<f64> = points.iter().map(|&(x, _)| x).collect();
        let ys: Vec<f64> = points.iter().map(|&(_, y)| y).collect();
        let cubic = match interp {
            Interpolation::Linear => Vec::new(),
            Interpolation::Cubic => natural_cubic(&xs, &ys),
        };
        Ok(Self {
            xs,
            ys,
            interp,
            policy,
            cubic,
        })
    }

    /// The sample wavelengths in nm, ascending.
    #[must_use]
    pub fn xs(&self) -> &[f64] {
        &self.xs
    }

    /// The sample values, in the order of [`SampleTable::xs`].
    #[must_use]
    pub fn ys(&self) -> &[f64] {
        &self.ys
    }

    /// The interpolation in use.
    #[must_use]
    pub fn interpolation(&self) -> Interpolation {
        self.interp
    }

    /// The out-of-range policy in use.
    #[must_use]
    pub fn out_of_range(&self) -> OutOfRange {
        self.policy
    }

    /// The covered range in nm, `(first, last)`.
    #[must_use]
    pub fn range_nm(&self) -> (f64, f64) {
        (self.xs[0], self.xs[self.xs.len() - 1])
    }

    /// Whether the samples cover a wavelength.
    #[must_use]
    pub fn covers(&self, wavelength_nm: f64) -> bool {
        let (lo, hi) = self.range_nm();
        (lo..=hi).contains(&wavelength_nm)
    }

    /// The interpolated value at a wavelength in nm, or NaN where the policy
    /// leaves it undefined.
    #[must_use]
    pub fn value(&self, wavelength_nm: f64) -> f64 {
        if self.covers(wavelength_nm) {
            return self.interpolate(wavelength_nm);
        }
        match self.policy {
            OutOfRange::Error => f64::NAN,
            OutOfRange::Clamp => {
                if wavelength_nm < self.xs[0] {
                    self.ys[0]
                } else {
                    self.ys[self.ys.len() - 1]
                }
            }
            OutOfRange::Extrapolate => self.extrapolate(wavelength_nm),
        }
    }

    /// The whole grid in one call: navette's kernel for the linear case, the
    /// spline point by point for the cubic one, then the policy.
    fn series(&self, wavelength_nm: ArrayView1<f64>) -> Array1<f64> {
        match self.interp {
            Interpolation::Linear => {
                // Views, not copies: the kernel only reads its grid.
                let clamped = table_nk(
                    wavelength_nm,
                    ArrayView1::from(&self.xs[..]),
                    ArrayView1::from(&self.ys[..]),
                    None,
                    1.0,
                    1.0,
                );
                match self.policy {
                    OutOfRange::Clamp => clamped.mapv(|index| index.re),
                    OutOfRange::Error => Array1::from_iter(
                        clamped
                            .iter()
                            .zip(wavelength_nm.iter())
                            .map(|(index, &w)| if self.covers(w) { index.re } else { f64::NAN }),
                    ),
                    OutOfRange::Extrapolate => Array1::from_iter(
                        clamped
                            .iter()
                            .zip(wavelength_nm.iter())
                            .map(|(index, &w)| if self.covers(w) { index.re } else { self.extrapolate(w) }),
                    ),
                }
            }
            Interpolation::Cubic => Array1::from_iter(wavelength_nm.iter().map(|&w| self.value(w))),
        }
    }

    /// Linear extension of the end segment that `x` lies beyond.
    fn extrapolate(&self, x: f64) -> f64 {
        let last = self.xs.len() - 1;
        let (x0, x1, y0, y1) = if x < self.xs[0] {
            (self.xs[0], self.xs[1], self.ys[0], self.ys[1])
        } else {
            (self.xs[last - 1], self.xs[last], self.ys[last - 1], self.ys[last])
        };
        y0 + (x - x0) * (y1 - y0) / (x1 - x0)
    }

    /// Evaluate inside the samples (the caller has bounds-checked).
    fn interpolate(&self, x: f64) -> f64 {
        if self.interp == Interpolation::Linear {
            return navette::materials::kk::interp(x, &self.xs, &self.ys);
        }
        let mut lo = 0;
        let mut hi = self.xs.len() - 1;
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if self.xs[mid] <= x { lo = mid } else { hi = mid }
        }
        let h = self.xs[hi] - self.xs[lo];
        let t = (x - self.xs[lo]) / h;
        let [c0, c1, c2, c3] = self.cubic[lo];
        c0 + t * (c1 + t * (c2 + t * c3))
    }
}

/// Natural cubic spline through `(xs, ys)`, returning per-interval
/// coefficients `[c0, c1, c2, c3]` in the normalised parameter
/// `t = (x − xᵢ)/(xᵢ₊₁ − xᵢ)`.
fn natural_cubic(xs: &[f64], ys: &[f64]) -> Vec<[f64; 4]> {
    let n = xs.len();
    if n == 2 {
        // One interval: the spline is the straight line.
        let slope = (ys[1] - ys[0]) / (xs[1] - xs[0]);
        return vec![[ys[0], slope * (xs[1] - xs[0]), 0.0, 0.0]];
    }
    // Second derivatives Mᵢ with natural boundaries M₀ = Mₙ₋₁ = 0, solved with
    // the Thomas algorithm.
    let mut lower = vec![0.0; n];
    let mut diag = vec![0.0; n];
    let mut upper = vec![0.0; n];
    let mut rhs = vec![0.0; n];
    for i in 1..n - 1 {
        let previous = xs[i] - xs[i - 1];
        let next = xs[i + 1] - xs[i];
        lower[i] = previous;
        diag[i] = 2.0 * (previous + next);
        upper[i] = next;
        rhs[i] = 6.0 * ((ys[i + 1] - ys[i]) / next - (ys[i] - ys[i - 1]) / previous);
    }
    for i in 2..n - 1 {
        let w = lower[i] / diag[i - 1];
        diag[i] -= w * upper[i - 1];
        rhs[i] -= w * rhs[i - 1];
    }
    let mut m = vec![0.0; n];
    for i in (1..n - 1).rev() {
        m[i] = (rhs[i] - upper[i] * m[i + 1]) / diag[i];
    }
    let mut out = Vec::with_capacity(n - 1);
    for i in 0..n - 1 {
        let h = xs[i + 1] - xs[i];
        let c0 = ys[i];
        let c1 = (ys[i + 1] - ys[i]) - h * h * (2.0 * m[i] + m[i + 1]) / 6.0;
        let c2 = h * h * m[i] / 2.0;
        let c3 = h * h * (m[i + 1] - m[i]) / 6.0;
        out.push([c0, c1, c2, c3]);
    }
    out
}

/// A tabulated model: `n` samples and optional `k` samples.
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    index: SampleTable,
    extinction: Option<SampleTable>,
}

impl Table {
    /// Build from `(wavelength nm, n, k)` triples.
    ///
    /// # Errors
    /// See [`SampleTable::from_points`].
    pub fn from_nk(points: &[(f64, f64, f64)], interp: Interpolation, policy: OutOfRange) -> Result<Self, TableError> {
        let n_points: Vec<(f64, f64)> = points.iter().map(|&(w, n, _)| (w, n)).collect();
        let k_points: Vec<(f64, f64)> = points.iter().map(|&(w, _, k)| (w, k)).collect();
        Ok(Self {
            index: SampleTable::from_points(&n_points, interp, policy)?,
            extinction: Some(SampleTable::from_points(&k_points, interp, policy)?),
        })
    }

    /// Build from `(wavelength nm, n)` pairs, with no absorption.
    ///
    /// # Errors
    /// See [`SampleTable::from_points`].
    pub fn from_n(points: &[(f64, f64)], interp: Interpolation, policy: OutOfRange) -> Result<Self, TableError> {
        Ok(Self {
            index: SampleTable::from_points(points, interp, policy)?,
            extinction: None,
        })
    }

    /// The index samples.
    #[must_use]
    pub fn index_table(&self) -> &SampleTable {
        &self.index
    }

    /// The extinction samples, if the table was built with `k`.
    #[must_use]
    pub fn extinction_table(&self) -> Option<&SampleTable> {
        self.extinction.as_ref()
    }

    /// The tabulated wavelengths in nm, ascending.
    #[must_use]
    pub fn grid_nm(&self) -> &[f64] {
        self.index.xs()
    }

    /// The covered range in nm, from the index samples.
    #[must_use]
    pub fn range_nm(&self) -> (f64, f64) {
        self.index.range_nm()
    }

    /// Wrap the table as a named material, declared over its own samples.
    #[must_use]
    pub fn named(self, name: impl Into<String>) -> NavetteMaterial<Self> {
        let (lo, hi) = self.range_nm();
        NavetteMaterial::new(name, self).with_validity(lo, hi)
    }

    /// Registers the tabulated material under a name in the given catalogue.
    pub fn register(self, library: &mut MaterialLibrary, catalogue: &str, name: &str) {
        library.insert_in(catalogue, Arc::new(self.named(name)));
    }
}

impl Dispersion for Table {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let n = self.index.series(wavelength_nm);
        match &self.extinction {
            Some(extinction) => {
                let k = extinction.series(wavelength_nm);
                Array1::from_iter(n.iter().zip(k.iter()).map(|(&n, &k)| Index::new(n, k)))
            }
            None => n.mapv(|n| Index::new(n, 0.0)),
        }
    }
}

/// A formula for `n` with a measured extinction `k` attached:
///
/// `nk(λ) = n_formula(λ) + i·k_table(λ)`.
///
/// This is how a refractiveindex.info page that carries a formula plus a
/// `tabulated k` block becomes one material: transparent glass has an
/// analytic dispersion and a measured absorption tail.
#[derive(Debug, Clone)]
pub struct Absorbing {
    name: String,
    refractive: Arc<dyn Material>,
    extinction: SampleTable,
}

impl Absorbing {
    /// Attach an extinction table to a refractive-index model, keeping the
    /// model's name.
    #[must_use]
    pub fn new(refractive: Arc<dyn Material>, extinction: SampleTable) -> Self {
        let name = refractive.name().to_string();
        Self {
            name,
            refractive,
            extinction,
        }
    }

    /// Override the display name.
    #[must_use]
    pub fn with_name(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// The refractive-index model.
    #[must_use]
    pub fn refractive(&self) -> &Arc<dyn Material> {
        &self.refractive
    }

    /// The extinction samples.
    #[must_use]
    pub fn extinction(&self) -> &SampleTable {
        &self.extinction
    }
}

impl Material for Absorbing {
    fn nk(&self, wavelength_nm: f64) -> Index {
        let n = self.refractive.nk(wavelength_nm).re;
        Index::new(n, self.extinction.value(wavelength_nm))
    }

    fn nk_on(&self, wavelengths_nm: &[f64]) -> Vec<Index> {
        self.refractive
            .nk_on(wavelengths_nm)
            .into_iter()
            .zip(wavelengths_nm)
            .map(|(index, &wavelength_nm)| Index::new(index.re, self.extinction.value(wavelength_nm)))
            .collect()
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        self.refractive.validity_nm()
    }
}
