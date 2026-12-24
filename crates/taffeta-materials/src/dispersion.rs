// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/dispersion.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-spectral/src/{dispersion.rs, sellmeier.rs} (MIT OR Apache-2.0).
//! Dispersion formulas, as [navette](navette::materials::Dispersion) models.
//!
//! [navette](navette::materials) is the formula library: its
//! [`Model`] carries Cauchy, Sellmeier, Lorentz,
//! Drude and Drude–Lorentz, and its kernels cover constant and linearly
//! interpolated tables. Everything here either *builds* one of those models —
//! [`Cauchy`], the three-term arm of [`SellmeierN`], [`DrudeLorentz`] — so that
//! there is a single implementation of each published equation, or fills a gap
//! navette leaves: Schott's polynomial, Sellmeier with more than three terms,
//! the nine refractiveindex.info equations, Herzberger, Conrady, the Handbook
//! of Optics and Extended forms, and the cubic-spline table.
//!
//! Every type here evaluates navette's grid API, in nm. The classic glass
//! equations are published in µm, so [`Dispersion::nk`] converts once per
//! point and the arithmetic stays in the published units. Wrap any of them in
//! [`NavetteMaterial`](crate::NavetteMaterial) to get a
//! [`Material`](taffeta_core::material::Material) with a name and a validity
//! range.
//!
//! Changes from the sources, on top of the move:
//! - One Sellmeier with a variable term count and an optional constant
//!   offset, instead of tpt's fixed three-term struct plus OpticsLab's
//!   `sellmeier_1`…`5` kernels. The up-to-three-term case is navette's
//!   [`Model::Sellmeier`]; only the longer fits are arithmetic here.
//! - Coefficients are vectors where the published fit has variable arity, so
//!   a catalog file with four or five oscillators loads.
//! - No silent fallbacks. tpt continued `n² < 0` as `n = 0, k = √(−n²)`, and
//!   OpticsLab replaced a failing formula with `n_d`; here an undefined value
//!   becomes NaN, [`Material::nk_checked`](taffeta_core::material::Material::nk_checked)
//!   reports it, and the validity range says where the model was fitted.
//! - `Schott` guards `n² < 0` like `Sellmeier` does instead of returning
//!   `sqrt` of a negative number.
//! - The Handbook of Optics forms keep OpticsLab's coefficients but drop its
//!   `Result` return: the model either has a value or it does not.
//! - Drude–Lorentz is expressed as navette's model, so the oscillator
//!   arithmetic (and its `√ε` branch) is navette's; the angular frequencies
//!   this API takes are converted to navette's electron-volt energies with
//!   `E = ħω`.

use core::f64::consts::TAU;

use navette::materials::{Dispersion, Model};
use ndarray::{Array1, Array2, ArrayView1};
use taffeta_core::error::{Error, Result};
use taffeta_core::fresnel::Index;

use crate::adapter::map_nm;

/// Speed of light in vacuum, m/s.
pub const SPEED_OF_LIGHT: f64 = 299_792_458.0;

/// Planck's constant in eV·s: navette's oscillator models are in electron
/// volts, this module's are angular frequencies.
const HBAR_EV_S: f64 = 6.582_119_569_4e-16;

/// The `(coefficient, partner)` pairs of an interleaved list, from `start`.
///
/// The paired form is what the AGF and refractiveindex.info catalogs publish:
/// `K1 L1 K2 L2 …`, or `c0`, then `(coefficient, exponent)`.
fn pairs_from(coefficients: &[f64], start: usize) -> Vec<(f64, f64)> {
    let mut pairs = Vec::new();
    let mut index = start;
    while index + 1 < coefficients.len() {
        pairs.push((coefficients[index], coefficients[index + 1]));
        index += 2;
    }
    pairs
}

/// `n = √n²`, NaN when the fitted `n²` is negative (at or beyond a resonance).
fn index_from_n_squared(n_squared: f64) -> Index {
    Index::new(n_squared.sqrt(), 0.0)
}

/// `n` as a complex index, NaN when the fitted value is not a positive number.
fn index_from_n(n: f64) -> Index {
    if n.is_finite() && n > 0.0 {
        Index::new(n, 0.0)
    } else {
        Index::new(f64::NAN, 0.0)
    }
}

/// Sellmeier's equation with a variable term count:
///
/// `n² = 1 + offset + Σᵢ Bᵢ·λ² / (λ² − Cᵢ)`, λ in µm.
///
/// `Cᵢ` is a squared resonance wavelength, so a published fit written with
/// resonance wavelengths (`λ_i`) has to square them first; refractiveindex.info
/// `formula 1` does that, `formula 2` does not, and [`RefindexFormula`] keeps
/// the difference in one place.
///
/// Up to three terms with no offset is navette's
/// [`Model::Sellmeier`], term for term and including its rule that a zero third
/// coefficient drops that term; longer fits, and the offset refractiveindex.info
/// formulas 1 and 2 add, are summed here.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SellmeierN {
    offset: f64,
    terms: Vec<(f64, f64)>,
}

impl SellmeierN {
    /// A model with no terms: `n = 1`.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Add one oscillator term `B·λ²/(λ² − C)` (both in µm).
    #[must_use]
    pub fn with_term(mut self, b: f64, c: f64) -> Self {
        self.terms.push((b, c));
        self
    }

    /// Add a constant to `n²`, as refractiveindex.info `formula 1`/`2` allow.
    #[must_use]
    pub fn with_offset(mut self, offset: f64) -> Self {
        self.offset = offset;
        self
    }

    /// Build from `(Bᵢ, Cᵢ)` pairs.
    pub fn from_pairs(pairs: impl IntoIterator<Item = (f64, f64)>) -> Self {
        Self {
            offset: 0.0,
            terms: pairs.into_iter().collect(),
        }
    }

    /// Build from alternating `[B₁, C₁, B₂, C₂, …]`, the coefficient order of
    /// the AGF and Zemax catalogs.
    pub fn from_interleaved(coefficients: &[f64]) -> Self {
        Self::from_pairs(pairs_from(coefficients, 0))
    }

    /// Number of oscillator terms.
    #[must_use]
    pub fn terms(&self) -> usize {
        self.terms.len()
    }

    /// n of Schott N-BK7 at the d line is 1.51680.
    #[must_use]
    pub fn bk7() -> Self {
        Self::from_pairs([
            (1.039_612_12, 0.006_000_698_67),
            (0.231_792_344, 0.020_017_914_4),
            (1.010_469_45, 103.560_653),
        ])
    }

    /// Fused silica, Malitson 1965.
    #[must_use]
    pub fn fused_silica() -> Self {
        Self::from_pairs([
            (0.696_166_3, 0.004_679_148_26),
            (0.407_942_6, 0.013_512_063_1),
            (0.897_479_4, 97.934_002_5),
        ])
    }

    /// Diamond (Peter 1923), two terms.
    #[must_use]
    pub fn diamond() -> Self {
        Self::from_pairs([(0.3306, 0.030_625), (4.3356, 0.011_236)])
    }

    /// Schott N-SF11.
    #[must_use]
    pub fn n_sf11() -> Self {
        Self::from_pairs([
            (1.737_596_95, 0.013_188_707),
            (0.313_747_346, 0.062_306_814_2),
            (1.898_781_01, 155.236_29),
        ])
    }

    /// The classic Schott F2 fit (`n_d` 1.62004, `V_d` 36.37, lead-containing
    /// glass): a genuine classic glass, distinct from N-F2 (`n_d` 1.62005,
    /// `V_d` 36.43).
    ///
    /// Coefficients from the CC0 1.0 refractiveindex.info entry
    /// `specs/schott/optical/F2.yml`
    /// (<https://refractiveindex.info/database/data/specs/schott/optical/F2.yml>,
    /// formula 2, 0.32–2.5 µm): B1 1.34533359, C1 0.00997743871,
    /// B2 0.209073176, C2 0.0470450767, B3 0.937357162, C3 111.886764.
    /// They match the classic F2 record
    /// (`NM F2 2 620364.360 1.62004 36.37`, lead-containing) in Schott's AGF
    /// catalogues and the current fit exactly.
    #[must_use]
    pub fn f2() -> Self {
        Self::from_pairs([
            (1.345_333_59, 0.009_977_438_71),
            (0.209_073_176, 0.047_045_076_7),
            (0.937_357_162, 111.886_764),
        ])
    }

    /// Schott N-SK16, the 620603 crown: `n_d` 1.62041, `V_d` 60.32, fitted
    /// over 0.31–2.5 µm.
    ///
    /// This is the N successor; classic `SK16` is not a preset here. A source
    /// prescription using `SK16` resolves only to an exact-name loaded
    /// catalogue entry or is modelled under the classic name; it is never
    /// redirected to this fit.
    #[must_use]
    pub fn n_sk16() -> Self {
        Self::from_pairs([
            (1.343_177_74, 0.007_046_873_39),
            (0.241_144_399, 0.022_900_5),
            (0.994_317_969, 92.750_852_6),
        ])
    }

    /// Schott N-SF5: `n_d` 1.67271, `V_d` 32.25, fitted over 0.37–2.5 µm.
    #[must_use]
    pub fn n_sf5() -> Self {
        Self::from_pairs([
            (1.524_818_89, 0.011_254_756),
            (0.187_085_527, 0.058_899_539_2),
            (1.427_290_15, 129.141_675),
        ])
    }

    /// OHARA S-LAM3: `n_d` 1.71700, `V_d` 47.93, fitted over 0.34–2.4 µm.
    #[must_use]
    pub fn s_lam3() -> Self {
        Self::from_pairs([
            (1.642_587_13, 0.008_682_460_2),
            (0.239_634_61, 0.035_122_624_2),
            (1.224_830_26, 116.604_369),
        ])
    }

    /// OHARA S-BAH11: `n_d` 1.66672, `V_d` 48.33, fitted over 0.34–2.4 µm.
    #[must_use]
    pub fn s_bah11() -> Self {
        Self::from_pairs([
            (1.571_388_6, 0.009_108_079_36),
            (0.147_869_313, 0.040_240_168_4),
            (1.280_928_46, 130.399_367),
        ])
    }

    /// OHARA S-FPL53: `n_d` 1.43875, `V_d` 94.91, fitted over 0.28–2.4 µm.
    ///
    /// The anomalous‑dispersion glass of the apochromat triplet: its relative
    /// partial dispersion sits well off the normal glass line, which is what makes
    /// a three‑glass apochromatic power split physically reasonable. Coefficients
    /// from the refractiveindex.info shelf (`S-FPL53.yml`, formula 2; CC0).
    #[must_use]
    pub fn s_fpl53() -> Self {
        Self::from_pairs([
            (0.983_532_327, 0.004_922_349_55),
            (0.069_568_814, 0.019_358_109_1),
            (1.114_092_38, 264.275_294),
        ])
    }

    /// navette's model for this fit, when navette covers it.
    fn navette_model(&self) -> Option<Model> {
        if self.offset != 0.0 || self.terms.len() > 3 {
            return None;
        }
        let mut b = [0.0; 3];
        let mut c = [0.0; 3];
        for (slot, &(coefficient, resonance)) in self.terms.iter().enumerate() {
            b[slot] = coefficient;
            c[slot] = resonance;
        }
        Some(Model::Sellmeier { b, c })
    }
}

impl Dispersion for SellmeierN {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        if let Some(model) = self.navette_model() {
            return model.nk(wavelength_nm);
        }
        let origin = 1.0 + self.offset;
        let terms = &self.terms;
        map_nm(wavelength_nm, move |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let l2 = um * um;
            let mut n_squared = origin;
            for &(coefficient, resonance_squared) in terms {
                let resonance = l2 - resonance_squared;
                if resonance == 0.0 {
                    return Index::new(f64::NAN, 0.0);
                }
                n_squared += coefficient * l2 / resonance;
            }
            index_from_n_squared(n_squared)
        })
    }
}

/// Cauchy's two-parameter series with a second dispersion term:
///
/// `n = A + B/λ² + C/λ⁴`, λ in µm.
///
/// The arithmetic is navette's [`Model::Cauchy`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Cauchy {
    /// Coefficient `A`.
    pub a: f64,
    /// Coefficient `B` (µm²).
    pub b: f64,
    /// Coefficient `C` (µm⁴).
    pub c: f64,
}

impl Cauchy {
    /// Construct from `A`, `B`, `C`.
    #[must_use]
    pub fn new(a: f64, b: f64, c: f64) -> Self {
        Self { a, b, c }
    }
}

impl Dispersion for Cauchy {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        Model::Cauchy {
            a: self.a,
            b: self.b,
            c: self.c,
        }
        .nk(wavelength_nm)
    }
}

/// Schott's polynomial:
///
/// `n² = A₀ + A₁λ² + A₂λ⁻² + A₃λ⁻⁴ + A₄λ⁻⁶ + A₅λ⁻⁸`, λ in µm.
///
/// navette has no Schott model, so this is Taffeta's.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Schott {
    /// Coefficients `A₀`…`A₅`.
    pub a: [f64; 6],
}

impl Schott {
    /// Construct from `A₀`…`A₅`.
    #[must_use]
    pub fn new(a: [f64; 6]) -> Self {
        Self { a }
    }
}

impl Dispersion for Schott {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let [a0, a1, a2, a3, a4, a5] = self.a;
        map_nm(wavelength_nm, move |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let l2 = um * um;
            let inverse = 1.0 / l2;
            // Horner in 1/λ² for the negative powers.
            let n_squared = a0 + a1 * l2 + inverse * (a2 + inverse * (a3 + inverse * (a4 + inverse * a5)));
            index_from_n_squared(n_squared)
        })
    }
}

/// The resonance of the Herzberger equation, in µm².
const HERZBERGER_RESONANCE: f64 = 0.028;

/// Herzberger's equation:
///
/// `n = A + B·λ² + C·λ⁴ + (D + E/(λ² − 0.028))/(λ² − 0.028)`, λ in µm.
///
/// refractiveindex.info `formula 7` publishes the same five coefficients in
/// the order `[A, D, E, B, C]`; [`Herzberger::from_refindex`] reads that order.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Herzberger {
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    e: f64,
}

impl Herzberger {
    /// Construct from `A`…`E` in the published OpticsLab order.
    #[must_use]
    pub fn new(coefficients: [f64; 5]) -> Self {
        let [a, b, c, d, e] = coefficients;
        Self { a, b, c, d, e }
    }

    /// Read refractiveindex.info `formula 7` coefficients `[A, D, E, B, C]`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if fewer than five coefficients are given.
    /// Any further coefficients are dropped; the database does not use them.
    pub fn from_refindex(coefficients: &[f64]) -> Result<Self> {
        if coefficients.len() < 5 {
            return Err(Error::InvalidParameter(format!(
                "formula 7 needs five coefficients, got {}",
                coefficients.len()
            )));
        }
        let (a, d, e, b, c) = (
            coefficients[0],
            coefficients[1],
            coefficients[2],
            coefficients[3],
            coefficients[4],
        );
        Ok(Self { a, b, c, d, e })
    }
}

impl Dispersion for Herzberger {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        map_nm(wavelength_nm, |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let l2 = um * um;
            let resonance = l2 - HERZBERGER_RESONANCE;
            if resonance == 0.0 {
                return Index::new(f64::NAN, 0.0);
            }
            let inverse = 1.0 / resonance;
            index_from_n(self.a + self.b * l2 + self.c * l2 * l2 + (self.d + self.e * inverse) * inverse)
        })
    }
}

/// Conrady's equation:
///
/// `n = n₀ + A/λ + B/λ^3.5`, λ in µm.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Conrady {
    /// Baseline index `n₀`.
    pub n0: f64,
    /// Coefficient `A`.
    pub a: f64,
    /// Coefficient `B`.
    pub b: f64,
}

impl Conrady {
    /// Construct from `n₀`, `A`, `B`.
    #[must_use]
    pub fn new(n0: f64, a: f64, b: f64) -> Self {
        Self { n0, a, b }
    }
}

impl Dispersion for Conrady {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        map_nm(wavelength_nm, |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            index_from_n(self.n0 + self.a / um + self.b / um.powf(3.5))
        })
    }
}

/// Handbook of Optics, form 1:
///
/// `n² = A + B/(λ² − C) − D·λ²`, λ in µm.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Handbook1 {
    /// Offset `A`.
    pub a: f64,
    /// Coefficient `B`.
    pub b: f64,
    /// Resonance `C` (µm²).
    pub c: f64,
    /// Dispersion slope `D`.
    pub d: f64,
}

impl Handbook1 {
    /// Construct from `A`, `B`, `C`, `D`.
    #[must_use]
    pub fn new(a: f64, b: f64, c: f64, d: f64) -> Self {
        Self { a, b, c, d }
    }
}

impl Dispersion for Handbook1 {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        map_nm(wavelength_nm, |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let l2 = um * um;
            index_from_n_squared(self.a + self.b / (l2 - self.c) - self.d * l2)
        })
    }
}

/// Handbook of Optics, form 2:
///
/// `n² = A + B·λ²/(λ² − C) − D·λ²`, λ in µm.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Handbook2 {
    /// Offset `A`.
    pub a: f64,
    /// Coefficient `B`.
    pub b: f64,
    /// Resonance `C` (µm²).
    pub c: f64,
    /// Dispersion slope `D`.
    pub d: f64,
}

impl Handbook2 {
    /// Construct from `A`, `B`, `C`, `D`.
    #[must_use]
    pub fn new(a: f64, b: f64, c: f64, d: f64) -> Self {
        Self { a, b, c, d }
    }
}

impl Dispersion for Handbook2 {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        map_nm(wavelength_nm, |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let l2 = um * um;
            index_from_n_squared(self.a + self.b * l2 / (l2 - self.c) - self.d * l2)
        })
    }
}

/// Extended form 1, the infrared polynomial:
///
/// `n² = A₀ + A₁λ² + A₂λ⁻² + A₃λ⁻⁴ + A₄λ⁻⁶ + A₅λ⁻⁸ + A₆λ⁻¹⁰ + A₇λ⁻¹²`.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Extended1 {
    /// Coefficients `A₀`…`A₇`.
    pub a: [f64; 8],
}

impl Extended1 {
    /// Construct from `A₀`…`A₇`.
    #[must_use]
    pub fn new(a: [f64; 8]) -> Self {
        Self { a }
    }
}

impl Dispersion for Extended1 {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let [a0, a1, a2, a3, a4, a5, a6, a7] = self.a;
        map_nm(wavelength_nm, move |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let l2 = um * um;
            let inverse = 1.0 / l2;
            let n_squared = a0
                + a1 * l2
                + inverse * (a2 + inverse * (a3 + inverse * (a4 + inverse * (a5 + inverse * (a6 + inverse * a7)))));
            index_from_n_squared(n_squared)
        })
    }
}

/// Extended form 2:
///
/// `n² = A₀ + A₁λ² + A₂λ⁻² + A₃λ⁻⁴ + A₄λ⁻⁶ + A₅λ⁴ + A₆λ⁶`, λ in µm.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Extended2 {
    /// Coefficients `A₀`…`A₆`.
    pub a: [f64; 7],
}

impl Extended2 {
    /// Construct from `A₀`…`A₆`.
    #[must_use]
    pub fn new(a: [f64; 7]) -> Self {
        Self { a }
    }
}

impl Dispersion for Extended2 {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let [a0, a1, a2, a3, a4, a5, a6] = self.a;
        map_nm(wavelength_nm, move |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let l2 = um * um;
            let inverse = 1.0 / l2;
            let n_squared = a0 + a1 * l2 + inverse * (a2 + inverse * (a3 + inverse * a4)) + l2 * l2 * (a5 + a6 * l2);
            index_from_n_squared(n_squared)
        })
    }
}

/// Extended Cauchy:
///
/// `n = A + B/λ² + C/λ⁴ + D/λ⁶`, λ in µm.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ExtendedCauchy {
    /// Coefficient `A`.
    pub a: f64,
    /// Coefficient `B` (µm²).
    pub b: f64,
    /// Coefficient `C` (µm⁴).
    pub c: f64,
    /// Coefficient `D` (µm⁶).
    pub d: f64,
}

impl ExtendedCauchy {
    /// Construct from `A`, `B`, `C`, `D`.
    #[must_use]
    pub fn new(a: f64, b: f64, c: f64, d: f64) -> Self {
        Self { a, b, c, d }
    }
}

impl Dispersion for ExtendedCauchy {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        map_nm(wavelength_nm, |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let inverse = 1.0 / (um * um);
            index_from_n(self.a + inverse * (self.b + inverse * (self.c + inverse * self.d)))
        })
    }
}

/// A power series in the wavelength: `n = c₀ + Σᵢ cᵢ·λ^{pᵢ}`, or `n² = …`.
///
/// This is refractiveindex.info `formula 3` (with `n²`) and `formula 5`
/// (with `n`), whose exponents are part of the coefficient list. It also
/// covers every "Schott-like" polynomial, which is why the named forms above
/// are thin wrappers over the same arithmetic.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PowerSeries {
    squared: bool,
    offset: f64,
    terms: Vec<(f64, f64)>,
}

impl PowerSeries {
    /// A series in `n²` when `squared` is set, in `n` otherwise.
    #[must_use]
    pub fn new(squared: bool) -> Self {
        Self {
            squared,
            offset: 0.0,
            terms: Vec::new(),
        }
    }

    /// Add one term `c·λ^exponent`, λ in µm.
    #[must_use]
    pub fn with_term(mut self, coefficient: f64, exponent: f64) -> Self {
        self.terms.push((coefficient, exponent));
        self
    }

    /// Read an interleaved `[c₀, c₁, p₁, c₂, p₂, …]` list, the coefficient
    /// form of refractiveindex.info `formula 3` and `formula 5`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the list length is not odd, since the
    /// terms are `(coefficient, exponent)` pairs after the constant.
    pub fn from_coefficients(squared: bool, coefficients: &[f64]) -> Result<Self> {
        if coefficients.is_empty() || coefficients.len().is_multiple_of(2) {
            return Err(Error::InvalidParameter(format!(
                "a power-series formula needs a constant and exponent pairs, got {} coefficients",
                coefficients.len()
            )));
        }
        let mut series = Self::new(squared).with_constant(coefficients[0]);
        for (coefficient, exponent) in pairs_from(coefficients, 1) {
            series = series.with_term(coefficient, exponent);
        }
        Ok(series)
    }

    /// Set the constant term.
    #[must_use]
    pub fn with_constant(mut self, offset: f64) -> Self {
        self.offset = offset;
        self
    }
}

impl Dispersion for PowerSeries {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let squared = self.squared;
        map_nm(wavelength_nm, |wavelength_nm| {
            let um = wavelength_nm * 1e-3;
            let value = self.terms.iter().fold(self.offset, |sum, (coefficient, exponent)| {
                sum + coefficient * um.powf(*exponent)
            });
            if squared {
                index_from_n_squared(value)
            } else {
                index_from_n(value)
            }
        })
    }
}

/// One of the nine published refractiveindex.info equations:
///
/// | code | equation |
/// |---|---|
/// | 1 | `n² = 1 + c₀ + Σ Sᵢλ²/(λ² − λᵢ²)` |
/// | 2 | `n² = 1 + c₀ + Σ Bᵢλ²/(λ² − Cᵢ)` |
/// | 3 | `n² = c₀ + Σ cᵢλ^{pᵢ}` |
/// | 4 | `n² = c₀ + c₁λ^{c₂}/(λ² − c₃^{c₄}) + c₅λ^{c₆}/(λ² − c₇^{c₈}) + Σ cᵢλ^{pᵢ}` |
/// | 5 | `n = c₀ + Σ cᵢλ^{pᵢ}` |
/// | 6 | `n = 1 + c₀ + Σ cᵢ/(Cᵢ − λ⁻²)` |
/// | 7 | Herzberger, [`Herzberger`] |
/// | 8 | `n = √((1 + 2A)/(1 − A))`, `A = c₀ + c₁λ²/(λ² − c₂) + c₃λ²` |
/// | 9 | `n² = c₀ + c₁/(λ² − c₂) + c₃(λ − c₄)/((λ − c₄)² + c₅)` |
///
/// A block in a database file is `type: formula N` plus a coefficient list;
/// [`RefindexFormula::new`] checks the arity the published equation needs and
/// keeps the raw coefficients, so a material can be written back out or
/// re-fitted. Codes 1 and 2 delegate to [`SellmeierN`] and code 7 to
/// [`Herzberger`]: the database's numbering is a coefficient convention, not a
/// second model.
#[derive(Debug, Clone, PartialEq)]
pub struct RefindexFormula {
    code: u8,
    coefficients: Vec<f64>,
    model: RefindexModel,
}

/// The normalized form of a [`RefindexFormula`].
#[derive(Debug, Clone, PartialEq)]
enum RefindexModel {
    Sellmeier(SellmeierN),
    Herzberger(Herzberger),
    PowerSeries(PowerSeries),
    /// `formula 4`: nine or more coefficients, six of them structural.
    Formula4(Vec<f64>),
    /// `formula 6`: the gas form, odd arity.
    Formula6(Vec<f64>),
    /// `formula 8`: exactly four coefficients.
    Formula8([f64; 4]),
    /// `formula 9`: exactly six coefficients.
    Formula9([f64; 6]),
}

impl RefindexFormula {
    /// Read `type: formula <code>` with the published coefficient list.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the code is not 1–9, a coefficient is
    /// not finite, or the coefficient count does not fit the equation.
    pub fn new(code: u8, coefficients: &[f64]) -> Result<Self> {
        if !coefficients.iter().all(|c| c.is_finite()) {
            return Err(Error::InvalidParameter(format!(
                "formula {code}: coefficients must be finite"
            )));
        }
        let count = coefficients.len();
        let odd_pairs = count >= 1 && !count.is_multiple_of(2);
        let model = match code {
            1 | 2 => {
                if !odd_pairs {
                    return Err(bad_arity(code, "a constant and oscillator pairs", count));
                }
                let offset = coefficients[0];
                let squared = code == 1;
                let terms = pairs_from(coefficients, 1).into_iter().map(|(coefficient, resonance)| {
                    (coefficient, if squared { resonance * resonance } else { resonance })
                });
                RefindexModel::Sellmeier(SellmeierN {
                    offset,
                    terms: terms.collect::<Vec<_>>(),
                })
            }
            3 => RefindexModel::PowerSeries(PowerSeries::from_coefficients(true, coefficients)?),
            4 => {
                if count < 9 || count.is_multiple_of(2) {
                    return Err(bad_arity(
                        code,
                        "at least nine coefficients, pairs after the ninth",
                        count,
                    ));
                }
                RefindexModel::Formula4(coefficients.to_vec())
            }
            5 => RefindexModel::PowerSeries(PowerSeries::from_coefficients(false, coefficients)?),
            6 => {
                if !odd_pairs {
                    return Err(bad_arity(code, "a constant and numerator/denominator pairs", count));
                }
                RefindexModel::Formula6(coefficients.to_vec())
            }
            7 => RefindexModel::Herzberger(Herzberger::from_refindex(coefficients)?),
            8 => {
                if count != 4 {
                    return Err(bad_arity(code, "exactly four coefficients", count));
                }
                RefindexModel::Formula8([coefficients[0], coefficients[1], coefficients[2], coefficients[3]])
            }
            9 => {
                if count != 6 {
                    return Err(bad_arity(code, "exactly six coefficients", count));
                }
                RefindexModel::Formula9([
                    coefficients[0],
                    coefficients[1],
                    coefficients[2],
                    coefficients[3],
                    coefficients[4],
                    coefficients[5],
                ])
            }
            _ => {
                return Err(Error::InvalidParameter(format!(
                    "refractiveindex.info formula {code} does not exist (1–9 are published)"
                )));
            }
        };
        Ok(Self {
            code,
            coefficients: coefficients.to_vec(),
            model,
        })
    }

    /// The published formula number, 1–9.
    #[must_use]
    pub fn code(&self) -> u8 {
        self.code
    }

    /// The coefficients as published, without normalization.
    #[must_use]
    pub fn coefficients(&self) -> &[f64] {
        &self.coefficients
    }
}

/// Build the arity error for one formula code.
fn bad_arity(code: u8, wanted: &str, got: usize) -> Error {
    Error::InvalidParameter(format!("formula {code} takes {wanted}, got {got} coefficients"))
}

impl Dispersion for RefindexFormula {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        match &self.model {
            RefindexModel::Sellmeier(sellmeier) => sellmeier.nk(wavelength_nm),
            RefindexModel::Herzberger(herzberger) => herzberger.nk(wavelength_nm),
            RefindexModel::PowerSeries(series) => series.nk(wavelength_nm),
            RefindexModel::Formula4(c) => {
                // Two resonance denominators, then a polynomial tail in λ.
                map_nm(wavelength_nm, |wavelength_nm| {
                    let um = wavelength_nm * 1e-3;
                    let l2 = um * um;
                    let mut n_squared = c[0]
                        + c[1] * um.powf(c[2]) / (l2 - c[3].powf(c[4]))
                        + c[5] * um.powf(c[6]) / (l2 - c[7].powf(c[8]));
                    let mut index = 9;
                    while index + 1 < c.len() {
                        n_squared += c[index] * um.powf(c[index + 1]);
                        index += 2;
                    }
                    index_from_n_squared(n_squared)
                })
            }
            RefindexModel::Formula6(c) => {
                // Gas refractivity: n − 1 = c₀ + Σ cᵢ/(Cᵢ − σ²), σ = 1/λ.
                map_nm(wavelength_nm, |wavelength_nm| {
                    let um = wavelength_nm * 1e-3;
                    let l2 = um * um;
                    let mut n = 1.0 + c[0];
                    let mut index = 1;
                    while index + 1 < c.len() {
                        n += c[index] / (c[index + 1] - 1.0 / l2);
                        index += 2;
                    }
                    index_from_n(n)
                })
            }
            RefindexModel::Formula8(c) => {
                // Sellmeier-3 of the AgBr/NaCl family, returned through the
                // (1 + 2Δ)/(1 − Δ) transform.
                map_nm(wavelength_nm, |wavelength_nm| {
                    let um = wavelength_nm * 1e-3;
                    let l2 = um * um;
                    let delta = c[0] + c[1] * l2 / (l2 - c[2]) + c[3] * l2;
                    index_from_n_squared((1.0 + 2.0 * delta) / (1.0 - delta))
                })
            }
            RefindexModel::Formula9(c) => {
                // Cauchy-2 with a Lorentzian absorption term.
                map_nm(wavelength_nm, |wavelength_nm| {
                    let um = wavelength_nm * 1e-3;
                    let l2 = um * um;
                    let resonance = um - c[4];
                    let n_squared = c[0] + c[1] / (l2 - c[2]) + c[3] * resonance / (resonance * resonance + c[5]);
                    index_from_n_squared(n_squared)
                })
            }
        }
    }
}

/// One Drude or Lorentz oscillator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Oscillator {
    /// Oscillator strength `S` (dimensionless), or `ω_p²` for a Drude term
    /// (rad²/s²).
    pub strength: f64,
    /// Resonance angular frequency `ω₀` in rad/s (0 for a free-electron term).
    pub omega0: f64,
    /// Damping angular frequency `γ` in rad/s.
    pub gamma: f64,
}

/// Drude–Lorentz dispersion in permittivity space:
///
/// `ε(ω) = ε∞ + Σⱼ Sⱼ·ω₀ⱼ²/(ω₀ⱼ² − ω² − i·γⱼ·ω)`, `n* = √ε`,
///
/// with `ω = 2πc/λ` in rad/s. A Drude metal is the `ω₀ → 0` case, added with
/// [`DrudeLorentz::drude`], which stores `ω_p²` directly:
/// `ε −= ω_p²/(ω² + iγω)`.
///
/// [navette](navette::materials::Model) evaluates the same equations in photon
/// energies, so this API keeps its angular frequencies and converts
/// (`E = ħω`) on the way in: a Drude term becomes
/// [`Model::Drude`] when it is the only
/// term, [`Model::Lorentz`] for bound
/// oscillators alone, and
/// [`Model::DrudeLorentz`] for both.
/// `√ε` is on the principal branch, so `Im(n*) = k >= 0`: the model describes
/// absorbing media without a separate `k` table.
///
/// navette carries one free-carrier term. `ω_p²` of several Drude terms with
/// the same damping adds up exactly, which `drude` relies on to stay
/// representable; two Drude terms with *different* damping have no navette
/// form, and the index there is NaN rather than a quietly wrong number.
#[derive(Debug, Clone, PartialEq)]
pub struct DrudeLorentz {
    /// High-frequency background permittivity `ε∞`.
    pub epsilon_infinity: f64,
    /// The oscillator terms.
    pub oscillators: Vec<Oscillator>,
}

impl DrudeLorentz {
    /// Construct from a background permittivity and explicit terms.
    #[must_use]
    pub fn new(epsilon_infinity: f64, oscillators: Vec<Oscillator>) -> Self {
        Self {
            epsilon_infinity,
            oscillators,
        }
    }

    /// Add a free-electron (Drude) term with plasma frequency `wp` and damping
    /// `gamma`, both angular frequencies in rad/s.
    #[must_use]
    pub fn drude(mut self, wp: f64, gamma: f64) -> Self {
        self.oscillators.push(Oscillator {
            strength: wp * wp,
            omega0: 0.0,
            gamma,
        });
        self
    }

    /// Add a bound-electron (Lorentz) term.
    #[must_use]
    pub fn lorentz(mut self, strength: f64, omega0: f64, gamma: f64) -> Self {
        self.oscillators.push(Oscillator {
            strength,
            omega0,
            gamma,
        });
        self
    }

    /// navette's model for these oscillators, when it has one.
    fn navette_model(&self) -> Option<Model> {
        let mut plasma_squared: f64 = 0.0;
        let mut damping: Option<f64> = None;
        let mut bound: Vec<f64> = Vec::new();
        for oscillator in &self.oscillators {
            if oscillator.omega0 == 0.0 {
                let term_damping = HBAR_EV_S * oscillator.gamma;
                if damping.is_some_and(|previous| previous != term_damping) {
                    // navette sums one ω_p² with one γ; two dampings do not fit.
                    return None;
                }
                damping = Some(term_damping);
                plasma_squared += HBAR_EV_S * HBAR_EV_S * oscillator.strength;
            } else {
                bound.extend([
                    HBAR_EV_S * oscillator.omega0,
                    HBAR_EV_S * oscillator.gamma,
                    oscillator.strength,
                ]);
            }
        }
        let oscillators = |rows: Vec<f64>| -> Option<Array2<f64>> {
            let count = rows.len() / 3;
            Array2::from_shape_vec((count, 3), rows).ok()
        };
        match damping {
            Some(damping) if bound.is_empty() => Some(Model::Drude {
                omega_p: plasma_squared.sqrt(),
                gamma: damping,
                eps_inf: self.epsilon_infinity,
            }),
            Some(damping) => Some(Model::DrudeLorentz {
                omega_p: plasma_squared.sqrt(),
                gamma_d: damping,
                eps_inf: self.epsilon_infinity,
                osc: oscillators(bound)?,
            }),
            None => Some(Model::Lorentz {
                osc: oscillators(bound)?,
                eps_inf: self.epsilon_infinity,
            }),
        }
    }
}

impl Dispersion for DrudeLorentz {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        match self.navette_model() {
            Some(model) => model.nk(wavelength_nm),
            None => map_nm(wavelength_nm, |_| Index::new(f64::NAN, 0.0)),
        }
    }
}

/// The angular frequency of a vacuum wavelength in nm, rad/s.
#[must_use]
pub fn angular_frequency(wavelength_nm: f64) -> f64 {
    TAU * SPEED_OF_LIGHT / (wavelength_nm * 1e-9)
}
