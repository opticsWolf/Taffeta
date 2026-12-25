//! Taffeta's own glass format: one JSON document per glass.
//!
//! A [`GlassRecord`] holds everything a vendor publishes about a glass — the
//! dispersion formula, but also line indices, partial dispersions, `dn/dT`,
//! internal transmittance, thermal, mechanical and chemical data — with the
//! vendor's name and the files it came from. `docs/glass-format.md` describes
//! the fields. `taffeta-glasscat` writes these files from Zemax AGF catalogues
//! and vendor workbooks; this module defines the format and reads it back. The
//! converted catalogues are in this crate's `data/glass`.
//!
//! Files are laid out as `<root>/<vendor>/<glass>.json`:
//! [`load_glass_dir`] loads such a tree into a
//! [`MaterialLibrary`], with the vendor name as the catalogue scope.
//!
//! Every quantity carries its unit in the field name. A value a vendor does
//! not publish is absent, never zero.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use navette::materials::Dispersion;
use ndarray::{Array1, ArrayView1};
use serde::{Deserialize, Serialize};
use taffeta_core::fresnel::Index;
use taffeta_core::material::{Material, MaterialLibrary};

use crate::adapter::{BoxedDispersion, map_nm};
use crate::dispersion::{Conrady, Extended1, Handbook1, Handbook2, PowerSeries, Schott, SellmeierN};
use crate::table::{Interpolation, OutOfRange, SampleTable};
use crate::thermal::{SchottThermal, Thermal, ThermalModel};
use crate::{Error, NavetteMaterial, Result};

/// The value of [`GlassRecord::format`].
pub const GLASS_FORMAT: &str = "taffeta-glass";
/// The format version this build writes and reads.
pub const GLASS_FORMAT_VERSION: u32 = 1;

/// One glass with everything its vendor publishes about it.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GlassRecord {
    /// Always [`GLASS_FORMAT`].
    pub format: String,
    /// The format version, [`GLASS_FORMAT_VERSION`].
    pub version: u32,
    /// The vendor, e.g. `SCHOTT`.
    pub vendor: String,
    /// The glass name as the vendor's Zemax catalogue spells it.
    pub name: String,
    /// Other spellings the vendor uses for the same glass.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub aliases: Vec<String>,
    /// Catalogue codes.
    #[serde(default, skip_serializing_if = "is_default")]
    pub codes: Codes,
    /// Availability and commercial data.
    #[serde(default, skip_serializing_if = "is_default")]
    pub availability: Availability,
    /// Published indices and dispersion figures.
    #[serde(default, skip_serializing_if = "is_default")]
    pub optical: Optical,
    /// The dispersion formula.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dispersion: Option<DispersionData>,
    /// Further fits the vendor prints for the same glass.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub dispersion_alternatives: Vec<DispersionData>,
    /// The temperature dependence of the index.
    #[serde(default, skip_serializing_if = "is_default")]
    pub thermo_optic: ThermoOptic,
    /// Transmission and colouring.
    #[serde(default, skip_serializing_if = "is_default")]
    pub transmission: Transmission,
    /// Thermal properties.
    #[serde(default, skip_serializing_if = "is_default")]
    pub thermal: ThermalProperties,
    /// Mechanical properties.
    #[serde(default, skip_serializing_if = "is_default")]
    pub mechanical: Mechanical,
    /// Chemical durability classes.
    #[serde(default, skip_serializing_if = "is_default")]
    pub chemical: Chemical,
    /// The files the record was built from, highest priority first.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sources: Vec<Source>,
    /// Values on which the sources disagree beyond rounding.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub conflicts: Vec<Conflict>,
}

fn is_default<T: Default + PartialEq>(value: &T) -> bool {
    *value == T::default()
}

/// Declare a section whose fields are all optional.
macro_rules! section {
    ($(#[$meta:meta])* $name:ident { $($(#[$field_meta:meta])* $field:ident : $ty:ty),* $(,)? }) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
        #[serde(deny_unknown_fields)]
        pub struct $name {
            $($(#[$field_meta])*
            #[serde(default, skip_serializing_if = "is_default")]
            pub $field: $ty,)*
        }
    };
}

section! {
    /// Catalogue codes.
    Codes {
        /// Six-digit code: `(n_d − 1)·1000` and `10·V_d`. For Schott, followed by `.` and the density.
        glass_code: Option<String>,
        /// The same code for the e line, `n_e` and `V_e`.
        glass_code_e: Option<String>,
    }
}

/// A glass's standing in the vendor's Zemax catalogue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GlassStatus {
    /// Zemax status 0.
    Standard,
    /// Zemax status 1.
    Preferred,
    /// Zemax status 2.
    Obsolete,
    /// Zemax status 3.
    Special,
    /// Zemax status 4.
    Melt,
}

section! {
    /// Availability and commercial data.
    Availability {
        /// The status in the Zemax catalogue.
        status: Option<GlassStatus>,
        /// The workbook sheets that list the glass, e.g. `Preferred glasses`.
        lists: Vec<String>,
        /// Remarks from every source, deduplicated.
        remarks: Vec<String>,
        /// Price relative to the vendor's BK7 equivalent.
        relative_price: Option<f64>,
        /// Melt frequency on the vendor's scale: a number (Schott: 1 = mass, 5 = minuscule)
        /// or a letter (`MA`, `A` … `D`).
        melt_frequency: Option<ClassValue>,
        /// The vendor's recommendation mark as printed, e.g. `★★★` (NHG) or `◎` (HOYA).
        recommendation: Option<String>,
        /// Production methods as printed.
        production_method: Option<String>,
        /// Glasses of other vendors that this vendor lists as similar. They are
        /// not equivalent: index and dispersion differ.
        similar_glasses: Vec<SimilarGlass>,
        /// When the glass moves to the inquiry list.
        becomes_inquiry: Option<String>,
        /// Date of the vendor's last revision of the record, ISO 8601.
        revised: Option<String>,
        /// The vendor excludes the glass from automatic substitution.
        exclude_from_substitution: bool,
    }
}

/// Another vendor's glass in a cross-reference list.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SimilarGlass {
    /// The other vendor.
    pub vendor: String,
    /// The name as printed; parentheses mark a loose match.
    pub name: String,
    /// The other glass's code, as printed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub code: Option<String>,
}

section! {
    /// Published indices and dispersion figures.
    Optical {
        /// Index at the d line, 587.56 nm.
        n_d: Option<f64>,
        /// Abbe number `(n_d − 1)/(n_F − n_C)`.
        v_d: Option<f64>,
        /// Index at the e line, 546.07 nm.
        n_e: Option<f64>,
        /// Abbe number `(n_e − 1)/(n_F' − n_C')`.
        v_e: Option<f64>,
        /// Principal dispersion `n_F − n_C`.
        n_f_minus_n_c: Option<f64>,
        /// Principal dispersion `n_F' − n_C'`.
        n_f_prime_minus_n_c_prime: Option<f64>,
        /// Abbe numbers of infrared glasses, keyed by their centre wavelength in µm.
        infrared_abbe_numbers: BTreeMap<String, f64>,
        /// Relative permittivity as printed; the vendor (NHG) does not state the frequency.
        dielectric_constant: Option<f64>,
        /// The wavelength range the vendor declares for the dispersion formula, nm.
        formula_range_nm: Option<[f64; 2]>,
        /// Printed indices, long wavelengths first.
        indices: Vec<LineIndex>,
        /// Partial dispersions `n_x − n_y`, keyed `x,y`.
        partial_dispersions: BTreeMap<String, f64>,
        /// Relative partial dispersions `(n_x − n_y)/(n_F − n_C)`, keyed `x,y`.
        relative_partial_dispersions: BTreeMap<String, f64>,
        /// Relative partial dispersions over `n_F' − n_C'`, keyed `x,y`.
        relative_partial_dispersions_e: BTreeMap<String, f64>,
        /// Deviations of the relative partial dispersion from the normal line, keyed `x,y`.
        partial_dispersion_deviations: BTreeMap<String, f64>,
    }
}

/// A printed index at a spectral line.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LineIndex {
    /// The line's name, or the wavelength for unnamed lines.
    pub line: String,
    /// The wavelength in air, nm.
    pub wavelength_nm: f64,
    /// The index.
    pub n: f64,
}

/// A dispersion equation, λ in µm: Zemax's thirteen, and one that Hikari prints.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DispersionFormula {
    /// `n² = a0 + a1·λ² + a2·λ⁻² + a3·λ⁻⁴ + a4·λ⁻⁶ + a5·λ⁻⁸`.
    Schott,
    /// `n² = 1 + Σ K_i·λ²/(λ² − L_i)`, three terms, `K1 L1 K2 L2 K3 L3`.
    #[serde(rename = "sellmeier_1")]
    Sellmeier1,
    /// `n = A + B·L + C·L² + D·λ² + E·λ⁴ + F·λ⁶`, `L = 1/(λ² − 0.028)`.
    Herzberger,
    /// `n² = 1 + A + B1·λ²/(λ² − λ1²) + B2/(λ² − λ2²)`, `A B1 λ1 B2 λ2`.
    #[serde(rename = "sellmeier_2")]
    Sellmeier2,
    /// `n = n0 + A/λ + B/λ^3.5`.
    Conrady,
    /// Four-term Sellmeier, `K1 L1 … K4 L4`.
    #[serde(rename = "sellmeier_3")]
    Sellmeier3,
    /// `n² = A + B/(λ² − C) − D·λ²`.
    #[serde(rename = "handbook_1")]
    Handbook1,
    /// `n² = A + B·λ²/(λ² − C) − D·λ²`.
    #[serde(rename = "handbook_2")]
    Handbook2,
    /// `n² = A + B·λ²/(λ² − C) + D·λ²/(λ² − E)`.
    #[serde(rename = "sellmeier_4")]
    Sellmeier4,
    /// Schott's equation continued with `a6·λ⁻¹⁰ + a7·λ⁻¹²`.
    Extended,
    /// Five-term Sellmeier, `K1 L1 … K5 L5`.
    #[serde(rename = "sellmeier_5")]
    Sellmeier5,
    /// Schott's equation continued with `a6·λ⁴ + a7·λ⁶`.
    #[serde(rename = "extended_2")]
    Extended2,
    /// `n² = a0 + a1·λ² + a2·λ⁴ + a3·λ⁻² + a4·λ⁻⁴ + … + a8·λ⁻¹²`.
    #[serde(rename = "extended_3")]
    Extended3,
    /// `(n² − 1)/(n² + 2) = Σ P_i·λ²/(λ² − Q_i)`, three terms, `P1 Q1 P2 Q2 P3 Q3`. Has no Zemax code.
    LorentzLorenz,
}

impl DispersionFormula {
    /// Zemax's formulas in its order: entry `i` has the code `i + 1`.
    pub const ALL: [Self; 13] = [
        Self::Schott,
        Self::Sellmeier1,
        Self::Herzberger,
        Self::Sellmeier2,
        Self::Conrady,
        Self::Sellmeier3,
        Self::Handbook1,
        Self::Handbook2,
        Self::Sellmeier4,
        Self::Extended,
        Self::Sellmeier5,
        Self::Extended2,
        Self::Extended3,
    ];

    /// The formula with a Zemax code, 1–13.
    #[must_use]
    pub fn from_zemax_code(code: u32) -> Option<Self> {
        let index = usize::try_from(code).ok()?.checked_sub(1)?;
        Self::ALL.get(index).copied()
    }

    /// Number of coefficients the equation takes.
    #[must_use]
    pub fn arity(self) -> usize {
        match self {
            Self::Conrady => 3,
            Self::Handbook1 | Self::Handbook2 => 4,
            Self::Sellmeier2 | Self::Sellmeier4 => 5,
            Self::Schott | Self::Sellmeier1 | Self::Herzberger | Self::LorentzLorenz => 6,
            Self::Sellmeier3 | Self::Extended | Self::Extended2 => 8,
            Self::Extended3 => 9,
            Self::Sellmeier5 => 10,
        }
    }
}

/// A dispersion formula with its coefficients.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DispersionData {
    /// The equation.
    pub formula: DispersionFormula,
    /// The coefficients, λ in µm, exactly [`DispersionFormula::arity`] of them.
    pub coefficients: Vec<f64>,
    /// Standard deviation of the fit in the visible, where printed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fit_error_visible: Option<f64>,
    /// Standard deviation of the fit in the infrared, where printed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fit_error_infrared: Option<f64>,
}

impl DispersionData {
    /// A formula with its coefficients and no stated fit error.
    #[must_use]
    pub fn new(formula: DispersionFormula, coefficients: Vec<f64>) -> Self {
        Self {
            formula,
            coefficients,
            fit_error_visible: None,
            fit_error_infrared: None,
        }
    }

    /// The dispersion model.
    ///
    /// # Errors
    /// [`Error::Core`] if the coefficient count does not fit the formula or a
    /// coefficient is not finite.
    pub fn model(&self) -> Result<BoxedDispersion> {
        let c = &self.coefficients;
        let formula = self.formula;
        if c.len() != formula.arity() || c.iter().any(|value| !value.is_finite()) {
            return Err(Error::Core(taffeta_core::Error::InvalidParameter(format!(
                "{formula:?} takes {} finite coefficients, got {c:?}",
                formula.arity()
            ))));
        }
        // `n² = c0 + Σ c_i·λ^p_i`.
        let series = |exponents: &[f64]| {
            let start = PowerSeries::new(true).with_constant(c[0]);
            BoxedDispersion::new(
                c[1..]
                    .iter()
                    .zip(exponents)
                    .fold(start, |series, (&value, &exponent)| series.with_term(value, exponent)),
            )
        };
        Ok(match formula {
            DispersionFormula::Schott => BoxedDispersion::new(Schott::new([c[0], c[1], c[2], c[3], c[4], c[5]])),
            DispersionFormula::Sellmeier1 | DispersionFormula::Sellmeier3 | DispersionFormula::Sellmeier5 => {
                BoxedDispersion::new(SellmeierN::from_interleaved(c))
            }
            DispersionFormula::Herzberger => {
                BoxedDispersion::new(ZemaxHerzberger([c[0], c[1], c[2], c[3], c[4], c[5]]))
            }
            DispersionFormula::Sellmeier2 => BoxedDispersion::new(Sellmeier2([c[0], c[1], c[2], c[3], c[4]])),
            DispersionFormula::Conrady => BoxedDispersion::new(Conrady::new(c[0], c[1], c[2])),
            DispersionFormula::Handbook1 => BoxedDispersion::new(Handbook1::new(c[0], c[1], c[2], c[3])),
            DispersionFormula::Handbook2 => BoxedDispersion::new(Handbook2::new(c[0], c[1], c[2], c[3])),
            // `SellmeierN` adds its offset to 1.
            DispersionFormula::Sellmeier4 => BoxedDispersion::new(
                SellmeierN::new()
                    .with_offset(c[0] - 1.0)
                    .with_term(c[1], c[2])
                    .with_term(c[3], c[4]),
            ),
            DispersionFormula::Extended => {
                BoxedDispersion::new(Extended1::new([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
            }
            DispersionFormula::Extended2 => series(&[2.0, -2.0, -4.0, -6.0, -8.0, 4.0, 6.0]),
            DispersionFormula::Extended3 => series(&[2.0, 4.0, -2.0, -4.0, -6.0, -8.0, -10.0, -12.0]),
            DispersionFormula::LorentzLorenz => {
                BoxedDispersion::new(LorentzLorenz([c[0], c[1], c[2], c[3], c[4], c[5]]))
            }
        })
    }
}

/// Zemax's six-coefficient Herzberger: resonance terms first, then `λ²`, `λ⁴`, `λ⁶`.
#[derive(Debug, Clone, Copy)]
struct ZemaxHerzberger([f64; 6]);

impl Dispersion for ZemaxHerzberger {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let [a, b, c, d, e, f] = self.0;
        map_nm(wavelength_nm, move |nm| {
            let l2 = (nm * 1e-3).powi(2);
            let l = 1.0 / (l2 - 0.028);
            Index::new(a + l * (b + l * c) + l2 * (d + l2 * (e + l2 * f)), 0.0)
        })
    }
}

/// Zemax's Sellmeier 2, whose second term has no `λ²` in the numerator.
#[derive(Debug, Clone, Copy)]
struct Sellmeier2([f64; 5]);

impl Dispersion for Sellmeier2 {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let [a, b1, l1, b2, l2] = self.0;
        map_nm(wavelength_nm, move |nm| {
            let w2 = (nm * 1e-3).powi(2);
            let squared = 1.0 + a + b1 * w2 / (w2 - l1 * l1) + b2 / (w2 - l2 * l2);
            Index::new(squared.sqrt(), 0.0)
        })
    }
}

/// A three-term Sellmeier sum for the Lorentz–Lorenz ratio `(n² − 1)/(n² + 2)`.
#[derive(Debug, Clone, Copy)]
struct LorentzLorenz([f64; 6]);

impl Dispersion for LorentzLorenz {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let c = self.0;
        map_nm(wavelength_nm, move |nm| {
            let w2 = (nm * 1e-3).powi(2);
            let ratio: f64 = c
                .as_chunks::<2>()
                .0
                .iter()
                .map(|term| term[0] * w2 / (w2 - term[1]))
                .sum();
            Index::new(((1.0 + 2.0 * ratio) / (1.0 - ratio)).sqrt(), 0.0)
        })
    }
}

section! {
    /// The temperature dependence of the index.
    ThermoOptic {
        /// Schott's `D₀`, 1/K.
        d0: Option<f64>,
        /// Schott's `D₁`, 1/K².
        d1: Option<f64>,
        /// Schott's `D₂`, 1/K³.
        d2: Option<f64>,
        /// Schott's `E₀`, µm²/K.
        e0: Option<f64>,
        /// Schott's `E₁`, µm²/K².
        e1: Option<f64>,
        /// Schott's `λ_TK`, µm.
        lambda_tk_um: Option<f64>,
        /// The temperature the indices are quoted at, °C.
        reference_temperature_c: Option<f64>,
        /// Printed `dn/dT` tables.
        dn_dt: Vec<DnDt>,
        /// Printed tables of the temperature coefficient of the Abbe number.
        dv_dt: Vec<DvDt>,
        /// Index change with the annealing rate, HOYA's and NHG's `β`, keyed by
        /// spectral line. As printed: the workbooks do not state the unit.
        annealing_rate_index_change: BTreeMap<String, f64>,
    }
}

impl ThermoOptic {
    /// Schott's thermal model, when all six constants are given.
    #[must_use]
    pub fn schott(&self) -> Option<SchottThermal> {
        Some(SchottThermal {
            d0: self.d0?,
            d1: self.d1?,
            d2: self.d2?,
            e0: self.e0?,
            e1: self.e1?,
            lambda_tk_um: self.lambda_tk_um?,
        })
    }
}

/// What a `dn/dT` value is measured against.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DnDtReference {
    /// Against air at the same temperature.
    Relative,
    /// Against vacuum.
    Absolute,
}

/// `dn/dT` at one line over consecutive temperature ranges.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DnDt {
    /// Relative to air, or absolute.
    pub reference: DnDtReference,
    /// The spectral line.
    pub line: String,
    /// The wavelength, nm.
    pub wavelength_nm: f64,
    /// Rows of `[T_low °C, T_high °C, dn/dT in 10⁻⁶/K]`.
    pub values_1e6_per_k: Vec<[f64; 3]>,
}

/// `dV/dT` of one Abbe number over consecutive temperature ranges.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DvDt {
    /// From indices relative to air, or absolute ones.
    pub reference: DnDtReference,
    /// `d` for `V_d`, `e` for `V_e`.
    pub line: String,
    /// Rows of `[T_low °C, T_high °C, dV/dT in 10⁻³/K]`.
    pub values_1e3_per_k: Vec<[f64; 3]>,
}

section! {
    /// Transmission and colouring.
    Transmission {
        /// Internal transmittance, one table per sample thickness.
        internal: Vec<InternalTransmittance>,
        /// The colour code as printed, e.g. `33/29`; `*` marks λ₇₀ in place of λ₈₀.
        colour_code: Option<String>,
        /// Wavelength where a 10 mm sample transmits 80 %, reflection losses included, nm.
        lambda_80_nm: Option<f64>,
        /// The same for 70 %, nm.
        lambda_70_nm: Option<f64>,
        /// The same for 5 %, nm.
        lambda_5_nm: Option<f64>,
        /// Wavelength of 80 % internal transmittance at 10 mm, nm.
        internal_lambda_80_nm: Option<f64>,
        /// Wavelength of 5 % internal transmittance at 10 mm, nm.
        internal_lambda_5_nm: Option<f64>,
        /// ISO/CCI colour contribution index `[B, G, R]`.
        colour_contribution_bgr: Option<[f64; 3]>,
        /// CIE chromaticity `[x, y]` as printed by HOYA.
        chromaticity_xy: Option<[f64; 2]>,
        /// Solarization: change of transmittance after irradiation, % (NHG).
        solarization_percent: Option<f64>,
    }
}

impl Transmission {
    /// The extinction coefficient `k = −ln τ/d · λ/4π` behind the internal
    /// transmittances `τ` of samples of thickness `d`.
    ///
    /// Printed transmittances have a fixed number of decimals, so where several
    /// thicknesses were measured at a wavelength the one with the largest `τ·d`
    /// has the smallest error in `k` and is taken. Rows printed as zero say only
    /// that no light came through and are left out. Between the wavelengths `k`
    /// is linear, and outside of them it keeps the value of the last one.
    ///
    /// `None` with fewer than two usable wavelengths.
    #[must_use]
    pub fn extinction(&self) -> Option<SampleTable> {
        let mut rows: Vec<(f64, f64, f64)> = Vec::new();
        for table in self.internal.iter().filter(|table| table.thickness_mm > 0.0) {
            for &[wavelength_nm, tau] in &table.samples {
                if wavelength_nm > 0.0 && tau > 0.0 {
                    let per_mm = -tau.min(1.0).ln() / table.thickness_mm;
                    let k = per_mm * wavelength_nm * 1e-6 / (4.0 * std::f64::consts::PI);
                    rows.push((wavelength_nm, tau * table.thickness_mm, k + 0.0));
                }
            }
        }
        // The best row of each wavelength comes first and stays.
        rows.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.total_cmp(&a.1)));
        rows.dedup_by(|later, first| later.0.total_cmp(&first.0).is_eq());
        let points: Vec<(f64, f64)> = rows
            .into_iter()
            .map(|(wavelength_nm, _, k)| (wavelength_nm, k))
            .collect();
        SampleTable::from_points(&points, Interpolation::Linear, OutOfRange::Clamp).ok()
    }
}

/// Internal transmittance at one sample thickness.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InternalTransmittance {
    /// The sample thickness, mm.
    pub thickness_mm: f64,
    /// Rows of `[wavelength nm, τ_i]`, ascending in wavelength.
    pub samples: Vec<[f64; 2]>,
}

section! {
    /// Thermal properties.
    ThermalProperties {
        /// Mean linear expansion, rows of `[T_low °C, T_high °C, α in 10⁻⁶/K]`.
        expansion_1e6_per_k: Vec<[f64; 3]>,
        /// Zemax's flag to ignore the expansion of this material.
        ignore_expansion: bool,
        /// Transformation temperature `T_g`, °C.
        transformation_c: Option<f64>,
        /// Yield (sag) point `A_t`, °C.
        yield_point_c: Option<f64>,
        /// Strain point `StP`, °C.
        strain_point_c: Option<f64>,
        /// Annealing point `AP`, °C; the temperature of 10¹³ dPa·s.
        annealing_point_c: Option<f64>,
        /// Softening point `SP`, °C; the temperature of 10⁷·⁶ dPa·s.
        softening_point_c: Option<f64>,
        /// Heat capacity `c_p`, J/(g·K).
        heat_capacity_j_per_g_k: Option<f64>,
        /// Thermal conductivity, W/(m·K).
        conductivity_w_per_m_k: Option<f64>,
        /// Thermal diffusivity, 10⁻⁶ m²/s.
        diffusivity_1e6_m2_per_s: Option<f64>,
    }
}

section! {
    /// Mechanical properties.
    Mechanical {
        /// Density, g/cm³.
        density_g_per_cm3: Option<f64>,
        /// Young's modulus, GPa.
        youngs_modulus_gpa: Option<f64>,
        /// Rigidity (shear) modulus, GPa.
        shear_modulus_gpa: Option<f64>,
        /// Poisson's ratio.
        poisson_ratio: Option<f64>,
        /// Knoop hardness.
        knoop_hardness: Option<f64>,
        /// Knoop hardness group (JOGIS).
        knoop_group: Option<f64>,
        /// Vickers hardness.
        vickers_hardness: Option<f64>,
        /// Flexural strength, MPa.
        flexural_strength_mpa: Option<f64>,
        /// Compressive strength, MPa.
        compressive_strength_mpa: Option<f64>,
        /// Flexural modulus, GPa.
        flexural_modulus_gpa: Option<f64>,
        /// Grindability class HG (ISO 12844).
        grindability_hg: Option<ClassValue>,
        /// Abrasion factor (JOGIS), relative to BSC7 = 100.
        abrasion_jogis: Option<f64>,
        /// Stress-optical coefficient `K` (Ohara's `β`), 10⁻⁶/MPa.
        stress_optical_1e6_per_mpa: Option<f64>,
        /// The wavelength of the stress-optical coefficient, nm.
        stress_optical_wavelength_nm: Option<f64>,
        /// Third and fourth slot of the AGF `BD` line, 10⁻⁶/MPa; `K` is the second minus the first.
        stress_optical_components_1e6_per_mpa: Option<[f64; 2]>,
    }
}

/// A durability class: a number, or text such as `1-2`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ClassValue {
    /// A plain class.
    Number(f64),
    /// A class range.
    Text(String),
}

section! {
    /// Composition and chemical durability classes. Lower is more durable.
    Chemical {
        /// The composition of infrared glasses, e.g. `Ge28Sb12Se60`.
        composition: Option<String>,
        /// Bubble class (Sumita).
        bubble_class: Option<ClassValue>,
        /// Climatic resistance: CR (Schott, CDGM, NHG), `CR(S)` (Hikari), `D_H` (HOYA), `DW` (Sumita), `W(S)` maximum (Ohara).
        climatic_cr: Option<ClassValue>,
        /// The lower bound Ohara prints with `W(S)`.
        climatic_cr_min: Option<ClassValue>,
        /// Weathering resistance by the surface method, `RC(S)` (CDGM, NHG).
        weathering_surface: Option<ClassValue>,
        /// Stain resistance FR (Schott), `T_blue` (HOYA).
        stain_fr: Option<ClassValue>,
        /// Acid resistance SR (ISO 8424).
        acid_sr: Option<ClassValue>,
        /// Acid resistance by the surface method, `RA(S)` (CDGM, NHG), `AR(S)` (Hikari).
        acid_surface: Option<ClassValue>,
        /// Alkali resistance AR (ISO 10629), `ROH(S)` (NHG).
        alkali_ar: Option<ClassValue>,
        /// Phosphate (detergent) resistance PR (ISO 9689), `PR(S)` (Hikari), `RP(S)` (NHG).
        phosphate_pr: Option<ClassValue>,
        /// Latent scratch resistance to NaOH (HOYA).
        latent_scratch_naoh: Option<ClassValue>,
        /// Latent scratch resistance to sodium tripolyphosphate (HOYA).
        latent_scratch_stpp: Option<ClassValue>,
        /// Intrinsic chemical durability to water, `D0` (HOYA, NHG).
        water_intrinsic: Option<ClassValue>,
        /// Water resistance, JOGIS powder method (`RW(P)`, `WR-J`, `DW`, `WR(P)`, Sumita's `RW`).
        water_jogis: Option<ClassValue>,
        /// Acid resistance, JOGIS powder method (`RA(P)`, `SR-J`, `DA`, `AR(P)`, Sumita's `RA`).
        acid_jogis: Option<ClassValue>,
    }
}

/// A file a record was built from.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Source {
    /// The file name.
    pub file: String,
    /// Where in the file: the line of the `NM` record, or the sheet and row.
    pub location: String,
    /// The edition the file states, if it states one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub edition: Option<String>,
}

/// A value on which two sources disagree beyond rounding.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Conflict {
    /// The field, as a dotted path.
    pub field: String,
    /// The value the record keeps.
    pub kept: serde_json::Value,
    /// The value that was not used.
    pub other: serde_json::Value,
    /// The file the unused value comes from.
    pub other_source: String,
}

impl GlassRecord {
    /// An empty record for a glass.
    #[must_use]
    pub fn new(vendor: impl Into<String>, name: impl Into<String>) -> Self {
        Self {
            format: GLASS_FORMAT.to_owned(),
            version: GLASS_FORMAT_VERSION,
            vendor: vendor.into(),
            name: name.into(),
            ..Self::default()
        }
    }

    /// Parse a JSON document.
    ///
    /// # Errors
    /// [`Error::Invalid`] if the text is not a glass record of a known version.
    pub fn from_json(origin: &str, text: &str) -> Result<Self> {
        let invalid = |message: String| Error::Invalid {
            origin: origin.to_owned(),
            message,
        };
        let record: Self = serde_json::from_str(text).map_err(|error| invalid(error.to_string()))?;
        if record.format != GLASS_FORMAT || record.version != GLASS_FORMAT_VERSION {
            return Err(invalid(format!(
                "expected `{GLASS_FORMAT}` version {GLASS_FORMAT_VERSION}, got `{}` version {}",
                record.format, record.version
            )));
        }
        Ok(record)
    }

    /// The material: the dispersion model with its declared range, and Schott's
    /// thermal model when the record has it.
    ///
    /// # Errors
    /// [`Error::MissingField`] if the record has no dispersion formula — the
    /// index is not guessed from `n_d` and `V_d` — or [`Error::Core`] if its
    /// coefficients are unusable.
    pub fn material(&self) -> Result<Arc<dyn Material>> {
        let dispersion = self.dispersion.as_ref().ok_or_else(|| Error::MissingField {
            origin: format!("{} {}", self.vendor, self.name),
            field: "dispersion".to_owned(),
        })?;
        let model = dispersion.model()?;
        let range = self.optical.formula_range_nm;
        let extinction = self.transmission.extinction();
        Ok(if let Some(schott) = self.thermo_optic.schott() {
            let mut material = Thermal::new(self.name.as_str(), model, ThermalModel::Schott(schott));
            if let Some(celsius) = self.thermo_optic.reference_temperature_c {
                material = material.with_reference_c(celsius);
            }
            if let Some([lo, hi]) = range {
                material = material.with_validity(lo, hi);
            }
            if let Some(k) = extinction {
                material = material.with_bulk_extinction(k);
            }
            Arc::new(material)
        } else {
            let mut material = NavetteMaterial::new(self.name.as_str(), model);
            if let Some([lo, hi]) = range {
                material = material.with_validity(lo, hi);
            }
            if let Some(k) = extinction {
                material = material.with_bulk_extinction(k);
            }
            Arc::new(material)
        })
    }

    /// Build the material and add it to `library` under the glass's name and
    /// aliases, in the vendor's scope.
    ///
    /// # Errors
    /// See [`Self::material`]; the library is then unchanged.
    pub fn register(&self, library: &mut MaterialLibrary) -> Result<()> {
        let material = self.material()?;
        for name in std::iter::once(&self.name).chain(&self.aliases) {
            library.insert_as_in(&self.vendor, name, Arc::clone(&material));
        }
        Ok(())
    }
}

/// Read one glass file.
///
/// # Errors
/// [`Error::Io`] if the file cannot be read, [`Error::Invalid`] if it is not a
/// glass record.
pub fn load_glass(path: &Path) -> Result<GlassRecord> {
    let text = std::fs::read_to_string(path).map_err(|error| io_error(path, &error))?;
    GlassRecord::from_json(&path.display().to_string(), &text)
}

/// A loaded glass tree.
#[derive(Debug, Default)]
pub struct GlassDirectory {
    /// Every glass with a usable model, scoped by vendor name.
    pub library: MaterialLibrary,
    /// Every record that parsed, including those without a model.
    pub records: Vec<GlassRecord>,
    /// Files that did not parse or have no usable model, with the reason.
    pub skipped: Vec<(PathBuf, Error)>,
}

/// Load `<root>/<vendor>/<glass>.json`. Files directly in `root` are not glasses.
///
/// # Errors
/// [`Error::Io`] if a directory cannot be listed. A bad file does not stop the
/// load; see [`GlassDirectory::skipped`].
pub fn load_glass_dir(root: &Path) -> Result<GlassDirectory> {
    let mut loaded = GlassDirectory::default();
    for vendor in sorted_entries(root)?.into_iter().filter(|path| path.is_dir()) {
        for path in sorted_entries(&vendor)? {
            if path.extension().is_none_or(|extension| extension != "json") {
                continue;
            }
            let record = match load_glass(&path) {
                Ok(record) => record,
                Err(error) => {
                    loaded.skipped.push((path, error));
                    continue;
                }
            };
            if let Err(error) = record.register(&mut loaded.library) {
                loaded.skipped.push((path, error));
            }
            loaded.records.push(record);
        }
    }
    Ok(loaded)
}

fn sorted_entries(directory: &Path) -> Result<Vec<PathBuf>> {
    let mut paths = std::fs::read_dir(directory)
        .and_then(|entries| {
            entries
                .map(|entry| entry.map(|entry| entry.path()))
                .collect::<std::io::Result<Vec<_>>>()
        })
        .map_err(|error| io_error(directory, &error))?;
    paths.sort();
    Ok(paths)
}

fn io_error(path: &Path, error: &std::io::Error) -> Error {
    Error::Io {
        path: path.to_owned(),
        message: error.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use taffeta_core::material::Environment;

    use super::*;
    use crate::testkit::n_at;

    fn n_bk7() -> GlassRecord {
        let mut record = GlassRecord::new("SCHOTT", "N-BK7");
        record.optical.n_d = Some(1.5168);
        record.dispersion = Some(DispersionData::new(
            DispersionFormula::Sellmeier1,
            vec![
                1.039_612_12,
                0.006_000_698_67,
                0.231_792_344,
                0.020_017_914_4,
                1.010_469_45,
                103.560_653,
            ],
        ));
        record.optical.formula_range_nm = Some([310.0, 2500.0]);
        record.thermo_optic = ThermoOptic {
            d0: Some(1.86e-6),
            d1: Some(1.31e-8),
            d2: Some(-1.37e-11),
            e0: Some(4.34e-7),
            e1: Some(6.27e-10),
            lambda_tk_um: Some(0.17),
            reference_temperature_c: Some(20.0),
            ..ThermoOptic::default()
        };
        record
    }

    #[test]
    fn a_record_survives_a_round_trip() {
        let record = n_bk7();
        let text = serde_json::to_string(&record).unwrap_or_else(|error| panic!("{error}"));
        assert!(text.contains("\"vendor\":\"SCHOTT\"") && text.contains("\"sellmeier_1\""));
        // An empty section is left out, not written as nulls.
        assert!(!text.contains("chemical") && !text.contains("null"), "{text}");
        assert_eq!(GlassRecord::from_json("t", &text), Ok(record));
    }

    #[test]
    fn a_later_version_is_refused() {
        let mut record = n_bk7();
        record.version = 2;
        let text = serde_json::to_string(&record).unwrap_or_else(|error| panic!("{error}"));
        assert!(GlassRecord::from_json("t", &text).is_err());
    }

    #[test]
    fn the_material_has_dispersion_range_and_temperature() {
        let material = n_bk7().material().unwrap_or_else(|error| panic!("{error}"));
        assert!((material.n(587.5618) - 1.5168).abs() < 1e-5);
        assert_eq!(material.validity_nm(), Some((310.0, 2500.0)));
        // Schott's sheet: absolute dn/dT at the e line, +20/+40 °C, is 1.6e-6/K.
        let warm = Environment {
            temperature_c: 40.0,
            pressure_pa: 101_325.0,
        };
        let slope = (material.nk_env(546.074, &warm).re - material.n(546.074)) / 20.0;
        assert!((slope - 1.6e-6).abs() < 0.05e-6, "dn/dT = {slope}");
    }

    #[test]
    fn the_measured_transmittance_is_the_bulk_extinction_and_not_the_index() {
        let record = n_bk7();
        let material = record.material().unwrap_or_else(|error| panic!("{error}"));
        for table in &record.transmission.internal {
            for &[nm, tau] in table.samples.iter().filter(|row| row[1] > 0.0) {
                assert_eq!(material.nk(nm).im, 0.0);
                let k = material.bulk_extinction(nm);
                let through = (-4.0 * std::f64::consts::PI * k * 1e6 / nm * table.thickness_mm).exp();
                // Printed with three decimals, for two thicknesses that round apart.
                assert!(
                    (through - tau).abs() < 2.1e-3,
                    "{nm} nm, {} mm: {through} for {tau}",
                    table.thickness_mm
                );
            }
        }
    }

    #[test]
    fn the_extinction_takes_the_best_sample_and_skips_opaque_rows() {
        let table = |thickness_mm, samples: &[[f64; 2]]| InternalTransmittance {
            thickness_mm,
            samples: samples.to_vec(),
        };
        let transmission = Transmission {
            internal: vec![
                table(10.0, &[[300.0, 0.5], [400.0, 0.99], [500.0, 1.0]]),
                table(25.0, &[[290.0, 0.0], [300.0, 0.1], [400.0, 0.97]]),
            ],
            ..Transmission::default()
        };
        let k = transmission.extinction().unwrap_or_else(|| panic!("no table"));
        assert_eq!(k.xs(), [300.0, 400.0, 500.0]);
        let expected = |tau: f64, d: f64, nm: f64| -tau.ln() / d * nm * 1e-6 / (4.0 * std::f64::consts::PI);
        assert!((k.value(300.0) - expected(0.5, 10.0, 300.0)).abs() < 1e-18);
        assert!((k.value(400.0) - expected(0.97, 25.0, 400.0)).abs() < 1e-18);
        assert_eq!(k.value(500.0), 0.0);
        assert_eq!(k.value(280.0), k.value(300.0));
        assert!(Transmission::default().extinction().is_none());
    }

    #[test]
    fn a_record_without_a_formula_has_no_material() {
        let mut record = n_bk7();
        record.dispersion = None;
        assert!(matches!(record.material(), Err(Error::MissingField { .. })));
    }

    #[test]
    fn each_formula_matches_its_written_equation() {
        let c = [
            2.1, 0.011, 0.012, 0.0013, 0.0014, 0.000_15, 0.000_16, 0.000_17, 0.000_18, 0.000_19,
        ];
        let w: f64 = 0.6;
        let w2 = w * w;
        let l = 1.0 / (w2 - 0.028);
        let sellmeier = |terms: usize| {
            let sum: f64 = (0..terms).map(|i| c[2 * i] * w2 / (w2 - c[2 * i + 1])).sum();
            (1.0 + sum).sqrt()
        };
        let schott = c[0] + c[1] * w2 + c[2] * w.powi(-2) + c[3] * w.powi(-4) + c[4] * w.powi(-6) + c[5] * w.powi(-8);
        for (index, formula) in DispersionFormula::ALL.into_iter().enumerate() {
            let expected = match formula {
                DispersionFormula::Schott => schott.sqrt(),
                DispersionFormula::Sellmeier1 => sellmeier(3),
                DispersionFormula::Herzberger => {
                    c[0] + c[1] * l + c[2] * l * l + c[3] * w2 + c[4] * w.powi(4) + c[5] * w.powi(6)
                }
                DispersionFormula::Sellmeier2 => {
                    (1.0 + c[0] + c[1] * w2 / (w2 - c[2] * c[2]) + c[3] / (w2 - c[4] * c[4])).sqrt()
                }
                DispersionFormula::Conrady => c[0] + c[1] / w + c[2] / w.powf(3.5),
                DispersionFormula::Sellmeier3 => sellmeier(4),
                DispersionFormula::Handbook1 => (c[0] + c[1] / (w2 - c[2]) - c[3] * w2).sqrt(),
                DispersionFormula::Handbook2 => (c[0] + c[1] * w2 / (w2 - c[2]) - c[3] * w2).sqrt(),
                DispersionFormula::Sellmeier4 => (c[0] + c[1] * w2 / (w2 - c[2]) + c[3] * w2 / (w2 - c[4])).sqrt(),
                DispersionFormula::Extended => (schott + c[6] * w.powi(-10) + c[7] * w.powi(-12)).sqrt(),
                DispersionFormula::Sellmeier5 => sellmeier(5),
                DispersionFormula::Extended2 => (schott + c[6] * w.powi(4) + c[7] * w.powi(6)).sqrt(),
                DispersionFormula::LorentzLorenz => unreachable!("not in ALL"),
                DispersionFormula::Extended3 => {
                    let tail: f64 = (3..9).map(|i| c[i] * w.powi(-2 * (i as i32 - 2))).sum();
                    (c[0] + c[1] * w2 + c[2] * w.powi(4) + tail).sqrt()
                }
            };
            let data = DispersionData::new(formula, c[..formula.arity()].to_vec());
            let model = data.model().unwrap_or_else(|error| panic!("{error}"));
            let n = n_at(&model, w * 1e3);
            assert!((n - expected).abs() < 1e-12, "{formula:?}: {n} vs {expected}");
            assert_eq!(DispersionFormula::from_zemax_code(index as u32 + 1), Some(formula));
        }
        assert_eq!(DispersionFormula::from_zemax_code(0), None);
        assert_eq!(DispersionFormula::from_zemax_code(14), None);
    }

    #[test]
    fn hikaris_three_term_fit_gives_its_printed_index() {
        // J-FK5, HIKARI_ALL_Catalog_Data.xlsx: n_d = 1.48749, n(1529.582 nm) = 1.47314.
        let data = DispersionData::new(
            DispersionFormula::LorentzLorenz,
            vec![
                0.129_676_653,
                81.757_378_2,
                0.028_412_759,
                0.017_045_617_7,
                0.255_329_066,
                0.004_256_722_46,
            ],
        );
        let model = data.model().unwrap_or_else(|error| panic!("{error}"));
        for (wavelength_nm, printed) in [(587.562, 1.48749), (1529.582, 1.47314)] {
            let n = n_at(&model, wavelength_nm);
            assert!((n - printed).abs() < 1e-5, "{wavelength_nm} nm: {n}");
        }
    }

    #[test]
    fn a_wrong_coefficient_count_is_an_error() {
        let data = DispersionData::new(DispersionFormula::Schott, vec![2.3, 0.01]);
        assert!(data.model().is_err());
    }
}
