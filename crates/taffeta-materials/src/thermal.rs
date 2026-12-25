// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-spectral/src/thermal.rs (MIT OR Apache-2.0).
//! Thermal change of the refractive index, applied through
//! [`Material::nk_env`].
//!
//! [`SchottThermal`] is Schott's temperature model (TIE-19), the one printed
//! on every glass datasheet: with `ΔT = T − T₀` in kelvin and `λ` in µm,
//!
//! `Δn_abs(λ, T) = ((n² − 1)/(2n))·[D₀ΔT + D₁ΔT² + D₂ΔT³ + (E₀ΔT + E₁ΔT²)/(λ² − λ_TK²)]`.
//!
//! It follows the glass's own dispersion, because `n` is the index at the
//! wavelength being asked for. A [`ThermalModel::Linear`] coefficient is the
//! cruder engineering form, `dn/dT` constant.
//!
//! [`Thermal`] wraps a *dispersion model*, not a material: the base is
//! evaluated through [navette](navette::materials::Dispersion) like every
//! other formula here, and the temperature is a parameter of the wrapper.
//! Since a navette model has no ambient conditions, `nk_env` is implemented on
//! the wrapper's [`Material`] side: it adds `Δn` for the temperature in the
//! [`Environment`] it is given, and `nk` answers at the reference temperature
//! (20 °C unless [`Thermal::with_reference_c`] says otherwise). This is the
//! one place where a material is not a plain [`crate::NavetteMaterial`].
//!
//! Changes from the sources: the model is a decorator instead of a method on a
//! concrete glass type, so it applies to tabulated and formula materials
//! alike, and a singularity at `λ_TK` gives NaN rather than a silently huge
//! shift.

use navette::materials::Dispersion;
use ndarray::ArrayView1;

use crate::table::SampleTable;
use taffeta_core::fresnel::Index;
use taffeta_core::material::{Environment, Material};

/// Schott's thermal coefficients, D₀…E₁ and λ_TK.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SchottThermal {
    /// `D₀`, 1/K.
    pub d0: f64,
    /// `D₁`, 1/K².
    pub d1: f64,
    /// `D₂`, 1/K³.
    pub d2: f64,
    /// `E₀`, 1/K.
    pub e0: f64,
    /// `E₁`, 1/K².
    pub e1: f64,
    /// `λ_TK`, µm.
    pub lambda_tk_um: f64,
}

impl SchottThermal {
    /// Change of the absolute index at `wavelength_um` for a material whose
    /// index there is `n`, when the temperature differs by `delta_t` kelvin.
    ///
    /// NaN at the thermal resonance `λ_TK` or on non-finite input.
    #[must_use]
    pub fn delta_n_abs(&self, n: f64, wavelength_um: f64, delta_t: f64) -> f64 {
        if !(n.is_finite() && n > 0.0 && wavelength_um.is_finite() && delta_t.is_finite()) {
            return f64::NAN;
        }
        let resonance = wavelength_um * wavelength_um - self.lambda_tk_um * self.lambda_tk_um;
        if resonance == 0.0 {
            return f64::NAN;
        }
        let squared = delta_t * delta_t;
        let polynomial = self.d0 * delta_t + self.d1 * squared + self.d2 * squared * delta_t;
        let resonant = (self.e0 * delta_t + self.e1 * squared) / resonance;
        (n * n - 1.0) / (2.0 * n) * (polynomial + resonant)
    }
}

/// How a material's index follows temperature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ThermalModel {
    /// A constant thermo-optic coefficient `dn/dT` in 1/K.
    Linear {
        /// `dn/dT`, 1/K.
        dn_dt_per_k: f64,
    },
    /// Schott's TIE-19 model, `Δn` as a function of wavelength and `ΔT`.
    Schott(SchottThermal),
}

impl ThermalModel {
    /// Index shift at `wavelength_nm` for a material of index `n`, given the
    /// temperature difference from the reference in kelvin.
    #[must_use]
    pub fn delta_n(&self, n: f64, wavelength_nm: f64, delta_t: f64) -> f64 {
        match *self {
            Self::Linear { dn_dt_per_k } => dn_dt_per_k * delta_t,
            Self::Schott(model) => model.delta_n_abs(n, wavelength_nm * 1e-3, delta_t),
        }
    }
}

/// A dispersion model at a reference temperature, with the temperature
/// dependence of [`Material::nk_env`] added on top.
///
/// `nk` answers at the reference temperature (20 °C unless
/// [`Thermal::with_reference_c`] says otherwise); `nk_env` adds `Δn` for the
/// temperature in the [`Environment`] and keeps `k`. Pressure is ignored: the
/// thermo-optic coefficients of a solid are the temperature part.
#[derive(Debug, Clone, PartialEq)]
pub struct Thermal<D> {
    name: String,
    base: D,
    model: ThermalModel,
    reference_c: f64,
    validity_nm: Option<(f64, f64)>,
    bulk_extinction: Option<SampleTable>,
}

impl<D: Dispersion> Thermal<D> {
    /// Attach a thermal model to a dispersion model.
    #[must_use]
    pub fn new(name: impl Into<String>, base: D, model: ThermalModel) -> Self {
        Self {
            name: name.into(),
            base,
            model,
            reference_c: Environment::GLASS_REFERENCE.temperature_c,
            validity_nm: None,
            bulk_extinction: None,
        }
    }

    /// Declare the wavelength range (nm) the base model was fitted over.
    #[must_use]
    pub fn with_validity(mut self, lo_nm: f64, hi_nm: f64) -> Self {
        self.validity_nm = Some((lo_nm, hi_nm));
        self
    }

    /// Set the temperature the base index is quoted at (20 °C by default).
    #[must_use]
    pub fn with_reference_c(mut self, celsius: f64) -> Self {
        self.reference_c = celsius;
        self
    }

    /// Keep the measured extinction of the bulk, which the model itself does not
    /// have; see [`Material::bulk_extinction`]. The index stays as it is.
    #[must_use]
    pub fn with_bulk_extinction(mut self, k: SampleTable) -> Self {
        self.bulk_extinction = Some(k);
        self
    }

    /// Override the display name.
    #[must_use]
    pub fn with_name(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// The thermal model.
    #[must_use]
    pub fn model(&self) -> &ThermalModel {
        &self.model
    }

    /// The dispersion model it decorates.
    #[must_use]
    pub fn base(&self) -> &D {
        &self.base
    }

    /// The reference temperature in °C.
    #[must_use]
    pub fn reference_c(&self) -> f64 {
        self.reference_c
    }

    /// The base index at the wavelength, with `Δn` for `delta_t` kelvin.
    fn index_at(&self, wavelength_nm: f64, delta_t: f64) -> Index {
        let grid = [wavelength_nm];
        let base = self
            .base
            .nk(ArrayView1::from(&grid))
            .first()
            .copied()
            .unwrap_or(Index::new(f64::NAN, 0.0));
        let shift = self.model.delta_n(base.re, wavelength_nm, delta_t);
        Index::new(base.re + shift, base.im)
    }
}

impl<D: Dispersion + Send + Sync + core::fmt::Debug> Material for Thermal<D> {
    fn nk(&self, wavelength_nm: f64) -> Index {
        self.index_at(wavelength_nm, 0.0)
    }

    fn bulk_extinction(&self, wavelength_nm: f64) -> f64 {
        match &self.bulk_extinction {
            Some(k) => k.value(wavelength_nm),
            None => self.nk(wavelength_nm).im,
        }
    }

    fn nk_env(&self, wavelength_nm: f64, env: &Environment) -> Index {
        self.index_at(wavelength_nm, env.temperature_c - self.reference_c)
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        self.validity_nm
    }
}
