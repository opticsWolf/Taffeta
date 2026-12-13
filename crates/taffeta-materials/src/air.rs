// Adapted from OpticsLab @ c17e08a, crates/optics-spectral/src/thermal.rs (MIT OR Apache-2.0),
// and tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0).
//! Air.
//!
//! Dry air's refractivity follows the updated Edlén equation, corrected for
//! temperature and pressure, which OpticsLab took from Birch and Downs:
//!
//! `(n_s − 1)·10⁸ = 8342.54 + 2406147/(130 − σ²) + 15998/(38.9 − σ²)`,
//!
//! with `σ = 1/λ` in µm⁻¹ at the reference condition (15 °C, 101 325 Pa,
//! 450 ppm CO₂), scaled by density with the virial factor `α`:
//!
//! `n − 1 = (n_s − 1)·(P·α)/(P_s·α_s)·(T_s/T)`.
//!
//! The dispersive part is [`Air`], a navette model at one fixed temperature
//! and pressure; [`AirMaterial`] is the [`Material`] a tracer uses, and it
//! rebuilds the model for the conditions a call passes to
//! [`Material::nk_env`]. Catalogue indices are quoted *relative to air*;
//! [`vacuum_from_air_index`] and [`air_from_vacuum_index`] convert between
//! them and vacuum.
//!
//! Changes from the sources: the range and the argument checks return NaN
//! instead of a plausible number (OpticsLab returned `Err`, tpt's `EdlenAir`
//! NaNs outside 0.2–2 µm and ignored `T`/`P` entirely), and the conversion
//! helpers take an [`Environment`] like the rest of the module. The formula is
//! only valid for 0.2–2 µm: outside it, `n` is NaN.

use navette::materials::Dispersion;
use ndarray::{Array1, ArrayView1};
use taffeta_core::fresnel::Index;
use taffeta_core::material::{Environment, Material};

use crate::adapter::map_nm;

/// The wavelength range of the Edlén fit, nm.
pub const VALIDITY_NM: (f64, f64) = (200.0, 2000.0);

/// The condition the Edlén standard refractivity `n_s` is quoted at: 15 °C
/// and one standard atmosphere, the reference for air-corrected catalogue
/// indices.
pub const REFRACTIVITY_REFERENCE: Environment = Environment {
    temperature_c: 15.0,
    pressure_pa: 101_325.0,
};

/// Standard atmospheric pressure, Pa.
const STANDARD_PRESSURE_PA: f64 = 101_325.0;
/// Standard temperature 15 °C, K.
const STANDARD_TEMPERATURE_K: f64 = 288.15;

/// Refractive index of dry air at a vacuum wavelength in nm under the given
/// conditions, or NaN outside [`VALIDITY_NM`], below absolute zero or at a
/// negative pressure.
#[must_use]
pub fn air_index(wavelength_nm: f64, env: &Environment) -> f64 {
    let temperature_c = env.temperature_c;
    let pressure_pa = env.pressure_pa;
    if !(wavelength_nm.is_finite() && wavelength_nm > 0.0) {
        return f64::NAN;
    }
    if !(VALIDITY_NM.0..=VALIDITY_NM.1).contains(&wavelength_nm) {
        return f64::NAN;
    }
    let um = wavelength_nm * 1e-3;
    if !temperature_c.is_finite() || temperature_c < -273.15 || !pressure_pa.is_finite() || pressure_pa < 0.0 {
        return f64::NAN;
    }
    let sigma_squared = 1.0 / (um * um);
    let long_wave = 130.0 - sigma_squared;
    let short_wave = 38.9 - sigma_squared;
    if long_wave.abs() < 1e-10 || short_wave.abs() < 1e-10 {
        return f64::NAN;
    }
    // Standard refractivity at 15 °C and 101 325 Pa.
    let n_s = 1.0 + 1e-8 * (8342.54 + 2_406_147.0 / long_wave + 15_998.0 / short_wave);
    // Virial correction, as a factor on the pressure ratio.
    let alpha = |pressure: f64, celsius: f64| 1.0 + pressure * (5.79e-7 - 9.325e-9 * celsius) * 1e-5;
    let pressure_factor =
        (pressure_pa * alpha(pressure_pa, temperature_c)) / (STANDARD_PRESSURE_PA * alpha(STANDARD_PRESSURE_PA, 15.0));
    let temperature_factor = STANDARD_TEMPERATURE_K / (temperature_c + 273.15);
    1.0 + (n_s - 1.0) * pressure_factor * temperature_factor
}

/// Convert an index quoted for air into the vacuum value: `n_vac = n_air·n(λ)`.
#[must_use]
pub fn vacuum_from_air_index(n_air: f64, wavelength_nm: f64, env: &Environment) -> f64 {
    n_air * air_index(wavelength_nm, env)
}

/// Convert a vacuum index into the value quoted for air: `n_air = n_vac/n(λ)`.
#[must_use]
pub fn air_from_vacuum_index(n_vacuum: f64, wavelength_nm: f64, env: &Environment) -> f64 {
    n_vacuum / air_index(wavelength_nm, env)
}

/// Dry air at fixed temperature and pressure, as a dispersion model.
///
/// This is the formula; [`AirMaterial`] is what a tracer holds, because only a
/// [`Material`] is asked for conditions. The index is 1.000271 at 633 nm,
/// 20 °C and one atmosphere.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Air {
    env: Environment,
}

impl Air {
    /// Dry air at the given conditions.
    #[must_use]
    pub fn at(env: &Environment) -> Self {
        Self { env: *env }
    }

    /// Dry air at the glass reference condition, 20 °C and one atmosphere.
    #[must_use]
    pub fn standard() -> Self {
        Self::at(&Environment::GLASS_REFERENCE)
    }

    /// The conditions this model is evaluated at.
    #[must_use]
    pub fn environment(&self) -> &Environment {
        &self.env
    }

    /// Wrap it as a named material over [`VALIDITY_NM`].
    #[must_use]
    pub fn named(self, name: impl Into<String>) -> crate::NavetteMaterial<Self> {
        crate::NavetteMaterial::new(name, self).with_validity(VALIDITY_NM.0, VALIDITY_NM.1)
    }
}

impl Default for Air {
    fn default() -> Self {
        Self::standard()
    }
}

impl Dispersion for Air {
    fn nk(&self, wavelength_nm: ArrayView1<f64>) -> Array1<Index> {
        let env = self.env;
        map_nm(wavelength_nm, move |wavelength_nm| {
            Index::new(air_index(wavelength_nm, &env), 0.0)
        })
    }
}

/// Air as a material: [`Material::nk`] answers at the reference condition and
/// [`Material::nk_env`] rebuilds [`Air`] for the conditions it is given.
#[derive(Debug, Clone, PartialEq)]
pub struct AirMaterial {
    name: String,
    env: Environment,
}

impl AirMaterial {
    /// Air at the given conditions.
    #[must_use]
    pub fn at(env: &Environment) -> Self {
        Self {
            name: "air".to_owned(),
            env: *env,
        }
    }

    /// Air at the glass reference condition, 20 °C and one atmosphere.
    #[must_use]
    pub fn standard() -> Self {
        Self::at(&Environment::GLASS_REFERENCE)
    }

    /// Override the display name.
    #[must_use]
    pub fn with_name(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// The conditions [`Material::nk`] answers at.
    #[must_use]
    pub fn environment(&self) -> &Environment {
        &self.env
    }
}

impl Default for AirMaterial {
    fn default() -> Self {
        Self::standard()
    }
}

impl Material for AirMaterial {
    fn nk(&self, wavelength_nm: f64) -> Index {
        Index::new(air_index(wavelength_nm, &self.env), 0.0)
    }

    fn nk_env(&self, wavelength_nm: f64, env: &Environment) -> Index {
        Index::new(air_index(wavelength_nm, env), 0.0)
    }

    fn nk_on(&self, wavelengths_nm: &[f64]) -> Vec<Index> {
        if wavelengths_nm.is_empty() {
            return Vec::new();
        }
        Air::at(&self.env).nk(ArrayView1::from(wavelengths_nm)).to_vec()
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        Some(VALIDITY_NM)
    }
}
