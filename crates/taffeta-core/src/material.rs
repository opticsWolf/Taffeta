//! Optical materials: a complex refractive index per wavelength.
//!
//! A [`Material`] answers `n + ik` at one vacuum wavelength in nm. Formula
//! (Sellmeier, Schott, …), tabulated and constant materials all implement
//! it; tables are one implementation, not the model. `taffeta-coatings`
//! adapts materials to navette's grid-based provider through
//! [`Material::nk_on`].

use crate::fresnel::Index;

/// Ambient conditions for temperature- and pressure-dependent materials.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Environment {
    /// Temperature in °C.
    pub temperature_c: f64,
    /// Pressure in Pa.
    pub pressure_pa: f64,
}

impl Default for Environment {
    /// 20 °C and one standard atmosphere, the glass catalog reference.
    fn default() -> Self {
        Self { temperature_c: 20.0, pressure_pa: 101_325.0 }
    }
}

/// A material's complex refractive index as a function of wavelength.
pub trait Material: Send + Sync + core::fmt::Debug {
    /// Complex index `n + ik` (`k >= 0` absorbs) at the vacuum wavelength in
    /// nm, at the reference [`Environment`].
    fn nk(&self, wavelength_nm: f64) -> Index;

    /// Complex index under the given conditions. The default ignores them.
    fn nk_env(&self, wavelength_nm: f64, _env: &Environment) -> Index {
        self.nk(wavelength_nm)
    }

    /// Complex index on a wavelength grid.
    fn nk_on(&self, wavelengths_nm: &[f64]) -> Vec<Index> {
        wavelengths_nm.iter().map(|&w| self.nk(w)).collect()
    }

    /// Real index `n` at the wavelength.
    fn n(&self, wavelength_nm: f64) -> f64 {
        self.nk(wavelength_nm).re
    }

    /// Display name.
    fn name(&self) -> &str;

    /// Wavelength range in nm where the data or formula is valid, if known.
    fn validity_nm(&self) -> Option<(f64, f64)> {
        None
    }
}

/// A wavelength-independent index.
#[derive(Debug, Clone, PartialEq)]
pub struct Constant {
    /// Display name.
    pub name: String,
    /// The index.
    pub index: Index,
}

impl Constant {
    /// A non-absorbing material of index `n`.
    #[must_use]
    pub fn real(name: impl Into<String>, n: f64) -> Self {
        Self { name: name.into(), index: Index::new(n, 0.0) }
    }

    /// Vacuum, n = 1.
    #[must_use]
    pub fn vacuum() -> Self {
        Self::real("vacuum", 1.0)
    }
}

impl Material for Constant {
    fn nk(&self, _wavelength_nm: f64) -> Index {
        self.index
    }

    fn name(&self) -> &str {
        &self.name
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constant_material() {
        let m = Constant::real("N-BK7 @ d", 1.5168);
        assert_eq!(m.n(400.0), 1.5168);
        assert_eq!(m.nk_on(&[400.0, 700.0]), vec![Index::new(1.5168, 0.0); 2]);
        assert_eq!(m.nk_env(550.0, &Environment::default()), m.nk(550.0));
        assert_eq!(Constant::vacuum().name(), "vacuum");
    }
}
