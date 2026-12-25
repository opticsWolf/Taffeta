// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0).
//! Optical materials: a complex refractive index per wavelength.
//!
//! A [`Material`] answers `n + ik` at one vacuum wavelength in nm, at a
//! reference [`Environment`]. A [`GradientMedium`] adds a dependence on
//! position. This module is the dependency-free half of the
//! material area: the trait, the ambient conditions, the two materials that
//! need nothing else (a constant index and vacuum), the [`library`] registry
//! and the [`lines`] the catalogs quote.
//!
//! The formulas, the tables, air, thermal coefficients and the catalog
//! readers live in `taffeta-materials`, which evaluates them through
//! [navette](https://crates.io/crates/navette)'s grid-based `Dispersion`
//! trait and adapts them back to [`Material`] there. Core stays free of
//! navette and of `ndarray` on purpose, so a tracer depends on this crate
//! alone.
//!
//! `nk` is infallible, as the tracers need it in inner loops, so a model that
//! is asked for an index it cannot define (beyond a resonance, outside a
//! table) returns NaN. [`Material::nk_checked`] turns that, and a declared
//! out-of-range wavelength, into an error for callers that can afford to
//! check.

use crate::error::Result;
use crate::fresnel::Index;

pub mod gradient;
pub mod library;
pub mod lines;
pub mod shifted;

pub use gradient::{GradientForm, GradientMedium, GradientProfile};
pub use library::MaterialLibrary;
pub use lines::{Abbe, FRAUNHOFER_LINES};
pub use shifted::ShiftedMaterial;

/// Ambient conditions for temperature- and pressure-dependent materials.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Environment {
    /// Temperature in °C.
    pub temperature_c: f64,
    /// Pressure in Pa.
    pub pressure_pa: f64,
}

impl Environment {
    /// 20 °C and one standard atmosphere, the glass catalog reference.
    pub const GLASS_REFERENCE: Self = Self {
        temperature_c: 20.0,
        pressure_pa: 101_325.0,
    };
}

impl Default for Environment {
    /// 20 °C and one standard atmosphere, the glass catalog reference.
    fn default() -> Self {
        Self::GLASS_REFERENCE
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

    /// Extinction coefficient for the absorption along a path through the
    /// material, `α = 4πk/λ`.
    ///
    /// This is the imaginary part of [`Material::nk`] unless the material knows
    /// better. A catalogue glass does: its dispersion formula is real, and its
    /// measured internal transmittance gives an extinction that matters over
    /// millimetres of glass and not at all in the Fresnel coefficients. It is
    /// kept out of [`Material::nk`], so interfaces and coatings see a real
    /// index. Tracers read it only when asked for bulk absorption.
    fn bulk_extinction(&self, wavelength_nm: f64) -> f64 {
        self.nk(wavelength_nm).im
    }

    /// Display name.
    fn name(&self) -> &str;

    /// How the index varies with position, for a gradient-index medium.
    ///
    /// The position is local to the surface the medium starts at, and
    /// [`Material::nk`] is then the index at that surface's vertex. `None` for
    /// a homogeneous material, which is every ordinary one.
    fn gradient(&self) -> Option<&GradientProfile> {
        None
    }

    /// The homogeneous material a gradient medium departs from.
    fn gradient_base(&self) -> Option<&std::sync::Arc<dyn Material>> {
        None
    }

    /// The `d`-line index and the Abbe number a model glass was made from.
    ///
    /// The index of such a glass is a fit through these two numbers and gives
    /// them back only to rounding. A document that names the glass again should
    /// state the numbers themselves. `None` for every other material.
    fn stated_nd_vd(&self) -> Option<(f64, f64)> {
        None
    }

    /// Wavelength range in nm where the data or formula is valid, if known.
    fn validity_nm(&self) -> Option<(f64, f64)> {
        None
    }

    /// Complex index at the wavelength, provided it is defined there.
    ///
    /// This is the loud form of [`Material::nk`]: the same evaluation, with
    /// the wavelength and the result checked instead of left to propagate as
    /// NaN. Use it at the boundaries of a trace, not in an inner loop.
    ///
    /// # Errors
    /// [`crate::Error::InvalidParameter`] if the wavelength is not positive
    /// and finite, if a declared [`Material::validity_nm`] range excludes it,
    /// or if the evaluation is not finite (a formula at or beyond one of its
    /// resonances, or a table read outside its samples).
    fn nk_checked(&self, wavelength_nm: f64) -> Result<Index> {
        self.nk_checked_env(wavelength_nm, &Environment::default())
    }

    /// [`Material::nk_checked`] under the given conditions.
    ///
    /// # Errors
    /// See [`Material::nk_checked`].
    fn nk_checked_env(&self, wavelength_nm: f64, env: &Environment) -> Result<Index> {
        if !(wavelength_nm.is_finite() && wavelength_nm > 0.0) {
            return Err(crate::Error::InvalidParameter(format!(
                "wavelength must be positive and finite, got {wavelength_nm} nm"
            )));
        }
        if let Some((lo, hi)) = self.validity_nm()
            && !(lo..=hi).contains(&wavelength_nm)
        {
            return Err(crate::Error::InvalidParameter(format!(
                "{}: {wavelength_nm} nm is outside the model's range {lo}–{hi} nm",
                self.name()
            )));
        }
        let index = self.nk_env(wavelength_nm, env);
        if !(index.re.is_finite() && index.im.is_finite()) {
            return Err(crate::Error::InvalidParameter(format!(
                "{}: the index is undefined at {wavelength_nm} nm (inside an absorption \
                 resonance or outside the fitted data)",
                self.name()
            )));
        }
        Ok(index)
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
        Self {
            name: name.into(),
            index: Index::new(n, 0.0),
        }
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

/// Vacuum: `n = 1` at every wavelength.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Vacuum;

impl Material for Vacuum {
    fn nk(&self, _wavelength_nm: f64) -> Index {
        Index::new(1.0, 0.0)
    }

    fn name(&self) -> &str {
        "vacuum"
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

    #[test]
    fn vacuum_is_one_everywhere() {
        assert_eq!(Vacuum.nk(1234.0), Index::new(1.0, 0.0));
        assert_eq!(Vacuum.name(), "vacuum");
        assert!(Vacuum.validity_nm().is_none());
    }

    #[test]
    fn checked_lookup_reports_bad_wavelength() {
        let m = Constant::real("glass", 1.5);
        assert!(m.nk_checked(500.0).is_ok());
        let err = m.nk_checked(0.0).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(err.contains("wavelength"), "{err}");
    }

    #[test]
    fn checked_lookup_reports_an_undefined_index() {
        let m = Constant {
            name: "bad".into(),
            index: Index::new(f64::NAN, 0.0),
        };
        let err = m.nk_checked(500.0).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(err.contains("undefined"), "{err}");
    }

    #[test]
    fn the_default_environment_is_the_glass_reference() {
        assert_eq!(Environment::default(), Environment::GLASS_REFERENCE);
        assert_eq!(Environment::default().temperature_c, 20.0);
        assert_eq!(Environment::default().pressure_pa, 101_325.0);
    }
}
