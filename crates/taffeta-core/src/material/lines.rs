// Adapted from OpticsLab @ c17e08a, crates/optics-spectral/src/abbe.rs (MIT OR Apache-2.0),
// and tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0).
//! The Fraunhofer lines and the numbers a glass catalog quotes: the Abbe
//! number and the six-digit glass code.
//!
//! The wavelengths themselves are [`crate::types::lines`] (vacuum nm), so a
//! tracer and a catalog read the same constants: `i`, `g`, `F`, `e`, `d` and
//! `C`. The Abbe number of the `d` line is
//!
//! `V_d = (n_d − 1)/(n_F − n_C)`,
//!
//! high for a crown (N-BK7: 64.17) and low for a flint (SF11: 25.76).
//!
//! Changes from the sources: OpticsLab returned `Result` from a formula that
//! cannot fail for a defined material, and tpt hard-coded the three
//! wavelengths it needed; both now read [`crate::types::lines`]. The
//! dispersion denominator is not an error: a material with no dispersion has
//! an infinite `V_d`, which is the honest answer and which [`glass_code`]
//! renders as `999` (tpt saturating it to a 19-digit number was a defect).

use crate::material::Material;

pub use crate::types::lines::{C, D, E, F, G, I};

/// The Fraunhofer lines this crate uses, in ascending wavelength, as
/// `(name, vacuum nm)`.
pub const FRAUNHOFER_LINES: [(&str, f64); 6] = [("i", I), ("g", G), ("F", F), ("e", E), ("d", D), ("C", C)];

/// A material's indices at the standard lines.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Abbe {
    /// Index at the mercury `i` line, 365.01 nm.
    pub n_i: f64,
    /// Index at the mercury `g` line, 435.83 nm.
    pub n_g: f64,
    /// Index at the hydrogen `F` line, 486.13 nm.
    pub n_f: f64,
    /// Index at the mercury `e` line, 546.07 nm.
    pub n_e: f64,
    /// Index at the helium `d` line, 587.56 nm.
    pub n_d: f64,
    /// Index at the hydrogen `C` line, 656.27 nm.
    pub n_c: f64,
}

impl Abbe {
    /// Sample a material at the six lines.
    #[must_use]
    pub fn of(material: &dyn Material) -> Self {
        Self {
            n_i: material.n(I),
            n_g: material.n(G),
            n_f: material.n(F),
            n_e: material.n(E),
            n_d: material.n(D),
            n_c: material.n(C),
        }
    }

    /// `V_d = (n_d − 1)/(n_F − n_C)`; infinite when the material has no
    /// dispersion at all.
    #[must_use]
    pub fn vd(&self) -> f64 {
        (self.n_d - 1.0) / (self.n_f - self.n_c)
    }

    /// `V_e = (n_e − 1)/(n_F − n_C)`, the `e`-line convention.
    #[must_use]
    pub fn ve(&self) -> f64 {
        (self.n_e - 1.0) / (self.n_f - self.n_c)
    }

    /// The relative partial dispersion `P_g,F = (n_g − n_F)/(n_F − n_C)`.
    #[must_use]
    pub fn partial_dispersion_gf(&self) -> f64 {
        (self.n_g - self.n_f) / (self.n_f - self.n_c)
    }
}

/// The Abbe number `V_d` of a material.
#[must_use]
pub fn abbe_number(material: &dyn Material) -> f64 {
    (material.n(D) - 1.0) / (material.n(F) - material.n(C))
}

/// The Abbe number `V_e` of a material.
#[must_use]
pub fn abbe_number_e(material: &dyn Material) -> f64 {
    (material.n(E) - 1.0) / (material.n(F) - material.n(C))
}

/// The six-digit glass code: `n_d − 1` to three decimals, then `V_d` to one
/// decimal, each clamped to three digits — N-BK7 is `517642`.
///
/// The digits come from the dispersion model, so the last one can differ from
/// a vendor's code. An infinite `V_d` (no dispersion) reads as `999`, and a
/// value that is not a number reads as `000`.
#[must_use]
pub fn glass_code(material: &dyn Material) -> String {
    let nd = material.n(D);
    let nd_digits = ((nd - 1.0) * 1000.0).round().clamp(0.0, 999.0) as i64;
    let vd = abbe_number(material);
    let vd_digits = if vd.is_finite() {
        (vd * 10.0).round().clamp(0.0, 999.0) as i64
    } else if vd > 0.0 {
        999
    } else {
        0
    };
    format!("{nd_digits:03}{vd_digits:03}")
}

#[cfg(test)]
mod tests {
    use crate::material::Constant;

    use super::*;

    #[test]
    fn the_lines_are_in_ascending_wavelength() {
        assert_eq!(FRAUNHOFER_LINES.len(), 6);
        assert!(FRAUNHOFER_LINES.windows(2).all(|pair| pair[0].1 < pair[1].1));
        assert_eq!(FRAUNHOFER_LINES[0], ("i", 365.0146));
        assert_eq!(FRAUNHOFER_LINES[5], ("C", 656.2725));
    }

    #[test]
    fn glass_without_dispersion_has_an_infinite_abbe_number() {
        let flat = Constant::real("flat", 1.5);
        assert!(abbe_number(&flat).is_infinite());
        assert_eq!(glass_code(&flat), "500999");
        assert!(Abbe::of(&flat).vd().is_infinite());
        assert!(Abbe::of(&flat).partial_dispersion_gf().is_nan());
        assert!((Abbe::of(&flat).n_d - 1.5).abs() < 1e-15);
        assert!((Abbe::of(&flat).n_i - 1.5).abs() < 1e-15);
    }

    #[test]
    fn a_dispersive_material_has_a_finite_abbe_number() {
        // n falls with wavelength, so V_d is positive and the code is not 999.
        #[derive(Debug)]
        struct Falling;
        impl Material for Falling {
            fn nk(&self, wavelength_nm: f64) -> crate::fresnel::Index {
                crate::fresnel::Index::new(1.5 + 1e4 / wavelength_nm, 0.0)
            }
            fn name(&self) -> &str {
                "falling"
            }
        }
        let n = |wavelength_nm: f64| 1.5 + 1e4 / wavelength_nm;
        let vd = abbe_number(&Falling);
        let expected = (n(D) - 1.0) / (n(F) - n(C));
        assert!((vd - expected).abs() < 1e-12, "V_d = {vd}");
        assert!((abbe_number_e(&Falling) - (n(E) - 1.0) / (n(F) - n(C))).abs() < 1e-12);
        assert!(vd.is_finite() && vd > 0.0);
        // The code clamps both fields to three digits: n_d - 1 is far past 999.
        assert_eq!(glass_code(&Falling), "999033");
    }
}
