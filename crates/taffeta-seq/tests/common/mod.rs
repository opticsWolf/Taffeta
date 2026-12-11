//! Fixtures shared by the integration tests.
//!
//! The catalogues here are the ones the published prescriptions need. Only
//! `taffeta-materials`' built-in presets (N-BK7, F2, N-SF11, fused silica) are
//! free; the rest are published datasheet fits written down for the test, which
//! is what the collected tpt reference tests do as well.

#![allow(dead_code)]

use std::sync::Arc;

use taffeta_core::material::{Constant, MaterialLibrary, Material, Vacuum};
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::presets::presets;
use taffeta_materials::NavetteMaterial;

/// A Sellmeier material from `(Bᵢ, Cᵢ)` pairs in µm².
fn sellmeier(name: &str, pairs: [(f64, f64); 3]) -> Arc<dyn Material> {
    Arc::new(NavetteMaterial::new(name, SellmeierN::from_pairs(pairs)))
}

/// The built-in presets plus the glasses of the reference prescriptions:
/// Schott SK16 at its d-line index, Schott N-SF5, OHARA S-LAM3 and S-BAH11 from
/// their Sellmeier fits.
pub fn catalogue() -> MaterialLibrary {
    let mut library = presets();
    library.insert(Arc::new(Vacuum));
    library.insert(Arc::new(Constant::real("SK16", 1.62041)));
    library.insert(sellmeier(
        "s-lam3",
        [
            (1.642_587_13, 0.008_682_460_20),
            (0.239_634_610, 0.035_122_624_2),
            (1.224_830_26, 116.604_369),
        ],
    ));
    library.insert(sellmeier(
        "s-bah11",
        [
            (1.571_388_60, 0.009_108_079_36),
            (0.147_869_313, 0.040_240_168_4),
            (1.280_928_46, 130.399_367),
        ],
    ));
    library.insert(sellmeier(
        "n-sf5",
        [
            (1.524_818_89, 0.011_254_756),
            (0.187_085_527, 0.058_899_539_2),
            (1.427_290_15, 129.141_675),
        ],
    ));
    library
}

/// A catalogue with only the built-in presets and vacuum.
pub fn simple_catalogue() -> MaterialLibrary {
    let mut library = presets();
    library.insert(Arc::new(Vacuum));
    library
}

/// The real index of a catalogue material at a wavelength in nm.
pub fn index_of(catalogue: &MaterialLibrary, name: &str, wavelength_nm: f64) -> f64 {
    catalogue.get(name).map(|m| m.n(wavelength_nm)).unwrap_or(f64::NAN)
}

/// The helium d line, 587.5618 nm: the reference wavelength of both published
/// prescriptions.
pub const D_LINE: f64 = 587.5618;


/// Asserts that a value is within `tolerance` of the expected one.
pub fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{what}: {actual} differs from {expected} by more than {tolerance}"
    );
}
