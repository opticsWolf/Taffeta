// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-spectral/src/{abbe.rs, material.rs} (MIT OR Apache-2.0).
//! The built-in reference materials, for tests and examples.
//!
//! [`presets()`] is a starting library, not a glass catalog: vacuum, air, and
//! the published fits for N-BK7, fused silica (with the true chemical synonym
//! SiO2), N-SF11, classic F2, N-SK16, N-SF5, OHARA S-LAM3, S-BAH11 and
//! S-FPL53 (the anomalous‑dispersion glass an apochromat needs), and diamond.
//! Load a real catalog with [`refindex`](crate::refindex) or
//! [`agf`](crate::agf).
//!
//! Classic `BK7` and `SK16` are not separate preset entries here: the preset
//! library ships only their N followers `N-BK7` and `N-SK16`, and neither
//! classic spelling is an alias of an N entry. A classic prescription keeps
//! its classic name; it resolves only to an exact-name entry from a loaded
//! catalogue (such as a Schott AGF) or is modelled from its source hints under
//! that classic name. `F2` is kept because it is the genuine classic Schott
//! fit, distinct from `N-F2`.

use std::sync::Arc;

use taffeta_core::material::{Material, MaterialLibrary, Vacuum};

use crate::adapter::NavetteMaterial;
use crate::air::AirMaterial;
use crate::dispersion::SellmeierN;

/// A named Sellmeier fit with its validity range, boxed for the registry.
fn named(model: SellmeierN, name: &str, lo_nm: f64, hi_nm: f64) -> Arc<dyn Material> {
    Arc::new(NavetteMaterial::new(name, model).with_validity(lo_nm, hi_nm))
}

/// The built-in reference materials: vacuum, air, and the published fits for
/// N-BK7, fused silica (synonym SiO2), N-SF11, classic F2, N-SK16, N-SF5,
/// S-LAM3, S-BAH11, S-FPL53 and diamond; no classic `BK7` or `SK16` entries.
#[must_use]
pub fn presets() -> MaterialLibrary {
    let mut library = MaterialLibrary::new();
    library.insert_in("presets", Arc::new(Vacuum));
    library.insert_in("presets", Arc::new(AirMaterial::standard()));

    // Schott's own fits, valid 0.3–2.5 µm.
    //
    // N-BK7 coefficient source: SCHOTT "Optical Glass Datasheets" 2025
    // collection, `schott-optical-glass-datasheet-collection-en_2025.pdf`
    // (N-BK7 sheet dated 01-Dec-2023),
    // https://media.schott.com/api/public/content/38cbbe876d324e03b1881d33f3d26635,
    // and the CC0 1.0 refractiveindex.info entry
    // `specs/schott/optical/N-BK7.yml` (formula 2, 0.3-2.5 um):
    // B1 1.03961212, C1 0.00600069867, B2 0.231792344, C2 0.0200179144,
    // B3 1.01046945, C3 103.560653. The Schott datasheet prints the same
    // constants with C1 rounded to 0.006000699. `SellmeierN::bk7()` carries
    // those exact terms, valid 300–2500 nm.
    let n_bk7 = named(SellmeierN::bk7(), "N-BK7", 300.0, 2500.0);
    library.insert_in("presets", Arc::clone(&n_bk7));
    library.insert_in("presets", named(SellmeierN::n_sf11(), "N-SF11", 370.0, 2500.0));

    // `SellmeierN::f2()` is the classic Schott F2 fit (n_d 1.62004, V_d 36.37),
    // not N-F2; the classic name is kept on the material. See its doc comment
    // for the CC0 refractiveindex.info `specs/schott/optical/F2.yml` citation.
    library.insert_in("presets", named(SellmeierN::f2(), "F2", 340.0, 2500.0));

    // The glasses of the published reference prescriptions, from the
    // refractiveindex.info shelf (CC0 1.0): the SCHOTT 2017-01-20b catalog for
    // the crowns and flints, the OHARA 2017-11-30 catalog for the lanthanum
    // and barium glasses. The shelf carries no classic `schott/SK16.yml`;
    // classic SK16 is not a preset here, while N-SK16 is.
    // N-SK16 coefficient source: SCHOTT "Optical Glass Datasheets" 2025
    // collection, `schott-optical-glass-datasheet-collection-en_2025.pdf`
    // (N-SK16 sheet dated 01-Feb-2014),
    // https://media.schott.com/api/public/content/38cbbe876d324e03b1881d33f3d26635,
    // and the CC0 1.0 refractiveindex.info entry
    // `specs/schott/optical/N-SK16.yml` (formula 2, 0.31-2.5 um):
    // B1 1.34317774, C1 0.00704687339, B2 0.241144399, C2 0.0229005,
    // B3 0.994317969, C3 92.7508526. The Schott datasheet prints the same
    // constants with C1 rounded to 0.007046873. `SellmeierN::n_sk16()`
    // carries those exact terms, valid 310–2500 nm.
    let n_sk16 = named(SellmeierN::n_sk16(), "N-SK16", 310.0, 2500.0);
    library.insert_in("presets", Arc::clone(&n_sk16));
    library.insert_in("presets", named(SellmeierN::n_sf5(), "N-SF5", 370.0, 2500.0));
    library.insert_in("presets", named(SellmeierN::s_lam3(), "S-LAM3", 340.0, 2400.0));
    library.insert_in("presets", named(SellmeierN::s_bah11(), "S-BAH11", 340.0, 2400.0));
    library.insert_in("presets", named(SellmeierN::s_fpl53(), "S-FPL53", 280.0, 2400.0));

    // Malitson 1965 covers 0.21–3.71 µm. `SiO2` is kept only as the true
    // chemical-formula synonym for fused silica (the same material, not a
    // shortcut between different glass families).
    let silica = named(SellmeierN::fused_silica(), "fused silica", 210.0, 3710.0);
    library.insert_in("presets", Arc::clone(&silica));
    library.insert_as_in("presets", "SiO2", silica);

    // Peter 1923, quoted for the visible; the source states no range.
    library.insert_in(
        "presets",
        Arc::new(NavetteMaterial::new("diamond", SellmeierN::diamond())),
    );
    library
}
