// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-spectral/src/{abbe.rs, material.rs} (MIT OR Apache-2.0).
//! The built-in reference materials, for tests and examples.
//!
//! [`presets()`] is a starting library, not a glass catalog: vacuum, air, and
//! the published fits for N-BK7, classic BK7, fused silica (with the true
//! chemical synonym SiO2), N-SF11, classic F2, N-SK16, classic SK16, N-SF5,
//! OHARA S-LAM3, S-BAH11 and S-FPL53 (the anomalous‑dispersion glass an
//! apochromat needs), and diamond. Load a real catalog with
//! [`refindex`](crate::refindex) or [`agf`](crate::agf).
//!
//! Classic glass names are separate materials here. `BK7` is never an alias of
//! `N-BK7`, and `SK16` is never an alias of `N-SK16`; a classic prescription
//! keeps its classic name and its own entry.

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
/// N-BK7, classic BK7, fused silica (synonym SiO2), N-SF11, classic F2, N-SK16,
/// classic SK16, N-SF5, S-LAM3, S-BAH11, S-FPL53 and diamond.
#[must_use]
pub fn presets() -> MaterialLibrary {
    let mut library = MaterialLibrary::new();
    library.insert_in("presets", Arc::new(Vacuum));
    library.insert_in("presets", Arc::new(AirMaterial::standard()));

    // Schott's own fits, valid 0.3–2.5 µm.
    //
    // Classic BK7 and N-BK7 are registered as two separate materials under
    // their own names. The Schott AGF catalog used by the literature converter
    // publishes the same Sellmeier terms for its classic `BK7` and `N-BK7`
    // records; they are still distinct catalog entries, and neither is an alias
    // of the other here. Source: `ZemaxSims/_Presets/AGF/Schott_Opt.AGF`,
    // header `CC SCHOTT April 2024` (catalogue date April 2024), classic
    // `NM BK7 2 517642 1.516800 64.167336` record with CD
    // `1.039612120E+00 6.000698670E-03 2.317923440E-01 2.001791440E-02
    //  1.010469450E+00 1.035606530E+02`; the same file's `N-BK7` record (line
    // 923) publishes the same six coefficients, and its classic record's LD
    // line gives the 310–2325 nm range.
    let classic_bk7 = named(
        SellmeierN::from_pairs([
            (1.039_612_12, 0.006_000_698_67),
            (0.231_792_344, 0.020_017_914_4),
            (1.010_469_45, 103.560_653),
        ]),
        "BK7",
        310.0,
        2325.0,
    );
    library.insert_in("presets", classic_bk7);
    let n_bk7 = named(SellmeierN::bk7(), "N-BK7", 300.0, 2500.0);
    library.insert_in("presets", Arc::clone(&n_bk7));
    library.insert_in("presets", named(SellmeierN::n_sf11(), "N-SF11", 370.0, 2500.0));

    // `SellmeierN::f2()` is the classic Schott F2 fit (n_d 1.62004, V_d 36.37),
    // not N-F2; the classic name is kept on the material.
    library.insert_in("presets", named(SellmeierN::f2(), "F2", 340.0, 2500.0));

    // The glasses of the published reference prescriptions, from the
    // refractiveindex.info shelf (CC0 1.0): the SCHOTT 2017-01-20b catalog for
    // the crowns and flints, the OHARA 2017-11-30 catalog for the lanthanum
    // and barium glasses. The shelf carries no `schott/SK16.yml`; classic
    // Schott SK16 and N-SK16 are registered separately under their own names.
    // The Schott AGF catalogue (`ZemaxSims/_Presets/AGF/Schott_Opt.AGF`,
    // header `CC SCHOTT April 2024`, catalogue date April 2024) publishes
    // these same terms for its classic `NM SK16 2 620603 1.620410 60.323649`
    // record (CD `1.343177740E+00 7.046873390E-03 2.411443990E-01
    // 2.290050000E-02 9.943179690E-01 9.275085260E+01`); its `N-SK16` record
    // (line 2851) carries the same coefficients.
    let classic_sk16 = named(
        SellmeierN::from_pairs([
            (1.343_177_74, 0.007_046_873_39),
            (0.241_144_399, 0.022_900_5),
            (0.994_317_969, 92.750_852_6),
        ]),
        "SK16",
        310.0,
        2500.0,
    );
    library.insert_in("presets", classic_sk16);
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
