// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-spectral/src/{abbe.rs, material.rs} (MIT OR Apache-2.0).
//! The built-in reference materials, for tests and examples.
//!
//! [`presets()`] is a starting library, not a glass catalog: vacuum, air, and
//! the published fits for N-BK7, fused silica, N-SF11, F2, the 620603 crown
//! (N-SK16, aliased SK16), N-SF5, OHARA S-LAM3, S-BAH11 and S-FPL53 (the
//! anomalous‑dispersion glass an apochromat needs), and diamond. Load
//! a real catalog with [`refindex`](crate::refindex) or [`agf`](crate::agf).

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
/// N-BK7, fused silica, N-SF11, F2, N-SK16 (alias SK16), N-SF5, S-LAM3,
/// S-BAH11, S-FPL53 and diamond.
#[must_use]
pub fn presets() -> MaterialLibrary {
    let mut library = MaterialLibrary::new();
    library.insert_in("presets", Arc::new(Vacuum));
    library.insert_in("presets", Arc::new(AirMaterial::standard()));

    // Schott's own fits, valid 0.3–2.5 µm.
    let n_bk7 = named(SellmeierN::bk7(), "N-BK7", 300.0, 2500.0);
    library.insert_in("presets", Arc::clone(&n_bk7));
    library.insert_as_in("presets", "BK7", n_bk7);
    library.insert_in("presets", named(SellmeierN::n_sf11(), "N-SF11", 370.0, 2500.0));
    library.insert_in("presets", named(SellmeierN::f2(), "F2", 340.0, 2500.0));

    // The glasses of the published reference prescriptions, from the
    // refractiveindex.info shelf (CC0 1.0): the SCHOTT 2017-01-20b catalog for
    // the crown and the flint, the OHARA 2017-11-30 catalog for the lanthanum
    // and barium glasses. The shelf carries no `schott/SK16.yml` — Schott
    // publishes this crown as N-SK16 — so the fit is registered under its
    // catalog name and the prescription's SK16 is an alias, as BK7 is for
    // N-BK7. (`hikari/SK16.yml` in the same shelf is Hikari's melt of the
    // glass, `V_d` 60.28, not Schott's 60.32.)
    let n_sk16 = named(SellmeierN::n_sk16(), "N-SK16", 310.0, 2500.0);
    library.insert_in("presets", Arc::clone(&n_sk16));
    library.insert_as_in("presets", "SK16", n_sk16);
    library.insert_in("presets", named(SellmeierN::n_sf5(), "N-SF5", 370.0, 2500.0));
    library.insert_in("presets", named(SellmeierN::s_lam3(), "S-LAM3", 340.0, 2400.0));
    library.insert_in("presets", named(SellmeierN::s_bah11(), "S-BAH11", 340.0, 2400.0));
    library.insert_in("presets", named(SellmeierN::s_fpl53(), "S-FPL53", 280.0, 2400.0));

    // Malitson 1965 covers 0.21–3.71 µm.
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
