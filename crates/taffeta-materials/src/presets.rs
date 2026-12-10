// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-spectral/src/{abbe.rs, material.rs} (MIT OR Apache-2.0).
//! The built-in reference materials, for tests and examples.
//!
//! [`presets()`] is a starting library, not a glass catalog: vacuum, air, and
//! the published fits for N-BK7, fused silica, N-SF11, F2 and diamond. Load a
//! real catalog with [`refindex`](crate::refindex) or [`agf`](crate::agf).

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
/// N-BK7, fused silica, N-SF11, F2 and diamond.
#[must_use]
pub fn presets() -> MaterialLibrary {
    let mut library = MaterialLibrary::new();
    library.insert(Arc::new(Vacuum));
    library.insert(Arc::new(AirMaterial::standard()));

    // Schott's own fits, valid 0.3–2.5 µm.
    let n_bk7 = named(SellmeierN::bk7(), "N-BK7", 300.0, 2500.0);
    library.insert(Arc::clone(&n_bk7));
    library.insert_as("BK7", n_bk7);
    library.insert(named(SellmeierN::n_sf11(), "N-SF11", 370.0, 2500.0));
    library.insert(named(SellmeierN::f2(), "F2", 340.0, 2500.0));

    // Malitson 1965 covers 0.21–3.71 µm.
    let silica = named(SellmeierN::fused_silica(), "fused silica", 210.0, 3710.0);
    library.insert(Arc::clone(&silica));
    library.insert_as("SiO2", silica);

    // Peter 1923, quoted for the visible; the source states no range.
    library.insert(Arc::new(NavetteMaterial::new("diamond", SellmeierN::diamond())));
    library
}
