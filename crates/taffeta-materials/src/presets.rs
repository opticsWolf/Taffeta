// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/material.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-spectral/src/{abbe.rs, material.rs} (MIT OR Apache-2.0).
//! The built-in reference materials, for tests and examples.
//!
//! [`presets()`] is a starting library, not a glass catalog: vacuum, air, and
//! the published fits for N-BK7, fused silica (with the true chemical synonym
//! SiO2), N-SF11, classic F2, N-SK16, N-SF5, OHARA S-LAM3, S-BAH11 and
//! S-FPL53 (the anomalous‑dispersion glass an apochromat needs), and diamond.
//! Load the vendor catalogues with [`load_glass_dir`](crate::load_glass_dir).
//!
//! The Schott and Ohara glasses are the catalogue files of `data/glass`,
//! compiled in, so a preset has the vendor's coefficients, range and thermal
//! constants and is the same glass as in the full catalogue.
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
use crate::glass_record::GlassRecord;

/// The catalogue files of the preset glasses.
const GLASSES: [&str; 8] = [
    include_str!("../data/glass/schott/N-BK7.json"),
    include_str!("../data/glass/schott/N-SF11.json"),
    include_str!("../data/glass/schott/F2.json"),
    include_str!("../data/glass/schott/N-SK16.json"),
    include_str!("../data/glass/schott/N-SF5.json"),
    include_str!("../data/glass/ohara/S-LAM3.json"),
    include_str!("../data/glass/ohara/S-BAH11.json"),
    include_str!("../data/glass/ohara/S-FPL53.json"),
];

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

    for text in GLASSES {
        // The files are compiled in, and a test loads every one of them.
        let added = GlassRecord::from_json("preset glass", text).and_then(|glass| {
            let material = glass.material()?;
            library.insert_in("presets", material);
            Ok(())
        });
        debug_assert!(added.is_ok(), "{added:?}");
    }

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
