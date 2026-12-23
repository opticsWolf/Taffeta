//! Loads lenses of the catalogue in `data/lenses` and prints their focal lengths at the d line.
//!
//! ```sh
//! cargo run --release --example lens_catalogue                 # every lens
//! cargo run --release --example lens_catalogue -- tessar        # names, files or patents containing "tessar"
//! ```
//!
//! Every focal length is computed from the lens file with Taffeta's own materials and compared
//! with the one in `index.json`.

use std::path::Path;

use taffeta::document::assembly_system;
use taffeta_core::material::lines;
use taffeta_io::document::AssemblyDocument;
use taffeta_materials::{load_glass_dir, optical_material_library};
use taffeta_seq::paraxial::ParaxialSystem;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let filter = std::env::args().nth(1).unwrap_or_default().to_lowercase();
    let repository = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let lenses = repository.join("data/lenses");

    let mut materials = optical_material_library();
    materials.extend(load_glass_dir(&repository.join("crates/taffeta-materials/data/glass"))?.library);

    let index: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(lenses.join("index.json"))?)?;
    let rows = index["lenses"].as_array().ok_or("index.json has no lenses")?;
    let (mut shown, mut different) = (0, 0);
    for row in rows {
        if !row.to_string().to_lowercase().contains(&filter) {
            continue;
        }
        let file = row["file"].as_str().ok_or("a lens has no file")?;
        let document: AssemblyDocument = serde_json::from_str(&std::fs::read_to_string(lenses.join(file))?)?;
        // The components are embedded in the file, so there is nothing to load by reference.
        let system = assembly_system(&document, &|_| None, &materials)?.system;
        let efl = ParaxialSystem::new(&system.resolve()?, lines::D)?.efl();

        let listed = row["efl_mm"].as_f64();
        let agrees = match (listed, efl) {
            (Some(listed), Some(efl)) => (listed - efl).abs() < 1e-4 * listed.abs().max(1.0),
            (listed, _) => listed.is_none(),
        };
        let efl = efl.map_or_else(|| "-".to_string(), |efl| format!("{efl:.3}"));
        println!(
            "{efl:>12} mm  {file:<60} {}{}",
            document.name,
            if agrees { "" } else { "  DIFFERS" }
        );
        shown += 1;
        different += usize::from(!agrees);
    }
    println!("{shown} lenses, {different} differ from index.json");
    Ok(())
}
