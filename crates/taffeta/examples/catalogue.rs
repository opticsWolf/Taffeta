//! Lists the catalogue: every entry with its built surface count and, for
//! sequential systems, its paraxial EFL at the d line.
//!
//! With `--manifest` it prints the JSON manifest instead.

use taffeta::catalogue::{entries, manifest_json, summaries};
use taffeta_materials::presets::presets;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let catalogue = presets();
    if std::env::args().any(|arg| arg == "--manifest") {
        println!("{}", manifest_json(&catalogue)?);
        return Ok(());
    }
    println!("{:<28} {:<12} {:>8} {:>12}  name", "id", "kind", "surfaces", "efl_mm");
    for (entry, summary) in entries().iter().zip(summaries(&catalogue)?) {
        let efl = summary
            .efl_mm
            .map_or_else(|| "-".to_string(), |efl| format!("{efl:.3}"));
        println!(
            "{:<28} {:<12} {:>8} {:>12}  {}",
            summary.id,
            summary.kind.label(),
            summary.surfaces,
            efl,
            entry.name
        );
    }
    Ok(())
}
