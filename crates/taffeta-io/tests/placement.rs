//! Every example assembly resolves, and the resolved frames are printed.
//!
//! This is the end-to-end check on [`resolve_placements`]: the examples in `tests/data` are the
//! ones the JSON Schema validates and the DTOs parse, so resolving them here means the schema,
//! the DTOs and the resolver agree on the same documents. Run with `-- --nocapture` to see the
//! frames.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::path::{Path, PathBuf};

use taffeta_io::document::{
    AssemblyDocument, ComponentDocument, ComponentRef, FrameSpec, resolve_placements,
};

fn data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("data")
}

/// Loads a component from a path relative to `tests/data`.
fn load(reference: &ComponentRef) -> Option<ComponentDocument> {
    let ComponentRef::Path { path } = reference else {
        return None;
    };
    let text = std::fs::read_to_string(data_dir().join(path)).ok()?;
    serde_json::from_str(&text).ok()
}

fn assemblies() -> Vec<PathBuf> {
    let mut paths: Vec<PathBuf> = std::fs::read_dir(data_dir())
        .expect("tests/data exists")
        .filter_map(|entry| {
            let path = entry.expect("readable").path();
            path.to_str()
                .is_some_and(|name| name.ends_with(".assembly.json"))
                .then_some(path)
        })
        .collect();
    paths.sort();
    paths
}

fn show(frame: &FrameSpec) -> String {
    format!(
        "origin [{:.6}, {:.6}, {:.6}] mm, tilt [{:.6}, {:.6}, {:.6}] deg",
        frame.decenter_mm[0],
        frame.decenter_mm[1],
        frame.decenter_mm[2],
        frame.tilt_deg[0],
        frame.tilt_deg[1],
        frame.tilt_deg[2]
    )
}

#[test]
fn every_example_assembly_resolves_and_reports_its_frames() {
    let paths = assemblies();
    assert!(
        paths.len() >= 2,
        "expected the cemented and air-spaced examples"
    );
    for path in paths {
        let name = Path::new(&path)
            .file_name()
            .and_then(|name| name.to_str())
            .expect("a file name");
        let text = std::fs::read_to_string(&path).expect("example is readable");
        let doc: AssemblyDocument = serde_json::from_str(&text).expect("example parses");
        let resolved = resolve_placements(&doc, &load);
        let errors: Vec<&str> = resolved
            .diagnostics
            .iter()
            .filter(|diagnostic| diagnostic.is_error())
            .map(|diagnostic| diagnostic.code)
            .collect();
        assert!(
            errors.is_empty(),
            "{name} does not resolve: {:?}",
            resolved.diagnostics
        );
        let placements = resolved.placements.expect("a resolved assembly has frames");
        println!("{name}: {} instances", placements.len());
        for (instance, frame) in &placements {
            println!("  {instance}: {}", show(frame));
        }
        for warning in &resolved.diagnostics {
            println!(
                "  {} at {}: {}",
                warning.code, warning.path, warning.message
            );
        }
    }
}
