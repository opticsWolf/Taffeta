//! Builds example Format 1 documents and prints what they trace, as JSON, for
//! the Python tests to compare with.
//!
//! ```text
//! cargo run --release -p taffeta --example python_reference_format1 -- doublet
//! ```
//!
//! `crates/taffeta-py/tests/test_format1.py` builds the same files in Python and
//! expects every number to be equal. A float is printed as text in its shortest
//! exact form, because JSON has no infinity.

use std::error::Error;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use taffeta::io::document::{AssemblyDocument, ComponentDocument, ComponentRef};
use taffeta_core::{Ray, Vec3};
use taffeta_materials::presets::presets;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{SequentialSystem, trace::trace};

/// The helium d line, nm.
const NM: f64 = 587.5618;
/// Where the image plane is put behind the last surface, mm.
const IMAGE_MM: f64 = 90.0;
/// `(x, y, direction y)` of each ray, from z = -10 mm.
const RAYS: [(f64, f64, f64); 7] = [
    (0.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, 5.0, 0.0),
    (3.0, -4.0, 0.0),
    (0.0, 9.0, 0.0),
    (0.0, 2.0, 0.03),
    (1.0, -6.0, -0.05),
];

fn number(value: f64) -> Value {
    json!(format!("{value:?}"))
}

fn optional(value: Option<f64>) -> Value {
    value.map_or(Value::Null, number)
}

fn measured(system: SequentialSystem) -> Result<Value, Box<dyn Error>> {
    let resolved = system.with_image_plane(IMAGE_MM, None)?.resolve()?;
    let paraxial = ParaxialSystem::new(&resolved, NM)?.properties();
    let mut rays = Vec::new();
    for (x, y, direction) in RAYS {
        let ray = Ray::new(Vec3::new(x, y, -10.0), Vec3::new(0.0, direction, 1.0), NM, 1.0)?;
        let result = trace(&resolved, &ray)?;
        let image = if result.blocked.is_some() {
            None
        } else {
            result.record_at_image(&resolved).map(|record| record.local)
        };
        rays.push(json!([
            image.is_some(),
            number(image.map_or(f64::NAN, |point| point.x)),
            number(image.map_or(f64::NAN, |point| point.y)),
            number(result.opl_mm),
            number(result.path_mm),
            number(result.throughput),
        ]));
    }
    let entrance = paraxial.entrance_pupil;
    let exit = paraxial.exit_pupil;
    Ok(json!({
        "paraxial": {
            "efl_mm": optional(paraxial.efl_mm),
            "bfl_mm": optional(paraxial.bfl_mm),
            "f_number": optional(paraxial.f_number),
            "working_f_number": optional(paraxial.working_f_number),
            "entrance_pupil_mm": optional(entrance.map(|pupil| pupil.diameter_mm)),
            "entrance_pupil_position_mm": optional(entrance.map(|pupil| pupil.position_mm)),
            "exit_pupil_mm": optional(exit.map(|pupil| pupil.diameter_mm)),
            "exit_pupil_position_mm": optional(exit.map(|pupil| pupil.position_mm)),
        },
        "rays": rays,
    }))
}

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/data")
}

fn component(file: &str) -> Result<ComponentDocument, Box<dyn Error>> {
    Ok(serde_json::from_str(&std::fs::read_to_string(data().join(file))?)?)
}

fn part(file: &str) -> Result<Value, Box<dyn Error>> {
    let library = presets();
    let build = taffeta::component_rows(&component(file)?, &library)?;
    measured(build.builder().build(&build.catalogue(&library))?)
}

fn assembly(file: &str) -> Result<Value, Box<dyn Error>> {
    let text = std::fs::read_to_string(data().join(file))?;
    let document: AssemblyDocument = serde_json::from_str(&text)?;
    let load = |reference: &ComponentRef| match reference {
        ComponentRef::Path { path } => component(path).ok(),
        ComponentRef::Inline { inline } => Some((**inline).clone()),
        ComponentRef::Ref { .. } => None,
    };
    measured(taffeta::assembly_system(&document, &load, &presets())?.system)
}

fn main() -> Result<(), Box<dyn Error>> {
    let which = std::env::args().nth(1).unwrap_or_default();
    let value = match which.as_str() {
        "component" => part("example-achromat.component.json")?,
        "doublet" => assembly("example-doublet.assembly.json")?,
        "airspace" => assembly("example-airspace.assembly.json")?,
        other => return Err(format!("unknown case {other:?}: use component, doublet or airspace").into()),
    };
    println!("{value}");
    Ok(())
}
