//! Prints ghost, hero-footprint and assembly results as JSON, for the Python
//! tests to compare with.
//!
//! ```text
//! cargo run --release -p taffeta --example python_bindings_reference -- ghost
//! ```
//!
//! The tests in `crates/taffeta-py/tests` build the same systems in Python and
//! expect every number to be equal. A float is printed as text in its shortest
//! exact form, because JSON has no infinity.

use std::error::Error;

use serde_json::{Value, json};
use taffeta_core::material::MaterialLibrary;
use taffeta_materials::presets::presets;
use taffeta_seq::analysis::ghost::{
    GhostAnalysis, GhostFocus, GhostLeg, GhostLight, GhostOptions, GhostScreen, GhostSite, GhostStation,
};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::{Field, SequentialSystem};

/// The helium d line, nm.
const NM: f64 = 587.5618;

fn number(value: f64) -> Value {
    json!(format!("{value:?}"))
}

fn optional(value: Option<f64>) -> Value {
    value.map_or(Value::Null, number)
}

fn leg(value: GhostLeg) -> &'static str {
    match value {
        GhostLeg::Outbound => "outbound",
        GhostLeg::FirstReflection => "first_reflection",
        GhostLeg::Return => "return",
        GhostLeg::SecondReflection => "second_reflection",
        GhostLeg::Final => "final",
    }
}

fn focus(value: &GhostFocus) -> Value {
    json!([
        value.after_surface,
        leg(value.leg),
        number(value.distance_mm),
        value.in_element
    ])
}

fn light(value: &GhostLight) -> Value {
    json!([
        number(value.power),
        number(value.rms_radius_mm),
        number(value.geometric_peak),
        optional(value.diffraction_peak),
        number(value.concentration),
        number(value.peak()),
    ])
}

fn station(value: &GhostStation) -> Value {
    let (kind, surface, at, inner) = match value.site {
        GhostSite::Surface { surface, leg: at } => ("surface", Some(surface), at, None),
        GhostSite::InElement(inner) => ("in_element", None, inner.leg, Some(inner)),
    };
    json!([kind, surface, leg(at), inner.as_ref().map(focus), light(&value.light)])
}

fn screen(value: &GhostScreen) -> Value {
    json!({
        "wavelength_nm": number(value.wavelength_nm),
        "pupil_radius_mm": number(value.pupil_radius_mm),
        "surfaces": value.surfaces,
        "ghosts": value.ghosts.iter().map(|g| json!({
            "path": [g.path.first, g.path.second],
            "reflectance": [number(g.reflectance.0), number(g.reflectance.1)],
            "image_radius_mm": number(g.image_radius_mm),
            "image_area_mm2": number(g.image_area_mm2),
            "image_defocus_mm": optional(g.image_defocus_mm),
            "foci": g.foci.iter().map(focus).collect::<Vec<_>>(),
            "score": number(g.score),
        })).collect::<Vec<_>>(),
    })
}

fn analysis(value: &GhostAnalysis) -> Value {
    json!({
        "screen": screen(&value.screen),
        "traced": value.traced.iter().map(|g| json!({
            "path": [g.path.first, g.path.second],
            "image": g.image.as_ref().map(light),
            "stations": g.stations.iter().map(station).collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
        "findings": value.findings.iter().map(|f| {
            json!([[f.path.first, f.path.second], station(&f.station)])
        }).collect::<Vec<_>>(),
    })
}

fn lens(builder: SystemBuilder, image_mm: f64) -> Result<SequentialSystem, Box<dyn Error>> {
    Ok(builder
        .build(&MaterialLibrary::new())?
        .with_image_plane(image_mm, None)?)
}

/// Six surfaces, 15 ghosts, with model glasses.
fn triplet() -> Result<SequentialSystem, Box<dyn Error>> {
    lens(
        SystemBuilder::new()
            .row(Row::new(30.0189, 4.0).index(1.62041))
            .row(Row::new(-63.0945, 4.21698))
            .row(Row::new(-18.2466, 4.0).index(1.62004))
            .row(Row::new(31.338, 2.17393).semi_diameter(4.0))
            .row(Row::new(623.507, 4.0).index(1.62041))
            .row(Row::new(-16.4225, 43.5928))
            .with_stop(3),
        43.5928,
    )
}

/// A singlet whose ghost focuses inside its glass.
fn inner_focus() -> Result<SequentialSystem, Box<dyn Error>> {
    lens(
        SystemBuilder::new()
            .row(Row::new(50.0, 15.0).index(1.5).semi_diameter(5.0))
            .row(Row::new(-20.0, 30.0))
            .with_stop(0),
        30.0,
    )
}

/// The refusals a Python caller can reach, by name.
fn refusals() -> Result<Value, Box<dyn Error>> {
    let mirror = lens(
        SystemBuilder::new().row(Row::new(-100.0, 50.0).mirror().semi_diameter(5.0)),
        50.0,
    )?;
    let tilted = lens(
        SystemBuilder::new()
            .row(Row::new(80.0, 4.0).index(1.5).semi_diameter(5.0))
            .row(Row::new(-80.0, 70.0).tilt_deg(taffeta_core::Vec3::new(1.0, 0.0, 0.0))),
        70.0,
    )?;
    let mut open = triplet()?;
    open.surfaces.pop();
    let message = |system: &SequentialSystem, pupil: Option<f64>| {
        GhostScreen::with_pupil_radius(system, NM, pupil)
            .map(|_| String::new())
            .unwrap_or_else(|error| error.to_string())
    };
    Ok(json!({
        "mirror": message(&mirror, None),
        "tilted": message(&tilted, None),
        "open": message(&open, None),
        "pupil": message(&triplet()?, Some(-1.0)),
    }))
}

fn ghost() -> Result<Value, Box<dyn Error>> {
    let cooke = taffeta_seq::presets::cooke_triplet_50mm(&presets())?.with_image_plane(42.0, None)?;
    let changed = GhostOptions {
        top_k: 15,
        trace_internal_foci: false,
        field: Some(Field::angle_y(3.0)),
        pupil_radius_mm: Some(4.0),
        rings: 8,
        grid: 32,
        surface_concentration_limit: 0.5,
    };
    let narrow = GhostOptions {
        top_k: 0,
        pupil_radius_mm: Some(1.0),
        ..GhostOptions::default()
    };
    Ok(json!({
        "triplet": analysis(&GhostAnalysis::compute(&triplet()?, NM, &GhostOptions::default())?),
        "cooke": analysis(&GhostAnalysis::compute(&cooke, NM, &changed)?),
        "inner_focus": analysis(&GhostAnalysis::compute(&inner_focus()?, NM, &narrow)?),
        "screen": screen(&GhostScreen::with_pupil_radius(&triplet()?, NM, Some(3.0))?),
        "refusals": refusals()?,
    }))
}

fn main() -> Result<(), Box<dyn Error>> {
    let which = std::env::args().nth(1).unwrap_or_default();
    let value = match which.as_str() {
        "ghost" => ghost()?,
        other => return Err(format!("unknown case {other:?}: use ghost").into()),
    };
    println!("{value}");
    Ok(())
}
