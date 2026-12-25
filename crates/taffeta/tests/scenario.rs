//! The `scenarios` block of an assembly document, all the way to the traces.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use serde_json::{Value, json};
use taffeta::core::irradiance::TubeMesh;
use taffeta::core::{Ray, Vec3};
use taffeta::document::{AssemblyBuild, assembly_system};
use taffeta::io::document::{AssemblyDocument, ComponentDocument};
use taffeta::materials::presets;
use taffeta::scenario::{assembly_gain, scenarios};
use taffeta::seq::{Pulse, ResolvedSystem, SystemGain, amplify, pumped_stores, trace_with_gain};

const NM: f64 = 1064.0;
const ROD: &str = include_str!("../../taffeta-io/tests/data/example-rod.component.json");
const AMPLIFIER: &str = include_str!("../../taffeta-io/tests/data/example-amplifier.assembly.json");

fn build(document: &Value) -> (AssemblyDocument, AssemblyBuild, ResolvedSystem) {
    let assembly: AssemblyDocument = serde_json::from_value(document.clone()).unwrap();
    let rod: ComponentDocument = serde_json::from_str(ROD).unwrap();
    let build = assembly_system(&assembly, &|_| Some(rod.clone()), &presets()).unwrap();
    let resolved = build.system.resolve().unwrap();
    (assembly, build, resolved)
}

fn gain(document: &Value, name: &str) -> (ResolvedSystem, SystemGain) {
    let (assembly, build, resolved) = build(document);
    let gain = assembly_gain(&assembly, &build, &resolved, name).unwrap();
    (resolved, gain)
}

fn ray(x: f64, z: f64) -> Ray {
    Ray::new(Vec3::new(x, 0.0, z), Vec3::z(), NM, 1.0).unwrap()
}

#[test]
fn every_scenario_of_the_example_is_what_it_says() {
    let document: Value = serde_json::from_str(AMPLIFIER).unwrap();
    // One ray along the axis at x = 0.7, from in front of the first rod.
    let pass = |name: &str| {
        let (system, gain) = gain(&document, name);
        let start = system.surfaces()[0].frame().origin().z - 5.0;
        trace_with_gain(&system, &ray(0.7, start), &gain).unwrap()
    };
    let cold = pass("cold");
    assert_eq!((cold.passes.len(), cold.gained), (1, 0.0));
    assert!((cold.factor() - (-0.05f64).exp()).abs() < 1e-14);
    assert!((pass("stated").factor() - 4.0).abs() < 1e-14);

    let shaped = pass("shaped");
    assert_eq!(shaped.passes.len(), 2);
    // ∫ over the bell at 0.5 mm from its centre and the absorbed pump along z.
    let bell = (-(0.5f64 / 1.5).powi(4)).exp() * (1.0 - (-2.0f64).exp()) / 0.08;
    assert!((shaped.passes[0].pass.gain - 0.06 * bell).abs() < 1e-13);
    // The ray at x > 0, y = 0 runs in the cell [1, 1] of the grid.
    assert!((shaped.passes[1].pass.gain - 0.03 * 25.0).abs() < 1e-13);
}

/// A folded, tilted assembly: the pump sits in the frame of the instance, on the
/// way there and on the way back.
#[test]
fn the_pump_follows_a_tilted_part_through_a_folded_path() {
    let mut document: Value = serde_json::from_str(AMPLIFIER).unwrap();
    document["instances"] = json!([
        {"id": "preamp", "component": {"path": "rod"},
         "frame": {"decenter_mm": [0.3, 0.0, 10.0], "tilt_deg": [0.0, 4.0, 0.0]}},
        {"id": "mirror", "component": {"inline": {
            "format": "taffeta.component/1", "kind": "stack", "name": "mirror", "medium": {"ref": "N-BK7"},
            "surfaces": [{"geometry": {"type": "plane"}, "interaction": {"type": "reflective"}}]}},
         "frame": {"decenter_mm": [0.0, 0.0, 50.0]}}
    ]);
    document["light_path"] = json!(["preamp", "mirror", "preamp/1", "preamp/0"]);
    document["scenarios"] = json!([{"id": "on", "pumped": [{
        "instance": "preamp",
        "host_loss_per_mm": 0.0,
        "gain": {"type": "small_signal", "peak_per_mm": 0.06, "pump": {
            "absorption": {"per_mm": 0.08, "direction": [0, 0, 1]}}}}]}]);
    let (system, gain) = gain(&document, "on");
    let traced = trace_with_gain(&system, &ray(0.0, -5.0), &gain).unwrap();
    assert!(traced.trace.blocked.is_none());
    assert_eq!(traced.passes.len(), 2);
    let local = |p: &Vec3| gain.elements()[0].frame.to_local_point(*p);
    let (enter, leave) = (local(&traced.passes[0].from), local(&traced.passes[0].to));
    assert!(enter.z.abs() < 1e-12 && (leave.z - 25.0).abs() < 1e-12);
    // The place of the entry, by hand: the plane through (0.3, 0, 10) of a part
    // tilted by 4° about y, met by the axis.
    let tilt = 4f64.to_radians();
    assert!((enter.x.abs() - 0.3 / tilt.cos()).abs() < 1e-12);
    // Both ways are the same integral along the slant inside the rod.
    let secant = (leave - enter).norm() / 25.0;
    let want = 0.06 * secant * (1.0 - (-2.0f64).exp()) / 0.08;
    for pass in &traced.passes {
        assert!((pass.pass.gain - want).abs() < 1e-12, "{} {want}", pass.pass.gain);
    }
}

#[test]
fn a_saturating_scenario_takes_a_pulse() {
    let document: Value = serde_json::from_str(AMPLIFIER).unwrap();
    let (system, gain) = gain(&document, "strong");
    let start = system.surfaces()[0].frame().origin().z - 5.0;
    let refused = trace_with_gain(&system, &ray(0.0, start), &gain).unwrap_err();
    assert!(refused.to_string().contains("'main' saturates"), "{refused}");

    let n = 17;
    let at = |i: usize| i as f64 / 8.0 - 1.0;
    let rays = (0..n * n)
        .map(|v| Ray::new(Vec3::new(at(v % n), at(v / n), start), Vec3::z(), NM, 1.0).unwrap())
        .collect();
    let pulse = Pulse::new(rays, &TubeMesh::rectangular(n, n), |_| 1e-3).unwrap();
    let mut stores = pumped_stores(&system, &gain, NM).unwrap();
    // The top hat of 2.5 mm, its rim smoothed by the cells.
    let full = 0.05 * 0.02 * 25.0 * core::f64::consts::PI * 6.25;
    assert!((stores[0].stored_energy() / full - 1.0).abs() < 0.01);
    let before = stores[0].stored_energy();
    let result = amplify(&system, &pulse, &gain, &mut stores).unwrap();
    // The beam stays inside the hat, so this is the closed form for the fluence
    // that the faces let through.
    let entered = result.passes[0].total().input / 4.0;
    let want = 0.02 * (1.0 + 1.25f64.exp() * (entered / 0.02).exp_m1()).ln();
    assert!((result.passes[0].total().output / 4.0 / want - 1.0).abs() < 1e-12);
    assert!((before - stores[0].stored_energy() - result.extracted).abs() < 1e-13);
}

#[test]
fn what_the_assembly_cannot_pump_is_refused() {
    let given: Value = serde_json::from_str(AMPLIFIER).unwrap();
    let message = |document: &Value, name: &str| {
        let (assembly, build, resolved) = build(document);
        assembly_gain(&assembly, &build, &resolved, name)
            .unwrap_err()
            .to_string()
    };
    assert!(message(&given, "full").contains("'cold'"));
    let mut document = given.clone();
    document["scenarios"][0]["pumped"][0]["instance"] = json!("booster");
    assert!(message(&document, "cold").contains("booster"));
    let mut document = given.clone();
    document["scenarios"][1]["id"] = json!("cold");
    assert!(message(&document, "cold").contains("two scenarios"));

    // Without a block there is nothing to choose.
    let mut document = given;
    document.as_object_mut().unwrap().remove("scenarios");
    let (assembly, ..) = build(&document);
    assert!(scenarios(&assembly).unwrap().is_empty());
}
