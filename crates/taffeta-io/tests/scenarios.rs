//! The `scenarios` block of an assembly: reading, writing and checking it.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use serde_json::{Value, json};
use taffeta_io::document::{AssemblyDocument, validate_assembly};

const EXAMPLE: &str = include_str!("data/example-amplifier.assembly.json");

fn example() -> Value {
    serde_json::from_str(EXAMPLE).unwrap()
}

fn spectral() -> Value {
    json!({
        "type": "spectral",
        "cross_sections": {
            "source": "made up for this test",
            "wavelength_nm": [1000.0, 1100.0],
            "absorption_cm2": [1e-21, 0.0],
            "mccumber": {"zero_line_nm": 980.0, "partition_ratio": 0.9, "temperature_k": 300.0}
        },
        "upper_per_mm3": 1e17,
        "lower_per_mm3": 2e17,
        "pump": {"across": {"type": "top_hat", "radius_mm": 1.0, "decenter_mm": [0.5, 0.0]}}
    })
}

/// The codes and paths of the errors of a document.
fn errors(document: &Value) -> Vec<(String, String)> {
    let parsed: AssemblyDocument = serde_json::from_value(document.clone()).unwrap();
    validate_assembly(&parsed)
        .into_iter()
        .filter(taffeta_io::document::Diagnostic::is_error)
        .map(|d| (d.code.to_owned(), d.path))
        .collect()
}

#[test]
fn the_block_round_trips_and_stays_out_of_documents_without_it() {
    let mut given = example();
    given["scenarios"][3]["pumped"][0]["gain"] = spectral();
    let parsed: AssemblyDocument = serde_json::from_value(given.clone()).unwrap();
    let written = serde_json::to_value(&parsed).unwrap();
    let again: AssemblyDocument = serde_json::from_value(written.clone()).unwrap();
    assert_eq!(again, parsed);
    assert_eq!(
        written["scenarios"][3]["pumped"][0]["gain"],
        given["scenarios"][3]["pumped"][0]["gain"]
    );
    assert_eq!(errors(&example()), []);
    assert_eq!(errors(&given), []);

    let old: AssemblyDocument =
        serde_json::from_str(include_str!("data/example-doublet.assembly.json")).expect("the older example parses");
    assert!(serde_json::to_value(old).unwrap().get("scenarios").is_none());
}

#[test]
fn what_does_not_fit_is_reported_where_it_stands() {
    let part = "/scenarios/3/pumped/0";
    let cases: [(&str, Value, &str, &str); 16] = [
        ("/scenarios/1/id", json!("cold"), "E051", "scenarios[1].id"),
        (
            &format!("{part}/instance"),
            json!("booster"),
            "E051",
            "scenarios[3].pumped[0].instance",
        ),
        (
            "/scenarios/2/pumped/1/instance",
            json!("preamp"),
            "E051",
            "scenarios[2].pumped[1].instance",
        ),
        (
            "/scenarios/0/pumped/0/gain/factor",
            json!(-1.0),
            "E052",
            "scenarios[0].pumped[0].gain.factor",
        ),
        (
            "/scenarios/0/pumped/0/host_loss_per_mm",
            json!(-0.1),
            "E052",
            "scenarios[0].pumped[0].host_loss_per_mm",
        ),
        (
            "/scenarios/2/pumped/0/gain/pump/across/order",
            json!(0.5),
            "E052",
            "scenarios[2].pumped[0].gain.pump.across",
        ),
        (
            "/scenarios/2/pumped/0/gain/pump/absorption/direction",
            json!([0.0, 0.0, 0.0]),
            "E052",
            "scenarios[2].pumped[0].gain.pump.absorption",
        ),
        (
            "/scenarios/2/pumped/1/gain/pump/grid/values",
            json!([1.0]),
            "E052",
            "scenarios[2].pumped[1].gain.pump.grid",
        ),
        (
            "/scenarios/2/pumped/1/gain/pump",
            json!({"across": {"type": "top_hat", "radius_mm": 1.0},
                   "grid": {"corner_mm": [0, 0, 0], "cell_mm": [1, 1, 1], "counts": [1, 1, 1], "values": [1]}}),
            "E052",
            "scenarios[2].pumped[1].gain.pump",
        ),
        (
            &format!("{part}/saturation/cell_mm"),
            json!([1.0, 0.0, 1.0]),
            "E052",
            "scenarios[3].pumped[0].saturation",
        ),
        (
            &format!("{part}/saturation/fluence_j_per_mm2"),
            json!(0.0),
            "E052",
            "scenarios[3].pumped[0].saturation.fluence_j_per_mm2",
        ),
        // Null is an omitted fluence, which only cross sections can stand in for.
        (
            &format!("{part}/saturation/fluence_j_per_mm2"),
            Value::Null,
            "E052",
            "scenarios[3].pumped[0].saturation",
        ),
        (
            &format!("{part}/gain"),
            json!({"type": "per_pass", "factor": 2.0}),
            "E052",
            "scenarios[3].pumped[0].saturation",
        ),
        (
            &format!("{part}/gain"),
            {
                let mut gain = spectral();
                gain["cross_sections"]["source"] = json!(" ");
                gain
            },
            "E052",
            "scenarios[3].pumped[0].gain.cross_sections.source",
        ),
        (
            &format!("{part}/gain"),
            {
                let mut gain = spectral();
                gain["cross_sections"]["emission_cm2"] = json!([1e-21, 1e-21]);
                gain
            },
            "E052",
            "scenarios[3].pumped[0].gain.cross_sections",
        ),
        (
            &format!("{part}/gain"),
            {
                let mut gain = spectral();
                gain["cross_sections"]["wavelength_nm"] = json!([1100.0, 1000.0]);
                gain
            },
            "E052",
            "scenarios[3].pumped[0].gain.cross_sections",
        ),
    ];
    for (pointer, value, code, path) in cases {
        let mut document = example();
        *document.pointer_mut(pointer).expect(pointer) = value;
        assert_eq!(errors(&document), [(code.to_owned(), path.to_owned())], "{pointer}");
    }
}

#[test]
fn a_misspelt_field_is_refused() {
    let mut document = example();
    document["scenarios"][3]["pumped"][0]["saturation"]["fluence_j_per_cm2"] = json!(2.0);
    assert!(serde_json::from_value::<AssemblyDocument>(document).is_err());
    let mut document = example();
    document["scenarios"][0]["pumped"][0]["gain"]["type"] = json!("per_trip");
    assert!(serde_json::from_value::<AssemblyDocument>(document).is_err());
}
