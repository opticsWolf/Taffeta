//! The catalogue: every entry builds, generators hit their focal length, and the
//! manifest carries every id.

use std::collections::HashSet;

use taffeta::catalogue::{Built, build, entries, get, manifest_json, summaries};
use taffeta::lenses::{Apochromat, ApochromatCoupling, ApochromatSpec};
use taffeta_materials::presets::presets;

fn catalogue() -> taffeta_core::material::MaterialLibrary {
    presets()
}

#[test]
fn ids_are_unique_and_lookup_works() {
    let mut seen = HashSet::new();
    for entry in entries() {
        assert!(seen.insert(entry.id), "duplicate catalogue id {}", entry.id);
        assert_eq!(get(entry.id), Some(entry));
    }
    assert!(get("lens.nope").is_none());
    assert!(build("lens.nope", &catalogue()).is_err());
}

#[test]
fn every_entry_builds() {
    let cat = catalogue();
    for entry in entries() {
        let built = build(entry.id, &cat).unwrap_or_else(|e| panic!("{}: {e}", entry.id));
        assert!(built.surface_count() > 0, "{} built empty", entry.id);
    }
}

#[test]
fn generators_hit_their_focal_length() {
    let cat = catalogue();
    let by_id: std::collections::HashMap<&str, f64> = summaries(&cat)
        .unwrap_or_else(|e| panic!("{e}"))
        .into_iter()
        .filter_map(|summary| summary.efl_mm.map(|efl| (summary.id, efl)))
        .collect();
    for id in [
        "lens.singlet.bk7-100",
        "lens.achromat.bk7-sf11-100",
        "lens.doublet.air-spaced.bk7-sf11-100",
        "lens.aspheric-singlet.bk7-100",
        "lens.apochromat.fpl53-f2-sf11-100",
        "lens.apochromat.cemented.fpl53-f2-sf11-100",
        "lens.apochromat.oil-coupled.fpl53-f2-sf11-100",
    ] {
        let efl = by_id[id];
        assert!((efl - 100.0).abs() < 1e-6, "{id} EFL {efl}, expected 100 mm");
    }
    // The published triplet's paraxial focal length is 50 mm to the tutorial's precision.
    let cooke = by_id["system.cooke-triplet-50mm"];
    assert!((cooke - 50.0).abs() < 0.5, "Cooke triplet EFL {cooke}, expected ~50 mm");
}

#[test]
fn system_and_prism_shapes() {
    let cat = catalogue();
    match build("system.cooke-triplet-50mm", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Sequential(system) => assert_eq!(system.len(), 6),
        _ => panic!("the Cooke triplet must build a sequential system"),
    }
    match build("system.double-gauss-100mm", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Sequential(system) => assert_eq!(system.len(), 13),
        _ => panic!("the Double Gauss must build a sequential system"),
    }
    match build("prism.equilateral.bk7-25", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Prism(prism) => assert_eq!(prism.scene.len(), 5, "3 faces + 2 ends"),
        _ => panic!("the equilateral entry must build a prism"),
    }
    match build("prism.pentaprism.bk7-25", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Prism(prism) => assert_eq!(prism.scene.len(), 7, "5 faces + 2 ends"),
        _ => panic!("the pentaprism entry must build a prism"),
    }
    match build("mirror.fold-90", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Row(_) => {}
        _ => panic!("the fold mirror entry must build a row"),
    }
}

#[test]
fn eyepieces_measure_near_their_nominal_focal_length() {
    let cat = catalogue();
    let by_id: std::collections::HashMap<&str, f64> = summaries(&cat)
        .unwrap_or_else(|e| panic!("{e}"))
        .into_iter()
        .filter_map(|summary| summary.efl_mm.map(|efl| (summary.id, efl)))
        .collect();
    for id in ["eyepiece.ramsden-25", "eyepiece.kellner-25", "eyepiece.plossl-25"] {
        let efl = by_id[id];
        assert!(
            (efl - 25.0).abs() < 7.5,
            "{id} measured EFL {efl} mm, expected within 30% of the 25 mm nominal"
        );
    }
}

#[test]
fn mirror_rows_carry_their_specification() {
    let cat = catalogue();
    match build("mirror.concave-spherical-f100", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Row(row) => {
            // Sequential convention: a concave mirror has a negative radius, f = −R/2.
            assert!((row.radius_mm + 200.0).abs() < 1e-9, "radius {}", row.radius_mm);
            assert!(row.mirror);
        }
        _ => panic!("the concave mirror entry must build a row"),
    }
    match build("mirror.off-axis-parabola-f200", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Row(row) => {
            assert!((row.radius_mm + 400.0).abs() < 1e-9, "radius {}", row.radius_mm);
            assert!((row.conic_constant + 1.0).abs() < 1e-12, "conic {}", row.conic_constant);
            assert!(row.decenter_mm.y > 0.0, "off-axis decenter {}", row.decenter_mm);
        }
        _ => panic!("the off-axis parabola entry must build a row"),
    }
}

#[test]
fn apochromat_focus_is_more_stable_than_achromat_across_gfc() {
    let cat = catalogue();
    let efl_range = |id: &str| -> f64 {
        let Built::Sequential(system) = build(id, &cat).unwrap_or_else(|e| panic!("{e}")) else {
            panic!("{id} must build a sequential system");
        };
        let resolved = system.resolve().unwrap_or_else(|e| panic!("{e}"));
        let efls: Vec<f64> = [435.83, 486.13, 587.56, 656.27]
            .iter()
            .map(|&wavelength| {
                taffeta_seq::paraxial::ParaxialSystem::new(&resolved, wavelength)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .efl()
                    .unwrap_or_else(|| panic!("{id} has no EFL at {wavelength} nm"))
            })
            .collect();
        efls.iter().copied().fold(f64::MIN_POSITIVE, f64::max) - efls.iter().copied().fold(f64::INFINITY, f64::min)
    };
    let achromat = efl_range("lens.achromat.bk7-sf11-100");
    for id in [
        "lens.apochromat.fpl53-f2-sf11-100",
        "lens.apochromat.cemented.fpl53-f2-sf11-100",
        "lens.apochromat.oil-coupled.fpl53-f2-sf11-100",
    ] {
        let apo = efl_range(id);
        assert!(
            apo < achromat,
            "{id} EFL range {apo} mm must beat the achromat's {achromat} mm"
        );
    }
}

#[test]
fn apochromat_rejects_a_collinear_glass_set() {
    let cat = catalogue();
    // Three normal glasses on one glass line: the apochromatic split is absurd.
    let spec = ApochromatSpec::new(100.0, ["N-BK7", "fused silica", "N-SF11"]);
    assert!(
        Apochromat::design(&spec.unwrap_or_else(|e| panic!("{e}")), &cat).is_err(),
        "normal glasses must not solve as an apochromat"
    );
}

#[test]
fn apochromat_couplings_have_their_surface_counts() {
    let cat = catalogue();
    let cemented = ApochromatSpec::new(100.0, ["S-FPL53", "F2", "N-SF11"])
        .unwrap_or_else(|e| panic!("{e}"))
        .coupling(ApochromatCoupling::Cemented)
        .gap_mm(0.0)
        .thicknesses([6.0, 4.0, 7.0])
        .semi_diameter_mm(10.0);
    // A cemented spec ignores the gap entirely, zero included.
    let design = Apochromat::design(&cemented, &cat).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(
        design.radii_mm.len(),
        4,
        "cemented: two outer faces + two shared interfaces"
    );
    match build("lens.apochromat.cemented.fpl53-f2-sf11-100", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Sequential(system) => assert_eq!(system.len(), 5, "4 surfaces + image plane"),
        _ => panic!("the cemented apochromat must build a sequential system"),
    }
    match build("lens.apochromat.oil-coupled.fpl53-f2-sf11-100", &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Sequential(system) => assert_eq!(system.len(), 7, "6 surfaces + image plane"),
        _ => panic!("the oil-coupled apochromat must build a sequential system"),
    }
}

#[test]
fn scaled_and_first_order_systems_hit_their_efl() {
    let cat = catalogue();
    let by_id: std::collections::HashMap<&str, f64> = summaries(&cat)
        .unwrap_or_else(|e| panic!("{e}"))
        .into_iter()
        .filter_map(|summary| summary.efl_mm.map(|efl| (summary.id, efl)))
        .collect();
    for (id, target) in [
        ("system.cooke-triplet-75mm", 75.0),
        ("system.double-gauss-50mm", 50.0),
        ("system.telephoto-300mm", 300.0),
        ("system.retrofocus-35mm", 35.0),
        ("system.petzval-100mm", 100.0),
    ] {
        let efl = by_id[id];
        assert!(
            (efl - target).abs() < 0.01 * target,
            "{id} measured EFL {efl} mm, expected {target} mm within 1%"
        );
    }
}

#[test]
fn telescopes_measure_their_magnification_and_exit_pupil() {
    let cat = catalogue();
    let telescope = |id: &str| match build(id, &cat).unwrap_or_else(|e| panic!("{e}")) {
        Built::Telescope(telescope) => telescope,
        _ => panic!("{id} must build a telescope"),
    };
    let kepler = telescope("telescope.keplerian-1000-plossl25");
    assert!(
        kepler.magnification < -5.0,
        "Keplerian inverts: {}",
        kepler.magnification
    );
    assert!(
        (kepler.exit_pupil_mm * kepler.magnification.abs() - 125.0).abs() < 1e-9,
        "exit pupil {} mm at {}× must come from the 125 mm objective",
        kepler.exit_pupil_mm,
        kepler.magnification
    );
    let galilean = telescope("telescope.galilean-500-neg25");
    assert!(
        galilean.magnification > 5.0,
        "Galilean erects: {}",
        galilean.magnification
    );
    let newtonian = telescope("telescope.newtonian-1000-plossl25");
    assert!(
        (newtonian.objective_efl_mm - 1000.0).abs() < 5.0,
        "Newtonian objective EFL {} mm, expected the 1000 mm primary",
        newtonian.objective_efl_mm
    );
    let cassegrain = telescope("telescope.cassegrain-2000-plossl25");
    assert!(
        (cassegrain.objective_efl_mm - 2000.0).abs() < 100.0,
        "Cassegrain effective EFL {} mm, expected 4 × 500 mm",
        cassegrain.objective_efl_mm
    );
    assert!(
        cassegrain.magnification < -5.0,
        "Cassegrain inverts: {}",
        cassegrain.magnification
    );
}

#[test]
fn manifest_carries_every_id() {
    let cat = catalogue();
    let manifest = manifest_json(&cat).unwrap_or_else(|e| panic!("{e}"));
    let value: serde_json::Value = serde_json::from_str(&manifest).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(value["format"], "taffeta.catalogue/1");
    let listed: Vec<&str> = value["entries"]
        .as_array()
        .unwrap_or_else(|| panic!("manifest entries must be an array"))
        .iter()
        .filter_map(|entry| entry["id"].as_str())
        .collect();
    assert_eq!(listed.len(), entries().len());
    for entry in entries() {
        assert!(listed.contains(&entry.id), "manifest is missing {}", entry.id);
    }
}
