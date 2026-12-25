//! A6 T2 to T4: ISO 10110 callouts as perturbations, the Monte Carlo runner,
//! compensators and the sensitivity pass.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use serde_json::{Value, json};
use taffeta::tolerance::{
    BackFocus, CenteringSampling, Compensator, Distribution, Evaluation, IrregularityModel, MeltCorrelation, Metric,
    MetricRays, MonteCarlo, MountingErrors, MtfDirection, NoCompensation, PowerRule, Requirement, SensitivityReport,
    Tolerance, ToleranceFindingKind, ToleranceKind, ToleranceModel, ToleranceOptions,
};
use taffeta::{ExportOptions, export_system};
use taffeta_core::Aperture;
use taffeta_core::material::lines;
use taffeta_io::document::{AssemblyDocument, ComponentDocument, ComponentRef};
use taffeta_materials::presets::presets;
use taffeta_seq::analysis::Sequence;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{Field, SequentialSystem};

/// An N-BK7 singlet, R = 100 / -80, 5 mm thick, Ø 20 mm, with the given
/// tolerances on its two surfaces. Datum A is the front surface, C the cylinder.
fn singlet(front: Value, rear: Value) -> ComponentDocument {
    serde_json::from_value(json!({
        "format": "taffeta.component/1",
        "kind": "stack",
        "name": "singlet",
        "medium": { "ref": "N-BK7" },
        "datums": {
            "A": { "kind": "surface_axis", "surface": 0 },
            "C": { "kind": "outer_cylinder" }
        },
        "surfaces": [
            {
                "geometry": { "type": "conic", "radius_mm": 100.0, "conic": 0.0 },
                "interaction": { "type": "refractive" },
                "aperture": { "outer": { "type": "circle", "radius_mm": 10.0 } },
                "to_next_mm": 5.0,
                "medium_after": { "ref": "N-BK7" },
                "tolerances": front
            },
            {
                "geometry": { "type": "conic", "radius_mm": -80.0, "conic": 0.0 },
                "interaction": { "type": "refractive" },
                "aperture": { "outer": { "type": "circle", "radius_mm": 10.0 } },
                "tolerances": rear
            }
        ]
    }))
    .unwrap()
}

fn model_with(component: &ComponentDocument, options: &ToleranceOptions) -> ToleranceModel {
    ToleranceModel::from_component(component, &presets(), options).unwrap()
}

fn model(component: &ComponentDocument) -> ToleranceModel {
    model_with(component, &ToleranceOptions::default())
}

/// The Cooke triplet preset, stopped down to a 4 mm stop radius, as Format 1
/// documents with commercial tolerances.
fn cooke(form: bool) -> ToleranceModel {
    cooke_with(form, &ToleranceOptions::default())
}

fn cooke_with(form: bool, options: &ToleranceOptions) -> ToleranceModel {
    let catalogue = presets();
    let mut system = taffeta_seq::presets::cooke_triplet_50mm(&catalogue).unwrap();
    system.surfaces[3].surface.aperture = Some(Aperture::circular(4.0));
    let mut export = export_system(&system, &catalogue, &ExportOptions::new("cooke")).unwrap();
    for part in &mut export.components {
        let mut document = serde_json::to_value(&part.document).unwrap();
        document["datums"] = json!({ "C": { "kind": "outer_cylinder" } });
        document["surfaces"][0]["medium_after"]["tolerances"] = json!({ "delta_n": 0.0005, "delta_vd_pct": 0.5 });
        for face in 0..2 {
            let mut tolerances = json!({ "centering": { "tilt_arcmin": 1.0, "datum_ref": "C" } });
            if face == 0 {
                tolerances["to_next_mm"] = json!({ "plus": 0.03 });
            }
            if form {
                tolerances["form"] = json!({ "power_fringes": 3.0, "irregularity_fringes": 0.5 });
            } else {
                tolerances["form"] = json!({ "power_fringes": 3.0 });
            }
            document["surfaces"][face]["tolerances"] = tolerances;
        }
        part.document = serde_json::from_value(document).unwrap();
    }
    let parts = export.components;
    let load = |reference: &ComponentRef| match reference {
        ComponentRef::Path { path } => parts
            .iter()
            .find(|part| part.file == *path)
            .map(|part| part.document.clone()),
        _ => None,
    };
    let assembly = export.assembly.expect("a triplet is an assembly");
    ToleranceModel::from_assembly(&assembly, &load, &catalogue, options).unwrap()
}

fn only(model: &ToleranceModel, kind: ToleranceKind) -> (usize, &Tolerance) {
    let mut found = model.tolerances().iter().enumerate().filter(|(_, t)| t.kind == kind);
    let first = found.next().unwrap_or_else(|| panic!("no {kind:?}"));
    assert!(found.next().is_none(), "more than one {kind:?}");
    first
}

/// An error list with one tolerance set and the rest zero.
fn alone(model: &ToleranceModel, tolerance: usize, own: &[f64]) -> Vec<f64> {
    let mut errors = vec![0.0; model.components()];
    let first: usize = model.tolerances()[..tolerance].iter().map(Tolerance::components).sum();
    errors[first..first + own.len()].copy_from_slice(own);
    errors
}

/// Peak-to-valley and RMS about the mean, in nm, of the sag change of one row
/// over Ø 20 mm. The rings are equal-area midpoints plus the rim, so the grid
/// shares no radius with the one the model scales on.
fn sag_error(model: &ToleranceModel, errors: &[f64], row: usize) -> (f64, f64) {
    let build = model.system(errors).unwrap();
    let old = &model.nominal().surfaces[row].surface.geometry;
    let new = &build.surfaces[row].surface.geometry;
    let at = |rho: f64, turn: f64| {
        let (sine, cosine) = (std::f64::consts::TAU * turn).sin_cos();
        let (x, y) = (10.0 * rho * cosine, 10.0 * rho * sine);
        (new.sag(x, y).unwrap() - old.sag(x, y).unwrap()) * 1e6
    };
    let (rings, spokes) = (150, 500);
    let (mut low, mut high, mut sum, mut square) = (f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0);
    for spoke in 0..spokes {
        let turn = (f64::from(spoke) + 0.3) / f64::from(spokes);
        for ring in 0..rings {
            let z = at(((f64::from(ring) + 0.5) / f64::from(rings)).sqrt(), turn);
            (low, high, sum, square) = (low.min(z), high.max(z), sum + z, square + z * z);
        }
        let rim = at(1.0, turn);
        (low, high) = (low.min(rim), high.max(rim));
    }
    let vertex = at(0.0, 0.0);
    let n = f64::from(rings * spokes);
    let mean = sum / n;
    (high.max(vertex) - low.min(vertex), (square / n - mean * mean).sqrt())
}

/// The errors of one tolerance at full amplitude and some orientation.
fn at_limit(tolerance: &Tolerance) -> Vec<f64> {
    let mut u = vec![0.0, 0.37, 0.81, 0.22, 0.64, 0.93, 0.11, 0.55];
    u.truncate(tolerance.dimensions());
    let mut own = vec![0.0; tolerance.components()];
    tolerance.sample(&u, &mut own);
    own
}

#[test]
fn form_errors_have_the_height_the_callout_states() {
    let fringe_nm = 546.07 / 2.0;
    let heights = json!({ "form": { "power_fringes": 3.0, "irregularity_fringes": 1.0, "rot_sym_fringes": 0.5 } });
    let only_b = json!({ "form": { "irregularity_fringes": 1.0 } });
    for irregularity in [
        IrregularityModel::Astigmatism,
        IrregularityModel::HalfAstigmatismHalfSpherical,
        IrregularityModel::LowOrderZernike,
    ] {
        let options = ToleranceOptions {
            irregularity,
            ..Default::default()
        };
        for form in [&heights, &only_b] {
            let model = model_with(&singlet(form.clone(), json!({})), &options);
            for (index, tolerance) in model.tolerances().iter().enumerate() {
                let (fringes, slack) = match tolerance.kind {
                    // The callout is a parabola's height; this sphere's is 0.75 % more.
                    ToleranceKind::Power => (3.0, 0.008),
                    ToleranceKind::Irregularity => (1.0, 0.005),
                    ToleranceKind::RotationalIrregularity => (0.5, 0.005),
                    other => panic!("{other:?}"),
                };
                let (pv, _) = sag_error(&model, &alone(&model, index, &at_limit(tolerance)), 0);
                println!(
                    "{irregularity:?} {:?}: PV {pv:.3} nm against {:.3}",
                    tolerance.kind,
                    fringes * fringe_nm
                );
                assert!((pv / (fringes * fringe_nm) - 1.0).abs() < slack);
            }
        }
    }
}

#[test]
fn rms_callouts_share_out_the_stated_rms() {
    let form = json!({ "form": { "rms_t_nm": 50.0, "rms_i_nm": 30.0, "rms_a_nm": 18.0 } });
    for irregularity in [IrregularityModel::Astigmatism, IrregularityModel::LowOrderZernike] {
        let options = ToleranceOptions {
            irregularity,
            ..Default::default()
        };
        let model = model_with(&singlet(form.clone(), json!({})), &options);
        for (kind, expected) in [
            (ToleranceKind::Irregularity, 18.0),
            (ToleranceKind::RotationalIrregularity, 24.0),
            (ToleranceKind::Power, 40.0),
        ] {
            let (index, tolerance) = only(&model, kind);
            let (_, rms) = sag_error(&model, &alone(&model, index, &at_limit(tolerance)), 0);
            println!("{kind:?}: RMS {rms:.4} nm against {expected}");
            assert!((rms / expected - 1.0).abs() < 0.008);
        }
        // All three at their limits together make up the total.
        let errors: Vec<f64> = model.tolerances().iter().flat_map(at_limit).collect();
        let (_, total) = sag_error(&model, &errors, 0);
        assert!((total / 50.0 - 1.0).abs() < 0.008, "{total}");
    }
}

#[test]
fn power_changes_the_focal_length_as_the_curvature_change_predicts() {
    let model = model(&singlet(json!({ "form": { "power_fringes": 4.0 } }), json!({})));
    let (_, tolerance) = only(&model, ToleranceKind::Power);
    let limit_nm = tolerance.plus;
    assert!((limit_nm - 4.0 * 546.07 / 2.0).abs() < 1e-9);
    let n = model.nominal().surfaces[0].medium_after.n(lines::D);
    let focal = |c1: f64| {
        let c2 = -1.0 / 80.0;
        1.0 / ((n - 1.0) * (c1 - c2 + (n - 1.0) * 5.0 * c1 * c2 / n))
    };
    let efl = |system: &SequentialSystem| {
        ParaxialSystem::new(&system.resolve().unwrap(), lines::D)
            .unwrap()
            .efl()
            .unwrap()
    };
    assert!((efl(model.nominal()) - focal(0.01)).abs() < 1e-9);
    for sign in [-1.0, 1.0] {
        let build = model.system(&[sign * limit_nm]).unwrap();
        // Δc = 8 ΔPV / D², with D = 20 mm.
        let delta_c = sign * 8.0 * limit_nm * 1e-6 / 400.0;
        let measured = efl(&build) - efl(model.nominal());
        let predicted = focal(0.01 + delta_c) - focal(0.01);
        println!("ΔEFL {measured:.9} mm against {predicted:.9} mm");
        assert!((measured - predicted).abs() < 1e-9);
    }
}

#[test]
fn no_error_is_the_nominal_system_bit_for_bit() {
    let model = cooke(true);
    let zeros = vec![0.0; model.components()];
    assert!(model.perturbations(&zeros).unwrap().is_empty());
    let evaluation = cooke_evaluation();
    let run = MonteCarlo {
        trials: 4,
        batches: 2,
        ..MonteCarlo::new(evaluation, vec![None; 2])
    };
    let result = run.run(&model.scaled(0.0)).unwrap();
    for trial in &result.trials {
        assert_eq!(trial.outcome.as_ref().unwrap(), &result.nominal);
    }
    assert_eq!(result.nominal.adjustment_mm, 0.0);
    // The compensated nominal is the nominal itself.
    let plain = Evaluation {
        compensator: std::sync::Arc::new(NoCompensation),
        ..cooke_evaluation()
    };
    let plain = SensitivityReport::run(&model.scaled(0.0), &plain).unwrap();
    assert_eq!(plain.nominal.values, result.nominal.values);
}

#[test]
fn a_datum_surface_has_no_error_and_a_tilt_leaves_the_others_in_place() {
    let centering = json!({ "centering": { "tilt_arcmin": 3.0, "decenter_mm": 0.05, "datum_ref": "A" } });
    let model = model(&singlet(centering.clone(), centering));
    let (_, tilt) = only(&model, ToleranceKind::Tilt);
    assert_eq!(tilt.surfaces, [1]);
    assert_eq!(model.tolerances().len(), 1);
    let kinds: Vec<_> = model.findings().iter().map(|f| (f.kind, f.path.as_str())).collect();
    assert_eq!(
        kinds,
        [
            (ToleranceFindingKind::NoEffect, "surfaces[0].tolerances.centering"),
            (
                ToleranceFindingKind::DoubleCounted,
                "surfaces[1].tolerances.centering.decenter_mm"
            ),
        ]
    );
    let build = model.system(&[3.0, 0.0]).unwrap();
    let (nominal, tilted) = (model.nominal().frames().unwrap(), build.frames().unwrap());
    // Datum and image stay, and the tilted sphere's centre moves by R sin σ.
    assert_eq!(nominal[0].origin(), tilted[0].origin());
    assert_eq!(nominal[2].origin(), tilted[2].origin());
    assert_eq!(nominal[2].axis(), tilted[2].axis());
    let centre = |frame: &taffeta_core::Frame| frame.origin() + frame.axis() * -80.0;
    let moved = centre(&tilted[1]) - centre(&nominal[1]);
    let expected = -80.0 * (3.0_f64 / 60.0).to_radians().sin();
    assert!((moved.x - expected).abs() < 1e-12, "{moved:?} against {expected}");
    assert!(moved.y.abs() < 1e-12);
}

#[test]
fn centering_draws_stay_inside_the_callout() {
    let rear = json!({ "centering": { "tilt_arcmin": 3.0, "datum_ref": "A" } });
    let component = singlet(json!({}), rear);
    let per_axis = ToleranceOptions {
        centering: CenteringSampling::PerAxis(Distribution::Uniform),
        ..Default::default()
    };
    let largest = |model: &ToleranceModel| {
        let tilt = &model.tolerances()[0];
        let mut own = [0.0; 2];
        (0..512)
            .map(|index| {
                let mut u = [0.0; 2];
                Sequence::Sobol.fill_point(index, 1, &mut u);
                tilt.sample(&u, &mut own);
                own[0].hypot(own[1])
            })
            .fold(0.0, f64::max)
    };
    let disc = largest(&model(&component));
    assert!(disc <= 3.0 && disc > 2.99, "{disc}");
    let square = largest(&model_with(&component, &per_axis));
    assert!(square > 3.5 && square <= 3.0 * 2.0_f64.sqrt(), "{square}");
}

/// Two singlets. The second touches the first at a 2 mm gap, or has a frame.
fn pair(second: Value) -> ToleranceModel {
    let thickness = json!({ "to_next_mm": { "plus": 0.1, "minus": -0.05 } });
    let lens = singlet(thickness, json!({}));
    let plain = singlet(json!({}), json!({}));
    let mut l2 = json!({ "id": "L2", "component": { "path": "plain" } });
    l2.as_object_mut().unwrap().extend(second.as_object().unwrap().clone());
    let assembly: AssemblyDocument = serde_json::from_value(json!({
        "format": "taffeta.assembly/1",
        "name": "pair",
        "instances": [
            { "id": "L1", "component": { "path": "lens" }, "frame": { "decenter_mm": [0, 0, 0] } },
            l2
        ]
    }))
    .unwrap();
    let load = |reference: &ComponentRef| match reference {
        ComponentRef::Path { path } if path == "lens" => Some(lens.clone()),
        ComponentRef::Path { .. } => Some(plain.clone()),
        _ => None,
    };
    ToleranceModel::from_assembly(&assembly, &load, &presets(), &ToleranceOptions::default()).unwrap()
}

#[test]
fn the_placement_decides_what_a_thickness_moves() {
    let touching = pair(json!({
        "relations": [{ "kind": "face_contact", "to": "L1/1", "self_face": 0, "gap_mm": 2.0 }]
    }));
    let framed = pair(json!({ "frame": { "decenter_mm": [0, 0, 7.0] } }));
    for (model, second_moves) in [(&touching, true), (&framed, false)] {
        let (_, thickness) = only(model, ToleranceKind::Thickness);
        assert_eq!((thickness.minus, thickness.plus), (-0.05, 0.1));
        // An asymmetric band is sampled about its centre.
        assert!((thickness.centre() - 0.025).abs() < 1e-15);
        let build = model.system(&[0.1]).unwrap();
        let z = |system: &SequentialSystem| -> Vec<f64> {
            system.frames().unwrap().iter().map(|frame| frame.origin().z).collect()
        };
        let moved: Vec<f64> = z(&build).iter().zip(z(model.nominal())).map(|(a, b)| a - b).collect();
        let second = if second_moves { 0.1 } else { 0.0 };
        // Rows: front, rear, second lens front and rear, image.
        for (moved, expected) in moved.iter().zip([0.0, 0.1, second, second, 0.0]) {
            assert!(
                (moved - expected).abs() < 1e-12,
                "{moved} against {expected}, second moves: {second_moves}"
            );
        }
    }
}

#[test]
fn the_shipped_doublet_gives_every_callout_a_tolerance_or_a_finding() {
    let data = concat!(env!("CARGO_MANIFEST_DIR"), "/../taffeta-io/tests/data/");
    let read = |file: &str| std::fs::read_to_string(format!("{data}{file}")).unwrap();
    let assembly: AssemblyDocument = serde_json::from_str(&read("example-doublet.assembly.json")).unwrap();
    let load = |reference: &ComponentRef| match reference {
        ComponentRef::Path { path } => serde_json::from_str(&read(path)).ok(),
        _ => None,
    };
    let read_with = |mounting| {
        let options = ToleranceOptions {
            mounting,
            ..ToleranceOptions::default()
        };
        ToleranceModel::from_assembly(&assembly, &load, &presets(), &options).unwrap()
    };
    let (full, model) = (read_with(MountingErrors::Sampled), read_with(MountingErrors::Reported));
    // The assembly's own errors come after those of the parts.
    let parts = model.tolerances().len();
    assert_eq!(&full.tolerances()[..parts], model.tolerances());
    let mounting: Vec<_> = full.tolerances()[parts..]
        .iter()
        .map(|t| (t.kind, t.path.as_str()))
        .collect();
    assert_eq!(
        mounting,
        [
            (
                ToleranceKind::MountTilt,
                "instances[L1].tolerances.centering.tilt_arcmin"
            ),
            (
                ToleranceKind::CementWedge,
                "interfaces[0].tolerances.cement_wedge_arcmin"
            ),
            (
                ToleranceKind::BondThickness,
                "interfaces[0].tolerances.bond_thickness_mm"
            ),
        ]
    );
    let found: Vec<_> = full.findings().iter().map(|f| (f.kind, f.path.as_str())).collect();
    use ToleranceFindingKind::{Check, DoubleCounted, NotMapped};
    assert_eq!(
        found,
        [
            (NotMapped, "tolerances.wavefront"),
            (DoubleCounted, "instances[L2].tolerances.centering.tilt_arcmin"),
            (DoubleCounted, "instances[L2].tolerances.axial_mm"),
            (Check, "interfaces[0].tolerances.cement_wedge_arcmin"),
        ]
    );

    // Without mounting errors every one of them is a finding.
    let sampled: Vec<_> = model.tolerances().iter().map(|t| (t.kind, t.path.as_str())).collect();
    assert_eq!(
        sampled,
        [
            (ToleranceKind::Radius, "instances[L1].surfaces[1].tolerances.radius_mm"),
            (
                ToleranceKind::Tilt,
                "instances[L1].surfaces[1].tolerances.centering.tilt_arcmin"
            ),
            (
                ToleranceKind::Power,
                "instances[L2].surfaces[1].tolerances.form.power_fringes"
            ),
            (
                ToleranceKind::Irregularity,
                "instances[L2].surfaces[1].tolerances.form.irregularity_fringes"
            ),
            (
                ToleranceKind::Tilt,
                "instances[L2].surfaces[1].tolerances.centering.tilt_arcmin"
            ),
        ]
    );
    let found: Vec<_> = model.findings().iter().map(|f| (f.kind, f.path.as_str())).collect();
    assert_eq!(
        found,
        [
            (NotMapped, "instances[L1].tolerances.centering"),
            (NotMapped, "instances[L2].tolerances.centering"),
            (NotMapped, "instances[L2].tolerances.axial_mm"),
            (NotMapped, "interfaces[0].tolerances.cement_wedge_arcmin"),
            (NotMapped, "interfaces[0].tolerances.bond_thickness_mm"),
            (NotMapped, "tolerances.wavefront"),
        ]
    );
}

#[test]
fn a_radius_and_a_power_on_one_surface_are_counted_once() {
    let both = json!({
        "radius_mm": { "plus": 0.2 },
        "form": { "power_fringes": 3.0, "irregularity_fringes": 0.5, "rms_i_nm": 20.0 }
    });
    let model = model(&singlet(both, json!({})));
    let kinds: Vec<_> = model.tolerances().iter().map(|t| t.kind).collect();
    assert_eq!(kinds, [ToleranceKind::Radius, ToleranceKind::Irregularity]);
    let double: Vec<_> = model
        .findings()
        .iter()
        .filter(|f| f.kind == ToleranceFindingKind::DoubleCounted)
        .map(|f| f.path.as_str())
        .collect();
    assert_eq!(
        double,
        [
            "surfaces[0].tolerances.form.rms_i_nm",
            "surfaces[0].tolerances.form.power_fringes"
        ]
    );
    // R + ΔR, exactly.
    let build = model.system(&alone(&model, 0, &[0.2])).unwrap();
    let curvature = build.surfaces[0].surface.geometry.paraxial_curvature();
    assert!((1.0 / curvature - 100.2).abs() < 1e-10);
}

#[test]
fn callouts_that_move_no_ray_are_reported() {
    let front = json!({
        "imperfections": { "count": 3, "grade_mm": 0.16 },
        "form": { "irregularity_fringes": 0.5, "area": { "subaperture_diameter_mm": 5.0, "all_subapertures": true } },
        "centering": { "tilt_arcmin": 1.0, "datum_ref": "missing" }
    });
    let mut component = serde_json::to_value(singlet(front, json!({}))).unwrap();
    component["medium"]["tolerances"] = json!({ "stress_birefringence_nm_per_cm": 10.0, "lot_variation_n": 0.0001 });
    component["tolerances"] = json!({ "diameter_mm": { "plus": 0.0, "minus": -0.1 } });
    let model = model(&serde_json::from_value(component).unwrap());
    assert!(model.tolerances().is_empty(), "{:?}", model.tolerances());
    let found: Vec<_> = model.findings().iter().map(|f| (f.kind, f.path.as_str())).collect();
    for expected in [
        (ToleranceFindingKind::ReportOnly, "surfaces[0].tolerances.imperfections"),
        (ToleranceFindingKind::NotMapped, "surfaces[0].tolerances.form"),
        (ToleranceFindingKind::NotMapped, "surfaces[0].tolerances.centering"),
        (ToleranceFindingKind::ReportOnly, "medium.tolerances"),
        (ToleranceFindingKind::NotMapped, "medium.tolerances.lot_variation_n"),
        (ToleranceFindingKind::ReportOnly, "tolerances.diameter_mm"),
    ] {
        assert!(found.contains(&expected), "{expected:?} is not in {found:?}");
    }
    assert_eq!(found.len(), 6, "{found:?}");
}

#[test]
fn a_glass_tolerance_shifts_index_and_abbe_number() {
    let mut component = serde_json::to_value(singlet(json!({}), json!({}))).unwrap();
    component["medium"]["tolerances"] = json!({ "delta_n": 0.001, "delta_vd_pct": 0.8 });
    let model = model(&serde_json::from_value(component).unwrap());
    assert_eq!(model.tolerances().len(), 2);
    let glass = |system: &SequentialSystem| {
        let glass = &system.surfaces[0].medium_after;
        let nd = glass.n(lines::D);
        (nd, (nd - 1.0) / (glass.n(lines::F) - glass.n(lines::C)))
    };
    let (nd, vd) = glass(model.nominal());
    let (new_nd, new_vd) = glass(&model.system(&[0.001, 0.8]).unwrap());
    assert!((new_nd - nd - 0.001).abs() < 1e-12);
    assert!((new_vd / vd - 1.008).abs() < 1e-9);
}

#[test]
fn one_melt_can_serve_every_part_of_a_glass() {
    let mut lens = serde_json::to_value(singlet(json!({}), json!({}))).unwrap();
    lens["medium"]["tolerances"] = json!({ "delta_n": 0.001 });
    let lens: ComponentDocument = serde_json::from_value(lens).unwrap();
    let assembly: AssemblyDocument = serde_json::from_value(json!({
        "format": "taffeta.assembly/1",
        "name": "pair",
        "instances": [
            { "id": "L1", "component": { "ref": "lens" }, "frame": { "decenter_mm": [0, 0, 0] } },
            { "id": "L2", "component": { "ref": "lens" }, "frame": { "decenter_mm": [0, 0, 8] } }
        ]
    }))
    .unwrap();
    let load = |_: &ComponentRef| Some(lens.clone());
    let surfaces = |melt: MeltCorrelation| -> Vec<Vec<usize>> {
        let options = ToleranceOptions {
            melt,
            ..Default::default()
        };
        let model = ToleranceModel::from_assembly(&assembly, &load, &presets(), &options).unwrap();
        model.tolerances().iter().map(|t| t.surfaces.clone()).collect()
    };
    assert_eq!(surfaces(MeltCorrelation::PerElement), [vec![0], vec![2]]);
    assert_eq!(surfaces(MeltCorrelation::PerGlass), [vec![0, 2]]);
}

fn cooke_evaluation() -> Evaluation {
    Evaluation::new(
        vec![
            Metric::RmsSpot {
                field: Field::on_axis(),
                wavelengths_nm: vec![lines::D, lines::F, lines::C],
            },
            Metric::RmsWavefront {
                field: Field::angle_y(5.0),
                wavelength_nm: lines::D,
            },
        ],
        lines::D,
    )
}

fn cooke_run(trials: usize) -> MonteCarlo {
    MonteCarlo {
        trials,
        seed: 7,
        ..MonteCarlo::new(cooke_evaluation(), vec![None; 2])
    }
}

#[test]
fn a_run_depends_on_its_seed_and_not_on_its_threads() {
    let model = cooke(true);
    let run = cooke_run(32);
    let on = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| run.run(&model).unwrap())
    };
    let one = on(1);
    assert_eq!(one, on(3));
    assert_eq!(one, on(8));
    // One trial can be built again alone.
    assert_eq!(one.trials[19], run.prepare(&model).unwrap().trial(19));
    let other = MonteCarlo { seed: 8, ..run.clone() };
    assert_ne!(one.trials[19].errors, other.prepare(&model).unwrap().errors(19));
    // More trials keep the ones that were there.
    let longer = MonteCarlo { trials: 64, ..run };
    assert_eq!(one.trials[19].errors, longer.prepare(&model).unwrap().errors(19));
}

#[test]
fn every_draw_stays_inside_its_limits_and_has_its_stated_spread() {
    let model = cooke(true);
    assert!(model.dimensions() > 32);
    let run = MonteCarlo {
        trials: 4096,
        ..cooke_run(0)
    };
    let prepared = run.prepare(&model).unwrap();
    let n = model.components();
    let (mut sums, mut largest) = (vec![0.0; n], vec![0.0_f64; n]);
    for index in 0..run.trials {
        for (slot, error) in prepared.errors(index).into_iter().enumerate() {
            sums[slot] += error * error;
            largest[slot] = largest[slot].max(error.abs());
        }
    }
    let mut slot = 0;
    for tolerance in model.tolerances() {
        for expected in tolerance.std_devs() {
            let measured = (sums[slot] / run.trials as f64).sqrt();
            assert!((measured / expected - 1.0).abs() < 0.06, "{}", tolerance.path);
            assert!(largest[slot] <= tolerance.plus * (1.0 + 1e-12), "{}", tolerance.path);
            slot += 1;
        }
    }
}

#[test]
fn past_32_dimensions_the_strongest_tolerances_take_the_sobol_points() {
    let model = cooke(true);
    let result = cooke_run(8).run(&model).unwrap();
    assert!(result.sobol_dimensions <= 32 && result.sobol_dimensions >= 31);
    assert_eq!(result.sobol_dimensions + result.pseudo_dimensions, model.dimensions());
    let few = cooke(false);
    let result = cooke_run(8).run(&few).unwrap();
    assert_eq!(
        (result.sobol_dimensions, result.pseudo_dimensions),
        (few.dimensions(), 0)
    );
}

#[test]
fn the_sensitivity_matches_a_finite_difference() {
    let model = cooke(true).scaled(0.01);
    let evaluation = Evaluation::new(
        vec![Metric::FocalLength {
            wavelength_nm: lines::D,
        }],
        lines::D,
    );
    let report = SensitivityReport::run(&model, &evaluation).unwrap();
    let (index, tolerance) = model
        .tolerances()
        .iter()
        .enumerate()
        .find(|(_, t)| t.kind == ToleranceKind::Power)
        .unwrap();
    let efl = |error: f64| {
        let build = model.system(&alone(&model, index, &[error])).unwrap();
        ParaxialSystem::new(&build.resolve().unwrap(), lines::D)
            .unwrap()
            .efl()
            .unwrap()
    };
    let step = tolerance.plus * 0.5;
    let slope = (efl(step) - efl(-step)) / (2.0 * step);
    let entry = report.entries.iter().find(|entry| entry.tolerance == index).unwrap();
    let change = entry.at_plus.as_ref().unwrap().values[0] - report.nominal.values[0];
    assert!((change / (slope * tolerance.plus) - 1.0).abs() < 1e-4);
}

/// Changes of focal length, axial spot and 5° spot in mm that Optiland gives for
/// the same triplet, rays and clear apertures, each error alone at its upper
/// limit: kind, component, row, changes. Power uses the same curvature change,
/// `8 ΔPV / D²`; Optiland's own fringe tolerance takes the exact axial sag.
const OPTILAND: [(ToleranceKind, usize, usize, [f64; 3]); 12] = [
    (
        ToleranceKind::Thickness,
        0,
        0,
        [1.211431178e-02, -3.219251967e-03, -3.344010139e-03],
    ),
    (
        ToleranceKind::Power,
        0,
        0,
        [-5.449429548e-02, 4.704356700e-03, 4.718508902e-03],
    ),
    (
        ToleranceKind::Irregularity,
        0,
        0,
        [0.0, -7.645071862e-06, 3.317228792e-05],
    ),
    (
        ToleranceKind::Irregularity,
        1,
        0,
        [0.0, 8.086928077e-06, 7.769508361e-06],
    ),
    (ToleranceKind::Tilt, 0, 0, [0.0, 1.648998399e-06, 1.283863008e-06]),
    (ToleranceKind::Tilt, 1, 0, [0.0, 4.725639990e-07, -9.132209181e-05]),
    (
        ToleranceKind::Index,
        0,
        0,
        [-4.701744840e-02, 3.884008698e-03, 3.917561778e-03],
    ),
    (
        ToleranceKind::Thickness,
        0,
        2,
        [4.313505306e-02, -1.402812993e-03, -1.377652927e-03],
    ),
    (
        ToleranceKind::Power,
        0,
        2,
        [-4.448125267e-02, 3.512384622e-03, 3.573441761e-03],
    ),
    (ToleranceKind::Tilt, 0, 2, [0.0, 1.312016678e-05, 1.659016598e-05]),
    (ToleranceKind::Tilt, 1, 2, [0.0, 4.930423125e-06, 3.393441822e-04]),
    (
        ToleranceKind::Index,
        0,
        2,
        [7.007544034e-02, -4.949723429e-03, -4.987301777e-03],
    ),
];

#[test]
fn single_errors_change_the_triplet_as_optiland_says() {
    let model = cooke(true);
    let spot = |field| Metric::RmsSpot {
        field,
        wavelengths_nm: vec![lines::D],
    };
    let metrics = vec![
        Metric::FocalLength {
            wavelength_nm: lines::D,
        },
        spot(Field::on_axis()),
        spot(Field::angle_y(5.0)),
    ];
    let evaluation = Evaluation::new(metrics, lines::D).with_compensator(NoCompensation);
    let report = SensitivityReport::run(&model, &evaluation).unwrap();
    let close = |ours: f64, theirs: f64| (ours - theirs).abs() < 1e-11;
    for (ours, theirs) in
        report
            .nominal
            .values
            .iter()
            .zip([50.00138590456503, 0.023392193428445677, 0.024234695446659214])
    {
        assert!(close(*ours, theirs), "{ours} against {theirs}");
    }
    for (kind, component, row, expected) in OPTILAND {
        let entry = report
            .entries
            .iter()
            .find(|entry| {
                let tolerance = &model.tolerances()[entry.tolerance];
                tolerance.kind == kind && tolerance.surfaces[0] == row && entry.component == component
            })
            .unwrap();
        let values = &entry.at_plus.as_ref().unwrap().values;
        for ((value, nominal), expected) in values.iter().zip(&report.nominal.values).zip(expected) {
            let change = value - nominal;
            assert!(
                close(change, expected),
                "{kind:?} {component} on row {row}: {change:e} against {expected:e}"
            );
        }
    }
}

#[test]
fn small_tolerances_add_up_as_the_sensitivities_predict() {
    let model = cooke(true).scaled(0.1);
    let report = SensitivityReport::run(&model, &cooke_evaluation()).unwrap();
    let result = cooke_run(512).run(&model).unwrap();
    let rss = report.rss(1);
    let summary = &result.metrics[1];
    println!(
        "RMS wavefront at 10 %: Monte Carlo {:.6} ± {:.6}, RSS {:.6} ± {:.6} waves",
        summary.mean, summary.std_dev, rss.mean, rss.std_dev
    );
    assert!((summary.std_dev / rss.std_dev - 1.0).abs() < 0.1);
    assert!((summary.mean - rss.mean).abs() < 0.1 * rss.std_dev);
}

#[test]
fn the_paraxial_compensator_follows_the_focus() {
    let model = model(&singlet(json!({ "radius_mm": { "plus": 1.0 } }), json!({})));
    let nominal = model.nominal();
    let compensator = BackFocus::Paraxial {
        wavelength_nm: lines::D,
    };
    let bfl = |system: &SequentialSystem| {
        ParaxialSystem::new(&system.resolve().unwrap(), lines::D)
            .unwrap()
            .bfl()
            .unwrap()
    };
    let build = model.system(&[1.0]).unwrap();
    let expected = bfl(&build) - bfl(nominal);
    let (adjusted, shift) = compensator.compensate(nominal, build, &MetricRays::default()).unwrap();
    assert!((shift - expected).abs() < 1e-10 && expected > 0.1, "{shift} {expected}");
    assert!((adjusted.surfaces[1].thickness_mm - bfl(&adjusted)).abs() < 1e-9);
}

#[test]
fn the_best_focus_search_beats_every_position_of_a_fine_scan() {
    let model = model(&singlet(json!({ "radius_mm": { "plus": 1.0 } }), json!({})));
    let rays = MetricRays::default();
    let spot = Metric::RmsSpot {
        field: Field::on_axis(),
        wavelengths_nm: vec![lines::D],
    };
    let mtf = Metric::Mtf {
        field: Field::on_axis(),
        wavelength_nm: lines::D,
        frequency_cpmm: 5.0,
        direction: MtfDirection::Lowest,
    };
    let value = |system: &SequentialSystem, metric: &Metric| {
        let evaluation = Evaluation::new(vec![metric.clone()], lines::D).with_compensator(NoCompensation);
        evaluation.measure(system).unwrap().values[0]
    };
    for metric in [spot, mtf] {
        let compensator = BackFocus::Best {
            metric: metric.clone(),
            range_mm: 0.05,
        };
        let build = model.system(&[1.0]).unwrap();
        let (best, _) = compensator.compensate(model.nominal(), build, &rays).unwrap();
        let found = value(&best, &metric);
        let sign = if metric.larger_is_better() { -1.0 } else { 1.0 };
        for step in -40..=40 {
            let mut other = best.clone();
            other.surfaces[1].thickness_mm += f64::from(step) * 0.005;
            let there = value(&other, &metric);
            assert!(
                sign * found <= sign * there + 1e-6,
                "{metric:?}: {found} against {there}"
            );
        }
    }
}

#[test]
fn the_cooke_yield_carries_an_interval() {
    let model = cooke(true);
    let mut run = cooke_run(256);
    // A spot of 22 µm on axis, and 0.67 waves RMS at 5°, both at the paraxial focus.
    let (spot, wavefront) = (0.022, 0.67);
    run.requirements = vec![Some(Requirement::AtMost(spot)), Some(Requirement::AtMost(wavefront))];
    let result = run.run(&model).unwrap();
    let share = result.yielded.share;
    println!("nominal {:?}", result.nominal);
    for metric in &result.metrics {
        println!("{metric:?}");
    }
    println!("joint {:?}, failed {}", result.yielded, result.failed);
    assert_eq!(result.failed, 0);
    assert!(share.low < share.value && share.value < share.high);
    assert!(share.high - share.low < 0.15);
    let counted = result
        .trials
        .iter()
        .filter(|trial| {
            let values = &trial.outcome.as_ref().unwrap().values;
            values[0] <= spot && values[1] <= wavefront
        })
        .count();
    assert_eq!(share.value, counted as f64 / 256.0);
    for metric in &result.metrics {
        for (_, interval) in &metric.percentiles {
            assert!(interval.low <= interval.value && interval.value <= interval.high);
        }
    }
}

#[test]
fn settings_that_cannot_run_are_refused() {
    let model = cooke(false);
    for broken in [
        MonteCarlo {
            trials: 33,
            ..cooke_run(0)
        },
        MonteCarlo {
            batches: 1,
            ..cooke_run(32)
        },
        MonteCarlo {
            requirements: Vec::new(),
            ..cooke_run(32)
        },
        MonteCarlo {
            confidence: 1.0,
            ..cooke_run(32)
        },
        cooke_run(0),
    ] {
        assert!(broken.run(&model).is_err());
    }
    let crossing = singlet(json!({ "radius_mm": { "plus": 1.0, "minus": -120.0 } }), json!({}));
    assert!(ToleranceModel::from_component(&crossing, &presets(), &ToleranceOptions::default()).is_err());
}

/// A singlet whose front has the given curvature radius, conic constant and
/// semi-diameter, with a power callout, read by the given rule.
fn powered(radius_mm: f64, conic: f64, semi_mm: f64, form: Value, power: PowerRule) -> ToleranceModel {
    let mut document = serde_json::to_value(singlet(json!({ "form": form }), json!({}))).unwrap();
    document["surfaces"][0]["geometry"]["radius_mm"] = json!(radius_mm);
    document["surfaces"][0]["geometry"]["conic"] = json!(conic);
    document["surfaces"][0]["aperture"]["outer"]["radius_mm"] = json!(semi_mm);
    let options = ToleranceOptions {
        power,
        ..Default::default()
    };
    model_with(&serde_json::from_value(document).unwrap(), &options)
}

/// The curvature change the front surface gets at the limit of its power callout.
fn curvature_change(model: &ToleranceModel) -> f64 {
    let (index, tolerance) = only(model, ToleranceKind::Power);
    let build = model.system(&alone(model, index, &[tolerance.plus])).unwrap();
    let curvature = |system: &SequentialSystem| system.surfaces[0].surface.geometry.paraxial_curvature();
    curvature(&build) - curvature(model.nominal())
}

#[test]
fn normal_power_has_the_stated_height_on_an_exact_sphere() {
    let pv_nm = 819.0;
    println!("  R mm   D mm    w      parabola/normal  axial/normal  exact PV nm (normal, parabola)");
    for (radius, semi) in [(1e6, 10.0), (100.0, 10.0), (16.4, 6.0), (10.0, 8.0), (10.0, 9.5)] {
        let form = json!({ "power_nm": pv_nm });
        let normal = curvature_change(&powered(radius, 0.0, semi, form.clone(), PowerRule::SurfaceNormal));
        let parabola = curvature_change(&powered(radius, 0.0, semi, form, PowerRule::Parabolic));
        let sine: f64 = semi / radius;
        let w = (1.0 - sine * sine).sqrt();
        let diameter = 2.0 * semi;
        // The candidate rule of the plan's T8.
        let candidate = 4.0 * pv_nm * 1e-6 * (1.0 + w) / (diameter * diameter);
        assert!(
            (normal / candidate - 1.0).abs() < 1e-7,
            "{radius}: {normal} vs {candidate}"
        );
        // Independent of any derivative: the distance from a rim point of the old
        // sphere, along its normal, to the new sphere touching it at the vertex.
        let exact_nm = |change: f64| {
            let shift = 1.0 / (1.0 / radius + change) - radius;
            // −e·cos θ + √(R'² − e² sin² θ) − R, rearranged to keep its digits.
            let (new, side) = (radius + shift, shift * sine);
            let root = (new * new - side * side).sqrt() * radius.signum();
            (shift * (1.0 - w) - side * side / (root + new)).abs() * 1e6
        };
        println!(
            "{radius:>8} {diameter:>5} {w:.4}   {:.4}           {:.4}        {:.4}, {:.4}",
            parabola / normal,
            1.0 / w,
            exact_nm(normal),
            exact_nm(parabola),
        );
        if radius.abs() < 1e5 {
            assert!(
                (exact_nm(normal) / pv_nm - 1.0).abs() < 1e-3,
                "{radius}: {}",
                exact_nm(normal)
            );
        }
        assert!((parabola / normal - 2.0 / (1.0 + w)).abs() < 1e-6);
    }
}

#[test]
fn normal_power_on_a_conic_follows_its_own_slope() {
    let (radius, semi): (f64, f64) = (20.0, 8.0);
    for conic in [-2.0, -1.0, -0.5, 0.0, 0.5] {
        let form = json!({ "power_nm": 500.0 });
        let change = curvature_change(&powered(radius, conic, semi, form, PowerRule::SurfaceNormal));
        // ∂z/∂c·cos θ for a conic, by hand.
        let s2 = (semi / radius).powi(2);
        let v = (1.0 - (1.0 + conic) * s2).sqrt();
        let expected = 500e-6 * (1.0 + v) * (v * v + s2).sqrt() / (semi * semi);
        let sphere = 500e-6 * (1.0 + (1.0 - s2).sqrt()) / (semi * semi);
        println!(
            "k {conic:>4}: own/sphere rule {:.4}, own/parabola {:.4}",
            expected / sphere,
            expected * semi * semi / 1e-3
        );
        assert!(
            (change / expected - 1.0).abs() < 1e-7,
            "{conic}: {change} vs {expected}"
        );
    }
}

#[test]
fn normal_power_shares_out_the_stated_rms() {
    for (radius, semi) in [(1e6, 10.0), (16.4, 6.0), (10.0, 9.0)] {
        let change = curvature_change(&powered(
            radius,
            0.0,
            semi,
            json!({ "rms_t_nm": 50.0, "rms_i_nm": 30.0 }),
            PowerRule::SurfaceNormal,
        ));
        // Midpoints in ρ², on another grid than the model's.
        let (steps, mut sum, mut square) = (4000, 0.0, 0.0);
        for step in 0..steps {
            let r2 = semi * semi * (f64::from(step) + 0.5) / f64::from(steps);
            let height = change * 1e6 * r2 / (1.0 + (1.0 - r2 / (radius * radius)).sqrt());
            (sum, square) = (sum + height, square + height * height);
        }
        let n = f64::from(steps);
        let rms = (square / n - (sum / n).powi(2)).sqrt();
        println!("R {radius}: RMS {rms:.5} nm");
        // √(50² − 30²): the rest of the total is power.
        assert!((rms / 40.0 - 1.0).abs() < 1e-3, "{radius}: {rms}");
    }
}

/// How the Cooke results move between the two rules.
#[test]
fn the_power_rule_moves_the_cooke_results_a_little() {
    // Without irregularity there are fewer than 33 dimensions, so both models
    // take the same draws and every trial is a pair.
    let of = |power| {
        cooke_with(
            false,
            &ToleranceOptions {
                power,
                ..Default::default()
            },
        )
    };
    let (parabolic, normal) = (of(PowerRule::Parabolic), of(PowerRule::SurfaceNormal));
    assert!(parabolic.dimensions() <= 32, "{}", parabolic.dimensions());
    let mut widest: f64 = 0.0;
    for (index, tolerance) in parabolic.tolerances().iter().enumerate() {
        if tolerance.kind != ToleranceKind::Power {
            continue;
        }
        let row = tolerance.surfaces[0];
        let nominal = &parabolic.nominal().surfaces[row].surface;
        let curvature = nominal.geometry.paraxial_curvature();
        let change = |model: &ToleranceModel| {
            let build = model.system(&alone(model, index, &[tolerance.plus])).unwrap();
            build.surfaces[row].surface.geometry.paraxial_curvature() - curvature
        };
        let ratio = change(&parabolic) / change(&normal);
        let semi = nominal.aperture.as_ref().map(Aperture::max_radial_extent).unwrap();
        let w = (1.0 - (semi * curvature).powi(2)).sqrt();
        println!(
            "row {row}: R {:.3}, D {:.3}, ratio {ratio:.4}",
            1.0 / curvature,
            2.0 * semi
        );
        assert!((ratio - 2.0 / (1.0 + w)).abs() < 1e-6, "row {row}: {ratio}");
        widest = widest.max(ratio);
    }
    assert!(widest > 1.03 && widest < 1.04, "{widest}");
    let [a, b] = [&parabolic, &normal].map(|model| cooke_run(256).run(model).unwrap());
    for (metric, (a, b)) in a.metrics.iter().zip(&b.metrics).enumerate() {
        println!(
            "metric {metric}: sd {:.6} parabolic, {:.6} normal; ratio {:.4}",
            a.std_dev,
            b.std_dev,
            b.std_dev / a.std_dev
        );
        // Smaller curvature errors: a slightly smaller spread, never a larger one.
        assert!(b.std_dev < a.std_dev && b.std_dev > 0.95 * a.std_dev);
    }
}

/// The headline Cooke yield under both rules: 39 dimensions, best axial focus.
#[test]
#[ignore = "about a minute in release"]
fn bench_power_rule_cooke_yield() {
    let wavefront = |field| Metric::RmsWavefront {
        field,
        wavelength_nm: lines::D,
    };
    let evaluation = Evaluation::new(
        vec![wavefront(Field::on_axis()), wavefront(Field::angle_y(5.0))],
        lines::D,
    )
    .with_compensator(BackFocus::best(wavefront(Field::on_axis())));
    for seed in [1, 2] {
        for power in [PowerRule::Parabolic, PowerRule::SurfaceNormal] {
            let options = ToleranceOptions {
                power,
                ..Default::default()
            };
            let run = MonteCarlo {
                trials: 8192,
                seed,
                ..MonteCarlo::new(
                    evaluation.clone(),
                    vec![Some(Requirement::AtMost(0.15)), Some(Requirement::AtMost(0.26))],
                )
            };
            let result = run.run(&cooke_with(true, &options)).unwrap();
            let sd: Vec<f64> = result.metrics.iter().map(|metric| metric.std_dev).collect();
            println!(
                "POWER_RULE_BENCH seed {seed} {power:?}: yield {:.4} se {:.4}, sd {sd:.5?}",
                result.yielded.share.value, result.yielded.standard_error
            );
        }
    }
}
