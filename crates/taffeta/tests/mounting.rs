//! Mounting errors: whole parts, cells and cemented joints that sit wrongly.
//!
//! The reference for a moved part is the same assembly with that part's frame
//! changed in the document. The reference for the document is Optiland, through
//! `docs/optiland_mounting_oracle.py`.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use serde_json::{Value, json};
use taffeta::tolerance::{
    BackFocus, BudgetRule, BudgetStatus, CenteringSampling, Compensator, Design, Distribution, Evaluation,
    InverseTolerancing, Metric, MonteCarlo, MountingErrors, Requirement, SensitivityReport, Tolerance,
    ToleranceFindingKind, ToleranceKind, ToleranceModel, ToleranceOptions,
};
use taffeta_core::Frame;
use taffeta_core::types::{Ray, Vec3, lines};
use taffeta_io::document::AssemblyDocument;
use taffeta_materials::presets::presets;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{Field, SequentialSystem, trace};

const PLACE: &str = "tolerances";

/// A part of an index that is the same at every wavelength. A radius of zero
/// is a plane.
fn lens(name: &str, radii: [f64; 2], thickness: f64, nd: f64) -> Value {
    let glass = json!({ "inline": { "name": format!("G{nd}"), "nd": nd } });
    let face = |radius: f64| {
        let shape = if radius == 0.0 {
            json!({ "type": "plane" })
        } else {
            json!({ "type": "conic", "radius_mm": radius, "conic": 0.0 })
        };
        json!({
            "geometry": shape,
            "interaction": { "type": "refractive" },
            "aperture": { "outer": { "type": "circle", "radius_mm": 12.0 } }
        })
    };
    let (mut front, rear) = (face(radii[0]), face(radii[1]));
    front["to_next_mm"] = json!(thickness);
    front["medium_after"] = glass.clone();
    json!({ "inline": {
        "format": "taffeta.component/1", "kind": "stack", "name": name, "medium": glass, "surfaces": [front, rear]
    }})
}

fn on(to: &str, gap: Option<f64>) -> Value {
    let mut relation = json!({ "kind": "face_contact", "to": to, "self_face": 0 });
    if let Some(gap) = gap {
        relation["gap_mm"] = json!(gap);
    }
    json!([relation])
}

fn at(z: f64) -> Value {
    json!({ "decenter_mm": [0.0, 0.0, z] })
}

/// Three air-spaced lenses, each placed on the one before.
fn triplet() -> Value {
    json!({
        "format": "taffeta.assembly/1",
        "name": "triplet",
        "datums": { "M": { "kind": "mechanical_axis" } },
        "image": { "frame": at(18.390_91 + 43.592_8) },
        "instances": [
            { "id": "A", "component": lens("a", [30.0189, -63.0945], 4.0, 1.62041), "frame": at(0.0) },
            { "id": "B", "component": lens("b", [-18.2466, 31.338], 4.0, 1.62004), "relations": on("A/1", Some(4.21698)) },
            { "id": "C", "component": lens("c", [623.507, -16.4225], 4.0, 1.62041), "relations": on("B/1", Some(2.17393)) }
        ]
    })
}

/// Two lenses with a cement layer of 5 µm between them.
fn doublet() -> Value {
    json!({
        "format": "taffeta.assembly/1",
        "name": "doublet",
        "datums": { "M": { "kind": "mechanical_axis" } },
        "image": { "frame": at(9.505 + 95.0) },
        "instances": [
            { "id": "A", "component": lens("a", [61.0, -44.0], 7.0, 1.5168), "frame": at(0.0) },
            { "id": "B", "component": lens("b", [-44.0, -130.0], 2.5, 1.6727), "relations": on("A/1", None) }
        ],
        "interfaces": [{
            "between": ["A/1", "B/0"], "kind": "cemented", "cement": { "inline": { "name": "cement", "nd": 1.56 } },
            "bond_thickness_mm": 0.005
        }]
    })
}

fn document(value: &Value) -> AssemblyDocument {
    serde_json::from_value(value.clone()).unwrap()
}

fn try_model(value: &Value, options: &ToleranceOptions) -> taffeta::Result<ToleranceModel> {
    ToleranceModel::from_assembly(&document(value), &|_| None, &presets(), options)
}

fn model(value: &Value) -> ToleranceModel {
    try_model(value, &ToleranceOptions::default()).unwrap()
}

fn centering(tilt: f64, decenter: f64) -> Value {
    json!({ "tilt_arcmin": tilt, "decenter_mm": decenter, "datum_ref": "M" })
}

/// Every mounting tolerance an instance or a group can state.
fn everything() -> Value {
    json!({ "centering": centering(5.0, 0.2), "axial_mm": { "plus": 0.2 }, "roll_arcmin": 60.0 })
}

/// An error list with the tolerances at these paths set.
fn errors(model: &ToleranceModel, set: &[(&str, &[f64])]) -> Vec<f64> {
    let mut errors = vec![0.0; model.components()];
    for (path, own) in set {
        let index = model
            .tolerances()
            .iter()
            .position(|t| t.path == *path)
            .unwrap_or_else(|| panic!("no tolerance {path}: {:?}", model.findings()));
        let first: usize = model.tolerances()[..index].iter().map(Tolerance::components).sum();
        errors[first..first + own.len()].copy_from_slice(own);
    }
    errors
}

/// The image point and direction of a ray that is given at root height `z`,
/// for a system whose first vertex is at root height `first_vertex`.
fn image_of(system: &SequentialSystem, first_vertex: f64, point: [f64; 3], (l, m): (f64, f64)) -> [f64; 4] {
    let direction = Vec3::new(l, m, (1.0 - l * l - m * m).sqrt());
    let start = Vec3::new(point[0], point[1], point[2] - first_vertex) - direction * 10.0;
    let ray = Ray::new(start, direction, lines::D, 1.0).unwrap();
    let traced = trace::trace(&system.resolve().unwrap(), &ray).unwrap();
    assert!(traced.blocked.is_none(), "{:?}", traced.blocked);
    let last = traced.records.last().unwrap();
    [last.local.x, last.local.y, last.direction.x, last.direction.y]
}

const RAYS: [([f64; 3], (f64, f64)); 4] = [
    ([0.0, 0.0, 0.0], (0.0, 0.0)),
    ([3.0, 2.0, 0.0], (0.0, 0.0)),
    ([-2.5, 4.0, 0.0], (0.03, -0.05)),
    ([1.0, -3.5, 0.0], (-0.06, 0.04)),
];

fn assert_rays(got: [f64; 4], want: [f64; 4], tolerance: f64, what: &str) {
    for (got, want) in got.iter().zip(want) {
        assert!((got - want).abs() < tolerance, "{what}: {got:e} for {want:e}");
    }
}

/// Decenter and slide of a datum, then its lean about itself, as a frame. The
/// lean is written as one turn about the axis at right angles to it, which is
/// not how the engine builds it.
fn placed(datum: &Frame, decenter: [f64; 2], slide: Vec3, tilt_arcmin: [f64; 2]) -> Frame {
    let [a, b] = tilt_arcmin;
    let angle = (a.hypot(b) / 60.0).to_radians();
    let moved = datum.to_global_point(Vec3::new(decenter[0], decenter[1], 0.0)) + slide;
    let there = Frame::from_tilts_deg(moved, 0.0, 0.0, 0.0).unwrap();
    let axis = Vec3::new(angle.sin() * a / a.hypot(b), angle.sin() * b / a.hypot(b), angle.cos());
    let lean = Frame::looking_along(Vec3::zeros(), if angle == 0.0 { Vec3::z() } else { axis }).unwrap();
    let axes = Frame::translation(-datum.origin()).unwrap().then(datum);
    there.then(&axes).then(&lean)
}

/// The frame as Format 1 writes one.
fn written(frame: &Frame) -> Value {
    let place = taffeta_core::CoordinateBreak::from_frame(frame);
    json!({ "decenter_mm": place.decenter_mm.as_slice(), "tilt_deg": place.tilt_deg.as_slice() })
}

/// The document without tolerances, with each instance at a frame of its own.
fn rebuilt(value: &Value, frames: &[Frame]) -> (SequentialSystem, f64) {
    let mut value = value.clone();
    for (instance, frame) in value["instances"].as_array_mut().unwrap().iter_mut().zip(frames) {
        let instance = instance.as_object_mut().unwrap();
        instance.remove("relations");
        instance.remove("tolerances");
        instance.insert("frame".into(), written(frame));
    }
    value.as_object_mut().unwrap().remove("groups");
    let model = try_model(&value, &ToleranceOptions::default()).unwrap();
    (model.nominal().clone(), frames[0].origin().z)
}

fn shift(z: f64) -> Frame {
    Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap()
}

/// Traces four rays through a build and through the rebuilt document.
///
/// The two differ in how their lean turns about the axis: a lean by two tilts
/// has a tiny twist that one turn does not have. No round part can show it.
fn compare(build: &SequentialSystem, (reference, first_vertex): &(SequentialSystem, f64), tolerance: f64, what: &str) {
    for (point, direction) in RAYS {
        let got = image_of(build, 0.0, point, direction);
        assert_rays(
            got,
            image_of(reference, *first_vertex, point, direction),
            tolerance,
            what,
        );
    }
}

#[test]
fn a_moved_part_equals_the_document_with_that_part_moved() {
    let mut value = triplet();
    for (index, pivot) in [2.0, 0.0, -3.0].into_iter().enumerate() {
        value["instances"][index][PLACE] = everything();
        value["instances"][index][PLACE]["pivot_mm"] = json!(pivot);
    }
    let model = model(&value);
    let nominal = [0.0, 8.216_98, 14.390_91];
    let (tilt, decenter, slide) = ([4.0, -2.5], [0.12, -0.07], 0.15);
    for (part, id) in ["A", "B", "C"].into_iter().enumerate() {
        let path = |name: &str| format!("instances[{id}].tolerances.{name}");
        let (lean, across, along) = (
            path("centering.tilt_arcmin"),
            path("centering.decenter_mm"),
            path("axial_mm"),
        );
        let pivot = [2.0, 0.0, -3.0][part];
        let build = |set: &[(&str, &[f64])]| model.system(&errors(&model, set)).unwrap();
        // Parts behind the moved one stand on it, so they slide along.
        let moved = |tilt, decenter, slide: f64| -> Vec<Frame> {
            (0..3)
                .map(|other| match other {
                    _ if other < part => shift(nominal[other]),
                    _ if other > part => shift(nominal[other] + slide),
                    _ => placed(
                        &shift(nominal[part] + pivot),
                        decenter,
                        Vec3::new(0.0, 0.0, slide),
                        tilt,
                    )
                    .then(&shift(-pivot)),
                })
                .collect()
        };
        let all = build(&[(&lean, &tilt), (&across, &decenter), (&along, &[slide])]);
        compare(&all, &rebuilt(&value, &moved(tilt, decenter, slide)), 1e-11, id);
        let tilted = build(&[(&lean, &tilt)]);
        compare(&tilted, &rebuilt(&value, &moved(tilt, [0.0; 2], 0.0)), 1e-11, id);
        let slid = build(&[(&along, &[slide])]);
        compare(&slid, &rebuilt(&value, &moved([0.0; 2], [0.0; 2], slide)), 1e-11, id);
        // A slide alone stays a change of gaps, which the first-order model sees.
        assert!(slid.surfaces.iter().all(|s| s.local_break.is_none()));
    }
}

#[test]
fn optiland_traces_the_same_rays_through_a_mounted_triplet_and_doublet() {
    let mut value = triplet();
    value["instances"][0][PLACE] = everything();
    value["instances"][0][PLACE]["pivot_mm"] = json!(2.0);
    value["instances"][1][PLACE] = everything();
    value["instances"][2][PLACE] = everything();
    value["groups"] =
        json!([{ "id": "cell", "members": ["A", "B", "C"], "frame": at(8.0), "tolerances": everything() }]);
    let mounted = model(&value);
    let build = mounted
        .system(&errors(
            &mounted,
            &[
                ("instances[A].tolerances.centering.tilt_arcmin", &[1.2, -0.7]),
                ("instances[A].tolerances.centering.decenter_mm", &[0.03, -0.02]),
                ("instances[A].tolerances.axial_mm", &[0.05]),
                ("instances[B].tolerances.centering.tilt_arcmin", &[-2.0, 1.0]),
                ("instances[B].tolerances.centering.decenter_mm", &[-0.01, 0.04]),
                ("instances[B].tolerances.axial_mm", &[-0.03]),
                ("instances[C].tolerances.centering.tilt_arcmin", &[0.5, 1.5]),
                ("instances[C].tolerances.centering.decenter_mm", &[0.02, 0.01]),
                ("groups[cell].tolerances.centering.tilt_arcmin", &[3.0, -2.0]),
                ("groups[cell].tolerances.centering.decenter_mm", &[0.05, 0.02]),
                ("groups[cell].tolerances.axial_mm", &[0.1]),
            ],
        ))
        .unwrap();
    // `docs/optiland_mounting_oracle.py`, TRIPLET.
    let optiland = [
        [
            1.560_444_354_100_9e-1,
            -8.153_041_382_067_3e-2,
            3.030_006_698_472_1e-3,
            -1.404_021_894_034_4e-3,
        ],
        [
            1.808_527_079_862_1e-1,
            -6.799_891_268_950_3e-2,
            -5.721_410_252_703_2e-2,
            -4.162_065_444_949_4e-2,
        ],
        [
            1.636_104_278_586_3,
            -2.547_053_023_028_5,
            7.627_386_882_279_7e-2,
            -1.200_920_770_229_3e-1,
        ],
        [
            -2.809_007_261_879_6,
            1.868_878_498_091_9,
            -6.287_407_963_874_1e-2,
            9.925_380_489_927_8e-2,
        ],
    ];
    for ((point, direction), want) in RAYS.into_iter().zip(optiland) {
        assert_rays(image_of(&build, 0.0, point, direction), want, 1e-9, "triplet");
    }

    let mut value = doublet();
    value["instances"][0][PLACE] = everything();
    value["instances"][1][PLACE] = json!({ "centering": { "decenter_mm": 0.2, "datum_ref": "M" } });
    value["interfaces"][0][PLACE] = json!({ "cement_wedge_arcmin": 3.0, "bond_thickness_mm": { "plus": 0.003 } });
    let cemented = model(&value);
    let build = cemented
        .system(&errors(
            &cemented,
            &[
                ("instances[A].tolerances.centering.tilt_arcmin", &[1.0, -2.0]),
                ("instances[A].tolerances.centering.decenter_mm", &[0.03, 0.01]),
                ("instances[A].tolerances.axial_mm", &[0.04]),
                ("instances[B].tolerances.centering.decenter_mm", &[0.02, -0.01]),
                ("interfaces[0].tolerances.cement_wedge_arcmin", &[2.0, -1.0]),
                ("interfaces[0].tolerances.bond_thickness_mm", &[0.002]),
            ],
        ))
        .unwrap();
    // The same script, DOUBLET.
    let optiland = [
        [
            6.047_006_074_522_5e-3,
            1.977_694_489_112_4e-2,
            3.838_050_525_378_3e-5,
            2.241_021_697_430_6e-4,
        ],
        [
            1.655_977_962_221_8e-2,
            2.684_820_144_703_1e-2,
            -2.996_677_673_122_6e-2,
            -1.977_934_000_078_1e-2,
        ],
        [
            3.005_494_691_711_1,
            -4.979_537_474_919_1,
            5.447_870_991_913_6e-2,
            -8.884_698_964_696_9e-2,
        ],
        [
            -5.998_967_820_424_8,
            4.025_934_251_832_1,
            -6.895_092_747_580_2e-2,
            7.455_834_641_233_8e-2,
        ],
    ];
    for ((point, direction), want) in RAYS.into_iter().zip(optiland) {
        assert_rays(image_of(&build, 0.0, point, direction), want, 1e-9, "doublet");
    }
}

#[test]
fn a_group_of_one_is_that_part_and_a_tilted_group_is_its_tilted_members() {
    let mut single = triplet();
    single["instances"][1][PLACE] = everything();
    let mut grouped = triplet();
    grouped["groups"] = json!([{ "id": "cell", "members": ["B"], "tolerances": everything() }]);
    let set = |owner: &str| {
        [
            (format!("{owner}.tolerances.centering.tilt_arcmin"), vec![4.0, -2.5]),
            (format!("{owner}.tolerances.centering.decenter_mm"), vec![0.12, -0.07]),
            (format!("{owner}.tolerances.axial_mm"), vec![0.15]),
        ]
    };
    let system = |value: &Value, owner: &str| {
        let model = model(value);
        let set = set(owner);
        let set: Vec<(&str, &[f64])> = set.iter().map(|(path, own)| (path.as_str(), own.as_slice())).collect();
        model.system(&errors(&model, &set)).unwrap()
    };
    let (part, cell) = (system(&single, "instances[B]"), system(&grouped, "groups[cell]"));
    assert_eq!(part.frames().unwrap(), cell.frames().unwrap());

    // The whole triplet about a point 40 mm behind it, against three parts
    // that each take the same tilt and the shift their own datum then has.
    let pivot = 40.0;
    let mut grouped = triplet();
    grouped["groups"] =
        json!([{ "id": "cell", "members": ["A", "B", "C"], "frame": at(pivot), "tolerances": everything() }]);
    let grouped = model(&grouped);
    let tilt = [3.0, -4.0];
    let cell = grouped
        .system(&errors(
            &grouped,
            &[("groups[cell].tolerances.centering.tilt_arcmin", &tilt)],
        ))
        .unwrap();
    let mut single = triplet();
    let nominal = [0.0, 8.216_98, 14.390_91];
    for (instance, z) in nominal.into_iter().enumerate() {
        // Own frames, so that one part's slide does not carry the next.
        single["instances"][instance]
            .as_object_mut()
            .unwrap()
            .remove("relations");
        single["instances"][instance]["frame"] = at(z);
        single["instances"][instance][PLACE] = everything();
        single["instances"][instance][PLACE]["centering"]["decenter_mm"] = json!(1.0);
    }
    let single = model(&single);
    let lean = placed(&shift(0.0), [0.0; 2], Vec3::zeros(), tilt);
    let mut own = Vec::new();
    for (id, z) in ["A", "B", "C"].into_iter().zip(nominal) {
        let moved = lean.to_global_direction(Vec3::new(0.0, 0.0, z - pivot)) - Vec3::new(0.0, 0.0, z - pivot);
        let path = |name: &str| format!("instances[{id}].tolerances.{name}");
        own.push((path("centering.tilt_arcmin"), tilt.to_vec()));
        own.push((path("centering.decenter_mm"), vec![moved.x, moved.y]));
        own.push((path("axial_mm"), vec![moved.z]));
    }
    let own: Vec<(&str, &[f64])> = own.iter().map(|(path, own)| (path.as_str(), own.as_slice())).collect();
    let parts = single.system(&errors(&single, &own)).unwrap();
    for (a, b) in cell.frames().unwrap().iter().zip(parts.frames().unwrap()) {
        assert!((a.origin() - b.origin()).norm() < 1e-11);
        assert!((a.rotation_matrix() - b.rotation_matrix()).norm() < 1e-13);
    }
}

#[test]
fn a_nested_group_is_applied_after_the_one_inside_it() {
    let mut value = triplet();
    value["groups"] = json!([
        { "id": "inner", "members": ["B"], "tolerances": everything() },
        { "id": "outer", "members": ["A", "inner", "C"], "frame": at(3.0), "tolerances": everything() }
    ]);
    let model = model(&value);
    let build = model
        .system(&errors(
            &model,
            &[
                ("groups[inner].tolerances.centering.tilt_arcmin", &[5.0, 1.0]),
                ("groups[outer].tolerances.centering.tilt_arcmin", &[-4.0, 0.0]),
                ("groups[outer].tolerances.centering.decenter_mm", &[0.1, 0.2]),
            ],
        ))
        .unwrap();
    let about = |z: f64, decenter, tilt| placed(&shift(z), decenter, Vec3::zeros(), tilt).then(&shift(-z));
    let outer = about(3.0, [0.1, 0.2], [-4.0, 0.0]);
    let inner = about(8.216_98, [0.0; 2], [5.0, 1.0]);
    let frames = [
        outer.then(&shift(0.0)),
        outer.then(&inner).then(&shift(8.216_98)),
        outer.then(&shift(14.390_91)),
    ];
    compare(&build, &rebuilt(&value, &frames), 1e-11, "nested");
}

#[test]
fn an_axial_error_follows_the_placement_of_the_document() {
    // By contact the axial error is the error of the gap, and the parts behind
    // follow: the same document with that gap changed.
    let mut value = triplet();
    value["instances"][1][PLACE] = json!({ "axial_mm": { "plus": 0.2 } });
    let contact = model(&value);
    assert_eq!(contact.tolerances()[0].surfaces, [2, 3, 4, 5]);
    let build = contact.system(&[0.15]).unwrap();
    let mut wider = value.clone();
    wider["instances"][1]["relations"][0]["gap_mm"] = json!(4.21698 + 0.15);
    compare(&build, &(model(&wider).nominal().clone(), 0.0), 1e-11, "contact");

    // With a frame of its own the third lens stays, and the gap in front of it
    // takes up the change.
    value["instances"][2].as_object_mut().unwrap().remove("relations");
    value["instances"][2]["frame"] = at(14.390_91);
    let framed = model(&value);
    assert_eq!(framed.tolerances()[0].surfaces, [2, 3]);
    let build = framed.system(&[0.15]).unwrap();
    let gaps: Vec<f64> = build.surfaces.iter().map(|s| s.thickness_mm).collect();
    assert!((gaps[1] - 4.366_98).abs() < 1e-12 && (gaps[3] - 2.023_93).abs() < 1e-12);

    // The object stays when the first part slides.
    let mut near = triplet();
    near["object"] = json!({ "distance_mm": 200.0 });
    near["instances"][0][PLACE] = json!({ "axial_mm": { "plus": 0.2 } });
    let near = model(&near);
    let build = near.system(&[0.2]).unwrap();
    assert!((build.conjugate.distance_mm() - 200.2).abs() < 1e-12);
    // All three parts moved and the image did not.
    assert!((build.surfaces[5].thickness_mm - 43.392_8).abs() < 1e-11);
}

#[test]
fn a_mounting_error_measures_from_where_the_part_is_after_its_own_errors() {
    let mut value = triplet();
    value["instances"][0]["component"]["inline"]["surfaces"][0]["tolerances"] =
        json!({ "to_next_mm": { "plus": 0.3 } });
    value["instances"][1][PLACE] = everything();
    let model = model(&value);
    let build = model
        .system(&errors(
            &model,
            &[
                ("instances[A].surfaces[0].tolerances.to_next_mm", &[0.3]),
                ("instances[B].tolerances.centering.tilt_arcmin", &[5.0, 0.0]),
            ],
        ))
        .unwrap();
    let mut thicker = value.clone();
    thicker["instances"][0]["component"]["inline"]["surfaces"][0]["to_next_mm"] = json!(4.3);
    let frames = [
        shift(0.0),
        placed(&shift(8.516_98), [0.0; 2], Vec3::zeros(), [5.0, 0.0]),
        shift(14.690_91),
    ];
    compare(&build, &rebuilt(&thicker, &frames), 1e-11, "thickness first");
}

#[test]
fn a_part_the_light_passes_twice_moves_once() {
    // Out through the lens, off the mirror, back through the lens.
    let mirror = json!({ "inline": {
        "format": "taffeta.component/1", "kind": "stack", "name": "m", "medium": { "inline": { "name": "G", "nd": 1.5 } },
        "surfaces": [{
            "geometry": { "type": "conic", "radius_mm": -150.0, "conic": 0.0 },
            "interaction": { "type": "reflective" },
            "aperture": { "outer": { "type": "circle", "radius_mm": 20.0 } }
        }]
    }});
    let mut value = json!({
        "format": "taffeta.assembly/1",
        "name": "double pass",
        "datums": { "M": { "kind": "mechanical_axis" } },
        "image": { "frame": at(-40.0) },
        "light_path": ["L", "S", "L/1", "L/0"],
        "instances": [
            { "id": "L", "component": lens("l", [80.0, -120.0], 4.0, 1.5168), "frame": at(0.0) },
            { "id": "S", "component": mirror, "frame": at(30.0) }
        ]
    });
    for part in 0..2 {
        value["instances"][part][PLACE] = everything();
    }
    let model = model(&value);
    assert_eq!(model.tolerances()[0].surfaces, [0, 1, 3, 4]);
    let (tilt, decenter, slide) = ([4.0, 3.0], [0.1, -0.15], 0.12);
    let up = Vec3::new(0.0, 0.0, slide);
    for (id, z) in [("L", 0.0), ("S", 30.0)] {
        let path = |name: &str| format!("instances[{id}].tolerances.{name}");
        let build = model
            .system(&errors(
                &model,
                &[
                    (&path("centering.tilt_arcmin"), &tilt),
                    (&path("centering.decenter_mm"), &decenter),
                    (&path("axial_mm"), &[slide]),
                ],
            ))
            .unwrap();
        let moved = placed(&shift(z), decenter, up, tilt);
        let frames = if id == "L" {
            [moved, shift(30.0)]
        } else {
            [shift(0.0), moved]
        };
        compare(&build, &rebuilt(&value, &frames), 1e-11, id);
    }
    // Along the axis, the first-order model agrees with the moved document too.
    let build = model
        .system(&errors(&model, &[("instances[S].tolerances.axial_mm", &[slide])]))
        .unwrap();
    let (reference, _) = rebuilt(&value, &[shift(0.0), shift(30.0 + slide)]);
    let focus = |system: &SequentialSystem| {
        let paraxial = ParaxialSystem::new(&system.resolve().unwrap(), lines::D).unwrap();
        paraxial.bfl().unwrap()
    };
    assert!((focus(&build) - focus(&reference)).abs() < 1e-9);
    assert!((focus(&build) - focus(model.nominal())).abs() > 1e-3);
}

#[test]
fn parts_behind_a_fold_mirror_move_in_their_own_axes() {
    let mirror = json!({ "inline": {
        "format": "taffeta.component/1", "kind": "stack", "name": "m", "medium": { "inline": { "name": "G", "nd": 1.5 } },
        "surfaces": [{
            "geometry": { "type": "plane" },
            "interaction": { "type": "reflective" },
            "aperture": { "outer": { "type": "circle", "radius_mm": 30.0 } }
        }]
    }});
    // The mirror turns the light from +z to +y.
    let mut value = json!({
        "format": "taffeta.assembly/1",
        "name": "fold",
        "datums": { "M": { "kind": "mechanical_axis" } },
        "image": { "frame": { "decenter_mm": [0.0, 60.0, 30.0], "tilt_deg": [-90.0, 0.0, 0.0] } },
        "light_path": ["A", "F", "B"],
        "instances": [
            { "id": "A", "component": lens("a", [80.0, -120.0], 4.0, 1.5168), "frame": at(0.0) },
            { "id": "F", "component": mirror, "frame": { "decenter_mm": [0.0, 0.0, 30.0], "tilt_deg": [45.0, 0.0, 0.0] } },
            { "id": "B", "component": lens("b", [90.0, -90.0], 4.0, 1.5168),
              "frame": { "decenter_mm": [0.0, 20.0, 30.0], "tilt_deg": [-90.0, 0.0, 0.0] } }
        ]
    });
    for part in 0..3 {
        value["instances"][part][PLACE] = everything();
    }
    let model = model(&value);
    let nominal = [
        shift(0.0),
        Frame::from_tilts_deg(Vec3::new(0.0, 0.0, 30.0), 45.0, 0.0, 0.0).unwrap(),
        Frame::from_tilts_deg(Vec3::new(0.0, 20.0, 30.0), -90.0, 0.0, 0.0).unwrap(),
    ];
    let (tilt, decenter, slide) = ([4.0, 3.0], [0.1, -0.15], 0.12);
    for (part, id) in ["A", "F", "B"].into_iter().enumerate() {
        let path = |name: &str| format!("instances[{id}].tolerances.{name}");
        let build = model
            .system(&errors(
                &model,
                &[
                    (&path("centering.tilt_arcmin"), &tilt),
                    (&path("centering.decenter_mm"), &decenter),
                    (&path("axial_mm"), &[slide]),
                ],
            ))
            .unwrap();
        // Each axis points forward here: +z, the mirror's own, and +y.
        let mut frames = nominal;
        frames[part] = placed(&nominal[part], decenter, nominal[part].axis() * slide, tilt);
        compare(&build, &rebuilt(&value, &frames), 1e-11, id);
    }
}

#[test]
fn a_decentered_thin_lens_moves_the_image_by_its_decenter() {
    // 0.1 mm thick, f about 100 mm, with the image at the paraxial focus.
    let mut value = triplet();
    value["instances"] = json!([
        { "id": "A", "component": lens("a", [100.0, -100.0], 0.1, 1.5), "frame": at(0.0), "tolerances": everything() }
    ]);
    value.as_object_mut().unwrap().remove("image");
    let model = model(&value);
    let error = |decenter: f64| {
        let build = model
            .system(&errors(
                &model,
                &[("instances[A].tolerances.centering.decenter_mm", &[decenter, 0.0])],
            ))
            .unwrap();
        image_of(&build, 0.0, [0.0; 3], (0.0, 0.0))[0] - decenter
    };
    // What is left is the spherical aberration of a ray at that height.
    let (coarse, fine) = (error(2.0), error(1.0));
    assert!(fine.abs() < 1e-3, "{fine:e}");
    assert!((coarse / fine - 8.0).abs() < 0.05, "{coarse:e} {fine:e}");
}

#[test]
fn a_cement_wedge_turns_light_by_its_index_difference() {
    // Two flat plates. The wedge is a prism of cement between them, and the
    // second plate leans as a whole, so in air behind it the light has turned
    // by (n_cement - 1)·α, and inside it by (n_cement - n_plate)/n_plate·α.
    let mut value = doublet();
    value["instances"][0]["component"] = lens("a", [0.0, 0.0], 7.0, 1.5168);
    value["instances"][1]["component"] = lens("b", [0.0, 0.0], 2.5, 1.6727);
    value["interfaces"][0][PLACE] = json!({ "cement_wedge_arcmin": 240.0 });
    let model = model(&value);
    let turned = |arcmin: f64| -> [f64; 2] {
        let build = model.system(&[arcmin, 0.0]).unwrap();
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), lines::D, 1.0).unwrap();
        let traced = trace::trace(&build.resolve().unwrap(), &ray).unwrap();
        [2, 3].map(|row| {
            let direction = traced.records[row].direction;
            direction.x.atan2(direction.z)
        })
    };
    let alpha = |arcmin: f64| (arcmin / 60.0).to_radians();
    let error = |arcmin: f64| {
        let [inside, behind] = turned(arcmin);
        // The plate leans towards +x, so the surface normal does as well.
        [
            inside - alpha(arcmin) * (1.6727 - 1.56) / 1.6727,
            behind + alpha(arcmin) * (1.56 - 1.0),
        ]
    };
    let (coarse, fine) = (error(120.0), error(60.0));
    for (coarse, fine) in coarse.into_iter().zip(fine) {
        assert!(fine.abs() < 1e-5, "{fine:e}");
        assert!((coarse / fine - 8.0).abs() < 0.05, "{coarse:e} {fine:e}");
    }
}

#[test]
fn a_bond_thickness_is_the_bond_of_the_document() {
    let mut value = doublet();
    value["interfaces"][0][PLACE] = json!({ "bond_thickness_mm": { "plus": 0.004, "minus": -0.004 } });
    let bonded = model(&value);
    let build = bonded.system(&[0.003]).unwrap();
    let mut thicker = value.clone();
    thicker["interfaces"][0]["bond_thickness_mm"] = json!(0.008);
    compare(&build, &(model(&thicker).nominal().clone(), 0.0), 1e-12, "bond");

    value["interfaces"][0][PLACE] = json!({ "bond_thickness_mm": { "plus": 0.006 } });
    let refused = try_model(&value, &ToleranceOptions::default()).unwrap_err().to_string();
    assert!(refused.contains("below zero"), "{refused}");
}

fn found(model: &ToleranceModel) -> Vec<(ToleranceFindingKind, &str)> {
    model.findings().iter().map(|f| (f.kind, f.path.as_str())).collect()
}

fn sampled(model: &ToleranceModel) -> Vec<(ToleranceKind, &str)> {
    model.tolerances().iter().map(|t| (t.kind, t.path.as_str())).collect()
}

#[test]
fn a_cemented_part_never_counts_an_error_twice() {
    use ToleranceFindingKind::{Approximated, DoubleCounted, NoEffect, NotMapped};
    use ToleranceKind::{AxialPosition, BondThickness, CementWedge, MountDecenter, MountTilt};
    let mut value = doublet();
    for part in 0..2 {
        value["instances"][part][PLACE] = everything();
    }
    value["interfaces"][0][PLACE] = json!({ "cement_wedge_arcmin": 1.0, "bond_thickness_mm": { "plus": 0.002 } });
    let both = model(&value);
    assert_eq!(
        sampled(&both),
        [
            (MountTilt, "instances[A].tolerances.centering.tilt_arcmin"),
            (MountDecenter, "instances[A].tolerances.centering.decenter_mm"),
            (AxialPosition, "instances[A].tolerances.axial_mm"),
            (MountDecenter, "instances[B].tolerances.centering.decenter_mm"),
            (CementWedge, "interfaces[0].tolerances.cement_wedge_arcmin"),
            (BondThickness, "interfaces[0].tolerances.bond_thickness_mm"),
        ]
    );
    assert_eq!(both.tolerances()[0].surfaces, [0, 1, 2, 3], "the mount moves the pair");
    assert_eq!(both.tolerances()[3].surfaces, [2, 3], "the joint moves the second lens");
    assert_eq!(
        found(&both),
        [
            (NoEffect, "instances[A].tolerances.roll_arcmin"),
            (DoubleCounted, "instances[B].tolerances.centering.tilt_arcmin"),
            (Approximated, "instances[B].tolerances.centering"),
            (DoubleCounted, "instances[B].tolerances.axial_mm"),
            (NoEffect, "instances[B].tolerances.roll_arcmin"),
        ]
    );

    // Without joint tolerances the part's own tilt is the only statement.
    value["interfaces"][0].as_object_mut().unwrap().remove(PLACE);
    let alone = model(&value);
    assert!(sampled(&alone).contains(&(MountTilt, "instances[B].tolerances.centering.tilt_arcmin")));
    assert!(found(&alone).contains(&(NotMapped, "instances[B].tolerances.axial_mm")));
}

#[test]
fn callouts_that_cannot_be_sampled_say_why() {
    use ToleranceFindingKind::{Check, NotMapped};
    // No such datum, and a datum that only a part can have.
    let mut value = triplet();
    value["datums"]["S"] = json!({ "kind": "surface_axis", "surface": 0 });
    value["instances"][0][PLACE] = json!({ "centering": { "tilt_arcmin": 1.0, "datum_ref": "Z" } });
    value["instances"][1][PLACE] = json!({ "centering": { "tilt_arcmin": 1.0, "datum_ref": "S" } });
    // Lens C would run into lens B.
    value["instances"][2][PLACE] = json!({ "axial_mm": { "plus": 3.0 } });
    value["interfaces"] = json!([{ "between": ["A/1", "B/0"], "kind": "air_gap",
        "tolerances": { "bond_thickness_mm": { "plus": 0.1 } } }]);
    let refused = model(&value);
    assert_eq!(
        found(&refused),
        [
            (NotMapped, "instances[A].tolerances.centering"),
            (NotMapped, "instances[B].tolerances.centering"),
            (NotMapped, "interfaces[0].tolerances"),
            (Check, "instances[C].tolerances.axial_mm"),
        ]
    );
    assert_eq!(refused.tolerances().len(), 1);

    // Groups that do not hold together are an error, not a finding.
    let mut value = doublet();
    value["groups"] = json!([{ "id": "cell", "members": ["B"], "tolerances": everything() }]);
    let torn = try_model(&value, &ToleranceOptions::default()).unwrap_err().to_string();
    assert!(torn.contains("E050"), "{torn}");
    let mut value = triplet();
    value["instances"][0][PLACE] = json!({ "centering": centering(-1.0, 0.0) });
    assert!(try_model(&value, &ToleranceOptions::default()).is_err());
}

#[test]
fn a_roll_matters_to_a_part_that_is_not_round() {
    let mut value = triplet();
    value["instances"][1]["component"]["inline"]["surfaces"][0]["geometry"] = json!({
        "type": "biconic", "radius_x_mm": -18.2466, "conic_x": 0.0, "radius_y_mm": -25.0, "conic_y": 0.0 });
    for part in 0..3 {
        value["instances"][part][PLACE] = json!({ "roll_arcmin": 90.0 });
    }
    let model = model(&value);
    assert_eq!(
        sampled(&model),
        [(ToleranceKind::Roll, "instances[B].tolerances.roll_arcmin")]
    );
    assert_eq!(found(&model).len(), 2, "the round parts have no roll");
    let build = model.system(&[60.0]).unwrap();
    let turned = Frame::from_tilts_deg(Vec3::new(0.0, 0.0, 8.216_98), 0.0, 0.0, 1.0).unwrap();
    let reference = rebuilt(&value, &[shift(0.0), turned, shift(14.390_91)]);
    compare(&build, &reference, 1e-11, "roll");
    // And it does something.
    let (point, direction) = RAYS[1];
    let moved = image_of(&build, 0.0, point, direction)[0] - image_of(model.nominal(), 0.0, point, direction)[0];
    assert!(moved.abs() > 1e-4);
}

#[test]
fn a_document_without_mounting_tolerances_is_drawn_as_before() {
    let mut value = triplet();
    value["instances"][0]["component"]["inline"]["surfaces"][0]["tolerances"] =
        json!({ "radius_mm": { "plus": 0.1 }, "to_next_mm": { "plus": 0.05 } });
    value["groups"] = json!([{ "id": "cell", "members": ["A", "B", "C"] }]);
    let wavefront = Metric::RmsWavefront {
        field: Field::on_axis(),
        wavelength_nm: lines::D,
    };
    let run = MonteCarlo {
        trials: 64,
        ..MonteCarlo::new(Evaluation::new(vec![wavefront], lines::D), vec![None])
    };
    let reported = ToleranceOptions {
        mounting: MountingErrors::Reported,
        ..ToleranceOptions::default()
    };
    let (on, off) = (model(&value), try_model(&value, &reported).unwrap());
    assert_eq!(on.tolerances(), off.tolerances());
    assert_eq!(on.findings(), off.findings());
    assert_eq!(run.run(&on).unwrap(), run.run(&off).unwrap());
}

#[test]
fn mounting_errors_leave_the_draws_of_the_parts_alone() {
    // 36 dimensions of the parts' own, more than Sobol points have, so the
    // sensitivities decide which get them.
    let mut value = triplet();
    for part in 0..3 {
        let component = &mut value["instances"][part]["component"]["inline"];
        component["datums"] = json!({ "C": { "kind": "outer_cylinder" } });
        for face in 0..2 {
            component["surfaces"][face]["tolerances"] = json!({
                "radius_mm": { "plus": 0.05 },
                "form": { "irregularity_fringes": 0.5, "rot_sym_fringes": 0.2 },
                "centering": { "tilt_arcmin": 1.0, "datum_ref": "C" }
            });
        }
        value["instances"][part][PLACE] = everything();
    }
    let reported = ToleranceOptions {
        mounting: MountingErrors::Reported,
        ..ToleranceOptions::default()
    };
    let (with, without) = (model(&value), try_model(&value, &reported).unwrap());
    let own = without.components();
    assert!(without.dimensions() > 32 && with.dimensions() > without.dimensions());
    assert_eq!(&with.tolerances()[..without.tolerances().len()], without.tolerances());
    let field = Field::angle_y(3.0);
    let metrics = vec![
        Metric::RmsWavefront {
            field,
            wavelength_nm: lines::D,
        },
        Metric::Boresight {
            field,
            wavelength_nm: lines::D,
        },
    ];
    let run = MonteCarlo::new(Evaluation::new(metrics, lines::D), vec![None, None]);
    let (a, b) = (run.prepare(&with).unwrap(), run.prepare(&without).unwrap());
    for index in 0..64 {
        assert_eq!(a.errors(index)[..own], b.errors(index), "trial {index}");
    }
}

#[test]
fn centering_is_drawn_over_a_disc_or_per_axis() {
    let mut value = triplet();
    value["instances"][0][PLACE] = json!({ "centering": centering(2.0, 0.1) });
    let disc = model(&value);
    let per_axis = try_model(
        &value,
        &ToleranceOptions {
            centering: CenteringSampling::PerAxis(Distribution::Uniform),
            ..ToleranceOptions::default()
        },
    )
    .unwrap();
    let largest = |model: &ToleranceModel| {
        let decenter = &model.tolerances()[1];
        let mut out = [0.0; 2];
        (0..=40)
            .flat_map(|a| (0..=40).map(move |b| [f64::from(a) / 40.0, f64::from(b) / 40.0]))
            .map(|u| {
                decenter.sample(&u, &mut out);
                out[0].hypot(out[1])
            })
            .fold(0.0, f64::max)
    };
    assert!((largest(&disc) - 0.1).abs() < 1e-12);
    assert!((largest(&per_axis) - 0.1 * 2.0_f64.sqrt()).abs() < 1e-12);
    assert!((disc.tolerances()[0].std_devs()[0] - 1.0).abs() < 1e-12);
}

#[test]
fn small_errors_spread_as_the_sensitivities_predict() {
    let mut value = triplet();
    let small = json!({ "centering": centering(0.3, 0.003), "axial_mm": { "plus": 0.005 } });
    for part in 0..3 {
        value["instances"][part][PLACE] = small.clone();
    }
    value["groups"] = json!([{ "id": "cell", "members": ["A", "B", "C"], "tolerances": small }]);
    let model = model(&value);
    let evaluation = Evaluation::new(
        vec![Metric::BackFocus {
            wavelength_nm: lines::D,
        }],
        lines::D,
    );
    let run = MonteCarlo {
        trials: 2048,
        ..MonteCarlo::new(evaluation.clone(), vec![None])
    };
    let result = run.run(&model).unwrap();
    // The back focus sees the axial errors.
    let predicted = SensitivityReport::run(&model, &evaluation).unwrap().rss(0).std_dev;
    let spread = result.metrics[0].std_dev;
    assert!((spread / predicted - 1.0).abs() < 0.02, "{spread:e} {predicted:e}");

    // The image point of one ray sees the tilts and decenters.
    let x = |errors: &[f64]| image_of(&model.system(errors).unwrap(), 0.0, [0.0; 3], (0.0, 0.0))[0];
    let mut variance = 0.0;
    let mut slot = 0;
    for tolerance in model.tolerances() {
        for sigma in tolerance.std_devs() {
            let mut errors = vec![0.0; model.components()];
            errors[slot] = tolerance.plus;
            variance += (x(&errors) / tolerance.plus * sigma).powi(2);
            slot += 1;
        }
    }
    let points: Vec<f64> = result.trials.iter().map(|trial| x(&trial.errors)).collect();
    let square = points.iter().map(|x| x * x).sum::<f64>() / points.len() as f64;
    let ratio = (square / variance).sqrt();
    assert!((ratio - 1.0).abs() < 0.02, "{ratio}");
}

#[test]
fn a_refocus_takes_out_an_axial_error() {
    let text = triplet().to_string().replace("12.0", "2.0");
    // Stopped down, so that the paraxial focus is the best one.
    let mut value: Value = serde_json::from_str(&text).unwrap();
    value["instances"][2][PLACE] = json!({ "axial_mm": { "plus": 0.1 } });
    let model = model(&value);
    let wavefront = Metric::RmsWavefront {
        field: Field::on_axis(),
        wavelength_nm: lines::D,
    };
    let fixed = Evaluation::new(vec![wavefront.clone()], lines::D);
    let mut fixed_run = fixed.clone();
    fixed_run.compensator = std::sync::Arc::new(taffeta::tolerance::NoCompensation);
    let mut refocused = fixed;
    let focus: std::sync::Arc<dyn Compensator> = std::sync::Arc::new(BackFocus::Paraxial {
        wavelength_nm: lines::D,
    });
    refocused.compensator = focus;
    let change = |evaluation: &Evaluation| {
        let report = SensitivityReport::run(&model, evaluation).unwrap();
        report.ranking(0)[0].1
    };
    let (refocused, fixed) = (change(&refocused), change(&fixed_run));
    assert!(refocused.abs() < 0.2 * fixed.abs(), "{refocused:e} {fixed:e}");
}

#[test]
fn a_budget_takes_mounting_errors_only_with_a_rule() {
    let mut value = triplet();
    value["instances"][0][PLACE] = json!({ "centering": { "tilt_arcmin": 1.0, "datum_ref": "M" } });
    let design = |value: &Value| Design::from_assembly(document(value), &|_| None).unwrap();
    let evaluation = Evaluation::new(
        vec![Metric::RmsWavefront {
            field: Field::on_axis(),
            wavelength_nm: lines::D,
        }],
        lines::D,
    );
    let nominal = evaluation.measure(model(&value).nominal()).unwrap().values[0];
    let run = MonteCarlo {
        trials: 128,
        ..MonteCarlo::new(evaluation, vec![Some(Requirement::AtMost(2.0 * nominal + 0.3))])
    };
    let search = InverseTolerancing::new(run, 0.7);
    let solve = |search: &InverseTolerancing, value: &Value| {
        search
            .solve(&design(value), &presets(), &ToleranceOptions::default())
            .unwrap()
    };
    let mounts = |budget: &taffeta::tolerance::ToleranceBudget| -> Vec<(String, BudgetStatus)> {
        let entries = budget.entries.iter().filter(|entry| entry.kind.is_mounting());
        entries.map(|entry| (entry.path.clone(), entry.status)).collect()
    };
    let tilt = "instances[A].tolerances.centering.tilt_arcmin";
    let stated = solve(&search, &value);
    assert_eq!(mounts(&stated), [(tilt.to_owned(), BudgetStatus::Stated)]);
    let why = |path: &str| {
        let finding = stated.findings.iter().find(|finding| finding.path == path);
        finding.map(|finding| finding.detail.clone()).unwrap_or_default()
    };
    assert!(why(tilt).contains("only when a rule"), "{}", why(tilt));
    assert!(why("instances").contains("nominal place"));

    // A rule for a kind, on a document that names no axis yet.
    value.as_object_mut().unwrap().remove("datums");
    value["instances"][0].as_object_mut().unwrap().remove(PLACE);
    value["groups"] = json!([{ "id": "cell", "members": ["A", "B"] }]);
    let search = search
        .with_kind(ToleranceKind::MountDecenter, BudgetRule::default().with_cost(3.0))
        .with_callout("instances[B].tolerances.axial_mm", BudgetRule::fixed(0.05));
    let budget = solve(&search, &value);
    let paths = [
        ("instances[A].tolerances.centering.decenter_mm", BudgetStatus::Budgeted),
        ("instances[B].tolerances.centering.decenter_mm", BudgetStatus::Budgeted),
        ("instances[B].tolerances.axial_mm", BudgetStatus::Fixed),
        ("instances[C].tolerances.centering.decenter_mm", BudgetStatus::Budgeted),
        ("groups[cell].tolerances.centering.decenter_mm", BudgetStatus::Budgeted),
    ];
    assert_eq!(mounts(&budget), paths.map(|(path, status)| (path.to_owned(), status)));
    assert!(budget.outcome.is_reached(), "{}", budget.reason);
    let Design::Assembly { assembly, .. } = &budget.design else {
        panic!("an assembly stays one");
    };
    assert_eq!(assembly.datums.len(), 1, "one axis was added");
    assert!(assembly.groups[0].tolerances.is_some());
    let again = budget.design.model(&presets(), &ToleranceOptions::default()).unwrap();
    assert_eq!(search.run.run(&again).unwrap(), budget.confirmation);
}
