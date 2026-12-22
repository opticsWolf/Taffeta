// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Roof prisms: a general convex solid of plane facets, an image-erecting 90°
//! turn, the ridge-angle double image, and watertightness.
//!
//! The solids here are built from closed-form planes written out in the fixture —
//! the extruded section's own half-spaces, plus the two roof planes tilted `±θ/2`
//! about the ridge — and `support::oracle` walks them with vector Snell's law and
//! Householder reflections. Nothing in this file asks the tracer or the builder
//! what the geometry is.

mod support;

use std::collections::HashMap;
use std::sync::Arc;
use std::time::Instant;

use support::oracle::{Draws, Face, Optic, walk};
use support::planes::{N_GLASS, amici as amici_planes, bare, roof_pentaprism as roof_pentaprism_planes};
use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::aperture::ApertureShape;
use taffeta_core::interaction::Absorbing;
use taffeta_core::nalgebra::{Matrix3, Rotation3, Unit};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, BranchKind, Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    PathRecord, RoofedFace, Scene, SceneSurface, Sequence, TraceConfig, Tracer, amici_roof, amici_roof_at,
    roof_pentaprism,
};

/// Errors and refusals of the fixtures.
type Failure = Box<dyn std::error::Error>;
/// The engine's own refusals.
type Engine<T> = core::result::Result<T, taffeta_waveguide::Error>;

/// The Amici's leg, mm.
const LEG_MM: f64 = 30.0;
/// The Amici's extrusion, and therefore the width across the ridge, mm.
const LENGTH_MM: f64 = 20.0;

fn glass() -> Arc<dyn Material> {
    n_glass(N_GLASS)
}

/// A detector facing back along `axis` at `point`.
fn detector(scene: &mut Scene, point: Vec3, axis: Vec3) -> usize {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(point, axis).expect("a detector frame"))
                .with_aperture(Aperture::circular(20.0)),
            air(),
            air(),
        )
        .detector()
        .named("detector"),
    )
}

/// The recorded path whose steps are exactly these surfaces, in this order.
fn the_path_through<'a>(paths: &'a [PathRecord], sequence: &[usize]) -> &'a PathRecord {
    let found: Vec<&PathRecord> = paths
        .iter()
        .filter(|path| {
            path.steps.len() == sequence.len()
                && path.steps.iter().map(|step| step.surface).eq(sequence.iter().copied())
        })
        .collect();
    assert_eq!(
        found.len(),
        1,
        "expected exactly one path through {sequence:?}, found {} of {}: {:?}",
        found.len(),
        paths.len(),
        paths
            .iter()
            .map(|path| path.steps.iter().map(|step| step.surface).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    );
    found[0]
}

/// Traces one ray with a detector where the oracle says the beam leaves, and
/// returns the direction it leaves the solid's last face in, its point, and the
/// oracle's own exit direction.
fn traced_exit(
    scene: &mut Scene,
    sequence: &[usize],
    faces: &[Face],
    origin: Vec3,
    direction: Vec3,
) -> Result<(Vec3, Vec3, Vec3), Failure> {
    let expected = walk(faces, origin, direction);
    assert_eq!(
        expected.faces.len(),
        sequence.len(),
        "the oracle must see the beam's own faces: {:?} against {sequence:?} at {origin:?}",
        expected.faces
    );
    let _ = detector(
        scene,
        expected.exit_point + expected.exit_direction * 15.0,
        -expected.exit_direction,
    );
    let mut config = TraceConfig::deterministic();
    config.max_paths = 32;
    config.energy_cutoff = 1e-18;
    config.max_depth = 32;
    let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0)?;
    let traced = Tracer::new(scene, &config).trace_one(&ray, 1)?;
    assert!(traced.closes(1e-12), "ledger {traced:?}");
    let path = the_path_through(&traced.paths, sequence);
    let last = path.steps.last().expect("a step");
    Ok((last.direction, last.point, expected.exit_direction))
}

/// The step, in radians, of the centred differences that measure a direction
/// map's transverse columns.
///
/// Any step measures a linear map exactly, so this is chosen by the aperture and
/// not by accuracy: the Amici's roof is wide enough for `2.9°` off axis, the roof
/// pentaprism's is not (its beam crosses the entrance's plane again beyond about
/// `2°`) and takes [`PENTAPRISM_MAP_STEP`].
const MAP_STEP: f64 = 0.05;

/// The roof pentaprism's step: `1.15°`, still past the `1°` of slant the
/// out-of-plane assertion needs.
const PENTAPRISM_MAP_STEP: f64 = 0.02;

/// The direction map's three columns, in the standard basis: the image of the
/// axial direction exactly, and the two transverse ones as centred differences.
/// Both refractions cancel, so the map is linear and the differences are exact
/// once the probe's own norm is divided out. Returned twice: as the trace has it
/// and as the oracle has it, measured identically from the oracle's own exits.
fn direction_map(
    scene: &mut Scene,
    sequence: &[usize],
    faces: &[Face],
    entry: Vec3,
    axis: Vec3,
    step: f64,
) -> Result<(Matrix3<f64>, Matrix3<f64>), Failure> {
    let mut measured = [Vec3::zeros(); 3];
    let mut oracle = [Vec3::zeros(); 3];
    let (out, _, want) = traced_exit(scene, sequence, faces, entry, axis)?;
    measured[1] = out;
    oracle[1] = want;
    for (slot, column) in [(0_usize, Vec3::x()), (2_usize, Vec3::z())] {
        let mut side = [Vec3::zeros(); 2];
        let mut other = [Vec3::zeros(); 2];
        for (index, sign) in [1.0_f64, -1.0].into_iter().enumerate() {
            let probe = (axis + column * (sign * step)).normalize();
            let (out, _, want) = traced_exit(scene, sequence, faces, entry, probe)?;
            side[index] = out;
            other[index] = want;
        }
        // `out(±) = (rho(axis) ± step·rho(column)) / sqrt(1 + step²)`, so the
        // difference is `2·step·rho(column)/sqrt(1 + step²)` exactly.
        let scale = (1.0 + step * step).sqrt() / (2.0 * step);
        measured[slot] = (side[0] - side[1]) * scale;
        oracle[slot] = (other[0] - other[1]) * scale;
    }
    Ok((Matrix3::from_columns(&measured), Matrix3::from_columns(&oracle)))
}

fn assert_close(got: Vec3, want: Vec3, what: &str, tolerance: f64) {
    let delta = (got - want).norm();
    assert!(
        delta <= tolerance,
        "{what}: got {got:?}, want {want:?}, |Δ| = {delta:e}"
    );
}

/// The critical angle inside a glass of index `n`, radians.
fn critical_angle(n: f64) -> f64 {
    (1.0 / n).asin()
}

/// The faces of a built solid, as world polygons reconstructed from the scene's
/// own frames and apertures.
fn face_polygons(scene: &Scene) -> Vec<Vec<Vec3>> {
    let mut polygons = Vec::with_capacity(scene.len());
    for surface in scene.surfaces() {
        let frame = &surface.surface.frame;
        let aperture = surface.surface.aperture.as_ref().expect("every face has an aperture");
        let vertices: Vec<(f64, f64)> = match &aperture.shape {
            ApertureShape::Polygonal { vertices } => vertices.clone(),
            ApertureShape::Rectangular {
                half_width_mm,
                half_height_mm,
            } => vec![
                (-*half_width_mm, -*half_height_mm),
                (*half_width_mm, -*half_height_mm),
                (*half_width_mm, *half_height_mm),
                (-*half_width_mm, *half_height_mm),
            ],
            other => panic!("a prism's side face is a polygon or a rectangle, got {other:?}"),
        };
        polygons.push(
            vertices
                .into_iter()
                .map(|(x, y)| frame.to_global_point(Vec3::new(x, y, 0.0)))
                .collect(),
        );
    }
    polygons
}

/// The point halfway between two points.
/// A corner pair, quantized to a micrometre, as an unordered edge.
type EdgeKey = (PointKey, PointKey);

fn halfway(a: Vec3, b: Vec3) -> Vec3 {
    (a + b) / 2.0
}

/// A point keyed to a micrometre, so two faces that name the same corner share it.
type PointKey = (i64, i64, i64);

fn point_key(point: &Vec3) -> PointKey {
    let quantize = |value: f64| (value * 1e6).round() as i64;
    (quantize(point.x), quantize(point.y), quantize(point.z))
}

#[test]
fn an_amici_roof_prism_turns_the_beam_ninety_degrees_by_two_tir() -> Result<(), Failure> {
    let mut amici = amici_roof(LEG_MM, LENGTH_MM)?;
    let faces = amici_planes(LEG_MM, LENGTH_MM, 90.0);
    let entrance = amici.surface(RoofedFace::Entrance).expect("the entrance");
    let roof_a = amici.surface(RoofedFace::RoofA).expect("roof A");
    let roof_b = amici.surface(RoofedFace::RoofB).expect("roof B");
    let exit = amici.surface(RoofedFace::Exit).expect("the exit");
    let ridge = amici.ridge();
    let along = (ridge[1] - ridge[0]).normalize();
    let half_turn = Rotation3::from_axis_angle(&Unit::new_normalize(along), core::f64::consts::PI);
    let critical = critical_angle(N_GLASS);
    // The axial beam travels along the entrance's normal once inside, and each roof
    // half-plane's normal is `cos 45` of the parent normal turned `45` out of the
    // section: `cos 45·cos 45 = cos 60`, so the roof is met at 60 degrees exactly,
    // with `60 - 41.245 = 18.8` degrees to spare over the glass's critical angle.
    for face in [roof_a, roof_b] {
        let normal = amici.scene().surface(face).expect("a roof face").surface.frame.axis();
        let incidence = (-Vec3::y().dot(&normal)).abs().clamp(-1.0, 1.0).acos();
        assert!(
            (incidence - 60.0_f64.to_radians()).abs() <= 1e-12,
            "a roof face is met at {:.9} degrees by the axial beam, not 60",
            incidence.to_degrees()
        );
        assert!(
            incidence > critical + 18.0_f64.to_radians(),
            "the axial beam is not far inside TIR"
        );
    }
    let mut config = TraceConfig::deterministic();
    config.max_paths = 32;
    let mut worst_rotation = 0.0_f64;
    let mut draws = Draws::new(0xA11C1);
    for trial in 0..16 {
        // A direction inside the acceptance cone, in and out of the section plane.
        let slant = draws.signed() * 1.0_f64.to_radians();
        let lift = draws.signed() * 1.0_f64.to_radians();
        let direction = Vec3::new(slant.sin() * lift.cos(), slant.cos() * lift.cos(), lift.sin()).normalize();
        // The two ways through the roof: a beam that passes on one side of the ridge
        // meets roof A first, one on the other side meets roof B first.
        let side = if trial % 2 == 0 { 1.0 } else { -1.0 };
        let sequence = if side > 0.0 {
            [entrance, roof_a, roof_b, exit]
        } else {
            [entrance, roof_b, roof_a, exit]
        };
        let entry = Vec3::new(10.0 + 6.0 * draws.next(), 0.0, side * (2.0 + 4.0 * draws.next()));
        let origin = entry - direction * 8.0;
        let (out, _, oracle) = traced_exit(amici.scene_mut(), &sequence, &faces, origin, direction)?;
        // The exit direction is the oracle's, to the last digit.
        assert_close(out, oracle, &format!("trial {trial}: the oracle"), 1e-12);
        // And it is the half turn about the ridge applied to the input: two
        // reflections, exactly, for a finite direction and not just in the limit.
        let want = half_turn * direction;
        worst_rotation = worst_rotation.max((out - want).norm());
        assert_close(out, want, &format!("trial {trial}: the half turn"), 1e-12);
        // The deviation is 90° exactly for a beam in the section plane; out of it
        // the roof folds the transverse part, and the closed form
        // `acos(2(k·ê)² − 1)` follows from the half turn.
        let closed = (2.0 * direction.dot(&along).powi(2) - 1.0)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        let measured = direction.dot(&out).clamp(-1.0, 1.0).acos().to_degrees();
        assert!(
            (measured - closed).abs() <= 1e-9,
            "trial {trial}: the deviation is {measured}°, the half turn's closed form says {closed}°"
        );
        if lift == 0.0 {
            assert!(
                (measured - 90.0).abs() <= 1e-9,
                "trial {trial}: the in-plane deviation is {measured}°"
            );
        }
        // Both roof faces are total internal reflections, by a wide margin.
        let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0)?;
        let traced = Tracer::new(amici.scene(), &config).trace_one(&ray, 1)?;
        let path = the_path_through(&traced.paths, &sequence);
        for step in &path.steps[1..3] {
            assert_eq!(
                step.kind,
                BranchKind::TotalInternalReflection,
                "trial {trial}: a roof face refracts"
            );
        }
        let mut incoming = path.steps[0].point;
        for (step, face) in [(&path.steps[1], sequence[1]), (&path.steps[2], sequence[2])] {
            let normal = amici.scene().surface(face).expect("a roof face").surface.frame.axis();
            let direction = (step.point - incoming).normalize();
            let incidence = (-direction.dot(&normal)).abs().clamp(-1.0, 1.0).acos();
            assert!(
                incidence > critical + 15.0_f64.to_radians(),
                "trial {trial}: an incidence of {:.3}° against the critical {:.3}°",
                incidence.to_degrees(),
                critical.to_degrees()
            );
            incoming = step.point;
        }
    }
    assert!(worst_rotation <= 1e-12, "the half turn is off by {worst_rotation:e}");
    Ok(())
}

#[test]
fn the_roof_erects_the_image_where_the_plain_prism_inverts_it() -> Result<(), Failure> {
    // The direction map of a roofed face is exactly a half turn about the ridge: two
    // reflections, determinant `+1`, and the legs' refractions cancel because the exit
    // face is the entrance face carried by the same turn. So the 3x3 map is measured
    // over the whole cone, not linearized about an axis, and compared with the oracle's.
    let mut amici = amici_roof(LEG_MM, LENGTH_MM)?;
    let faces = amici_planes(LEG_MM, LENGTH_MM, 90.0);
    let sequence = [
        amici.surface(RoofedFace::Entrance).expect("the entrance"),
        amici.surface(RoofedFace::RoofA).expect("roof A"),
        amici.surface(RoofedFace::RoofB).expect("roof B"),
        amici.surface(RoofedFace::Exit).expect("the exit"),
    ];
    let ridge = amici.ridge();
    let along = (ridge[1] - ridge[0]).normalize();
    let half_turn = Rotation3::from_axis_angle(&Unit::new_normalize(along), core::f64::consts::PI);
    let entry = Vec3::new(13.0, -8.0, 5.0);
    let (map, oracle) = direction_map(amici.scene_mut(), &sequence, &faces, entry, Vec3::y(), MAP_STEP)?;
    // The oracle's own map is the half turn, to the last digit: the identity the
    // trace is measured against is a closed form, not a second implementation.
    let delta = (oracle - half_turn.matrix()).norm();
    assert!(delta <= 1e-12, "the oracle's map is {delta:e} from the half turn");
    let delta = (map - oracle).norm();
    assert!(delta <= 1e-12, "the trace's map is {delta:e} from the oracle's");
    let determinant = map.determinant();
    assert!(
        (determinant - 1.0).abs() <= 1e-12,
        "the roof's direction map has determinant {determinant}, want +1 (two reflections)"
    );
    let orthonormality = (map.transpose() * map - Matrix3::identity()).norm();
    assert!(
        orthonormality <= 1e-12,
        "the map is not a rotation: |MtM - I| = {orthonormality:e}"
    );
    // Two reflections about planes 45 degrees apart are a half turn about their line
    // of intersection, and a half turn erects the image: the transverse axis is
    // reversed while the axial one is carried.
    let transverse = map * Vec3::z();
    assert!(
        (transverse + Vec3::z()).norm() <= 1e-12,
        "the roof does not erect the image: z goes to {transverse:?}"
    );
    Ok(())
}

#[test]
fn the_plain_right_angle_prism_has_determinant_minus_one() -> Result<(), Failure> {
    // The comparison the roof is defined against: one reflection, `det = −1`.
    let mut prism =
        taffeta_waveguide::PrismBuilder::new(glass(), air(), taffeta_waveguide::PrismSection::right_angle(LEG_MM)?)
            .length_mm(LENGTH_MM)?
            .build()?;
    let half = LENGTH_MM / 2.0;
    let faces = vec![
        Face::through(Vec3::zeros(), -Vec3::y(), bare()),
        Face::through(
            Vec3::new(LEG_MM, 0.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0).normalize(),
            Optic::Mirror,
        ),
        Face::through(Vec3::zeros(), -Vec3::x(), bare()),
        Face::through(Vec3::new(0.0, 0.0, half), Vec3::z(), Optic::Stop),
        Face::through(Vec3::new(0.0, 0.0, -half), -Vec3::z(), Optic::Stop),
    ];
    let sequence = [
        prism.face(0).expect("the x leg"),
        prism.face(1).expect("the hypotenuse"),
        prism.face(2).expect("the y leg"),
    ];
    let (map, oracle) = direction_map(
        &mut prism.scene,
        &sequence,
        &faces,
        Vec3::new(15.0, -8.0, 3.0),
        Vec3::y(),
        MAP_STEP,
    )?;
    let delta = (map - oracle).norm();
    assert!(delta <= 1e-12, "the trace's map is {delta:e} from the oracle's");
    let determinant = map.determinant();
    assert!(
        (determinant + 1.0).abs() <= 1e-12,
        "the plain prism's direction map has determinant {determinant}, want one reflection"
    );
    // One reflection: orthogonal but improper, so it does not erect the image. That
    // is the defect the roof removes.
    let orthonormality = (map.transpose() * map - Matrix3::identity()).norm();
    assert!(
        orthonormality <= 1e-12,
        "the plain prism's map is not orthogonal: {orthonormality:e}"
    );
    Ok(())
}

#[test]
fn a_ridge_angle_error_separates_the_two_orders_into_two_beams() -> Result<(), Failure> {
    // A roof whose dihedral is `90° + ε` is not a half turn: the two roof planes meet
    // at `90° + ε`, so the two reflections compose to a rotation about the ridge by
    // `±(180° + 2ε)` — twice the angle between the planes — and the two ways through
    // the roof, roof A first and roof B first, are the two signs.
    //
    // The axial beam is at 45° to the ridge (the Amici's entrance is at 45° to the
    // hypotenuse's own edge), so it splits into `1/√2` along the ridge, which both
    // orders carry unchanged, and `1/√2` in the plane the rotation acts in, which the
    // two orders turn by `180° ± 2ε`. Their images therefore part by
    // `2·(1/√2)·sin 2ε = √2·sin 2ε`, *out of the section plane* — the double image of
    // a roof error lies across the section, which is why a roof's error is seen as two
    // rows of the image and not as a smear. The exit face is met at normal incidence by
    // the undeviated beam, and refraction there multiplies a transverse split by `n`,
    // so the two beams leave
    //
    //     `n·√2·sin 2ε`  —  `2√2·n·ε` for the small errors a real part has,
    //
    // which is the closed form this test asserts. (No textbook figure is compared
    // against: a small-angle formula quoted second-hand cannot state its own geometry,
    // and the exact form above is derived here from the dihedral alone.)
    for (label, epsilon_deg) in [("1′", 1.0 / 60.0), ("10″", 10.0 / 3600.0), ("30″", 30.0 / 3600.0)] {
        let ridge_angle = 90.0 + epsilon_deg;
        let mut amici = amici_roof_at(LEG_MM, LENGTH_MM, ridge_angle)?;
        let faces = amici_planes(LEG_MM, LENGTH_MM, ridge_angle);
        let entrance = amici.surface(RoofedFace::Entrance).expect("the entrance");
        let roof_a = amici.surface(RoofedFace::RoofA).expect("roof A");
        let roof_b = amici.surface(RoofedFace::RoofB).expect("roof B");
        let exit = amici.surface(RoofedFace::Exit).expect("the exit");
        let direction = Vec3::y();
        let mut outs = Vec::new();
        for (order, offset) in [
            ([entrance, roof_a, roof_b, exit], 5.0),
            ([entrance, roof_b, roof_a, exit], -5.0),
        ] {
            let origin = Vec3::new(13.0, 0.0, offset) - direction * 8.0;
            let (out, _, oracle) = traced_exit(amici.scene_mut(), &order, &faces, origin, direction)?;
            assert_close(out, oracle, &format!("{label}: the oracle"), 1e-12);
            outs.push(out);
        }
        let separation = outs[0].dot(&outs[1]).clamp(-1.0, 1.0).acos();
        let epsilon = epsilon_deg.to_radians();
        let closed = N_GLASS * core::f64::consts::SQRT_2 * (2.0 * epsilon).sin();
        assert!(
            (separation - closed).abs() <= 1e-6 * closed,
            "{label}: the beams part by {separation:e} rad; the closed form n·√2·sin 2ε says {closed:e}"
        );
        // And the split is across the section: the two exit directions differ along
        // `z`, out of the plane the part is drawn in, by `√2·sin 2ε` inside the glass
        // and `n` times that outside.
        let across = (outs[0] - outs[1]).normalize();
        assert!(
            across.dot(&Vec3::z()).abs() >= 1.0 - 1e-12,
            "{label}: the two orders part along {across:?}, not across the section"
        );
        eprintln!(
            "{label}: ε = {epsilon:e} rad; separation {separation:e} rad, closed form n·√2·sin 2ε = \
             {closed:e}, ratio {:.9}",
            separation / closed
        );
    }
    Ok(())
}

#[test]
fn the_solids_are_watertight_and_euler_closes() -> Engine<()> {
    use std::collections::hash_map::Entry;

    // A roofed prism on an `n`-gon of working faces: `2n + 2` corners (each of the
    // `n` corners of the section becomes two, plus the two ends) and `n + 3` faces
    // (the `n − 1` working faces, the two roof faces, the two ends).
    for (label, solid, want_v, want_f) in [
        ("amici", amici_roof(LEG_MM, LENGTH_MM)?, 8, 6),
        ("roof pentaprism", roof_pentaprism(25.0)?, 12, 8),
    ] {
        let polygons = face_polygons(solid.scene());
        assert_eq!(polygons.len(), solid.solid().len());
        let mut edges: HashMap<EdgeKey, usize> = HashMap::new();
        let mut vertices: HashMap<(i64, i64, i64), Vec3> = HashMap::new();
        for polygon in &polygons {
            for (index, point) in polygon.iter().enumerate() {
                let next = polygon[(index + 1) % polygon.len()];
                let (a, b) = (point_key(point), point_key(&next));
                assert_ne!(a, b, "{label}: a face has a zero-length edge");
                match vertices.entry(a) {
                    Entry::Occupied(seen) => assert!(
                        (seen.get() - point).norm() <= 1e-9,
                        "{label}: a shared corner is two points, at {point:?} and at {:?}",
                        seen.get()
                    ),
                    Entry::Vacant(slot) => {
                        slot.insert(*point);
                    }
                }
                *edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        for (edge, count) in &edges {
            assert_eq!(*count, 2, "{label}: the edge {edge:?} is on {count} faces");
        }
        let (v, e, f) = (vertices.len(), edges.len(), polygons.len());
        assert_eq!(
            v as i64 - e as i64 + f as i64,
            2,
            "{label}: V − E + F = {v} − {e} + {f}"
        );
        assert_eq!(v, want_v, "{label}: a roofed prism has 2n + 2 corners");
        assert_eq!(f, want_f, "{label}: a roofed prism has n + 3 faces");
    }
    Ok(())
}

#[test]
fn the_amici_volume_by_the_divergence_theorem_is_the_closed_form() -> Result<(), Failure> {
    let amici = amici_roof(LEG_MM, LENGTH_MM)?;
    let half = LENGTH_MM / 2.0;
    let extrusion = 0.5 * LEG_MM * LEG_MM * LENGTH_MM;
    // The tent beyond the hypotenuse, in the (m, z) plane: at `m ∈ [leg/√2,
    // leg/√2 + h]` its height is `2(leg/√2 + h − m)`, and the legs cut it to a
    // length `2m` along the ridge, so `∫ 4m(leg/√2 + h − m) dm = 2·leg/√2·h² + 2h³/3`.
    let tent = 2.0 * LEG_MM / 2.0_f64.sqrt() * half * half + 2.0 * half * half * half / 3.0;
    let want = extrusion + tent;
    let got = amici.solid().volume_mm3();
    assert!(
        (got - want).abs() <= 1e-12 * want,
        "the Amici's volume is {got} mm³; the closed form says {want}"
    );
    // The same body measured the other way round: the solid is the extrusion plus
    // the tent, so it is bigger than the extrusion and smaller than the extrusion
    // plus the tent's envelope, and the roof pentaprism's volume sits between its
    // own section's extrusion and the same plus its tent.
    assert!(got > extrusion, "the roof must add material");
    let plain =
        taffeta_waveguide::PrismBuilder::new(glass(), air(), taffeta_waveguide::PrismSection::pentaprism(25.0)?)
            .length_mm(20.0)?
            .build()?;
    let roofed = roof_pentaprism(25.0)?;
    assert!(
        roofed.solid().volume_mm3() > plain.section().area_mm2() * 20.0,
        "the roof pentaprism must be bigger than its own section's extrusion"
    );
    Ok(())
}

#[test]
fn a_hundred_thousand_rays_from_inside_each_meet_exactly_one_face() -> Engine<()> {
    // No leaks and no misses: every ray from an interior point meets the boundary,
    // once, at the first surface the search offers -- including rays aimed at the
    // ridge and at the vertices, where two faces meet.
    for (label, solid, planes) in [
        (
            "amici",
            amici_roof(LEG_MM, LENGTH_MM)?,
            amici_planes(LEG_MM, LENGTH_MM, 90.0),
        ),
        (
            "roof pentaprism",
            roof_pentaprism(25.0)?,
            roof_pentaprism_planes(25.0, 20.0),
        ),
    ] {
        let mut solid = solid;
        let polygons = face_polygons(solid.scene());
        let mut scratch = Vec::new();
        let centroid = polygons.iter().flatten().fold(Vec3::zeros(), |sum, point| sum + point)
            / polygons.iter().map(Vec::len).sum::<usize>() as f64;
        let mut special: Vec<Vec3> = vec![solid.ridge()[0], solid.ridge()[1], Vec3::zeros()];
        for polygon in &polygons {
            special.push(polygon[0]);
            special.push(polygon[polygon.len() / 2]);
            for (index, point) in polygon.iter().enumerate() {
                special.push(halfway(*point, polygon[(index + 1) % polygon.len()]));
            }
        }
        let mut draws = Draws::new(0xB0A7);
        for index in 0..100_000usize {
            // An interior start: the centroid, or part of the way towards a corner,
            // an edge midpoint or a ridge end — all strictly inside a convex solid.
            let start = if index % 3 == 0 {
                centroid
            } else {
                let target = special[(index / 3) % special.len()];
                centroid + (target - centroid) * (0.9 * draws.next())
            };
            let z = 2.0 * draws.next() - 1.0;
            let phi = core::f64::consts::TAU * draws.next();
            let r = (1.0 - z * z).max(0.0).sqrt();
            let direction = Vec3::new(r * phi.cos(), r * phi.sin(), z);
            let ray = Ray::new(start, direction, LAMBDA_NM, 1.0)?;
            let Some((id, hit)) = solid.scene_mut().nearest(&ray, 0.0, &mut scratch)? else {
                panic!("{label}: the ray from {start:?} along {direction:?} met nothing");
            };
            for face in &planes {
                assert!(
                    face.holds(&hit.global.point),
                    "{label}: the hit {id} at {:?} is outside a face's half-space",
                    hit.global.point
                );
            }
            // Exactly one face carries the hit point: no crack admits it twice.
            let mut carriers = 0usize;
            for surface in solid.scene().surfaces() {
                let local = surface.surface.frame.to_local_point(hit.global.point);
                if let Some(aperture) = surface.surface.aperture.as_ref()
                    && aperture.contains(local.x, local.y)
                    && local.z.abs() <= 1e-9
                {
                    carriers += 1;
                }
            }
            assert_eq!(
                carriers, 1,
                "{label}: the hit at {:?} is on {carriers} faces",
                hit.global.point
            );
        }
    }
    Ok(())
}

#[test]
fn the_energy_ledger_closes_for_both_roof_prisms() -> Engine<()> {
    let mut config = TraceConfig::deterministic();
    config.energy_cutoff = 1e-18;
    let mut worst = 0.0_f64;
    for (index, direction) in [
        Vec3::y(),
        Vec3::new(0.02, 1.0, 0.0),
        Vec3::new(0.0, 1.0, 0.02),
        Vec3::new(-0.02, 1.0, -0.02),
    ]
    .into_iter()
    .enumerate()
    {
        let entry = Vec3::new(12.0 + index as f64, 0.0, 4.0 - index as f64) - direction.normalize() * 8.0;
        let amici = amici_roof(LEG_MM, LENGTH_MM)?;
        let traced = Tracer::new(amici.scene(), &config).trace_one(&Ray::new(entry, direction, LAMBDA_NM, 1.0)?, 1)?;
        worst = worst.max(traced.imbalance().abs());
        assert!(traced.closes(1e-12), "amici {index}: {traced:?}");
        let roof = roof_pentaprism(25.0)?;
        let traced = Tracer::new(roof.scene(), &config).trace_one(&Ray::new(entry, direction, LAMBDA_NM, 1.0)?, 1)?;
        worst = worst.max(traced.imbalance().abs());
        assert!(traced.closes(1e-12), "roof pentaprism {index}: {traced:?}");
    }
    assert!(worst <= 1e-12, "worst imbalance {worst:e}");
    Ok(())
}

#[test]
fn the_roof_pentaprism_keeps_a_quarter_turn_and_three_reflections() -> Result<(), Failure> {
    // Roofing one reflector replaces that reflection by a half turn about the ridge,
    // so the map is the unroofed pentaprism's quarter turn composed with the roof's
    // own turn: exactly 90° in the section plane, three reflections, `det = −1`. Out
    // of the section plane the roof flips the transverse part, which is the image
    // erection the roof exists for.
    let mut roof = roof_pentaprism(25.0)?;
    let faces = roof_pentaprism_planes(25.0, 20.0);
    let entrance = roof.surface(RoofedFace::Entrance).expect("the entrance");
    let reflecting = roof.surface(RoofedFace::Reflecting).expect("the reflector");
    let roof_a = roof.surface(RoofedFace::RoofA).expect("roof A");
    let roof_b = roof.surface(RoofedFace::RoofB).expect("roof B");
    let exit = roof.surface(RoofedFace::Exit).expect("the exit");
    let quarter_turn = Rotation3::from_axis_angle(&Unit::new_normalize(Vec3::z()), core::f64::consts::FRAC_PI_2);
    let section_flip = Matrix3::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0);
    let mut draws = Draws::new(0x9E07);
    for trial in 0..8 {
        // Both orders through the roof: a ray at `+z` meets roof A first, one at
        // `−z` meets roof B first.
        let offset = 3.0 + 2.0 * draws.next();
        let (order, sequence) = if trial % 2 == 0 {
            (offset, [entrance, reflecting, roof_a, roof_b, exit])
        } else {
            (-offset, [entrance, reflecting, roof_b, roof_a, exit])
        };
        let slant = draws.signed() * 0.5_f64.to_radians();
        let direction = Vec3::new(slant.sin(), slant.cos(), 0.0).normalize();
        let entry = Vec3::new(11.0, 0.0, order);
        let (out, _, oracle) = traced_exit(roof.scene_mut(), &sequence, &faces, entry - direction * 8.0, direction)?;
        assert_close(out, oracle, &format!("trial {trial}: the oracle"), 1e-12);
        // In the section plane the deviation is exactly 90°, whichever order.
        let deviation = direction.dot(&out).acos().to_degrees();
        assert!(
            (deviation - 90.0).abs() <= 1e-9,
            "trial {trial}: the deviation is {deviation}°"
        );
        // And the map is the section's quarter turn composed with the roof's flip.
        let want = quarter_turn * (section_flip * direction);
        assert_close(out, want, &format!("trial {trial}: the roof's map"), 1e-12);
    }
    // The **out-of-plane** map, which is what the roof exists for: `section_flip` is
    // the identity on the section plane, so only a beam with a `z` component can tell
    // a roofed pentaprism from a plain one. Measured the way the Amici's map is —
    // centred differences about the section's own axis, so the `z` column's probes are
    // ±2.86° out of the plane and the `x` column's are in it. The composite is a fixed
    // linear map, `R(90°)` about the mirror-line composed with the roof's own flip of
    // the section, so the differences are exact over the whole cone.
    let closed = quarter_turn.matrix() * section_flip;
    for (order, side, sequence) in [
        ("+z", 4.0, [entrance, reflecting, roof_a, roof_b, exit]),
        ("−z", -4.0, [entrance, reflecting, roof_b, roof_a, exit]),
    ] {
        let axis = Vec3::y();
        let entry = Vec3::new(11.0, 0.0, side) - axis * 8.0;
        let (map, oracle) = direction_map(roof.scene_mut(), &sequence, &faces, entry, axis, PENTAPRISM_MAP_STEP)?;
        // The oracle's own map is the closed form, and the trace's is the oracle's.
        let delta = (oracle - closed).norm();
        assert!(delta <= 1e-12, "{order}: the oracle's map is {delta:e} from R(90°)·S");
        let delta = (map - oracle).norm();
        assert!(
            delta <= 1e-12,
            "{order}: the trace's map is {delta:e} from the oracle's"
        );
        // Three reflections, so an improper map — and orthogonal, which is what makes
        // it a direction map at all.
        let determinant = map.determinant();
        assert!(
            (determinant + 1.0).abs() <= 1e-12,
            "{order}: the roof pentaprism's map has determinant {determinant}, want −1 (three reflections)"
        );
        let orthonormality = (map.transpose() * map - Matrix3::identity()).norm();
        assert!(
            orthonormality <= 1e-12,
            "{order}: the map is not orthogonal: |MtM − I| = {orthonormality:e}"
        );
        // The image erection, out of plane: the section's transverse axis is reversed
        // by the roof's flip while the beam's own axis is carried by the quarter turn.
        let transverse = map * Vec3::z();
        assert!(
            (transverse + Vec3::z()).norm() <= 1e-12,
            "{order}: the roof does not flip the transverse axis: z goes to {transverse:?}"
        );
        let axial = map * Vec3::y();
        assert_close(axial, -Vec3::x(), &format!("{order}: the beam's own axis"), 1e-12);
        // The two slants together, which is the beam a real field of view has: 1° in
        // the section and 1° across it, four ways. Each exits exactly where
        // `R(90°)·S` says.
        for (x_slant, z_slant) in [
            (1.0_f64.to_radians(), 1.0_f64.to_radians()),
            (1.0_f64.to_radians(), -1.0_f64.to_radians()),
            (-1.0_f64.to_radians(), 1.0_f64.to_radians()),
            (-1.0_f64.to_radians(), -1.0_f64.to_radians()),
        ] {
            let direction = Vec3::new(x_slant.sin(), x_slant.cos() * z_slant.cos(), z_slant.sin()).normalize();
            let (out, _, oracle) = traced_exit(roof.scene_mut(), &sequence, &faces, entry, direction)?;
            assert_close(out, oracle, &format!("{order}: the oracle at {direction:?}"), 1e-12);
            assert_close(
                out,
                (closed * direction).normalize(),
                &format!("{order}: the roof's map at {direction:?}"),
                1e-12,
            );
            assert!(
                out.z.abs() >= 1e-3,
                "{order}: a beam slanted across the section left the plane: {out:?}"
            );
        }
        eprintln!(
            "{order}: |map − oracle| = {:.3e}, determinant {determinant:.15}, |MtM − I| = {orthonormality:.3e}",
            (map - oracle).norm()
        );
    }
    Ok(())
}

/// Generates a deterministic batch of rays aimed through the Amici roof.
fn amici_bench_rays(count: usize, seed: u64) -> Result<Vec<Ray>, Failure> {
    let mut rays = Vec::with_capacity(count);
    let slant_max = 0.4_f64.to_radians();
    for i in 0..count {
        #[allow(clippy::cast_possible_truncation)]
        let u = Sequence::Pseudo.point::<4>(i as u32, seed);
        let x = 11.0 + 4.0 * u[0];
        let z = -4.0 + 8.0 * u[1];
        let slant = (u[2] - 0.5) * 2.0 * slant_max;
        let lift = (u[3] - 0.5) * 2.0 * slant_max;
        let direction = Vec3::new(slant.sin() * lift.cos(), slant.cos() * lift.cos(), lift.sin()).normalize();
        let entry = Vec3::new(x, 0.0, z);
        let origin = entry - direction * 8.0;
        rays.push(Ray::new(origin, direction, LAMBDA_NM, 1.0)?);
    }
    Ok(rays)
}

/// Generates a deterministic batch of rays aimed through the roof pentaprism.
fn pentaprism_bench_rays(count: usize, seed: u64) -> Result<Vec<Ray>, Failure> {
    let mut rays = Vec::with_capacity(count);
    let slant_max = 0.4_f64.to_radians();
    for i in 0..count {
        #[allow(clippy::cast_possible_truncation)]
        let u = Sequence::Pseudo.point::<4>(i as u32, seed ^ 0x9E37_79B9);
        let x = 10.0 + 4.0 * u[0];
        let z = -4.0 + 8.0 * u[1];
        let slant = (u[2] - 0.5) * 2.0 * slant_max;
        let lift = (u[3] - 0.5) * 2.0 * slant_max;
        let direction = Vec3::new(slant.sin(), slant.cos() * lift.cos(), lift.sin()).normalize();
        let entry = Vec3::new(x, 0.0, z);
        let origin = entry - direction * 8.0;
        rays.push(Ray::new(origin, direction, LAMBDA_NM, 1.0)?);
    }
    Ok(rays)
}

fn roof_bench_medians(scene: &Scene, rays: &[Ray], cfg: &TraceConfig) -> (f64, f64, f64, f64, f64, f64, f64) {
    let jones = JonesVector::linear_horizontal();
    let mut scalar_ms = Vec::with_capacity(7);
    let mut pol_ms = Vec::with_capacity(7);
    let mut mean_interactions = 0.0;
    // Warm up both code paths before timing.
    let warm = Tracer::new(scene, cfg).trace(rays).unwrap();
    let _ = Tracer::new(scene, cfg).trace_polarized(rays, &jones).unwrap();
    for run in 0..7 {
        let t0 = Instant::now();
        let res = Tracer::new(scene, cfg).trace(rays).unwrap();
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        if run == 0 {
            let n = res.len() as f64;
            mean_interactions = res.iter().map(|r| f64::from(r.interactions)).sum::<f64>() / n;
            let _ = warm;
        }
        std::hint::black_box(&res);
        scalar_ms.push(dt);

        let t1 = Instant::now();
        let res_p = Tracer::new(scene, cfg).trace_polarized(rays, &jones).unwrap();
        let dtp = t1.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(&res_p);
        pol_ms.push(dtp);
    }
    let stats = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        (v[3], v[0], v[6])
    };
    let (sm, s0, s1) = stats(scalar_ms);
    let (pm, p0, p1) = stats(pol_ms);
    (sm, s0, s1, pm, p0, p1, mean_interactions)
}

#[test]
#[ignore = "release wall-clock benchmark for the Amici roof and roof pentaprism"]
fn bench_roof_prisms_wall_clock() {
    let count = 4096_usize;
    let cfg = TraceConfig {
        mode: taffeta_waveguide::TraceMode::Deterministic,
        energy_cutoff: 1e-18,
        max_depth: 32,
        ..TraceConfig::default()
    };
    let amici = amici_roof(LEG_MM, LENGTH_MM).unwrap();
    let amici_rays = amici_bench_rays(count, 0xA11C_1000).unwrap();
    let (as_m, as_lo, as_hi, ap_m, ap_lo, ap_hi, a_int) = roof_bench_medians(amici.scene(), &amici_rays, &cfg);

    let penta = roof_pentaprism(25.0).unwrap();
    let penta_rays = pentaprism_bench_rays(count, 0x9E07_0000).unwrap();
    let (ps_m, ps_lo, ps_hi, pp_m, pp_lo, pp_hi, p_int) = roof_bench_medians(penta.scene(), &penta_rays, &cfg);

    println!(
        "ROOF_WALL_BENCH rays={count} | amici scalar={as_m:.3}ms [{as_lo:.3}..{as_hi:.3}] pol={ap_m:.3}ms [{ap_lo:.3}..{ap_hi:.3}] mean_interactions={a_int:.1} | \
         pentaprism scalar={ps_m:.3}ms [{ps_lo:.3}..{ps_hi:.3}] pol={pp_m:.3}ms [{pp_lo:.3}..{pp_hi:.3}] mean_interactions={p_int:.1}"
    );
}
