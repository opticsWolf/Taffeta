// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The pentaprism: constant deviation, a proper rotation, and why its reflectors
//! must be mirrored.
//!
//! Every expectation here is ray optics on the section's own closed form: the
//! vertices are written out from `face_mm` in the fixture, and `support::oracle`
//! walks the five planes with vector Snell's law and Householder reflections. The
//! tracer is compared against that walk, never against the builder's own
//! bookkeeping.
//!
//! The deviation is a rotation of 90° about the line where the two reflector
//! planes meet — the `z` axis, because both planes contain the extrusion. It holds
//! for every direction inside the acceptance cone, in and out of the section
//! plane, and the reason is in `PrismSection::pentaprism`'s documentation: the
//! exit face is the entrance face carried by that same rotation, so the two
//! refractions cancel exactly.

mod support;

use std::sync::Arc;

use support::oracle::{Draws, Face, Optic, walk};
use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::interaction::Absorbing;
use taffeta_core::nalgebra::{Rotation3, Unit};
use taffeta_core::{Aperture, Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    PathRecord, Pentaprism, PentaprismFace, Prism, PrismBuilder, PrismSection, Scene, SceneSurface, TraceConfig,
    Tracer, WallBehaviour,
};

/// Errors and refusals of the fixtures.
type Failure = Box<dyn std::error::Error>;
/// The engine's own refusals.
type Engine<T> = core::result::Result<T, taffeta_waveguide::Error>;

/// N-BK7's helium-d-line index, which the fixtures build their glass at.
const N_GLASS: f64 = 1.5168;
/// Section face length of the fixtures, mm.
const FACE_MM: f64 = 25.0;
/// Extrusion length of the fixtures, mm.
const LENGTH_MM: f64 = 20.0;
/// `sin 22.5°`, the pentaprism's own angle, written out because `f64::sin` is not
/// a constant expression: `sin(π/8) = 0.382 683 432 365 089 8`.
const SIN_HALF: f64 = 0.382_683_432_365_089_8;
/// `cos 22.5° = 0.923 879 532 511 286 7`.
const COS_HALF: f64 = 0.923_879_532_511_286_7;

fn glass() -> Arc<dyn Material> {
    n_glass(N_GLASS)
}

/// The closed-form vertices of the fixture's section, as
/// `PrismSection::pentaprism` documents them: `v0` the right angle, then `v1 … v4`
/// anticlockwise, each face `face_mm` long except the truncation.
fn vertices(face_mm: f64) -> Vec<(f64, f64)> {
    let (s, c) = (SIN_HALF, COS_HALF);
    vec![
        (0.0, 0.0),
        (face_mm, 0.0),
        (face_mm * (1.0 + s), face_mm * c),
        (face_mm * c, face_mm * (1.0 + s)),
        (0.0, face_mm),
    ]
}

/// The interior angle at vertex `index` of a polygon, radians.
fn interior_angle(polygon: &[(f64, f64)], index: usize) -> f64 {
    let count = polygon.len();
    let unit = |from: (f64, f64), to: (f64, f64)| {
        let length = (to.0 - from.0).hypot(to.1 - from.1);
        ((to.0 - from.0) / length, (to.1 - from.1) / length)
    };
    let (previous, here, next) = (
        polygon[(index + count - 1) % count],
        polygon[index],
        polygon[(index + 1) % count],
    );
    let incoming = unit(previous, here);
    let outgoing = unit(here, next);
    let cross = incoming.0 * outgoing.1 - incoming.1 * outgoing.0;
    let dot = incoming.0 * outgoing.0 + incoming.1 * outgoing.1;
    core::f64::consts::PI - cross.atan2(dot)
}

/// The seven planes of the closed-form fixture as an oracle: the five section
/// edges in edge order, then the two ends.
///
/// Edges 0 and 4 are the entrance and exit (refractive), edges 1 and 3 the
/// reflectors (ideal mirrors), edge 2 the truncation (a mirror too, so that the
/// walk has no special case for a face no beam reaches), and the ends stop the
/// walk: a beam that reaches one has left the intended path.
fn planes(face_mm: f64, refraction: Optic) -> Vec<Face> {
    let polygon = vertices(face_mm);
    let mut faces = Vec::with_capacity(7);
    for index in 0..polygon.len() {
        let (x0, y0) = polygon[index];
        let (x1, y1) = polygon[(index + 1) % polygon.len()];
        let (dx, dy) = (x1 - x0, y1 - y0);
        let length = dx.hypot(dy);
        // The outward normal of a counter-clockwise section: `(dy, −dx)`.
        let normal = Vec3::new(dy / length, -dx / length, 0.0);
        let point = Vec3::new(f64::midpoint(x0, x1), f64::midpoint(y0, y1), 0.0);
        let optic = if index == 0 || index == 4 {
            refraction
        } else {
            Optic::Mirror
        };
        faces.push(Face::through(point, normal, optic));
    }
    let half = LENGTH_MM / 2.0;
    faces.push(Face::through(Vec3::new(0.0, 0.0, half), Vec3::z(), Optic::Stop));
    faces.push(Face::through(Vec3::new(0.0, 0.0, -half), -Vec3::z(), Optic::Stop));
    faces
}

/// The refractive optic of a bare N-BK7-to-air interface.
fn bare() -> Optic {
    Optic::Refractive {
        n_inside: N_GLASS,
        n_outside: 1.0,
    }
}

/// A detector facing back along `axis` at `point`, wide enough that only a real
/// disagreement about the exit *point* can make the beam miss it.
fn detector(scene: &mut Scene, point: Vec3, axis: Vec3) -> usize {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(point, axis).expect("a detector frame"))
                .with_aperture(Aperture::circular(15.0)),
            air(),
            air(),
        )
        .detector()
        .named("detector"),
    )
}

/// The recorded path whose steps are exactly these surfaces, in this order.
///
/// Exact, not a prefix: every ghost shares a prefix with the beam.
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

/// Places a detector where the oracle says the beam leaves, traces the ray, and
/// returns the direction and point it left the solid's last face with.
///
/// `sequence` is the prism's own surface ids in the order the beam meets them.
fn traced_exit(
    scene: &mut Scene,
    sequence: &[usize],
    faces: &[Face],
    origin: Vec3,
    direction: Vec3,
) -> Result<(Vec3, Vec3, Vec3, f64), Failure> {
    let expected = walk(faces, origin, direction);
    let detector = detector(
        scene,
        expected.exit_point + expected.exit_direction * 15.0,
        -expected.exit_direction,
    );
    let mut config = TraceConfig::deterministic();
    config.max_paths = 16;
    config.energy_cutoff = 1e-18;
    config.max_depth = 32;
    let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0)?;
    let traced = Tracer::new(scene, &config).trace_one(&ray, 1)?;
    assert!(traced.closes(1e-12), "ledger {:?}", traced);
    let _ = detector;
    // The beam's path is the one that meets exactly the prism's own faces, in
    // order: a ghost shares a prefix with it and goes on to a detector hit too, so
    // a prefix match would find ghosts as well.
    let path = the_path_through(&traced.paths, sequence);
    let last = path.steps.last().expect("a step");
    Ok((last.direction, last.point, expected.exit_direction, path.final_energy()))
}

fn assert_close(got: Vec3, want: Vec3, what: &str, tolerance: f64) {
    let delta = (got - want).norm();
    assert!(
        delta <= tolerance,
        "{what}: got {got:?}, want {want:?}, |Δ| = {delta:e}"
    );
}

/// The unpolarized Fresnel power transmittance of one bare interface, written out
/// here: the mean of the two channel powers, at `cos_i` from `n1` into `n2`.
fn fresnel_transmittance(n1: f64, n2: f64, cos_i: f64) -> f64 {
    let sin_i = (1.0 - cos_i * cos_i).max(0.0).sqrt();
    let sin_t = n1 * sin_i / n2;
    let cos_t = (1.0 - sin_t * sin_t).max(0.0).sqrt();
    let ts = 2.0 * n1 * cos_i / (n1 * cos_i + n2 * cos_t);
    let tp = 2.0 * n1 * cos_i / (n2 * cos_i + n1 * cos_t);
    // `|t|²` is a field ratio; the power ratio carries the flux factor.
    let flux = n2 * cos_t / (n1 * cos_i);
    0.5 * (ts * ts + tp * tp) * flux
}

/// An orthonormal pair spanning the plane transverse to the unit `axis`, in the
/// right-handed order `(e1, e2, axis)`.
fn transverse_basis(axis: Vec3) -> [Vec3; 2] {
    let seed = if axis.x.abs() < 0.9 { Vec3::x() } else { Vec3::y() };
    let e1 = (seed - axis * seed.dot(&axis)).normalize();
    [e1, axis.cross(&e1)]
}

/// The 2×2 direction map on the plane transverse to `axis`, measured from the
/// traces of two probes.
///
/// The columns are the images of the transverse basis, read in the output's own
/// transverse basis; the determinant is therefore the map's, whatever bases a
/// caller would have chosen. `axial_out` is where the oracle sends the axial ray,
/// which is what the output's basis is built on: the oracle's geometry, not the
/// tracer's.
fn direction_map(
    scene: &mut Scene,
    sequence: &[usize],
    faces: &[Face],
    entry: Vec3,
    axis: Vec3,
    axial_out: Vec3,
) -> Result<f64, Failure> {
    let [in_1, in_2] = transverse_basis(axis);
    let [out_1, out_2] = transverse_basis(axial_out);
    // A finite difference's own round-off is `ε/step` per column — the direction
    // is accurate to about `1e-12` absolute — so the step is as large as the
    // acceptance cone allows: the map is exactly linear, so a wide one costs
    // nothing but the aperture.
    let step: f64 = 0.05;
    // The traced directions are unit vectors, so `axis + step·p`, normalized, has
    // a transverse part scaled by `1/|axis + step·p|`: that factor is undone here
    // rather than left in the determinant.
    let norm = (1.0 + step * step).sqrt();
    let mut columns = [[0.0_f64; 2]; 2];
    for (index, probe) in [in_1, in_2].into_iter().enumerate() {
        let direction = (axis + probe * step).normalize();
        let (out, _, _, _) = traced_exit(scene, sequence, faces, entry - direction * 8.0, direction)?;
        let transverse = out - axial_out * out.dot(&axial_out);
        columns[0][index] = transverse.dot(&out_1) * norm / step;
        columns[1][index] = transverse.dot(&out_2) * norm / step;
    }
    Ok(columns[0][0] * columns[1][1] - columns[0][1] * columns[1][0])
}

#[test]
fn the_section_is_the_five_angled_pentagon_it_claims_to_be() -> Result<(), Failure> {
    let section = PrismSection::pentaprism(FACE_MM)?;
    let polygon = vertices(FACE_MM);
    assert_eq!(section.faces(), 5);
    for (got, want) in section.vertices().iter().zip(&polygon) {
        assert!(
            (got.0 - want.0).abs() <= 1e-12 && (got.1 - want.1).abs() <= 1e-12,
            "{got:?} vs {want:?}"
        );
    }
    let expected = [90.0, 112.5, 112.5, 112.5, 112.5];
    for (index, want) in expected.into_iter().enumerate() {
        let got = interior_angle(&polygon, index).to_degrees();
        assert!(
            (got - want).abs() <= 1e-12,
            "the angle at v{index} is {got}°, want {want}°"
        );
    }
    let side = |index: usize| {
        let (x0, y0) = polygon[index];
        let (x1, y1) = polygon[(index + 1) % polygon.len()];
        (x1 - x0).hypot(y1 - y0)
    };
    for index in [0usize, 1, 3, 4] {
        assert!(
            (side(index) - FACE_MM).abs() <= 1e-12,
            "side {index} is {}",
            side(index)
        );
    }
    let truncation = 2.0_f64.sqrt() * FACE_MM * (1.0 + SIN_HALF - COS_HALF);
    assert!((side(2) - truncation).abs() <= 1e-12, "the truncation is {}", side(2));
    let area = FACE_MM * FACE_MM * (0.5 + SIN_HALF + COS_HALF - 2.0_f64.sqrt() / 4.0);
    assert!(
        (section.area_mm2() - area).abs() <= 1e-10,
        "area {}",
        section.area_mm2()
    );
    assert!(
        (section.perimeter_mm() - (4.0 * FACE_MM + truncation)).abs() <= 1e-10,
        "perimeter {}",
        section.perimeter_mm()
    );
    // Entrance perpendicular to exit; the reflectors 45° apart; the truncation's
    // normal on the section's axis of symmetry.
    let normals = [
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(COS_HALF, -SIN_HALF, 0.0),
        Vec3::new(core::f64::consts::FRAC_1_SQRT_2, core::f64::consts::FRAC_1_SQRT_2, 0.0),
        Vec3::new(-SIN_HALF, COS_HALF, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
    ];
    assert!(normals[0].dot(&normals[4]).abs() <= 1e-15, "entrance ⊥ exit");
    // The angle between the two outward normals is 135°, so the *planes* meet at
    // 45°: two reflections in them compose to a quarter turn.
    let normal_angle = normals[1].dot(&normals[3]).acos().to_degrees();
    assert!(
        (normal_angle - 135.0).abs() <= 1e-12,
        "the reflectors' normals meet at {normal_angle}°"
    );
    assert_close(
        normals[2],
        Vec3::new(1.0, 1.0, 0.0).normalize(),
        "the truncation faces the axis",
        1e-15,
    );
    Ok(())
}

#[test]
fn the_roles_are_the_faces_the_section_orders_them_in() -> Engine<()> {
    let pentaprism = Pentaprism::new(glass(), air(), FACE_MM, LENGTH_MM)?;
    for (role, id) in pentaprism.roles() {
        assert_eq!(pentaprism.prism().face(role.index()), Some(id), "{role:?}");
    }
    assert_eq!(PentaprismFace::ALL.map(PentaprismFace::index), [0, 1, 2, 3, 4]);
    for role in PentaprismFace::ALL {
        let surface = pentaprism
            .prism()
            .scene
            .surface(pentaprism.surface(role))
            .expect("a surface");
        let name = surface.name.as_deref().unwrap_or_default();
        let want = if role.is_reflecting() { "mirror" } else { "polished" };
        assert!(name.ends_with(want), "{role:?} is named {name}, want a {want} face");
    }
    // A section that is not a pentaprism is refused by the wrapper.
    let right = PrismBuilder::new(glass(), air(), PrismSection::right_angle(30.0)?).build()?;
    assert!(Pentaprism::from_prism(right).is_err());
    Ok(())
}

#[test]
fn the_deviation_is_a_quarter_turn_for_every_direction_in_the_cone() -> Result<(), Failure> {
    let mut pentaprism = Pentaprism::new(glass(), air(), FACE_MM, LENGTH_MM)?;
    let fields = planes(FACE_MM, bare());
    let sequence = [
        pentaprism.surface(PentaprismFace::Entrance),
        pentaprism.surface(PentaprismFace::ReflectingB),
        pentaprism.surface(PentaprismFace::ReflectingA),
        pentaprism.surface(PentaprismFace::Exit),
    ];
    // The line the two reflector planes meet on. Both planes contain the
    // extrusion axis, so they meet along a line parallel to it.
    let quarter_turn = Rotation3::from_axis_angle(&Unit::new_normalize(Vec3::z()), core::f64::consts::FRAC_PI_2);
    let mut draws = Draws::new(0x5EED);
    let mut in_plane = 0usize;
    let mut out_of_plane = 0usize;
    for trial in 0..24 {
        let tilted = trial % 2 == 1;
        // A direction up to 1.5° off `+y`: slanted inside the section's plane, and
        // — for half the trials — lifted out of it.
        let slant = draws.signed() * 1.5_f64.to_radians();
        let lift = if tilted {
            draws.signed() * 1.5_f64.to_radians()
        } else {
            0.0
        };
        let direction = Vec3::new(slant.sin() * lift.cos(), slant.cos() * lift.cos(), lift.sin()).normalize();
        let entry = Vec3::new(
            8.0 + 9.0 * draws.next(),
            0.0,
            if tilted { 4.0 * draws.signed() } else { 0.0 },
        );
        let (out, _, oracle, _) = traced_exit(
            pentaprism.scene_mut(),
            &sequence,
            &fields,
            entry - direction * 8.0,
            direction,
        )?;
        let want = quarter_turn * direction;
        assert_close(out, want, &format!("trial {trial}: the exit direction"), 1e-12);
        assert_close(out, oracle, &format!("trial {trial}: the oracle"), 1e-12);
        if tilted {
            out_of_plane += 1;
        } else {
            in_plane += 1;
        }
    }
    assert_eq!((in_plane, out_of_plane), (12, 12));
    Ok(())
}

#[test]
fn the_direction_map_is_a_proper_rotation() -> Result<(), Failure> {
    // Two reflections compose to a rotation, so the map's determinant is `+1`;
    // one reflection -- the plain right-angle prism -- has `-1`. That sign is what
    // "the roof erects the image" means.
    let mut pentaprism = Pentaprism::new(glass(), air(), FACE_MM, LENGTH_MM)?;
    let fields = planes(FACE_MM, bare());
    let sequence = [
        pentaprism.surface(PentaprismFace::Entrance),
        pentaprism.surface(PentaprismFace::ReflectingB),
        pentaprism.surface(PentaprismFace::ReflectingA),
        pentaprism.surface(PentaprismFace::Exit),
    ];
    let axial_out = walk(&fields, Vec3::new(12.0, -8.0, 0.0), Vec3::y()).exit_direction;
    let det = direction_map(
        pentaprism.scene_mut(),
        &sequence,
        &fields,
        Vec3::new(12.0, 0.0, 0.0),
        Vec3::y(),
        axial_out,
    )?;
    assert!(
        (det - 1.0).abs() <= 1e-12,
        "the pentaprism's direction map has determinant {det}, want +1"
    );

    // The same measurement on the plain right-angle prism: one TIR, so `-1`.
    let mut prism = PrismBuilder::new(glass(), air(), PrismSection::right_angle(30.0)?)
        .length_mm(LENGTH_MM)?
        .build()?;
    let plain = {
        let mut faces = Vec::with_capacity(5);
        let polygon: [(f64, f64); 3] = [(0.0, 0.0), (30.0, 0.0), (0.0, 30.0)];
        for index in 0..3 {
            let (x0, y0) = polygon[index];
            let (x1, y1) = polygon[(index + 1) % 3];
            let (dx, dy) = (x1 - x0, y1 - y0);
            let length = dx.hypot(dy);
            faces.push(Face::through(
                Vec3::new(f64::midpoint(x0, x1), f64::midpoint(y0, y1), 0.0),
                Vec3::new(dy / length, -dx / length, 0.0),
                if index == 1 { Optic::Mirror } else { bare() },
            ));
        }
        let half = LENGTH_MM / 2.0;
        faces.push(Face::through(Vec3::new(0.0, 0.0, half), Vec3::z(), Optic::Stop));
        faces.push(Face::through(Vec3::new(0.0, 0.0, -half), -Vec3::z(), Optic::Stop));
        faces
    };
    let sequence = [
        prism.face(0).expect("the x leg"),
        prism.face(1).expect("the hypotenuse"),
        prism.face(2).expect("the y leg"),
    ];
    let axial_out = walk(&plain, Vec3::new(15.0, -8.0, 0.0), Vec3::y()).exit_direction;
    let det = direction_map(
        &mut prism.scene,
        &sequence,
        &plain,
        Vec3::new(15.0, 0.0, 0.0),
        Vec3::y(),
        axial_out,
    )?;
    assert!(
        (det + 1.0).abs() <= 1e-12,
        "the plain prism's direction map has determinant {det}, want −1"
    );
    Ok(())
}

#[test]
fn a_polished_pentaprism_leaks_the_beam_at_its_reflectors() -> Result<(), Failure> {
    // The reflectors are met at 22.5° inside the glass, so a polished one is a
    // bare interface: it reflects only the Fresnel part and refracts the rest out
    // of the part. This is why a pentaprism is silvered.
    let mut prism: Prism = PrismBuilder::new(glass(), air(), PrismSection::pentaprism(FACE_MM)?)
        .length_mm(LENGTH_MM)?
        .build()?;
    let fields = planes(FACE_MM, bare());
    let direction = Vec3::y();
    let sequence = [
        prism.face(0).expect("the entrance"),
        prism.face(3).expect("reflecting B"),
        prism.face(1).expect("reflecting A"),
        prism.face(4).expect("the exit"),
    ];
    let entry = Vec3::new(12.0, 0.0, -8.0);
    let (_, _, _, carried) = traced_exit(&mut prism.scene, &sequence, &fields, entry - direction * 8.0, direction)?;

    // The closed form of the two-reflector path's weight.
    let cos_i = 22.5_f64.to_radians().cos();
    let through_mirror = fresnel_transmittance(N_GLASS, 1.0, cos_i);
    let reflected = 1.0 - through_mirror;
    let entry_t = fresnel_transmittance(1.0, N_GLASS, 1.0);
    let want = entry_t * reflected * reflected * entry_t;
    assert!(
        (carried - want).abs() <= 1e-12,
        "the two-reflector path carries {carried} of the beam; the closed form says {want}"
    );
    // Most of the light leaves the part at the reflectors: they pass
    // `1 − R² = 0.19` of what reaches them straight out.
    let leaked = 1.0 - reflected * reflected;
    assert!(
        leaked > 0.5,
        "a polished pentaprism must leak most of the beam, leaks {leaked}"
    );
    Ok(())
}

#[test]
fn the_energy_ledger_closes_for_a_mirrored_pentaprism() -> Engine<()> {
    let pentaprism = Pentaprism::new(glass(), air(), FACE_MM, LENGTH_MM)?;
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
        let entry = Vec3::new(9.0 + 2.0 * index as f64, 0.0, 0.5 * index as f64);
        let ray = Ray::new(entry - direction.normalize() * 6.0, direction, LAMBDA_NM, 1.0)?;
        let traced = Tracer::new(pentaprism.scene(), &config).trace_one(&ray, 1)?;
        worst = worst.max(traced.imbalance().abs());
        assert!(traced.closes(1e-12), "{index}: {traced:?}");
    }
    assert!(worst <= 1e-12, "worst imbalance {worst:e}");
    Ok(())
}

#[test]
fn a_mirror_wall_is_an_ideal_reflector() -> Engine<()> {
    // The wall behaviour the pentaprism's reflectors are built with: nothing is
    // lost, at any angle, and a polarized trace sees no diattenuation.
    let prism = PrismBuilder::new(glass(), air(), PrismSection::right_angle(30.0)?)
        .length_mm(LENGTH_MM)?
        .face(1, WallBehaviour::Mirror)?
        .face(2, WallBehaviour::Absorbing)?
        .build()?;
    let ray = Ray::new(Vec3::new(15.0, -6.0, -5.0), Vec3::y(), LAMBDA_NM, 1.0)?;
    let mut config = TraceConfig::deterministic();
    config.energy_cutoff = 1e-18;
    let traced = Tracer::new(&prism.scene, &config).trace_one(&ray, 1)?;
    // An absorbing wall books what it removes at the edge, not among the optical
    // losses: the light left the intended beam.
    assert!(
        traced.edge > 0.9,
        "the mirror reflects and the far leg absorbs: edge {}, absorbed {}",
        traced.edge,
        traced.absorbed
    );
    assert!(traced.edge < 1.0, "the entrance's own reflection still leaves the part");
    assert!(traced.closes(1e-12), "{traced:?}");
    let surface = prism
        .scene
        .surface(prism.face(1).expect("the hypotenuse"))
        .expect("a surface");
    assert!(surface.name.as_deref().unwrap_or_default().ends_with("mirror"));
    Ok(())
}
