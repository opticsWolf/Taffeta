// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The shared-face assembly builder: one surface per cemented joint, the right
//! medium on each side of it, and a refusal for every joint the geometry does
//! not support.

mod support;

use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::coating::{CoatingSide, IdealCoating};
use taffeta_core::material::Constant;
use taffeta_core::{Material, Ray, Vec3};
use taffeta_waveguide::{
    Assembly, AssemblyBuilder, FaceRef, HalfSpace, Joint, Polyhedron, PolyhedronBuilder, Prism, PrismBuilder,
    PrismSection, Result, SceneSurface, SurfaceRole, TraceConfig, TraceResult, Tracer, WallBehaviour,
};

/// A box `[x0, x1] × [y0, y1]`, 10 mm long in z. Faces: 0 −y, 1 +x, 2 +y, 3 −x.
fn block(n: f64, x: [f64; 2], y: [f64; 2]) -> Prism {
    block_in(n, x, y, air())
}

fn block_in(n: f64, x: [f64; 2], y: [f64; 2], ambient: Arc<dyn Material>) -> Prism {
    let section = PrismSection::new(vec![(x[0], y[0]), (x[1], y[0]), (x[1], y[1]), (x[0], y[1])]).unwrap();
    PrismBuilder::new(n_glass(n), ambient, section)
        .length_mm(10.0)
        .unwrap()
        .build()
        .unwrap()
}

/// The same box as a polyhedron. Faces: 0 −x, 1 +x, 2 −y, 3 +y, 4 −z, 5 +z.
fn solid_block(n: f64, x: [f64; 2], y: [f64; 2]) -> Polyhedron {
    let space = |normal: Vec3, offset: f64| HalfSpace::new(normal, offset, WallBehaviour::Polished).unwrap();
    PolyhedronBuilder::from_half_spaces(
        n_glass(n),
        air(),
        vec![
            space(-Vec3::x(), -x[0]),
            space(Vec3::x(), x[1]),
            space(-Vec3::y(), -y[0]),
            space(Vec3::y(), y[1]),
            space(-Vec3::z(), 5.0),
            space(Vec3::z(), 5.0),
        ],
    )
    .unwrap()
    .build()
    .unwrap()
}

/// Two boxes side by side along x with this joint.
fn pair(second: &Prism, joint: Joint) -> Result<Assembly> {
    AssemblyBuilder::new()
        .prism("a", &block(1.5, [0.0, 10.0], [0.0, 10.0]))?
        .prism("b", second)?
        .joint(joint)
        .build()
}

const A_RIGHT: FaceRef = FaceRef::new(0, 1);
const B_LEFT: FaceRef = FaceRef::new(1, 3);

fn touching(n: f64) -> Prism {
    block(n, [10.0, 20.0], [0.0, 10.0])
}

fn trace(assembly: &Assembly, origin: Vec3, direction: Vec3) -> TraceResult {
    let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0).unwrap();
    let result = Tracer::new(&assembly.scene, &TraceConfig::deterministic())
        .trace_one(&ray, 1)
        .unwrap();
    assert!(result.closes(1e-12), "ledger open by {}", result.imbalance());
    result
}

/// Turns a face into a detector, so the ledger books what reaches it.
fn detect_at(assembly: &mut Assembly, id: usize) {
    let mut face = assembly.scene.surfaces()[id].clone();
    face.surface.interaction = WallBehaviour::Absorbing.interaction(face.surface.frame.axis());
    let detector = SceneSurface::new(face.surface, face.front, face.back).detector();
    assembly.scene.replace(id, detector);
}

#[track_caller]
fn refused(result: Result<Assembly>, reason: &str) {
    let message = result.expect_err("the joint must be refused").to_string();
    assert!(message.contains(reason), "expected `{reason}` in `{message}`");
}

#[test]
fn a_cemented_joint_is_one_surface_with_a_solid_on_each_side() {
    let assembly = pair(&touching(1.7), Joint::cemented(A_RIGHT, B_LEFT)).unwrap();
    assert_eq!(assembly.scene.len(), 11);
    let id = assembly.surface(A_RIGHT).unwrap();
    assert_eq!(assembly.surface(B_LEFT), Some(id));
    assert_eq!(assembly.joints(), &[[id, id]]);
    let on_plane = assembly
        .scene
        .surfaces()
        .iter()
        .filter(|s| (s.surface.frame.axis().x.abs() - 1.0).abs() < 1e-12)
        .filter(|s| (s.surface.frame.origin().x - 10.0).abs() < 1e-9)
        .count();
    assert_eq!(on_plane, 1, "the second copy must be gone");

    let interface = &assembly.scene.surfaces()[id];
    assert_eq!(interface.front.n(LAMBDA_NM), 1.5);
    assert_eq!(interface.back.n(LAMBDA_NM), 1.7);
    assert_eq!(interface.role, SurfaceRole::Optical);
    assert_eq!(interface.name.as_deref(), Some("a+b.joint.0"));

    // Ownership: every surface belongs to exactly one part, in part order.
    let [a, b] = assembly.parts() else { panic!("two parts") };
    let mut owned: Vec<usize> = Vec::new();
    for part in [a, b] {
        owned.extend(part.owned_faces());
        owned.extend(part.ends().unwrap());
    }
    assert_eq!(owned, (0..11).collect::<Vec<_>>());
    assert_eq!(b.faces().len(), 4);
    assert_eq!(b.owned_faces().count(), 3);
}

#[test]
fn the_ledger_at_a_joint_is_one_fresnel_interface() {
    let mut assembly = pair(&touching(1.7), Joint::cemented(A_RIGHT, B_LEFT)).unwrap();
    // From inside the first solid into a detector on the second's far face, so
    // the joint is the first thing met and nothing comes back from the far side.
    let exit = assembly.surface(FaceRef::new(1, 1)).unwrap();
    detect_at(&mut assembly, exit);
    let result = trace(&assembly, Vec3::new(5.0, 5.0, 0.0), Vec3::x());
    let r_joint = (0.2_f64 / 3.2).powi(2);
    let r_air = (0.5_f64 / 2.5).powi(2);
    // Direct light plus the cavity between the joint and the entrance face.
    let first = result.detector_hits.iter().map(|h| h.energy).fold(0.0, f64::max);
    assert!((first - (1.0 - r_joint)).abs() < 1e-14, "direct {first}");
    let total = (1.0 - r_joint) / (1.0 - r_joint * r_air);
    assert!(
        (result.delivered - total).abs() < 1e-6,
        "delivered {}",
        result.delivered
    );
}

#[test]
fn an_index_matched_joint_is_invisible() {
    let joined = pair(&touching(1.5), Joint::cemented(A_RIGHT, B_LEFT)).unwrap();
    let whole = AssemblyBuilder::new()
        .prism("whole", &block(1.5, [0.0, 20.0], [0.0, 10.0]))
        .unwrap()
        .build()
        .unwrap();
    // Oblique, so it refracts in, crosses the joint and refracts out.
    let direction = Vec3::new(1.0, 0.2, 0.1).normalize();
    let (a, b) = (
        trace(&joined, Vec3::new(-5.0, 2.0, 0.0), direction),
        trace(&whole, Vec3::new(-5.0, 2.0, 0.0), direction),
    );
    assert!((a.escaped - b.escaped).abs() < 1e-12, "{} vs {}", a.escaped, b.escaped);
    assert!((a.edge - b.edge).abs() < 1e-12);
}

#[test]
fn an_air_gap_keeps_both_boundaries_and_reflects_past_the_critical_angle() {
    let gap = 0.05;
    let second = block(1.5, [10.0 + gap, 20.0 + gap], [0.0, 10.0]);
    let mut assembly = pair(&second, Joint::air_gap(A_RIGHT, B_LEFT, gap)).unwrap();
    assert_eq!(assembly.scene.len(), 12);
    let &[[a, b]] = assembly.joints() else {
        panic!("one joint")
    };
    assert_ne!(a, b);
    for id in [a, b] {
        assert_eq!(assembly.scene.surfaces()[id].back.n(LAMBDA_NM), 1.0);
    }
    detect_at(&mut assembly, b);
    let critical = (1.0_f64 / 1.5).asin();
    // The box's other walls keep the incidence on this face, so past the
    // critical angle nothing crosses on any later bounce either.
    for (offset, crosses) in [(-1e-3, true), (1e-3, false)] {
        let angle: f64 = critical + offset;
        let direction = Vec3::new(angle.cos(), angle.sin(), 0.0);
        let delivered = trace(&assembly, Vec3::new(9.0, 2.0, 0.0), direction).delivered;
        assert_eq!(delivered > 0.1, crosses, "{delivered} crosses at critical {offset:+}");
        assert!(crosses || delivered == 0.0, "{delivered} leaks past the critical angle");
    }
}

#[test]
fn a_coated_joint_lists_its_stack_from_the_named_side() {
    let coating = Arc::new(IdealCoating::splitter(0.3));
    for side in [
        CoatingSide::Front,
        CoatingSide::Back,
        CoatingSide::FacingDirection(-Vec3::x()),
    ] {
        let assembly = pair(
            &touching(1.5),
            Joint::coated(A_RIGHT, B_LEFT, side, coating.clone()).named("splitter"),
        )
        .unwrap();
        let id = assembly.surface(A_RIGHT).unwrap();
        let interface = &assembly.scene.surfaces()[id];
        assert_eq!(interface.name.as_deref(), Some("splitter"));
        let printed = format!("{:?}", interface.surface.interaction);
        assert_eq!(
            printed.contains("Reversed"),
            side != CoatingSide::Front,
            "{side:?}: {printed}"
        );
    }
}

#[test]
fn a_joint_replaces_the_behaviour_the_faces_were_built_with() {
    // An absorbing prism end cemented to a mirrored polyhedron face: neither
    // behaviour survives at the interface.
    let lower = block(1.5, [0.0, 10.0], [0.0, 10.0]);
    let upper = PolyhedronBuilder::from_half_spaces(
        n_glass(1.6),
        air(),
        [
            (-Vec3::x(), 0.0),
            (Vec3::x(), 10.0),
            (-Vec3::y(), 0.0),
            (Vec3::y(), 10.0),
            (-Vec3::z(), -5.0),
            (Vec3::z(), 9.0),
        ]
        .into_iter()
        .map(|(normal, offset)| HalfSpace::new(normal, offset, WallBehaviour::Mirror).unwrap())
        .collect(),
    )
    .unwrap()
    .build()
    .unwrap();
    let assembly = AssemblyBuilder::new()
        .prism("lower", &lower)
        .unwrap()
        .polyhedron("upper", &upper)
        .unwrap()
        .joint(Joint::cemented(FaceRef::end_plus(0), FaceRef::new(1, 4)))
        .build()
        .unwrap();
    let id = assembly.surface(FaceRef::end_plus(0)).unwrap();
    assert_eq!(assembly.scene.surfaces()[id].role, SurfaceRole::Optical);
    // Up through the joint, off the mirror, and down into the absorbing −z end.
    let result = trace(&assembly, Vec3::new(5.0, 5.0, 0.0), Vec3::z());
    assert!((result.edge - 1.0).abs() < 1e-12, "edge {}", result.edge);
}

#[test]
fn unrelated_joints_share_one_assembly() {
    // A closed 2 × 2 ring of cemented boxes, prisms and polyhedra mixed, and a
    // fifth part across an air gap.
    let assembly = AssemblyBuilder::new()
        .prism("a", &block(1.5, [0.0, 10.0], [0.0, 10.0]))
        .unwrap()
        .polyhedron("b", &solid_block(1.6, [10.0, 20.0], [0.0, 10.0]))
        .unwrap()
        .prism("c", &block(1.7, [10.0, 20.0], [10.0, 20.0]))
        .unwrap()
        .polyhedron("d", &solid_block(1.8, [0.0, 10.0], [10.0, 20.0]))
        .unwrap()
        .prism("e", &block(1.9, [20.5, 30.0], [0.0, 10.0]))
        .unwrap()
        // The owner is the joint's first face, here in later parts too.
        .joint(Joint::cemented(FaceRef::new(1, 0), FaceRef::new(0, 1)))
        .joint(Joint::cemented(FaceRef::new(2, 0), FaceRef::new(1, 3)))
        .joint(Joint::cemented(FaceRef::new(3, 1), FaceRef::new(2, 3)))
        .joint(Joint::cemented(FaceRef::new(0, 2), FaceRef::new(3, 2)))
        .joint(Joint::air_gap(FaceRef::new(1, 1), FaceRef::new(4, 3), 0.5))
        .build()
        .unwrap();
    assert_eq!(assembly.scene.len(), 5 * 6 - 4);
    let media = [(1.6, 1.5), (1.7, 1.6), (1.8, 1.7), (1.5, 1.8)];
    for (&[first, second], (front, back)) in assembly.joints().iter().zip(media) {
        assert_eq!(first, second);
        let interface = &assembly.scene.surfaces()[first];
        assert_eq!(interface.front.n(LAMBDA_NM), front);
        assert_eq!(interface.back.n(LAMBDA_NM), back);
    }
    assert_ne!(assembly.joints()[4][0], assembly.joints()[4][1]);
    let owned: usize = assembly
        .parts()
        .iter()
        .map(|part| part.owned_faces().count() + part.ends().map_or(0, |ends| ends.len()))
        .sum();
    assert_eq!(owned, assembly.scene.len());
    trace(
        &assembly,
        Vec3::new(-5.0, 6.0, 0.0),
        Vec3::new(1.0, 0.3, 0.02).normalize(),
    );
}

#[test]
fn references_that_name_nothing_or_repeat_are_refused() {
    let b = touching(1.7);
    refused(pair(&b, Joint::cemented(A_RIGHT, FaceRef::new(2, 0))), "part 2 face 0");
    refused(pair(&b, Joint::cemented(FaceRef::new(0, 4), B_LEFT)), "part 0 face 4");
    refused(
        pair(&b, Joint::cemented(A_RIGHT, FaceRef::new(0, 3))),
        "cannot be joined to itself",
    );
    let solid = AssemblyBuilder::new()
        .prism("a", &block(1.5, [0.0, 10.0], [0.0, 10.0]))
        .unwrap()
        .polyhedron("b", &solid_block(1.6, [10.0, 20.0], [0.0, 10.0]))
        .unwrap();
    refused(
        solid
            .clone()
            .joint(Joint::cemented(A_RIGHT, FaceRef::end_minus(1)))
            .build(),
        "part 1 end minus",
    );
    // Reuse, whichever side of the earlier joint the face was on.
    for again in [
        Joint::cemented(A_RIGHT, FaceRef::new(1, 0)),
        Joint::cemented(FaceRef::new(1, 0), A_RIGHT),
    ] {
        refused(
            solid
                .clone()
                .joint(Joint::cemented(A_RIGHT, FaceRef::new(1, 0)))
                .joint(again)
                .build(),
            "already joins",
        );
    }
    refused(AssemblyBuilder::new().build(), "at least one part");
    let twice = AssemblyBuilder::new().prism("a", &b).unwrap().prism("a", &b);
    assert!(twice.is_err(), "part names must be unique");
}

#[test]
fn faces_that_do_not_meet_as_declared_are_refused() {
    // Same direction, and perpendicular.
    refused(
        pair(&touching(1.7), Joint::cemented(A_RIGHT, FaceRef::new(1, 1))),
        "do not face each other",
    );
    refused(
        pair(&touching(1.7), Joint::cemented(A_RIGHT, FaceRef::new(1, 0))),
        "do not face each other",
    );
    // Opposed and in contact, but taller, or slid sideways.
    let taller = block(1.7, [10.0, 20.0], [0.0, 12.0]);
    let slid = block(1.7, [10.0, 20.0], [1.0, 11.0]);
    for other in [&taller, &slid] {
        refused(pair(other, Joint::cemented(A_RIGHT, B_LEFT)), "same outline");
    }
    let apart = |mm: f64| block(1.7, [10.0 + mm, 20.0], [0.0, 10.0]);
    // Contact declared across a gap or an overlap.
    for mm in [1e-6, -1e-6, 0.5] {
        refused(
            pair(&apart(mm), Joint::cemented(A_RIGHT, B_LEFT)),
            "the joint declares 0 mm",
        );
    }
    // A gap of the wrong size, one that is contact, and an overlap.
    for (mm, declared) in [(0.5, 0.4), (0.0, 0.1), (-0.1, 0.1)] {
        refused(
            pair(&apart(mm), Joint::air_gap(A_RIGHT, B_LEFT, declared)),
            "in front of",
        );
    }
    for declared in [0.0, -0.1, f64::NAN, f64::INFINITY] {
        refused(
            pair(&apart(0.1), Joint::air_gap(A_RIGHT, B_LEFT, declared)),
            "must be positive",
        );
    }
    refused(
        pair(&apart(0.0), Joint::air_gap(A_RIGHT, B_LEFT, 1e-12)),
        "cannot be told from contact",
    );
    // A gap is full-face too, and holds one medium.
    refused(
        pair(
            &block(1.7, [10.5, 20.0], [1.0, 11.0]),
            Joint::air_gap(A_RIGHT, B_LEFT, 0.5),
        ),
        "same outline",
    );
    let water: Arc<dyn Material> = Arc::new(Constant::real("water", 1.33));
    refused(
        pair(
            &block_in(1.7, [10.5, 20.0], [0.0, 10.0], water),
            Joint::air_gap(A_RIGHT, B_LEFT, 0.5),
        ),
        "two media",
    );
}

#[test]
fn a_part_must_be_a_bare_convex_solid() {
    let dart = PrismSection::new(vec![(0.0, 0.0), (10.0, 0.0), (3.0, 3.0), (0.0, 10.0)]).unwrap();
    let dart = PrismBuilder::new(n_glass(1.5), air(), dart).build().unwrap();
    let message = AssemblyBuilder::new().prism("dart", &dart).unwrap_err().to_string();
    assert!(message.contains("not convex"), "{message}");

    let mut crowded = touching(1.5);
    let extra = crowded.scene.surfaces()[0].clone().detector();
    crowded.scene.push(extra);
    let message = AssemblyBuilder::new()
        .prism("crowded", &crowded)
        .unwrap_err()
        .to_string();
    assert!(message.contains("finished assembly"), "{message}");
}

#[test]
fn distant_parts_still_need_to_fit_the_declared_joint() {
    let x = 1e9;
    let left = block(1.5, [x, x + 10.0], [0.0, 10.0]);
    let right = block(1.7, [x + 10.05, x + 20.0], [0.0, 10.0]);
    let builder = AssemblyBuilder::new()
        .prism("left", &left)
        .unwrap()
        .prism("right", &right)
        .unwrap();
    refused(
        builder.clone().joint(Joint::cemented(A_RIGHT, B_LEFT)).build(),
        "declares 0 mm",
    );
    assert!(builder.joint(Joint::air_gap(A_RIGHT, B_LEFT, 0.05)).build().is_ok());
}

#[test]
fn an_empty_aperture_on_a_part_is_rejected() {
    let mut part = touching(1.5);
    let id = part.faces()[0];
    let mut face = part.scene.surface(id).unwrap().clone();
    face.surface.aperture = Some(taffeta_core::Aperture::polygon(Vec::new()));
    part.scene.replace(id, face).unwrap();
    assert!(AssemblyBuilder::new().prism("invalid", &part).is_err());
}
