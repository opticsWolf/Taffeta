// The in-coupler as a part of its own: one interface, one slot, the same maths.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The in-coupling prism, attached to a built plate instead of built into it.
//!
//! A coupler is a value the caller makes ([`IncouplingPrism::at_face`]) and hands
//! to [`FacetArray::attach`], which puts the prism's **one shared refractive
//! interface** in the end face — plate on its front, prism on its back — in place
//! of that edge's wall. Three things have to hold, and they are what this file
//! checks:
//!
//! - **One surface, one hit.** A launch ray crossing the interface meets it
//!   exactly once: no second face a nanometre behind the first, and no gap a ray
//!   aimed at the plate can slip through. Two surfaces in the same plane answer
//!   with a double hit or a gap depending on which side a ray grazes, which is
//!   why the prism replaces the wall rather than standing beside it.
//! - **The slot, not a new place.** The face keeps the replaced wall's surface id,
//!   so the scene keeps its length and everything that recorded the id — a wall
//!   slot, a path record — goes on naming the same place. On an edge opened with
//!   [`EdgeWalls::open_edge`] the face goes into the hole instead.
//! - **The same launch.** The direction a launch ray must have inside the prism
//!   and the guided direction it refracts to are the maths the builder used to do
//!   ([`CouplingFace`]'s `coupler_surface`), moved whole onto the part. The test
//!   recomputes the old expressions here and compares **bit for bit**.

mod support;

use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::material::Constant;
use taffeta_core::{Material, Ray, Vec3};
use taffeta_waveguide::{
    CascadeBuilder, Edge, EdgeWalls, FacetArrayBuilder, FacetRow, GuidedBeam, IncouplingPrism, Scene, SlabBuilder,
    TraceConfig, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Plate index of the fixtures.
const N_PLATE: f64 = 1.75;
/// In-coupling prism index: below the plate's, so the interface is a real
/// refraction and not a window.
const N_PRISM: f64 = 1.70;
/// Guided momentum `n sin θ` inside the plate, the design number of
/// `tests/facet_array.rs`.
const MOMENTUM: f64 = 1.40;
/// Plate thickness, mm.
const THICKNESS: f64 = 2.0;
/// Face half-width, mm.
const HALF_WIDTH: f64 = 6.0;
/// Face half-height, mm.
const HALF_HEIGHT: f64 = 4.0;

/// The plate's material.
fn plate() -> Arc<dyn Material> {
    n_glass(N_PLATE)
}

/// The prism's material.
fn prism() -> Arc<dyn Material> {
    Arc::new(Constant::real("prism", N_PRISM))
}

/// The prism every fixture attaches: `−x`, momentum `1.40`, square cut, at the
/// test wavelength.
fn coupler() -> IncouplingPrism {
    IncouplingPrism::at_face(Edge::MinusX, prism(), GuidedBeam::Momentum(MOMENTUM), 0.0, LAMBDA_NM)
}

/// A facet-array plate with three 26.57° facets and an absorbing rim: the design
/// the reflective family is built on, small enough to trace in a test.
fn array() -> core::result::Result<taffeta_waveguide::FacetArray, taffeta_waveguide::Error> {
    let row = FacetRow::new(
        Vec3::new(-1.0, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        1.2,
        3,
        taffeta_waveguide::out_coupling_facet(MOMENTUM / N_PLATE)?.normal,
        HALF_HEIGHT,
        (0..3)
            .map(|_| Arc::new(taffeta_core::coating::IdealCoating::splitter(0.05)) as Arc<dyn taffeta_core::Coating>)
            .collect(),
    )?;
    FacetArrayBuilder::new(plate(), air(), THICKNESS)?
        .size(HALF_WIDTH, HALF_HEIGHT)?
        .named("coupler")
        .row(row)?
        .walls(EdgeWalls::absorbing())
        .build()
}

/// The old `FacetArrayBuilder::coupler_surface` expression, kept here as the
/// reference the moved helper has to reproduce: the guided direction from the
/// momentum, the prism direction by Snell through a wedge-tilted end face.
fn old_launch(guided_momentum: f64, tilt_deg: f64, wavelength_nm: f64) -> Option<(Vec3, Vec3)> {
    let n_plate = plate().nk(wavelength_nm).re;
    let n_prism = prism().nk(wavelength_nm).re;
    if !(0.0..1.0).contains(&(guided_momentum / n_plate)) {
        return None;
    }
    let sine = guided_momentum / n_plate;
    let guided = Vec3::new(sine, 0.0, (1.0 - sine * sine).sqrt());
    let tilt = tilt_deg.to_radians();
    let outward = Vec3::new(-tilt.cos(), 0.0, tilt.sin());
    let input = taffeta_core::snell::refract(&guided, &outward, n_plate, n_prism)?;
    Some((input, guided))
}

/// A detector plane across `center` whose local `+z` is `axis`: an absorbing
/// rectangle marked as a detector, so what reaches it is the trace's `delivered`.
fn eye(
    scene: &mut Scene,
    center: Vec3,
    axis: Vec3,
    half_width: f64,
    half_height: f64,
) -> core::result::Result<usize, taffeta_waveguide::Error> {
    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::Absorbing;
    use taffeta_core::{Aperture, Frame, Surface};
    use taffeta_waveguide::SceneSurface;
    Ok(scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(center, axis)?)
                .with_aperture(Aperture::rectangular(half_width, half_height)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    ))
}

/// Asserts two vectors agree to the last bit of every component.
fn assert_bit_identical(label: &str, want: Vec3, got: Vec3) {
    for (name, want, got) in [("x", want.x, got.x), ("y", want.y, got.y), ("z", want.z, got.z)] {
        assert_eq!(
            want.to_bits(),
            got.to_bits(),
            "{label}: {name} is {got:?}, want {want:?} bit for bit"
        );
    }
}

#[test]
fn the_interface_takes_the_wall_s_slot_and_the_scene_keeps_its_length() -> TestResult {
    let before = array()?;
    let facets = before.facets.len();
    let surfaces = before.scene.len();
    let wall = before
        .wall(Edge::MinusX)
        .expect("the rim is shut before the part goes on");
    assert_eq!(surfaces, 2 + facets + 4, "two faces, the facets and four walls");
    assert_eq!(wall, 2 + facets, "the −x wall is the first of the four");

    let mut after = array()?;
    let id = after.attach(coupler())?;
    assert_eq!(
        after.scene.len(),
        surfaces,
        "the prism replaces a surface; it does not add one"
    );
    assert_eq!(id, wall, "the face keeps the wall's id");
    assert_eq!(after.coupler, Some(id));
    assert_eq!(after.wall(Edge::MinusX), None, "the prism is what closes that end now");
    for edge in [Edge::PlusX, Edge::MinusY, Edge::PlusY] {
        assert_eq!(
            after.wall(edge),
            before.wall(edge),
            "the other three edges are untouched"
        );
    }
    // The two media are the plate on the front (its local `−z` is the plate's
    // inside, since the face's `+z` points out of the end face) and the prism
    // behind it: one interface, not a solid face on either side.
    let face = after.scene.surface(id).expect("the face is in the scene");
    assert_eq!(face.front.nk(LAMBDA_NM).re.to_bits(), N_PLATE.to_bits());
    assert_eq!(face.back.nk(LAMBDA_NM).re.to_bits(), N_PRISM.to_bits());

    let launch = coupler().launch(N_PLATE)?;
    assert_eq!(after.input_direction, Some(launch.input));
    assert_eq!(after.guided_direction, Some(launch.guided));
    Ok(())
}

#[test]
fn a_launch_ray_meets_the_interface_once_with_no_twin_behind_it() -> TestResult {
    let mut array = array()?;
    let id = array.attach(coupler())?;
    let launch = coupler().launch(N_PLATE)?;

    // The face's own plane: nothing else in the scene may stand in it.
    let face = array.scene.surface(id).expect("the face is in the scene");
    let origin = face.surface.frame.origin();
    let axis = face.surface.frame.axis();
    let in_the_face = array
        .scene
        .surfaces()
        .iter()
        .filter(|surface| {
            let other = surface.surface.frame;
            (other.origin() - origin).norm() < 1e-12 && (other.axis() - axis).norm() < 1e-12
        })
        .count();
    assert_eq!(in_the_face, 1, "one surface in the end face, not two");

    // A grid over the end face, from inside the prism: every ray meets the
    // interface first (no gap) and nothing else in the same place (no double hit).
    let mut scratch = Vec::new();
    for row in 0..5 {
        for column in 0..5 {
            let y = -HALF_HEIGHT * 0.8 + 1.6 * HALF_HEIGHT * f64::from(row) / 4.0;
            let z = THICKNESS * 0.2 + 0.6 * THICKNESS * f64::from(column) / 4.0;
            let start = Vec3::new(-HALF_WIDTH, y, z) - launch.input * 0.75;
            let ray = Ray::new(start, launch.input, LAMBDA_NM, 1.0)?;
            let (hit, _) = array
                .scene
                .nearest(&ray, 0.0, &mut scratch)?
                .expect("a ray aimed at the end face must meet the interface");
            assert_eq!(hit, id, "the first surface a launch ray meets is the interface");

            // Just inside the plate: the interface is behind the ray and the next
            // surface is a face or a facet, never the interface again.
            let inside = Ray::new(ray.at(0.75 + 1e-6), launch.guided, LAMBDA_NM, 1.0)?;
            let (next, next_hit) = array
                .scene
                .nearest(&inside, 0.0, &mut scratch)?
                .expect("the plate's other surfaces are ahead");
            assert_ne!(next, id, "the interface cannot be met twice by one straight ray");
            assert!(
                inside.at(0.0) != next_hit.global.point,
                "the next hit is a real one, not a coincident second face"
            );
        }
    }
    Ok(())
}

#[test]
fn a_traced_launch_crosses_the_interface_once_and_keeps_its_ledger() -> TestResult {
    let mut array = array()?;
    let id = array.attach(coupler())?;
    let launch = coupler().launch(N_PLATE)?;
    // A detector above the plate, windowed to the whole face: what the facets
    // deliver is the trace's `delivered`.
    let eye = eye(
        &mut array.scene,
        Vec3::new(0.0, 0.0, THICKNESS + 4.0),
        -Vec3::z(),
        HALF_WIDTH,
        HALF_HEIGHT,
    )?;

    let mut config = TraceConfig::deterministic();
    config.max_paths = 1;
    let tracer = Tracer::new(&array.scene, &config);
    let mut arrivals = 0;
    let mut recorded = 0;
    for index in 0..9 {
        let y = -HALF_HEIGHT * 0.6 + 1.2 * HALF_HEIGHT * f64::from(index) / 8.0;
        let start = Vec3::new(-HALF_WIDTH, y, THICKNESS * 0.5) - launch.input * 0.75;
        let ray = Ray::new(start, launch.input, LAMBDA_NM, 1.0)?;
        let result = tracer.trace_one(&ray, 0)?;
        assert!(
            result.interactions >= 1,
            "the launch must meet the interface, got {} interactions",
            result.interactions
        );
        assert!(
            result.imbalance().abs() < 1e-12,
            "the ledger must close, imbalance {:e}",
            result.imbalance()
        );
        arrivals += result.detector_hits.iter().filter(|hit| hit.surface == eye).count();
        if let Some(path) = result.paths.first() {
            recorded += 1;
            let first = path.steps.first().expect("a recorded path has steps");
            assert_eq!(first.surface, id, "a launch ray's first interaction is the interface");
            // A guided beam may legitimately come back to the launch end — the
            // interface is a refractive face on that side too — but no hit may be
            // repeated at the same point, which is what a second coincident face
            // would answer with.
            let crossings: Vec<Vec3> = path
                .steps
                .iter()
                .filter(|step| step.surface == id)
                .map(|step| step.point)
                .collect();
            assert!(
                !crossings.is_empty() && crossings.len() <= 4,
                "one interface, met a handful of times at most, got {}",
                crossings.len()
            );
            for (index, point) in crossings.iter().enumerate() {
                for other in &crossings[index + 1..] {
                    assert!(
                        (point - other).norm() > 1e-6,
                        "two hits on the interface at {point:?}: a double hit, not a revisit"
                    );
                }
            }
        }
    }
    assert!(
        arrivals > 0,
        "the guided beam must reach the eye through the facets at least once"
    );
    assert!(recorded > 0, "at least one launch must be recorded to the eye");
    Ok(())
}

#[test]
fn an_open_edge_takes_the_interface_into_its_hole() -> TestResult {
    let mut array = FacetArrayBuilder::new(plate(), air(), THICKNESS)?
        .size(HALF_WIDTH, HALF_HEIGHT)?
        .walls(EdgeWalls::absorbing().open_edge(Edge::MinusX))
        .build()?;
    assert_eq!(array.scene.len(), 2 + 3, "two faces and three walls");
    assert_eq!(array.wall(Edge::MinusX), None);
    let open = array.scene.len();
    let id = array.attach(coupler())?;
    assert_eq!(id, open, "an open edge takes the face at the end of the scene");
    assert_eq!(array.coupler, Some(id));
    assert_eq!(array.scene.len(), open + 1);
    Ok(())
}

#[test]
fn a_plate_has_one_way_in() -> TestResult {
    let mut array = array()?;
    array.attach(coupler())?;
    let second = array.attach(IncouplingPrism::at_face(
        Edge::PlusX,
        prism(),
        GuidedBeam::Momentum(MOMENTUM),
        0.0,
        LAMBDA_NM,
    ));
    match second {
        Err(taffeta_waveguide::Error::InvalidParameter(message)) => {
            assert!(
                message.contains("already has an in-coupler"),
                "the refusal names the reason: {message}"
            );
        }
        other => panic!("a second coupler must be refused, got {other:?}"),
    }
    Ok(())
}

#[test]
fn a_slab_and_a_cascade_refuse_a_rim_with_a_hole_in_it() {
    let slab = SlabBuilder::new(plate(), air(), THICKNESS)
        .expect("a positive thickness")
        .walls(EdgeWalls::absorbing().open_edge(Edge::MinusX))
        .build();
    match slab {
        Err(taffeta_waveguide::Error::InvalidParameter(message)) => assert!(
            message.contains("minus_x"),
            "the refusal names the open edge: {message}"
        ),
        other => panic!("a slab keeps its walls in a flat list, got {other:?}"),
    }
    let cascade = CascadeBuilder::new(plate(), air(), THICKNESS)
        .expect("a positive thickness")
        .walls(EdgeWalls::absorbing().open_edge(Edge::PlusY))
        .build();
    match cascade {
        Err(taffeta_waveguide::Error::InvalidParameter(message)) => {
            assert!(message.contains("plus_y"), "the refusal names the open edge: {message}")
        }
        other => panic!("a cascade keeps its walls in a flat list, got {other:?}"),
    }
}

#[test]
fn the_launch_is_the_maths_the_coupling_face_used() -> TestResult {
    let mut compared = 0;
    for momentum in [0.5_f64, 0.9, 1.10, MOMENTUM, 1.60, 1.749] {
        for tilt_deg in [0.0_f64, -12.0, 5.5, 30.0] {
            let beam = IncouplingPrism::at_face(
                Edge::MinusX,
                prism(),
                GuidedBeam::Momentum(momentum),
                tilt_deg,
                LAMBDA_NM,
            );
            let label = format!("momentum {momentum} tilt {tilt_deg}");
            let expected =
                old_launch(momentum, tilt_deg, LAMBDA_NM).filter(|_| momentum / N_PLATE > tilt_deg.to_radians().sin());
            match (expected, beam.launch(N_PLATE)) {
                (Some((input, guided)), Ok(got)) => {
                    assert_bit_identical(&label, input, got.input);
                    assert_bit_identical(&label, guided, got.guided);
                    compared += 1;
                }
                (None, Err(taffeta_waveguide::Error::InvalidParameter(_))) => {}
                (Some(_), Err(error)) => panic!("{label}: the old maths answered, the part refuses: {error}"),
                (None, Ok(got)) => panic!("{label}: the old maths refused, the part answers {got:?}"),
                (None, Err(other)) => panic!("{label}: the refusal is a parameter error, got {other:?}"),
            }
        }
    }
    assert!(
        compared >= 16,
        "the grid must actually reproduce a launch in most of its cells, got {compared}"
    );

    // The two refusals, with the messages the builder used to give.
    let too_fast = IncouplingPrism::at_face(Edge::MinusX, prism(), GuidedBeam::Momentum(N_PLATE), 0.0, LAMBDA_NM);
    match too_fast.launch(N_PLATE) {
        Err(taffeta_waveguide::Error::InvalidParameter(message)) => assert!(
            message.contains("does not fit a plate of index"),
            "the momentum refusal keeps its message: {message}"
        ),
        other => panic!("a momentum of n does not fit the plate, got {other:?}"),
    }
    let too_slow = IncouplingPrism::at_face(
        Edge::MinusX,
        Arc::new(Constant::real("air_prism", 1.0)),
        GuidedBeam::Momentum(MOMENTUM),
        0.0,
        LAMBDA_NM,
    );
    match too_slow.launch(N_PLATE) {
        Err(taffeta_waveguide::Error::InvalidParameter(message)) => assert!(
            message.contains("cannot carry the beam"),
            "the prism refusal keeps its message: {message}"
        ),
        other => panic!("air cannot carry a momentum of 1.4 out of a 1.75 plate, got {other:?}"),
    }
    Ok(())
}

#[test]
fn a_launch_must_cross_from_the_prism_into_the_plate() -> TestResult {
    let theta_deg = (MOMENTUM / N_PLATE).asin().to_degrees();
    for edge in Edge::ALL {
        let part = |tilt| IncouplingPrism::at_face(edge, prism(), GuidedBeam::Momentum(MOMENTUM), tilt, LAMBDA_NM);
        let valid = part(theta_deg - 20.0);
        let launch = valid.launch(N_PLATE)?;
        assert!(launch.input.dot(&valid.outward()) < 0.0);
        assert!(launch.guided.dot(&valid.outward()) < 0.0);
        for tilt in [theta_deg, theta_deg + 5.0, -90.0, 90.0, f64::NAN] {
            assert!(matches!(
                part(tilt).launch(N_PLATE),
                Err(taffeta_waveguide::Error::InvalidParameter(_))
            ));
        }
    }
    Ok(())
}

#[test]
fn the_angle_and_the_momentum_are_the_same_beam() -> TestResult {
    let sine = MOMENTUM / N_PLATE;
    let from_momentum = IncouplingPrism::at_face(Edge::MinusX, prism(), GuidedBeam::Momentum(MOMENTUM), 8.0, LAMBDA_NM)
        .launch(N_PLATE)?;
    let from_angle = IncouplingPrism::at_face(Edge::MinusX, prism(), GuidedBeam::Angle(sine.asin()), 8.0, LAMBDA_NM)
        .launch(N_PLATE)?;
    assert!((from_momentum.guided - from_angle.guided).norm() < 1e-15);
    assert!((from_momentum.input - from_angle.input).norm() < 1e-15);
    Ok(())
}

#[test]
fn the_interface_follows_the_edge_it_is_put_on() -> TestResult {
    for (edge, inward) in [
        (Edge::MinusX, Vec3::x()),
        (Edge::PlusX, -Vec3::x()),
        (Edge::MinusY, Vec3::y()),
        (Edge::PlusY, -Vec3::y()),
    ] {
        let beam = IncouplingPrism::at_face(edge, prism(), GuidedBeam::Momentum(MOMENTUM), 0.0, LAMBDA_NM);
        let launch = beam.launch(N_PLATE)?;
        assert!(
            (launch.guided
                - Vec3::new(
                    inward.x * MOMENTUM / N_PLATE,
                    inward.y * MOMENTUM / N_PLATE,
                    launch.guided.z
                ))
            .norm()
                < 1e-15,
            "the guided beam runs into the plate from {}",
            edge.label()
        );
        assert!(launch.guided.z > 0.0, "and up the thickness, whichever edge");
        assert!(launch.input.dot(&inward) > 0.0, "the launch arrives at the end face");
        assert_eq!(beam.outward(), edge.outward());
    }
    Ok(())
}

/// The part's whole purpose: a launch ray aimed along
/// [`IncouplingPrism::launch`]'s `input` leaves the interface along `guided`, so
/// the plate carries the design momentum.
///
/// The interface lists the plate on its **front** (the plate's inside, since the
/// face's local `+z` points out of it) and the prism on its **back**, so a launch
/// ray arriving from inside the prism arrives on the back and the tracer refracts
/// `n1 = prism, n2 = plate` — the exact inverse of the map `launch` was built
/// from. A 1.40 design momentum therefore arrives at 1.40, and this asserts it to
/// round-off. With the two media the other way round the ray is taken to arrive
/// from the plate, the refraction composes with itself instead of undoing, and
/// the momentum lands at 1.35 (`docs/coating-side-report.md` §6).
#[test]
fn the_interface_refracts_the_launch_onto_the_guided_beam() -> TestResult {
    let mut array = array()?;
    array.attach(coupler())?;
    let launch = coupler().launch(N_PLATE)?;
    let eye = eye(
        &mut array.scene,
        Vec3::new(0.0, 0.0, THICKNESS + 4.0),
        -Vec3::z(),
        HALF_WIDTH,
        HALF_HEIGHT,
    )?;

    let mut config = TraceConfig::deterministic();
    config.max_paths = 1;
    let tracer = Tracer::new(&array.scene, &config);
    let mut measured = Vec::new();
    for index in 0..5 {
        let y = -HALF_HEIGHT * 0.4 + 0.8 * HALF_HEIGHT * f64::from(index) / 4.0;
        let start = Vec3::new(-HALF_WIDTH, y, THICKNESS * 0.5) - launch.input * 0.75;
        let ray = Ray::new(start, launch.input, LAMBDA_NM, 1.0)?;
        let result = tracer.trace_one(&ray, 0)?;
        let path = result.paths.first().expect("the launch must reach the eye");
        let first = path.steps.first().expect("a recorded path has steps");
        let momentum = N_PLATE * (1.0 - first.direction.z * first.direction.z).sqrt();
        measured.push(momentum);
        assert!(
            (momentum - MOMENTUM).abs() < 1e-12,
            "the plate carries the design momentum {MOMENTUM}, got {momentum}"
        );
    }
    println!("the plate carries the design momentum {MOMENTUM} as {measured:?} over five launch rays");
    let _ = eye;
    Ok(())
}
