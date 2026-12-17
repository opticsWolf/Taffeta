// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Which side of a surface a coating's stack is listed from.
//!
//! A [`Coating`] calls the surface's **front** its local `−z` side, the side a
//! ray travelling along local `+z` arrives from, and a stack is listed first
//! layer first: a ray meeting it from the back sees the films reversed. Every
//! builder in `taffeta-waveguide` therefore has to say which side its stack was
//! written from, and `CoatingSide` is the vocabulary for it — `Front`, `Back`,
//! or a direction the stack faces.
//!
//! The checks below are all of one shape: trace a ray through a builder's own
//! scene and compare the bookkeeping with the coating evaluated **directly**,
//! with the `front` flag the geometry says should be passed. The stack is
//! asymmetric and lossy — a low-index film with absorption — so `R` from the two
//! sides differs by four per cent, and a flipped side cannot hide in a rounding.
//!
//! The intermediate rows are predictions from the geometry alone: the incidence
//! cosine is a dot product of the beam's direction with the facet's normal, and
//! the side is the sign of the same product. Nothing here reads the tracer's own
//! answer back.

mod support;

use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_coatings::{CoatingLut, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::{CoatingSide, IdealCoating, Reversed};
use taffeta_core::fresnel::{Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::Constant;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Coating, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    CascadeBuilder, Edge, EdgeWalls, Error, FacetArray, FacetArrayBuilder, FacetRow, FacetSpec, MirrorSpec, Plate,
    Scene, SceneSurface, SlabBuilder, TraceConfig, TraceResult, Tracer, WallBehaviour,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Index of the plate in every fixture: a real glass, so the faces are not
/// index-matched to air and nothing is accidentally symmetric.
const N_PLATE: f64 = 1.5;
/// Plate thickness of the fixtures, mm.
const THICKNESS: f64 = 2.0;
/// Face half-width and half-height of the fixtures, mm.
const HALF_SIZE: f64 = 5.0;

/// The plate's index.
fn plate_index() -> Index {
    Index::new(N_PLATE, 0.0)
}

/// The ambient's index.
fn ambient_index() -> Index {
    Index::new(1.0, 0.0)
}

/// A two-layer film with absorption in the low-index layer: asymmetric (the
/// layers are not palindromic) and lossy (`R + T < 1`).
///
/// Written **air first** — the SiO2 layer is the one the listing starts with —
/// so the stack has a side to get wrong.
fn asymmetric_stack() -> (Arc<MaterialRegistry>, LayerStack) {
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let sio2: Arc<dyn Material> = Arc::new(Constant {
        name: "SiO2_lossy".to_string(),
        index: Index::new(1.46, 0.03),
    });
    let registry = Arc::new(MaterialRegistry::new().with(tio2).with(sio2));
    let stack = LayerStack::new(vec![
        LayerSpec::new("SiO2_lossy", 120.0),
        LayerSpec::new("TiO2", 60.0),
        LayerSpec::new("SiO2_lossy", 40.0),
    ]);
    (registry, stack)
}

/// The same stack as one coating.
fn asymmetric_coating(stack: &LayerStack, registry: &Arc<MaterialRegistry>) -> Arc<dyn Coating> {
    Arc::new(NavetteCoating::new(stack.clone(), Arc::clone(registry)))
}

/// An absorbing plane across `center` whose local `+z` is `axis`, marked as a
/// detector so what reaches it is the trace's delivered energy.
fn detector(scene: &mut Scene, center: Vec3, axis: Vec3, half: f64) -> core::result::Result<usize, Error> {
    Ok(scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(center, axis)?)
                .with_aperture(Aperture::rectangular(half, half)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    ))
}

/// Asserts two traces agree to the last bit in every bucket that can be read
/// back, so a `FacingDirection` that resolves to the same side is *the same* run
/// and not a close one.
fn assert_bit_identical(label: &str, want: &TraceResult, got: &TraceResult) {
    let pairs = [
        ("delivered", want.delivered, got.delivered),
        ("absorbed", want.absorbed, got.absorbed),
        ("edge", want.edge, got.edge),
        ("cutoff", want.cutoff, got.cutoff),
        ("escaped", want.escaped, got.escaped),
    ];
    for (name, want, got) in pairs {
        assert_eq!(
            want.to_bits(),
            got.to_bits(),
            "{label}: {name} is {got:?}, want {want:?} bit for bit"
        );
    }
    assert_eq!(want.interactions, got.interactions, "{label}: interactions");
    assert_eq!(want.detector_hits.len(), got.detector_hits.len(), "{label}: hits");
    for (index, (want, got)) in want.detector_hits.iter().zip(&got.detector_hits).enumerate() {
        assert_eq!(
            want.energy.to_bits(),
            got.energy.to_bits(),
            "{label}: hit {index} energy"
        );
        assert_eq!(want.surface, got.surface, "{label}: hit {index} surface");
    }
}

#[test]
fn an_asymmetric_lossy_stack_reflects_differently_from_each_side_and_transmits_alike() {
    // The property every test below leans on, stated on the coating alone: a
    // reciprocal stack transmits the same either way round — absorption does not
    // break that — while its reflectance does depend on the side.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let n = plate_index();
    let mut least_asymmetry = f64::INFINITY;
    for cos_i in [1.0_f64, 0.95, 0.87, 0.71, 0.5] {
        let front = coating.response(cos_i, LAMBDA_NM, n, n, true);
        let back = coating.response(cos_i, LAMBDA_NM, n, n, false);
        assert!(
            (front.t() - back.t()).abs() < 1e-12,
            "cos = {cos_i}: transmittance {} against {} is not reciprocal",
            front.t(),
            back.t()
        );
        least_asymmetry = least_asymmetry.min((front.r() - back.r()).abs());
        for (side, power) in [("front", front), ("back", back)] {
            let loss = 1.0 - power.r() - power.t();
            assert!(
                loss > 1e-3,
                "cos = {cos_i}, {side}: the stack must absorb, loss {loss:.3e}"
            );
        }
    }
    assert!(
        least_asymmetry > 0.02,
        "the stack must reflect visibly differently from its two sides, got {least_asymmetry:.4}"
    );
}

/// A facet-array plate with one 45° facet across it, its faces ideal
/// transmitters, and a detector inside the plate where the facet's reflection
/// goes.
///
/// The beam runs along `+x` from the −x end, so it meets the facet at `cos =
/// 1/√2`, the facet reflects it to `+z` — where the detector is — and the
/// transmitted branch carries on to the open `+x` rim and escapes.
fn one_facet(side: CoatingSide, coating: Arc<dyn Coating>) -> core::result::Result<(FacetArray, Vec3), Error> {
    let normal = Vec3::new(1.0, 0.0, -1.0).normalize();
    let facet = FacetSpec::new(
        Vec3::new(0.0, 0.0, THICKNESS / 2.0),
        3.0,
        3.0,
        normal,
        Vec3::y(),
        coating,
    )?
    .with_side(side);
    let mut array = FacetArrayBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_SIZE, HALF_SIZE)?
        .walls(EdgeWalls::open())
        // Ideal AR faces: the only split these fixtures measure is the facet's.
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)))
        .facet(facet)
        .build()?;
    let _ = detector(&mut array.scene, Vec3::new(0.0, 0.0, THICKNESS - 0.2), -Vec3::z(), 4.0)?;
    Ok((array, normal))
}

/// The incidence cosine and the side flag a beam travelling along `direction`
/// meets a surface whose local `+z` is `normal`, from the geometry alone.
fn incidence(direction: Vec3, normal: Vec3) -> (f64, bool) {
    let dot = direction.dot(&normal);
    (dot.abs().min(1.0), dot > 0.0)
}

fn trace(scene: &Scene, ray: &Ray) -> core::result::Result<TraceResult, Error> {
    Tracer::new(scene, &TraceConfig::deterministic()).trace_one(ray, 0)
}

#[test]
fn a_facet_asks_its_stack_from_the_side_the_beam_arrives_from() -> TestResult {
    // The facet's local +z is its normal, so a beam arriving from the side the
    // normal points to meets the back. The beam here runs along +x onto a normal
    // tilted the other way, so it arrives from the normal's own side: the stack
    // is asked with front = true, and `Back` must get the other answer.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let (array, normal) = one_facet(CoatingSide::Front, Arc::clone(&coating))?;
    let ray = Ray::new(
        Vec3::new(-HALF_SIZE + 1.0, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        LAMBDA_NM,
        1.0,
    )?;
    let (cos_i, front) = incidence(Vec3::x(), normal);
    assert!(front, "this fixture puts the beam on the normal's own side");
    let want = coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), true);
    let traced = trace(&array.scene, &ray)?;
    assert_eq!(traced.detector_hits.len(), 1, "the reflection reaches the eye");
    assert!(
        (traced.delivered - want.r()).abs() < 1e-12,
        "delivered {} against the coating's R {}",
        traced.delivered,
        want.r()
    );
    assert!(
        (traced.escaped - want.t()).abs() < 1e-12,
        "escaped {} against the coating's T {}",
        traced.escaped,
        want.t()
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");

    // The other side of the same stack: same geometry, same beam, a different R.
    let (flipped, _) = one_facet(CoatingSide::Back, Arc::clone(&coating))?;
    let other = coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), false);
    assert!(
        (other.r() - want.r()).abs() > 0.02,
        "the two sides must differ for this test to mean anything"
    );
    let traced_other = trace(&flipped.scene, &ray)?;
    assert!(
        (traced_other.delivered - other.r()).abs() < 1e-12,
        "delivered {} against the coating's back R {}",
        traced_other.delivered,
        other.r()
    );
    assert!(traced_other.closes(1e-12), "ledger: {traced_other:?}");
    Ok(())
}

#[test]
fn facing_direction_matches_front_and_back_bit_for_bit() -> TestResult {
    // `FacingDirection(v)` is the side a ray travelling along `v` arrives from,
    // which is the `−v` side: along the normal that is the front, against it the
    // back. The same run, not a similar one.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let (front, normal) = one_facet(CoatingSide::Front, Arc::clone(&coating))?;
    let (facing, _) = one_facet(CoatingSide::FacingDirection(normal), Arc::clone(&coating))?;
    let (back, _) = one_facet(CoatingSide::Back, Arc::clone(&coating))?;
    let (facing_back, _) = one_facet(CoatingSide::FacingDirection(-normal), Arc::clone(&coating))?;
    let ray = Ray::new(
        Vec3::new(-HALF_SIZE + 1.0, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        LAMBDA_NM,
        1.0,
    )?;
    let want_front = trace(&front.scene, &ray)?;
    let want_back = trace(&back.scene, &ray)?;
    // The two sides really do part company, so equality below is not vacuous.
    assert!(
        (want_front.delivered - want_back.delivered).abs() > 0.02,
        "the sides must differ: {} against {}",
        want_front.delivered,
        want_back.delivered
    );
    assert_bit_identical("facing along the normal", &want_front, &trace(&facing.scene, &ray)?);
    assert_bit_identical("facing against it", &want_back, &trace(&facing_back.scene, &ray)?);
    Ok(())
}

#[test]
fn a_facet_row_carries_its_side_to_every_facet() -> TestResult {
    // A row is one normal and one side for all of its facets, and it hands both
    // to every `FacetSpec` it expands into.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let normal = Vec3::new(1.0, 0.0, -1.0).normalize();
    let row = |side: CoatingSide| -> core::result::Result<Scene, Error> {
        let row = FacetRow::new(
            Vec3::new(-1.0, 0.0, THICKNESS / 2.0),
            Vec3::x(),
            2.0,
            2,
            normal,
            3.0,
            vec![Arc::clone(&coating), Arc::clone(&coating)],
        )?
        .with_side(side);
        let mut array = FacetArrayBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
            .size(HALF_SIZE, HALF_SIZE)?
            .walls(EdgeWalls::open())
            .coat_faces(Arc::new(IdealCoating::splitter(0.0)))
            .row(row)?
            .build()?;
        let _ = detector(&mut array.scene, Vec3::new(0.0, 0.0, THICKNESS - 0.2), -Vec3::z(), 4.0)?;
        Ok(array.scene)
    };
    // The first facet of the row is at x = -1, where a beam along +x meets it.
    let ray = Ray::new(
        Vec3::new(-HALF_SIZE + 0.5, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        LAMBDA_NM,
        1.0,
    )?;
    let (cos_i, is_front) = incidence(Vec3::x(), normal);
    assert!(is_front, "this row puts the beam on the normal's own side");
    let want = coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), true);
    let want_back = coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), false);
    assert!(
        (want.r() - want_back.r()).abs() > 0.02,
        "the sides must differ for this test to mean anything"
    );

    // Both facets are met the same way, so the eye sees the first one's
    // reflection and the second one's share of what the first transmitted:
    // `R + T·R`, from the coating's own numbers.
    let series = |power: Power| power.r() + power.t() * power.r();
    let front = trace(&row(CoatingSide::Front)?, &ray)?;
    assert!(
        (front.delivered - series(want)).abs() < 1e-12,
        "delivered {} against R + T·R = {}",
        front.delivered,
        series(want)
    );
    let back = trace(&row(CoatingSide::Back)?, &ray)?;
    assert!(
        (back.delivered - series(want_back)).abs() < 1e-12,
        "delivered {} against the back's R + T·R = {}",
        back.delivered,
        series(want_back)
    );
    assert_bit_identical(
        "a row facing along its normal",
        &front,
        &trace(&row(CoatingSide::FacingDirection(normal))?, &ray)?,
    );
    assert_bit_identical(
        "a row facing against it",
        &back,
        &trace(&row(CoatingSide::FacingDirection(-normal))?, &ray)?,
    );
    Ok(())
}

/// A cascade with one 45° mirror across it, its faces ideal transmitters, and a
/// detector on the reflected side.
///
/// The beam runs up the plate along `+z` from below, so it meets the mirror from
/// the normal's own side, the mirror reflects it to `−x` and the transmitted
/// branch carries on out of the top face and escapes.
fn one_mirror(side: CoatingSide, coating: Arc<dyn Coating>) -> core::result::Result<(Vec3, Scene), Error> {
    let mirror = MirrorSpec::new(Vec3::new(0.0, 0.0, 2.0), 3.0, 3.0, (0.0, 45.0, 0.0), coating)?.with_side(side);
    let mut cascade = CascadeBuilder::new(n_glass(N_PLATE), air(), 4.0)?
        .size(HALF_SIZE, HALF_SIZE)?
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)))
        .mirror(mirror)
        .build()?;
    let _ = detector(&mut cascade.scene, Vec3::new(-20.0, 0.0, 2.0), Vec3::x(), 20.0)?;
    let normal = Frame::from_tilts_deg(Vec3::new(0.0, 0.0, 2.0), 0.0, 45.0, 0.0)?.axis();
    Ok((normal, cascade.scene))
}

#[test]
fn a_cascade_mirror_asks_its_stack_from_the_side_the_beam_arrives_from() -> TestResult {
    // A mirror's local +z comes from its Euler tilts. The beam running up the
    // plate meets a 45° mirror from the normal's own side, so `front` is what
    // the coating is asked with — and the detector on the reflected side reads
    // exactly the stack's R.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let (normal, scene) = one_mirror(CoatingSide::Front, Arc::clone(&coating))?;
    let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let (cos_i, front) = incidence(Vec3::z(), normal);
    let (want, other) = (
        coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), front),
        coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), !front),
    );
    assert!(
        (want.r() - other.r()).abs() > 0.02,
        "the sides must differ for this test to mean anything"
    );
    let traced = trace(&scene, &ray)?;
    assert_eq!(traced.detector_hits.len(), 1, "the reflection reaches the eye");
    assert!(
        (traced.delivered - want.r()).abs() < 1e-12,
        "delivered {} against the coating's R {} (the other side is {})",
        traced.delivered,
        want.r(),
        other.r()
    );
    assert!(
        (traced.escaped - want.t()).abs() < 1e-12,
        "escaped {} against the coating's T {}",
        traced.escaped,
        want.t()
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");

    // A mirror's side behaves like a facet's: `Back` reads the stack the other
    // way round and `FacingDirection` names exactly the side `Front` or `Back`
    // does, to the bit.
    let (_, back_scene) = one_mirror(CoatingSide::Back, Arc::clone(&coating))?;
    let back = trace(&back_scene, &ray)?;
    assert!(
        (back.delivered - other.r()).abs() < 1e-12,
        "delivered {} against the back's R {}",
        back.delivered,
        other.r()
    );
    let (_, facing_scene) = one_mirror(CoatingSide::FacingDirection(normal), Arc::clone(&coating))?;
    assert_bit_identical(
        "a mirror facing along its normal",
        &traced,
        &trace(&facing_scene, &ray)?,
    );
    let (_, facing_back_scene) = one_mirror(CoatingSide::FacingDirection(-normal), Arc::clone(&coating))?;
    assert_bit_identical("a mirror facing against it", &back, &trace(&facing_back_scene, &ray)?);
    Ok(())
}

#[test]
fn the_cascade_forwards_its_face_coatings() -> TestResult {
    // A cascade is a facet array underneath, so its faces take the same three
    // coat methods and answer with the same numbers.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let ray = Ray::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    for (label, faces) in [
        ("bottom from the ambient side", Faces::BottomFromAmbient),
        ("top from the ambient side", Faces::TopFromAmbient),
        ("coat_faces", Faces::TopRaw),
    ] {
        let want = trace(&coated_slab(faces, &coating)?.scene, &ray)?;
        let got = trace(&coated_cascade(faces, &coating)?, &ray)?;
        assert!(
            (want.delivered - got.delivered).abs() < 1e-12 && (want.escaped - got.escaped).abs() < 1e-12,
            "{label}: the cascade delivers {} / escapes {} against the slab's {} / {}",
            got.delivered,
            got.escaped,
            want.delivered,
            want.escaped
        );
    }
    Ok(())
}

/// The two large faces of a slab, at normal incidence, with one of them ideal so
/// only the other one splits.
///
/// `bottom` and `top` are the two ways to install a stack; `faces` is the
/// last-call-wins order the builders use when both are set.
#[derive(Clone, Copy)]
enum Faces {
    /// `coat_bottom(stack)` and an ideal top.
    BottomFromAmbient,
    /// `coat_top(stack)` and an ideal bottom.
    TopFromAmbient,
    /// `coat_faces(stack)`, then an ideal bottom: the top keeps the raw stack.
    TopRaw,
}

fn coated_slab(faces: Faces, coating: &Arc<dyn Coating>) -> core::result::Result<Plate, Error> {
    let ideal: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.0));
    let builder = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_SIZE, HALF_SIZE)?
        .walls(EdgeWalls::open());
    let mut slab = match faces {
        Faces::BottomFromAmbient => builder.coat_bottom(Arc::clone(coating)).coat_top(ideal),
        Faces::TopFromAmbient => builder.coat_top(Arc::clone(coating)).coat_bottom(ideal),
        Faces::TopRaw => builder.coat_faces(Arc::clone(coating)).coat_bottom(ideal),
    }
    .build()?;
    let _ = detector(&mut slab.scene, Vec3::new(0.0, 0.0, THICKNESS + 2.0), -Vec3::z(), 4.0)?;
    Ok(slab)
}

/// The same two faces through the cascade's builder, with the detector the slab
/// fixtures carry: a cascade has no rim and no mirrors here, so it is its faces.
fn coated_cascade(faces: Faces, coating: &Arc<dyn Coating>) -> core::result::Result<Scene, Error> {
    let ideal: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.0));
    let builder = CascadeBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_SIZE, HALF_SIZE)?
        .walls(EdgeWalls::open());
    let mut cascade = match faces {
        Faces::BottomFromAmbient => builder.coat_bottom(Arc::clone(coating)).coat_top(ideal),
        Faces::TopFromAmbient => builder.coat_top(Arc::clone(coating)).coat_bottom(ideal),
        Faces::TopRaw => builder.coat_faces(Arc::clone(coating)).coat_bottom(ideal),
    }
    .build()?;
    let _ = detector(
        &mut cascade.scene,
        Vec3::new(0.0, 0.0, THICKNESS + 2.0),
        -Vec3::z(),
        4.0,
    )?;
    Ok(cascade.scene)
}

/// The same slab as [`coated_slab`], through the facet array's builder: one
/// family's faces are the other's, which is the point of `FaceCoating`.
fn coated_array(faces: Faces, coating: &Arc<dyn Coating>) -> core::result::Result<FacetArray, Error> {
    let ideal: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.0));
    let builder = FacetArrayBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_SIZE, HALF_SIZE)?
        .walls(EdgeWalls::open());
    let mut array = match faces {
        Faces::BottomFromAmbient => builder.coat_bottom(Arc::clone(coating)).coat_top(ideal),
        Faces::TopFromAmbient => builder.coat_top(Arc::clone(coating)).coat_bottom(ideal),
        Faces::TopRaw => builder.coat_faces(Arc::clone(coating)).coat_bottom(ideal),
    }
    .build()?;
    let _ = detector(&mut array.scene, Vec3::new(0.0, 0.0, THICKNESS + 2.0), -Vec3::z(), 4.0)?;
    Ok(array)
}

#[test]
fn the_faces_list_their_stack_from_the_ambient_side() -> TestResult {
    // At normal incidence there is no angle to get wrong, so the numbers here are
    // the orientations and nothing else. The bottom face's front is the ambient
    // side already; the top face's front is the plate's inside, so a stack taken
    // as written from the ambient side has to be reversed on it.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let ray = Ray::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let (ambient, plate) = (ambient_index(), plate_index());
    let (from_air, from_glass) = (
        coating.response(1.0, LAMBDA_NM, ambient, plate, true),
        coating.response(1.0, LAMBDA_NM, plate, ambient, false),
    );
    let raw_on_the_top = coating.response(1.0, LAMBDA_NM, plate, ambient, true);
    assert!(
        (from_glass.t() - raw_on_the_top.t()).abs() > 1e-3,
        "reversing the top face's stack must change its answer"
    );

    // The bottom face: met from the ambient side, so `front`, and its R comes
    // back as the reflected branch while its T crosses to the detector.
    let bottom = coated_slab(Faces::BottomFromAmbient, &coating)?;
    let traced = trace(&bottom.scene, &ray)?;
    assert!(
        (traced.delivered - from_air.t()).abs() < 1e-12,
        "bottom: delivered {} against T {}",
        traced.delivered,
        from_air.t()
    );
    assert!(
        (traced.escaped - from_air.r()).abs() < 1e-12,
        "bottom: escaped {} against R {}",
        traced.escaped,
        from_air.r()
    );
    assert!(traced.closes(1e-12), "bottom ledger: {traced:?}");

    // The top face: the same stack written from the ambient side, read from
    // behind when the beam arrives from inside the plate.
    let top = coated_slab(Faces::TopFromAmbient, &coating)?;
    let traced = trace(&top.scene, &ray)?;
    assert!(
        (traced.delivered - from_glass.t()).abs() < 1e-12,
        "top: delivered {} against T {}",
        traced.delivered,
        from_glass.t()
    );
    assert!(
        (traced.escaped - from_glass.r()).abs() < 1e-12,
        "top: escaped {} against R {}",
        traced.escaped,
        from_glass.r()
    );
    assert!(traced.closes(1e-12), "top ledger: {traced:?}");

    // `coat_faces` is unchanged: one stack on both faces, each listed from its own
    // face's front, so the top face reads the stack as written from the plate.
    let raw = coated_slab(Faces::TopRaw, &coating)?;
    let traced = trace(&raw.scene, &ray)?;
    assert!(
        (traced.delivered - raw_on_the_top.t()).abs() < 1e-12,
        "coat_faces: delivered {} against the raw stack's T {}",
        traced.delivered,
        raw_on_the_top.t()
    );

    // The facet array's faces are the same surfaces built by the same rule.
    for faces in [Faces::BottomFromAmbient, Faces::TopFromAmbient, Faces::TopRaw] {
        let (slab, array) = (coated_slab(faces, &coating)?, coated_array(faces, &coating)?);
        let (a, b) = (trace(&slab.scene, &ray)?, trace(&array.scene, &ray)?);
        assert_bit_identical("the facet array's faces", &a, &b);
    }
    Ok(())
}

/// A slab whose `−x` rim carries the stack and whose other three edges are
/// blackened, with a detector inside the plate on the reflected side.
///
/// A wall's local `+z` is its outward normal, so the `−x` wall's **front** (its
/// local `−z`) is the plate's inside: a beam running along `−x` arrives from the
/// plate, meets the front, and the stack written from the plate's side is the
/// raw stack. `side` is how the stack is read — `None` is the default every rim
/// has carried since walls existed.
fn rim_plate(side: Option<CoatingSide>, coating: &Arc<dyn Coating>) -> core::result::Result<Plate, Error> {
    let behaviour = match side {
        Some(side) => WallBehaviour::coated_from(side, Arc::clone(coating)),
        None => WallBehaviour::coated(Arc::clone(coating)),
    };
    slab_with(EdgeWalls::absorbing().edge(Edge::MinusX, behaviour))
}

/// The same slab with a rim of the caller's choosing, and the detector.
fn slab_with(rim: EdgeWalls) -> core::result::Result<Plate, Error> {
    let mut slab = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_SIZE, HALF_SIZE)?
        .walls(rim)
        .build()?;
    let _ = detector(
        &mut slab.scene,
        Vec3::new(HALF_SIZE - 1.5, 0.0, THICKNESS / 2.0),
        -Vec3::x(),
        1.0,
    )?;
    Ok(slab)
}

#[test]
fn a_rim_carries_its_stack_from_the_plate_side_by_default() -> TestResult {
    // The last surface kind to get a `CoatingSide`, and the one that needed it
    // most: a rim is met from *inside* the plate, so a stack written from the
    // outside is the one that has to be reversed. The default is the plate's
    // side, which is what a wall's `Coating` has always meant here, so the
    // default must be bit-identical to `Front` and today's rims keep their
    // numbers.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let (plate_i, ambient_i) = (plate_index(), ambient_index());
    // Normal incidence on the `−x` face: nothing here depends on an angle.
    let front = coating.response(1.0, LAMBDA_NM, plate_i, ambient_i, true);
    let back = coating.response(1.0, LAMBDA_NM, plate_i, ambient_i, false);
    // Between glass and air the two readings differ by 0.0106 here, which is
    // four orders above the 1e-12 every assertion below uses.
    assert!(
        (front.r() - back.r()).abs() > 5e-3,
        "the two sides must differ for this test to mean anything: {} against {}",
        front.r(),
        back.r()
    );
    println!(
        "the rim's stack glass|air: R {} from the plate's side and {} from the outside",
        front.r(),
        back.r()
    );

    let ray = Ray::new(
        Vec3::new(HALF_SIZE - 2.0, 0.0, THICKNESS / 2.0),
        -Vec3::x(),
        LAMBDA_NM,
        1.0,
    )?;
    // Listed from the plate's side (the default): the reflected branch is the
    // stack's front `R`, and the transmitted branch leaves the part.
    let default = trace(&rim_plate(None, &coating)?.scene, &ray)?;
    assert!(
        (default.delivered - front.r()).abs() < 1e-12,
        "default: delivered {} against the front R {}",
        default.delivered,
        front.r()
    );
    assert!(
        (default.escaped - front.t()).abs() < 1e-12,
        "default: escaped {} against the front T {}",
        default.escaped,
        front.t()
    );
    assert!(default.closes(1e-12), "default ledger: {default:?}");

    // Spelled out, the same reading is the same run, bit for bit.
    let explicit = trace(&rim_plate(Some(CoatingSide::Front), &coating)?.scene, &ray)?;
    assert_bit_identical("a rim's default side", &default, &explicit);

    // And the other reading is the other side of the same stack.
    let reversed = trace(&rim_plate(Some(CoatingSide::Back), &coating)?.scene, &ray)?;
    assert!(
        (reversed.delivered - back.r()).abs() < 1e-12,
        "back: delivered {} against the back R {}",
        reversed.delivered,
        back.r()
    );
    assert!(
        (reversed.escaped - back.t()).abs() < 1e-12,
        "back: escaped {} against the back T {}",
        reversed.escaped,
        back.t()
    );
    assert!(reversed.closes(1e-12), "back ledger: {reversed:?}");

    // A direction resolves against the wall's outward normal: the plate's side
    // is the one a beam travelling *into* the wall arrives from, and the outside
    // is the other.
    let into = trace(
        &rim_plate(Some(CoatingSide::FacingDirection(-Vec3::x())), &coating)?.scene,
        &ray,
    )?;
    assert_bit_identical("a rim facing into the wall", &default, &into);
    let out_of = trace(
        &rim_plate(Some(CoatingSide::FacingDirection(Vec3::x())), &coating)?.scene,
        &ray,
    )?;
    assert_bit_identical("a rim facing out of the wall", &reversed, &out_of);

    // The whole-rim constructors keep the same default, and `with_side` moves
    // one behaviour without touching the others.
    let all = EdgeWalls::coated(Arc::clone(&coating));
    assert_eq!(all.behaviour(Edge::PlusY).side(), Some(CoatingSide::Front));
    assert_bit_identical(
        "EdgeWalls::coated_from(front)",
        &default,
        &trace(
            &slab_with(EdgeWalls::coated_from(CoatingSide::Front, Arc::clone(&coating)))?.scene,
            &ray,
        )?,
    );
    assert!(
        matches!(
            WallBehaviour::Polished.with_side(CoatingSide::Back),
            WallBehaviour::Polished
        ),
        "a wall with no stack of its own has no side to move"
    );
    assert_eq!(
        WallBehaviour::coated(Arc::clone(&coating)).side(),
        Some(CoatingSide::Front),
        "the default is the plate's side, spelled out"
    );
    assert_eq!(
        WallBehaviour::coated(Arc::clone(&coating))
            .with_side(CoatingSide::Back)
            .side(),
        Some(CoatingSide::Back)
    );
    Ok(())
}

#[test]
fn a_polarized_trace_reads_the_same_side() -> TestResult {
    // The polarization trace reads the amplitudes through the fused door, which
    // the reversal has to flip as well. For one split of a pure s and a pure p
    // state the ledger's delivered energy *is* the channel power, so both sides
    // can be checked against the coating's own numbers.
    let (registry, stack) = asymmetric_stack();
    let coating = asymmetric_coating(&stack, &registry);
    let normal = Vec3::new(1.0, 0.0, -1.0).normalize();
    let (cos_i, front) = incidence(Vec3::x(), normal);
    assert!(front);
    let ray = Ray::new(
        Vec3::new(-HALF_SIZE + 1.0, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        LAMBDA_NM,
        1.0,
    )?;
    let [s_state, p_state] = JonesVector::orthogonal_pair();
    for (side, flag) in [(CoatingSide::Front, front), (CoatingSide::Back, !front)] {
        let (array, _) = one_facet(side, Arc::clone(&coating))?;
        let start = &coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), flag);
        let config = TraceConfig::deterministic();
        let tracer = Tracer::new(&array.scene, &config);
        let s = tracer.trace_one_polarized(&ray, &s_state, 1)?;
        let p = tracer.trace_one_polarized(&ray, &p_state, 1)?;
        assert!(
            (s.trace.delivered - start.rs).abs() < 1e-12,
            "{side:?}: the s state delivers {}, the coating says {}",
            s.trace.delivered,
            start.rs
        );
        assert!(
            (p.trace.delivered - start.rp).abs() < 1e-12,
            "{side:?}: the p state delivers {}, the coating says {}",
            p.trace.delivered,
            start.rp
        );
        assert!(s.trace.closes(1e-12), "{side:?} s ledger: {:?}", s.trace);
        assert!(p.trace.closes(1e-12), "{side:?} p ledger: {:?}", p.trace);
        // The scalar trace keeps its own answer: the s/p average.
        let scalar = trace(&array.scene, &ray)?;
        assert!(
            (scalar.delivered - 0.5 * (start.rs + start.rp)).abs() < 1e-12,
            "{side:?}: the scalar trace delivers {} against {}",
            scalar.delivered,
            start.r()
        );
    }
    Ok(())
}

#[test]
fn a_back_side_facet_is_the_reversed_stack_evaluated_directly() -> TestResult {
    // The physical statement behind `CoatingSide::Back`, end to end: the same facet
    // geometry carrying the *reversed* stack with `side = Front` must answer exactly
    // like the original stack with `side = Back`, in the scalar ledger and in the
    // polarized split. That is what makes a side a labelling of the listing rather
    // than a second copy of the physics — `taffeta-coatings` proves the same
    // equivalence on the coating alone (`the_back_port_is_the_reversed_stack_…`).
    let (registry, stack) = asymmetric_stack();
    let listed = asymmetric_coating(&stack, &registry);
    let reversed = asymmetric_coating(&stack.reversed(), &registry);
    let ray = Ray::new(
        Vec3::new(-HALF_SIZE + 1.0, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        LAMBDA_NM,
        1.0,
    )?;
    let (back, _) = one_facet(CoatingSide::Back, Arc::clone(&listed))?;
    let (front, _) = one_facet(CoatingSide::Front, Arc::clone(&reversed))?;
    let want = trace(&back.scene, &ray)?;
    let got = trace(&front.scene, &ray)?;
    assert_bit_identical("a back-side facet against the reversed stack", &want, &got);
    // And both differ from the stack as written, so the check is not vacuous.
    let (as_written, _) = one_facet(CoatingSide::Front, Arc::clone(&listed))?;
    let other = trace(&as_written.scene, &ray)?;
    assert!(
        (other.delivered - want.delivered).abs() > 0.02,
        "the two sides must differ: {} against {}",
        other.delivered,
        want.delivered
    );

    // The field as well: the s and p states deliver the reversed stack's own
    // channel powers, and the coating's amplitudes are the reversed stack's.
    let (cos_i, _) = incidence(Vec3::x(), Vec3::new(1.0, 0.0, -1.0).normalize());
    let want_amplitudes = Coating::amplitudes(&*reversed, cos_i, LAMBDA_NM, plate_index(), plate_index(), true)
        .ok_or("a solved stack has amplitudes")?;
    let [s_state, p_state] = JonesVector::orthogonal_pair();
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&back.scene, &config);
    let s = tracer.trace_one_polarized(&ray, &s_state, 1)?;
    let p = tracer.trace_one_polarized(&ray, &p_state, 1)?;
    assert!(
        (s.trace.delivered - want_amplitudes.rs.norm_sqr()).abs() < 1e-12,
        "the s state delivers {}, the reversed stack's |rs|² is {}",
        s.trace.delivered,
        want_amplitudes.rs.norm_sqr()
    );
    assert!(
        (p.trace.delivered - want_amplitudes.rp.norm_sqr()).abs() < 1e-12,
        "the p state delivers {}, the reversed stack's |rp|² is {}",
        p.trace.delivered,
        want_amplitudes.rp.norm_sqr()
    );
    Ok(())
}

#[test]
fn a_facet_specs_side_defaults_to_leaving_the_coating_alone() -> TestResult {
    // The default has to be the behaviour from before the side existed: every
    // existing fixture — a symmetric film, a bare interface — keeps its numbers
    // because `Front` installs the coating itself, unwrapped.
    let coating: Arc<dyn Coating> = Arc::new(taffeta_core::coating::FresnelCoating);
    let spec = FacetSpec::new(
        Vec3::new(0.0, 0.0, 1.0),
        2.0,
        2.0,
        Vec3::new(1.0, 0.0, -1.0).normalize(),
        Vec3::y(),
        Arc::clone(&coating),
    )?;
    assert_eq!(spec.side, CoatingSide::Front);
    // And orienting for the front hands the very same `Arc` back.
    assert!(Arc::ptr_eq(
        &CoatingSide::Front.orient(Arc::clone(&coating), spec.normal),
        &coating
    ));
    // A bare Fresnel interface is its own reverse, so a side cannot change it.
    let (cos_i, _) = incidence(Vec3::x(), spec.normal);
    let front: Power = coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), true);
    let back = coating.response(cos_i, LAMBDA_NM, plate_index(), plate_index(), false);
    assert!((front.r() - back.r()).abs() < 1e-15 && (front.t() - back.t()).abs() < 1e-15);
    Ok(())
}

/// The slab face whose two bounding media differ, at the coating level.
///
/// Every other fixture in this file sits a facet inside a plate, where the two
/// media are the same index and both traps below are invisible. A top face is
/// different — glass on one side, air on the other — and it has two traps:
///
/// - **The angle.** `cos_i` is measured in the *incidence* medium, so the same
///   physical path reversed enters the glass at `cos θ = 0.978` when it left the
///   air at `0.95`. Comparing the two sides at one `cos_i` compares two different
///   rays, and even a bare Fresnel interface then appears not to transmit alike
///   (0.95982 against 0.95889). The test uses the conjugate angle, the exit
///   cosine the front query itself reports.
/// - **The field.** `t_f` and `t_b` are ratios to the *incident* field, so they
///   cannot be equal when the media differ: `|t_f|² = 0.487` against
///   `|t_b|² = 1.219` at `cos_i = 0.95`. Only the powers are equal, and only
///   because the `Re(n cos θ)` flux factor differs by the same ratio. So the test
///   compares powers, and it checks the amplitudes *reconcile with them* through
///   that factor rather than comparing `t_f` against `t_b`.
#[test]
fn a_slab_face_with_different_media_transmits_alike_and_reflects_differently() -> TestResult {
    let (registry, listed) = asymmetric_stack();
    let coating = asymmetric_coating(&listed, &registry);
    let (air_i, glass_i) = (ambient_index(), plate_index());
    let mut least_r_asymmetry = f64::INFINITY;
    for cos_i in [1.0_f64, 0.95, 0.87, 0.71, 0.5] {
        // Listed air first, so the front port is air → glass and the back one is
        // glass → air: the swapped media of the same structure, met backwards.
        let front = coating.response(cos_i, LAMBDA_NM, air_i, glass_i, true);
        let from_air = coating
            .amplitudes(cos_i, LAMBDA_NM, air_i, glass_i, true)
            .ok_or("a solved stack has amplitudes")?;
        // The angle of the same ray inside the glass, which is the conjugate of
        // `cos_i` and the only angle at which the reverse path is the same path.
        let cos_glass = from_air.cos_t.re;
        let back = coating.response(cos_glass, LAMBDA_NM, glass_i, air_i, false);
        assert!(
            (front.t() - back.t()).abs() < 1e-12,
            "cos = {cos_i}: T from air {} against T from glass {} — a reciprocal \
             stack transmits the same power both ways",
            front.t(),
            back.t()
        );
        for (side, power) in [("air side", front), ("glass side", back)] {
            let loss = 1.0 - power.r() - power.t();
            assert!(
                loss > 1e-3,
                "cos = {cos_i}, {side}: the stack must absorb, loss {loss:.3e}"
            );
        }
        least_r_asymmetry = least_r_asymmetry.min((front.r() - back.r()).abs());

        // The fields do not agree, and the flux factor is what puts them right.
        let from_glass = coating
            .amplitudes(cos_glass, LAMBDA_NM, glass_i, air_i, false)
            .ok_or("a solved stack has amplitudes")?;
        let field_air = from_air.ts.norm_sqr();
        let field_glass = from_glass.ts.norm_sqr();
        assert!(
            (field_air - field_glass).abs() > 0.1,
            "cos = {cos_i}: the raw field powers must differ ({field_air} against {field_glass}), \
             or comparing them directly would look right"
        );
        let flux_air = glass_i.re * from_air.cos_t.re / (air_i.re * cos_i);
        let flux_glass = air_i.re * from_glass.cos_t.re / (glass_i.re * cos_glass);
        assert!(
            (flux_air - flux_glass).abs() > 0.1,
            "cos = {cos_i}: the two flux factors must differ, got {flux_air} against {flux_glass}"
        );
        assert!(
            (flux_air * field_air - front.ts).abs() < 1e-12,
            "cos = {cos_i}: T_s from air {} against the amplitude's {}",
            front.ts,
            flux_air * field_air
        );
        assert!(
            (flux_glass * field_glass - back.ts).abs() < 1e-12,
            "cos = {cos_i}: T_s from glass {} against the amplitude's {}",
            back.ts,
            flux_glass * field_glass
        );
    }
    assert!(
        least_r_asymmetry > 0.02,
        "the stack must reflect visibly differently from its two sides, got {least_r_asymmetry:.4}"
    );

    // And the port a real hit asks for: a slab's top face with the stack listed
    // from the ambient side. The face's own front is the plate's inside, so a ray
    // from above arrives on the back and the hit evaluates the listing from its
    // own first side with the media swapped — not the face's front side.
    let slab = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(HALF_SIZE, HALF_SIZE)?
        .coat_top(Arc::clone(&coating))
        .build()?;
    let ray = Ray::new(Vec3::new(0.0, 0.0, THICKNESS + 1.0), -Vec3::z(), LAMBDA_NM, 1.0)?;
    let mut scratch = Vec::new();
    let (id, hit) = slab
        .scene
        .nearest(&ray, 0.0, &mut scratch)?
        .expect("a ray from above meets the top face");
    assert_eq!(id, slab.top, "the first surface above the plate is its top face");
    assert!(
        !hit.global.front_face,
        "a ray from the ambient arrives on the top face's back"
    );
    let entry = slab.scene.surface(id).expect("the face is in the scene");
    let (n1, n2) = entry.media(hit.global.front_face, LAMBDA_NM);
    assert_eq!(
        (n1.re.to_bits(), n2.re.to_bits()),
        (1.0_f64.to_bits(), N_PLATE.to_bits())
    );
    let cos_hit = ray.direction.dot(&hit.global.normal).abs().min(1.0);
    let mut amplitudes = None;
    let _power = entry.surface.coating.as_ref().expect("the top face is coated").answer(
        cos_hit,
        LAMBDA_NM,
        n1,
        n2,
        hit.global.front_face,
        &mut amplitudes,
    );
    let answered = amplitudes.ok_or("the hit's coating has amplitudes")?;
    // The same structure from Navette: the listing installed on the face is the
    // one written from its own front (glass first here), so the hit's side is that
    // listing reversed, with the two media swapped.
    let from_front = listed.reversed();
    let direct_coating = NavetteCoating::new(from_front.reversed(), Arc::clone(&registry));
    let direct = Coating::amplitudes(&direct_coating, cos_hit, LAMBDA_NM, n1, n2, true)
        .ok_or("the direct listing has amplitudes")?;
    for (name, want, got) in [
        ("rs", direct.rs, answered.rs),
        ("rp", direct.rp, answered.rp),
        ("ts", direct.ts, answered.ts),
        ("tp", direct.tp, answered.tp),
    ] {
        assert_eq!(
            (want.re.to_bits(), want.im.to_bits()),
            (got.re.to_bits(), got.im.to_bits()),
            "the hit's {name} {got:?} against Navette's direct answer {want:?}"
        );
    }
    assert!((answered.cos_t.re - direct.cos_t.re).abs() < 1e-15);
    assert!((answered.cos_t.im - direct.cos_t.im).abs() < 1e-15);
    let hit_coating = entry.surface.coating.as_ref().expect("the top face is coated");
    let direct_power = hit_coating.response(cos_hit, LAMBDA_NM, n1, n2, hit.global.front_face);
    assert!((answered.rs.norm_sqr() - direct_power.rs).abs() < 1e-12);
    assert!((answered.rp.norm_sqr() - direct_power.rp).abs() < 1e-12);
    Ok(())
}

/// The amplitudes a back-side hit uses, against Navette's own back port, for the
/// exact coating and for `CoatingLut` within the error the table states.
///
/// This is the check that a LUT's `front = false` really is `S22`/`S12` of the
/// structure with the media swapped: the table is built over the listing **from
/// the face's front** (glass first), a ray from the ambient asks its side 1 — what
/// the wrapped `Reversed` coating of a `coat_top` face asks — and the answer is
/// compared against the exact solve of the list reversed and the media swapped. The powers are compared to the table's measured power error and
/// the amplitudes to its measured amplitude error — the LUT's own statement of how
/// far a table may be trusted, not a tolerance chosen for the test.
#[test]
fn a_back_side_hit_is_navettes_back_port_for_the_exact_coating_and_the_lut() -> TestResult {
    let (registry, listed) = asymmetric_stack();
    // The stack as a top face carries it: listed from the face's own front (the
    // plate's inside, glass first), installed behind `Reversed` from the ambient
    // listing — the same object `coat_top` puts on the face.
    let exact = asymmetric_coating(&listed, &registry);
    let installed: Arc<dyn Coating> = Arc::new(Reversed::new(exact));
    let from_front = listed.reversed();
    let glass = n_glass(N_PLATE);
    let ambient = air();
    let lut = CoatingLut::builder(
        from_front.clone(),
        Arc::clone(&registry),
        glass.as_ref(),
        ambient.as_ref(),
    )
    .wavelength_range_nm(520.0, 544.0, 4.0)
    .angle_intervals(48)
    .build()?;
    assert!(
        lut.max_error() < 1e-2,
        "the table's own amplitude error is {}, too coarse to check anything",
        lut.max_error()
    );
    let (air_i, glass_i) = (ambient_index(), plate_index());
    // Angles and wavelengths deliberately off the table's nodes: a check at a node
    // would read the solve the build stashed there and say nothing about the
    // interpolation a traced ray actually gets.
    for cos_i in [1.0_f64, 0.9613, 0.9237, 0.8871] {
        for wavelength_nm in [520.0_f64, 521.7, 533.4] {
            // What a ray from the ambient asks of a top face carrying the stack
            // listed from the ambient side.
            let hit = installed
                .amplitudes(cos_i, wavelength_nm, air_i, glass_i, false)
                .ok_or("a solved stack has amplitudes")?;
            let direct_coating = NavetteCoating::new(from_front.reversed(), Arc::clone(&registry));
            let direct = Coating::amplitudes(&direct_coating, cos_i, wavelength_nm, air_i, glass_i, true)
                .ok_or("the direct listing has amplitudes")?;
            for (name, want, got) in [
                ("rs", direct.rs, hit.rs),
                ("rp", direct.rp, hit.rp),
                ("ts", direct.ts, hit.ts),
                ("tp", direct.tp, hit.tp),
            ] {
                assert_eq!(
                    (want.re.to_bits(), want.im.to_bits()),
                    (got.re.to_bits(), got.im.to_bits()),
                    "cos = {cos_i}, lambda = {wavelength_nm}: the hit's {name} {got:?} against {want:?}"
                );
            }

            // The same query through the table: side 1 is the back port.
            // The table stores navette's amplitudes, `t_p` included as the
            // tangential ratio, so this is the reference it is compared with; the
            // hit's full-field pair is compared above.
            let (rs, rp, ts, tp) = lut
                .lookup_amplitudes(cos_i, wavelength_nm, air_i, glass_i, false)
                .expect("the table covers this query");
            let (want_rs, want_rp, want_ts, want_tp) =
                direct_coating.amplitudes(cos_i, wavelength_nm, air_i, glass_i, true);
            let error = lut.max_error();
            for (name, want, got) in [
                ("rs", want_rs, rs),
                ("rp", want_rp, rp),
                ("ts", want_ts, ts),
                ("tp", want_tp, tp),
            ] {
                let difference = (got - want).norm();
                assert!(
                    difference <= error,
                    "cos = {cos_i}, lambda = {wavelength_nm}: the table's {name} is {difference:e} \
                     from Navette, past its stated {error:e}"
                );
            }
            let table = lut
                .lookup(cos_i, wavelength_nm, air_i, glass_i, false)
                .expect("the table covers this query");
            let want = installed.response(cos_i, wavelength_nm, air_i, glass_i, false);
            let power_error = lut.max_power_error();
            for (name, want, got) in [
                ("Rs", want.rs, table.rs),
                ("Rp", want.rp, table.rp),
                ("Ts", want.ts, table.ts),
                ("Tp", want.tp, table.tp),
            ] {
                assert!(
                    (got - want).abs() <= power_error,
                    "cos = {cos_i}, lambda = {wavelength_nm}: the table's {name} is {:e} from the \
                     exact solve, past its stated {power_error:e}",
                    (got - want).abs()
                );
            }
        }
    }
    assert_eq!(
        lut.fallbacks(),
        0,
        "every query above must have been answered by the table, not by a fallback solve"
    );
    Ok(())
}
