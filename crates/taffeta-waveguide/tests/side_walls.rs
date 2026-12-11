//! The four edge faces of a slab: absorbing, polished and coated rims.
//!
//! A plate is a rectangle, so light that reaches its rim meets a surface. What
//! that surface does is the difference between a part that loses the guided
//! leftover at the edge and one that hands it back to the guide — and it must
//! never be invisible: an absorbing rim books its energy in its own bucket, so
//! `delivered + edge + escaped` still adds up to what was launched.
//!
//! The guided ray used here sits in the narrow window where *both* conditions
//! hold: `n·|sin θ| = 1.5 × 0.7 = 1.05 > 1` at the large faces (so it is
//! guided), and `1.5 × √(1 − 0.7²) = 1.07 > 1` against the edge normal (so the
//! rim reflects it). With `|dx| > 0.745` the rim would let it out instead, and
//! with `|dx| < 0.667` the faces would.

mod support;

use std::sync::Arc;

use support::{
    air, expansion_plate_with_rim, geometric_total, n_glass, table, LAMBDA_NM, N_PLATE, THICKNESS,
};

use taffeta_core::coating::IdealCoating;
use taffeta_core::interaction::BranchKind;
use taffeta_core::{Coating, Ray, Vec3};
use taffeta_waveguide::{
    Edge, EdgeWalls, Eyebox, Plate, Scene, SlabBuilder, TraceConfig, TraceResult, Tracer,
    WallBehaviour,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Half-width of the wall fixtures, mm.
const HALF_WIDTH: f64 = 20.5;
/// Sine of the guided angle against the large faces: `n·sin = 1.05`, a TIR.
const SIN_THETA: f64 = 0.7;
/// Cosine of the same angle, which is the sine against the edge normal:
/// `n·sin = 1.07`, also a TIR. `0.7 < 0.745` is exactly the guided window.
const COS_THETA: f64 = 0.714_142_857_142_857_1;

/// A glass slab with the given rim.
fn slab(walls: EdgeWalls) -> core::result::Result<Plate, taffeta_waveguide::Error> {
    SlabBuilder::new(n_glass(1.5), air(), THICKNESS)?
        .size(HALF_WIDTH, 5.0)?
        .walls(walls)
        .build()
}

/// A guided ray inside the slab, launched on the axis and heading at the `+x`
/// wall: grazing enough that every face *and* the rim are TIRs.
fn edge_ray(energy: f64) -> core::result::Result<Ray, taffeta_core::Error> {
    Ray::new(
        Vec3::new(0.0, 0.0, THICKNESS / 2.0),
        Vec3::new(SIN_THETA, 0.0, COS_THETA),
        LAMBDA_NM,
        energy,
    )
}

/// A ray 0.1 mm short of the `+x` wall, aimed at it: it reaches the rim before
/// the large faces, so the rim is the only surface it meets.
fn rim_probe(dx: f64) -> core::result::Result<Ray, taffeta_core::Error> {
    Ray::new(
        Vec3::new(HALF_WIDTH - 0.1, 0.0, THICKNESS / 2.0),
        Vec3::new(dx, 0.0, (1.0 - dx * dx).sqrt()),
        LAMBDA_NM,
        1.0,
    )
}

/// The nearest surface a global ray meets.
fn nearest_id(scene: &Scene, ray: &Ray) -> core::result::Result<usize, Box<dyn std::error::Error>> {
    let mut scratch = Vec::new();
    let (id, _) = scene
        .nearest(ray, 1e-9, &mut scratch)?
        .ok_or("the ray met nothing")?;
    Ok(id)
}

#[test]
fn a_ray_that_reaches_the_outline_hits_the_edge_wall() -> TestResult {
    let plate = slab(EdgeWalls::absorbing())?;
    // Inside the plate and 0.5 mm short of the +x edge: the next surface is the
    // wall, not the void the plate used to end in.
    let probe = Ray::new(
        Vec3::new(HALF_WIDTH - 0.5, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        LAMBDA_NM,
        1.0,
    )?;
    let id = nearest_id(&plate.scene, &probe)?;
    assert_eq!(
        Some(id),
        plate.wall(Edge::PlusX),
        "the +x wall is the nearest surface"
    );
    let wall = plate.scene.surface(id).ok_or("no wall")?;
    // The plate material is on the wall's inward side, the ambient behind it.
    assert!((wall.front.nk(LAMBDA_NM).re - 1.5).abs() < 1e-12);
    assert!((wall.back.nk(LAMBDA_NM).re - 1.0).abs() < 1e-12);
    Ok(())
}

#[test]
fn a_ray_aimed_at_the_edge_is_absorbed_and_the_books_close() -> TestResult {
    let plate = slab(EdgeWalls::absorbing())?;
    let ray = edge_ray(0.75)?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&plate.scene, &config).trace_one(&ray, 1)?;

    // The guided ray bounces between the faces and then stops at the rim: none
    // of it is delivered, reflected out or left in the optical-loss bucket.
    assert!(
        (traced.edge - 0.75).abs() < 1e-15,
        "the rim took {:.6} of 0.75",
        traced.edge
    );
    assert!(traced.delivered.abs() < 1e-15);
    assert!(
        traced.absorbed.abs() < 1e-15,
        "an edge loss is not an optical loss: {traced:?}"
    );
    assert!(
        traced.escaped.abs() < 1e-15,
        "nothing may leave through the rim: {traced:?}"
    );
    assert!(traced.cutoff.abs() < 1e-15);
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    assert!((traced.accounted() - ray.energy).abs() < 1e-15);
    // It really ran the guided loop first: several face TIRs, then the rim.
    assert!(traced.tir_count >= 10, "tir_count {}", traced.tir_count);
    Ok(())
}

#[test]
fn a_polished_edge_reflects_the_guided_ray_by_tir() -> TestResult {
    let plate = slab(EdgeWalls::polished())?;

    // Direct check first: a grazing hit on the rim is a TIR back into the
    // plate, carrying all the power in one branch.
    let probe = rim_probe(SIN_THETA)?;
    let id = nearest_id(&plate.scene, &probe)?;
    assert_eq!(Some(id), plate.wall(Edge::PlusX), "the probe meets the rim");
    let mut scratch = Vec::new();
    let (_, hit) = plate
        .scene
        .nearest(&probe, 1e-9, &mut scratch)?
        .ok_or("the probe met nothing")?;
    let wall = plate.scene.surface(id).ok_or("no wall")?;
    // The ray arrives from the plate's side of the rim.
    assert!(hit.global.front_face);
    let (n1, n2) = wall.media(hit.global.front_face, LAMBDA_NM);
    let mut branches = Vec::new();
    wall.surface.interact(&hit, n1, n2, &mut branches)?;
    assert_eq!(branches.len(), 1, "a polished rim neither splits nor absorbs");
    assert_eq!(branches[0].kind, BranchKind::TotalInternalReflection);
    assert!((branches[0].ray.energy - 1.0).abs() < 1e-15);
    assert!(
        branches[0].ray.direction.x < 0.0,
        "it comes back into the plate: {:?}",
        branches[0].ray.direction
    );

    // Then a full trace: the ray runs into the rim, turns round, and keeps
    // bouncing until the depth limit stops it — no edge loss anywhere.
    let ray = edge_ray(0.75)?;
    let config = TraceConfig::deterministic().with_max_depth(8);
    let traced = Tracer::new(&plate.scene, &config).trace_one(&ray, 1)?;
    assert!(traced.edge.abs() < 1e-15, "edge {}", traced.edge);
    assert!(traced.escaped.abs() < 1e-15, "escaped {}", traced.escaped);
    assert!(traced.absorbed.abs() < 1e-15);
    assert!(
        traced.tir_count >= 2,
        "rim plus faces, tir_count {}",
        traced.tir_count
    );
    assert!(
        traced.cutoff > 0.7,
        "the depth limit stops it: cutoff {}",
        traced.cutoff
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    Ok(())
}

#[test]
fn a_coated_edge_splits_the_beam_between_the_guide_and_the_outside() -> TestResult {
    let coating: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.5));
    let plate = slab(EdgeWalls::coated(coating))?;

    // A ray that meets the rim below the critical angle sees the coating: half
    // of it reflects back into the plate and half refracts out.
    let probe = rim_probe(0.9)?;
    let id = nearest_id(&plate.scene, &probe)?;
    assert_eq!(Some(id), plate.wall(Edge::PlusX));
    let mut scratch = Vec::new();
    let (_, hit) = plate
        .scene
        .nearest(&probe, 1e-9, &mut scratch)?
        .ok_or("the probe met nothing")?;
    let wall = plate.scene.surface(id).ok_or("no wall")?;
    let (n1, n2) = wall.media(hit.global.front_face, LAMBDA_NM);
    let mut branches = Vec::new();
    wall.surface.interact(&hit, n1, n2, &mut branches)?;
    assert_eq!(branches.len(), 2, "{branches:?}");
    let reflected = branches
        .iter()
        .find(|b| b.kind == BranchKind::Reflected)
        .ok_or("no reflected branch")?;
    let transmitted = branches
        .iter()
        .find(|b| b.kind == BranchKind::Refracted)
        .ok_or("no transmitted branch")?;
    assert!((reflected.ray.energy - 0.5).abs() < 1e-12);
    assert!((transmitted.ray.energy - 0.5).abs() < 1e-12);
    assert!(transmitted.ray.direction.x > 0.0, "it leaves the part");

    // In a full trace the transmitted half escapes and the reflected half is
    // still bouncing when the depth limit stops it: no edge loss either way.
    let traced = Tracer::new(&plate.scene, &TraceConfig::deterministic().with_max_depth(2))
        .trace_one(&rim_probe(0.9)?, 1)?;
    assert!(traced.edge.abs() < 1e-15, "a coated rim absorbs nothing here");
    assert!(traced.absorbed.abs() < 1e-15);
    assert!((traced.escaped - 0.5).abs() < 1e-12, "escaped {}", traced.escaped);
    assert!((traced.cutoff - 0.5).abs() < 1e-12, "cutoff {}", traced.cutoff);
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    Ok(())
}

#[test]
fn each_edge_keeps_its_own_behaviour() -> TestResult {
    // Absorbing on +x, polished on the other three: the guided ray that runs
    // into +x stops there, and the bucket says so.
    let walls = EdgeWalls::polished().edge(Edge::PlusX, WallBehaviour::Absorbing);
    assert!(matches!(
        walls.behaviour(Edge::PlusX),
        WallBehaviour::Absorbing
    ));
    assert!(matches!(
        walls.behaviour(Edge::MinusX),
        WallBehaviour::Polished
    ));
    let plate = slab(walls)?;

    let ray = edge_ray(1.0)?;
    let traced = Tracer::new(&plate.scene, &TraceConfig::deterministic()).trace_one(&ray, 1)?;
    assert!((traced.edge - 1.0).abs() < 1e-15, "edge {}", traced.edge);
    assert!(traced.escaped.abs() < 1e-15);
    assert!(traced.closes(1e-12));
    Ok(())
}

/// The books a waveguide study reports on: what reached the eye, what the rim
/// swallowed and what left the part must add up to what was launched.
#[test]
fn delivered_plus_edge_plus_outside_equals_launched() -> TestResult {
    let eta: f64 = 0.3;
    let n_hits = 4_usize;
    let leftover = (1.0 - eta).powi(n_hits as i32);

    // The expansion fixture with the *default* rim: the guided remainder is
    // stopped at the +x wall instead of leaving the scene.
    let (plate, detector) =
        expansion_plate_with_rim(table(vec![(-1, eta)]), EdgeWalls::absorbing())?;
    let source = support::expansion_source()?;
    let rays = source.rays()?;
    let config = TraceConfig::deterministic();
    let results = Tracer::new(&plate.scene, &config)
        .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let traced: &TraceResult = &results[0];

    // The delivered series is untouched by the rim: η(1−η)^k still.
    assert!(
        (traced.delivered - geometric_total(eta, n_hits)).abs() < 1e-12,
        "delivered {}",
        traced.delivered
    );
    assert!(
        (traced.edge - leftover).abs() < 1e-12,
        "edge loss {}",
        traced.edge
    );
    assert!(
        traced.escaped.abs() < 1e-12,
        "nothing leaves the part: {}",
        traced.escaped
    );
    assert!(traced.absorbed.abs() < 1e-12);
    assert!(traced.closes(1e-12), "ledger: {traced:?}");

    // And through the eyebox, which is how a study reports it: the map holds
    // what the detector saw, and the four buckets add up to what was launched.
    let mut eyebox = Eyebox::new(detector, 20, 5, (0.0, 14.0), (-3.0, 3.0), 1, 1)?;
    eyebox.accumulate_batch(&plate.scene, &rays, &results)?;
    let map: f64 = eyebox.map(0, 0)?.iter().sum();
    let launched = eyebox.launched(0, 0)?;
    let delivered = eyebox.delivered(0, 0)?;
    let outside = eyebox.outside();
    assert!((map - delivered).abs() < 1e-12, "the map holds the delivered flux");
    // Every out-coupled beam landed inside the eyebox window, so nothing of the
    // delivered flux is "outside"; what is missing from the launch is the rim.
    assert!(outside.abs() < 1e-12, "outside {outside}");
    assert!((delivered - geometric_total(eta, n_hits)).abs() < 1e-12);
    let lost = traced.edge + traced.escaped + traced.absorbed + traced.cutoff;
    assert!(
        (delivered + outside + lost - launched).abs() < 1e-12,
        "books: delivered {delivered} + outside {outside} + lost {lost} against {launched}"
    );
    assert!((launched - 1.0).abs() < 1e-15);
    Ok(())
}

/// The books still close when the rim is the only thing that takes any energy
/// at all, and the default rim is what does it.
#[test]
fn the_default_rim_is_absorbing_and_closes_every_bucket() -> TestResult {
    let plate = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(4.0, 2.0)?
        .build()?;
    assert_eq!(plate.walls.len(), 4, "four edge surfaces by default");
    let ray = Ray::new(
        Vec3::new(0.0, 0.0, 0.5),
        Vec3::new(0.7, 0.0, 0.714),
        LAMBDA_NM,
        1.0,
    )?;
    let traced = Tracer::new(&plate.scene, &TraceConfig::deterministic()).trace_one(&ray, 1)?;
    assert!(traced.edge > 0.0, "the rim caught something: {traced:?}");
    assert!(traced.delivered.abs() < 1e-15);
    assert!(traced.absorbed.abs() < 1e-15);
    assert!(traced.escaped.abs() < 1e-15);
    assert!((traced.edge - 1.0).abs() < 1e-12);
    Ok(())
}

/// An open slab is the pre-wall behaviour: there is nowhere to stop, so the
/// guided leftover leaves the scene.
#[test]
fn an_open_slab_lets_the_guided_ray_leave() -> TestResult {
    let plate = slab(EdgeWalls::open())?;
    assert!(plate.walls.is_empty());
    let traced =
        Tracer::new(&plate.scene, &TraceConfig::deterministic()).trace_one(&edge_ray(0.75)?, 1)?;
    assert!(traced.edge.abs() < 1e-15);
    assert!((traced.escaped - 0.75).abs() < 1e-15);
    assert!(traced.closes(1e-12));
    Ok(())
}

/// What the rim costs and what it never changes: the same expansion fixture
/// with the rim open and with the default absorbing rim, on the same rays. The
/// four extra surfaces add one interaction per ray (the guided leftover now
/// stops instead of leaving) and the delivered series is identical.
#[test]
fn the_rim_costs_one_interaction_and_changes_no_delivered_energy() -> TestResult {
    use std::time::Instant;

    let eta = 0.3;
    let source = support::expansion_source()?.with_pupil(taffeta_waveguide::PupilGrid::square(0.2, 0.2, 5, 5)?)?;
    let photo = source.rays()?;
    let batch: Vec<Ray> = (0..2000).flat_map(|_| photo.iter().map(|r| r.ray)).collect();
    let config = TraceConfig::deterministic();

    let mut report = Vec::new();
    for (name, walls) in [("open", EdgeWalls::open()), ("rim", EdgeWalls::absorbing())] {
        let (plate, _) = expansion_plate_with_rim(table(vec![(-1, eta)]), walls)?;
        let tracer = Tracer::new(&plate.scene, &config);
        let start = Instant::now();
        let results = tracer.trace(&batch)?;
        let seconds = start.elapsed().as_secs_f64();
        let interactions: u64 = results.iter().map(|r| u64::from(r.interactions)).sum();
        let delivered: f64 = results.iter().map(|r| r.delivered).sum::<f64>() / results.len() as f64;
        println!(
            "{name}: {} surfaces, {} rays, {interactions} interactions in {:.3} ms = {:.0} rays/s, {:.2e} rays·hits/s",
            plate.scene.len(),
            batch.len(),
            seconds * 1e3,
            batch.len() as f64 / seconds,
            interactions as f64 / seconds
        );
        assert!(interactions > 0);
        report.push((plate.scene.len(), interactions, delivered));
    }
    // Two faces and the detector against those plus the four edge walls, and
    // exactly one more hit per ray (the guided leftover, stopped at the rim).
    assert_eq!(report[0].0, 3);
    assert_eq!(report[1].0, 7);
    assert_eq!(report[1].1 - report[0].1, batch.len() as u64);
    // The delivered flux is the same to the last bit: the rim only sees what
    // the out-couplers left behind.
    assert!((report[0].2 - report[1].2).abs() < 1e-15);
    Ok(())
}
