// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The rim of a partial-mirror cascade.
//!
//! A cascade is a slab, so it has the same four side walls a grating plate has
//! and [`CascadeBuilder::walls`] takes the same [`EdgeWalls`]. What a rim does
//! is the difference between light that leaves the outline and light that stops
//! at it, and the ledger has to show which happened: an absorbing rim books its
//! energy in [`TraceResult::edge`](taffeta_waveguide::TraceResult::edge), not in
//! the optical-loss bucket and not as escaped. A cascade built without walls has
//! no rim at all, which is the pre-wall behaviour the cascade fixtures were
//! measured with.

mod support;

use std::sync::Arc;
use std::time::Instant;

use support::{air, n_glass, LAMBDA_NM};

use taffeta_core::coating::IdealCoating;
use taffeta_core::{Coating, Ray, Vec3};
use taffeta_waveguide::{
    Cascade, CascadeBuilder, DEFAULT_MIN_SURFACES, Edge, EdgeWalls, MirrorSpec, Rng, SlabBuilder,
    SurfaceRole, TraceConfig, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// A cascade of `mirrors` 45° partial mirrors, with the partial-mirror
/// fixture's geometry and the given rim.
fn cascade(mirrors: usize, walls: EdgeWalls) -> core::result::Result<Cascade, taffeta_waveguide::Error> {
    let splitter: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.25));
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), 4.0 * mirrors as f64 + 10.0)?
        .size(20.0, 5.0)?
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)))
        .walls(walls);
    for k in 0..mirrors {
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * k as f64),
            2.0,
            4.0,
            (0.0, 45.0, 0.0),
            splitter.clone(),
        )?);
    }
    builder.build()
}

/// A guided ray launched inside the cascade, grazing enough that both the faces
/// and the rim of the outline are total internal reflections — the ring of
/// `tests/side_walls.rs`, moved into a cascade.
fn edge_ray(thickness_mm: f64, energy: f64) -> core::result::Result<Ray, taffeta_core::Error> {
    Ray::new(
        Vec3::new(-19.0, 0.0, thickness_mm / 2.0),
        Vec3::new(0.7, 0.0, 0.714_142_857_142_857_1),
        LAMBDA_NM,
        energy,
    )
}

/// A beam launched up +z through the mirror ladder, as `tests/broad_phase.rs`
/// launches it.
fn cascade_rays(seed: u64, count: usize) -> Vec<Ray> {
    let mut rng = Rng::new(seed);
    let mut rays = Vec::with_capacity(count);
    for _ in 0..count {
        let x = (rng.next_f64() * 2.0 - 1.0) * 1.8;
        let y = (rng.next_f64() * 2.0 - 1.0) * 4.0;
        // A ray whose launch cannot fail: an on-axis direction and positive
        // wavelength and energy are always valid.
        rays.push(Ray::new(Vec3::new(x, y, 0.5), Vec3::z(), LAMBDA_NM, 1.0).expect("a valid ray"));
    }
    rays
}

#[test]
fn a_cascade_without_walls_has_no_rim() -> TestResult {
    let plain = cascade(3, EdgeWalls::open())?;
    assert!(plain.walls.is_empty());
    assert!(plain.wall(Edge::PlusX).is_none());
    assert_eq!(plain.scene.len(), 2 + 3, "two faces and three mirrors");
    Ok(())
}

#[test]
fn the_walls_of_a_cascade_are_the_walls_of_a_slab() -> TestResult {
    // The same outline built two ways: the four walls must be the same
    // surfaces, because both builders ask `EdgeWalls` for them.
    let cascade = cascade(2, EdgeWalls::absorbing())?;
    // The same thickness the cascade fixture builds: 4 mm a mirror plus 10.
    let slab = SlabBuilder::new(n_glass(1.5), air(), 18.0)?
        .size(20.0, 5.0)?
        .walls(EdgeWalls::absorbing())
        .build()?;
    assert_eq!(cascade.scene.len(), 2 + 2 + 4);
    assert_eq!(cascade.walls.len(), 4);
    for edge in Edge::ALL {
        let from_cascade = cascade
            .scene
            .surface(cascade.wall(edge).ok_or("the cascade has the wall")?)
            .ok_or("a wall surface")?;
        let from_slab = slab
            .scene
            .surface(slab.wall(edge).ok_or("the slab has the wall")?)
            .ok_or("a wall surface")?;
        assert_eq!(from_cascade.role, SurfaceRole::Edge);
        assert_eq!(from_cascade.role, from_slab.role);
        assert!((from_cascade.surface.frame.axis() - edge.outward()).norm() < 1e-12);
        assert!((from_cascade.surface.frame.axis() - from_slab.surface.frame.axis()).norm() < 1e-12);
        // The plate is on the wall's front side, the ambient behind it, in both.
        assert!((from_cascade.front.nk(LAMBDA_NM).re - 1.5).abs() < 1e-12);
        assert!((from_cascade.back.nk(LAMBDA_NM).re - 1.0).abs() < 1e-12);
        assert_eq!(from_cascade.front.name(), from_slab.front.name());
        assert_eq!(from_cascade.back.name(), from_slab.back.name());
    }
    Ok(())
}

#[test]
fn an_absorbing_rim_stops_light_at_the_edge() -> TestResult {
    let open = cascade(1, EdgeWalls::open())?;
    let rimmed = cascade(1, EdgeWalls::absorbing())?;
    let ray = edge_ray(4.0 * 1.0 + 10.0, 1.0)?;
    let config = TraceConfig::deterministic();

    let through_the_void = Tracer::new(&open.scene, &config).trace_one(&ray, 1)?;
    let through_the_rim = Tracer::new(&rimmed.scene, &config).trace_one(&ray, 1)?;

    // Without a rim the guided leftover leaves the outline.
    assert!(
        through_the_void.escaped > 0.1,
        "the open cascade lets light out: {through_the_void:?}"
    );
    assert!(through_the_void.edge.abs() < 1e-15, "{through_the_void:?}");
    // With one, the same light stops at the wall and is booked there — every
    // joule of it, which is why the drop in `escaped` is exactly the new
    // `edge` bucket.
    assert!(
        through_the_rim.edge > 0.1,
        "the rim takes the leftover: {through_the_rim:?}"
    );
    assert!(
        (through_the_rim.edge - (through_the_void.escaped - through_the_rim.escaped)).abs() < 1e-12,
        "rim edge {} against the escaped drop {}",
        through_the_rim.edge,
        through_the_void.escaped - through_the_rim.escaped
    );
    assert!(
        through_the_rim.absorbed.abs() < 1e-15,
        "an edge loss is not an optical loss: {through_the_rim:?}"
    );
    assert!(through_the_rim.closes(1e-12), "ledger: {through_the_rim:?}");
    assert!(through_the_void.closes(1e-12), "ledger: {through_the_void:?}");
    Ok(())
}

#[test]
fn a_probe_that_can_only_meet_the_rim_loses_everything_to_it() -> TestResult {
    let rimmed = cascade(1, EdgeWalls::absorbing())?;
    let thickness = 4.0 * 1.0 + 10.0;
    // 0.1 mm short of the +x wall, aimed at it: the rim is the only surface the
    // ray can reach before the outline.
    let probe = Ray::new(
        Vec3::new(20.0 - 0.1, 0.0, thickness / 2.0),
        Vec3::x(),
        LAMBDA_NM,
        0.8,
    )?;
    let traced = Tracer::new(&rimmed.scene, &TraceConfig::deterministic()).trace_one(&probe, 1)?;
    assert!((traced.edge - 0.8).abs() < 1e-15, "{traced:?}");
    assert!(traced.escaped.abs() < 1e-15, "{traced:?}");
    assert!(traced.absorbed.abs() < 1e-15, "{traced:?}");
    assert!(traced.closes(1e-12), "{traced:?}");
    Ok(())
}

#[test]
fn the_ledger_of_a_beam_through_the_ladder_closes_with_its_rim() -> TestResult {
    let rimmed = cascade(8, EdgeWalls::absorbing())?;
    let rays = cascade_rays(7, 200);
    let config = TraceConfig::deterministic();
    let results = Tracer::new(&rimmed.scene, &config).trace(&rays)?;
    let mut edge = 0.0;
    let mut out = 0.0;
    for result in &results {
        assert!(result.closes(1e-12), "ledger: {result:?}");
        assert!((result.accounted() - 1.0).abs() < 1e-12, "{result:?}");
        edge += result.edge;
        out += result.escaped;
    }
    // No detector in this scene, so nothing is delivered: the ladder hands the
    // reflected quarter of each mirror to the outline, and the rim takes it.
    assert!(edge > 0.0, "the rim took nothing: some light must overshoot");
    assert!(out > 0.0, "and some light leaves above the last mirror");
    Ok(())
}

#[test]
fn a_roulette_trace_books_the_rim_without_tracing_the_wall() -> TestResult {
    // A roulette trace with the eyebox declared settles every branch of this
    // cascade without a draw: the quarter each mirror reflects flies into the
    // absorbing rim, which the look-ahead sees, so its energy is booked at the
    // edge instead of being carried into a wall that delivers nothing; the
    // transmitted branch is what is left, and it hands its energy to the eye.
    // The ledger is therefore the deterministic one, bucket for bucket — which is
    // what "unbiased" means for a mode whose answer is a sample.
    let mut rimmed = cascade(8, EdgeWalls::absorbing())?;
    // A detector across the top of the stack, which is where the ladder's
    // transmitted light ends up.
    let thickness = 4.0 * 8.0 + 10.0;
    let detector = rimmed.scene.push(
        taffeta_waveguide::SceneSurface::new(
            taffeta_core::Surface::new(
                Arc::new(taffeta_core::geometry::Conic::plane()),
                Arc::new(taffeta_core::interaction::Absorbing),
            )
            .with_frame(taffeta_core::Frame::translation(Vec3::new(0.0, 0.0, thickness + 5.0))?)
            .with_aperture(taffeta_core::Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let eye = rimmed.scene;
    let rays = cascade_rays(7, 200);
    let deterministic = Tracer::new(&eye, &TraceConfig::deterministic()).trace(&rays)?;
    let config = TraceConfig::roulette(3).with_eyebox(detector);
    let roulette = Tracer::new(&eye, &config).trace(&rays)?;
    let (mut edge, mut delivered) = (0.0, 0.0);
    for (drawn, exact) in roulette.iter().zip(&deterministic) {
        for (name, drawn, exact) in [
            ("delivered", drawn.delivered, exact.delivered),
            ("absorbed", drawn.absorbed, exact.absorbed),
            ("edge", drawn.edge, exact.edge),
            ("escaped", drawn.escaped, exact.escaped),
        ] {
            let scale = exact.max(drawn).max(1.0);
            assert!(
                (drawn - exact).abs() < 1e-12 * scale,
                "{name}: {drawn} against {exact}"
            );
        }
        assert!(drawn.closes(1e-12), "ledger: {drawn:?}");
        edge += drawn.edge;
        delivered += drawn.delivered;
    }
    assert!(edge > 0.0, "the reflected quarter really does reach the rim");
    assert!(delivered > 0.0, "and the eye catches the ladder's light");
    Ok(())
}

type TestResult2<T> = core::result::Result<T, Box<dyn std::error::Error>>;

/// Rays per second of one cascade under its default search, best of five, with
/// the ledger's interaction count.
fn rate(
    scene: &taffeta_waveguide::Scene,
    rays: &[Ray],
    config: &TraceConfig,
) -> TestResult2<(f64, u64)> {
    let tracer = Tracer::new(scene, config);
    let warm = tracer.trace(rays)?;
    let hits: u64 = warm.iter().map(|r| u64::from(r.interactions)).sum();
    let mut best = f64::INFINITY;
    for _ in 0..5 {
        let start = Instant::now();
        let _ = tracer.trace(rays)?;
        best = best.min(start.elapsed().as_secs_f64());
    }
    Ok((rays.len() as f64 / best, hits))
}

/// An eye that catches whatever leaves the top of the stack.
fn with_eye(mut scene: taffeta_waveguide::Scene) -> TestResult2<taffeta_waveguide::Scene> {
    scene.push(
        taffeta_waveguide::SceneSurface::new(
            taffeta_core::Surface::new(
                Arc::new(taffeta_core::geometry::Conic::plane()),
                Arc::new(taffeta_core::interaction::Absorbing),
            )
            .with_frame(taffeta_core::Frame::from_tilts_deg(
                Vec3::new(-50.0, 0.0, 0.0),
                0.0,
                90.0,
                0.0,
            )?)
            .with_aperture(taffeta_core::Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok(scene)
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn throughput_of_the_cascade_with_the_default_search() -> TestResult {
    // 40 mirrors, 42 surfaces, plus the eye the beam lands on: past the
    // crossover, so the default search is the hierarchy.
    let scene = with_eye(cascade(40, EdgeWalls::open())?.scene)?;
    assert!(scene.len() >= DEFAULT_MIN_SURFACES);
    let rays = cascade_rays(21, 2000);
    let (rays_per_second, hits) = rate(&scene, &rays, &TraceConfig::deterministic())?;
    assert_eq!(scene.broad_phase().name(), "bvh", "the default search is the hierarchy");
    println!(
        "cascade default search: {} surf, {} rays, {hits} hits, {rays_per_second:.0} rays/s",
        scene.len(),
        rays.len()
    );
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn cost_of_the_cascade_walls_under_the_hierarchy() -> TestResult {
    // Two comparisons, because a rim costs in two ways.
    //
    // 1. The hierarchy: four more surfaces in the search. An energy cutoff
    //    above the mirrors' reflected quarter keeps every branch on the axis,
    //    so no ray ever reaches a wall and the only difference between the two
    //    scenes is the four boxes the hierarchy carries. This is the number
    //    the target is about.
    //
    // 2. The rim itself: with the cutoff back at its default the reflected
    //    quarter of every mirror really does fly into the outline, and an
    //    absorbing wall stops it where an open one let it leave. Those are
    //    extra interactions the physics asked for, not overhead, so they are
    //    reported per interaction.
    let open = cascade(40, EdgeWalls::open())?.scene;
    let rimmed = cascade(40, EdgeWalls::absorbing())?.scene;
    let rays = cascade_rays(21, 1500);
    // The cut trace is about two hits per ray; it needs many rays to be measurable.
    let cut_rays = cascade_rays(22, 40_000);
    assert!(rimmed.len() >= DEFAULT_MIN_SURFACES);

    let cut = TraceConfig::deterministic().with_energy_cutoff(0.5);
    let mut open_best = 0.0_f64;
    let mut rimmed_best = 0.0_f64;
    let mut hits = 0;
    for _ in 0..5 {
        let (open_rate, open_hits) = rate(&open, &cut_rays, &cut)?;
        let (rimmed_rate, rimmed_hits) = rate(&rimmed, &cut_rays, &cut)?;
        assert_eq!(open_hits, rimmed_hits, "the two scenes did different work");
        open_best = open_best.max(open_rate);
        rimmed_best = rimmed_best.max(rimmed_rate);
        hits = open_hits;
    }
    println!(
        "cascade walls in the hierarchy (BVH): open {} surf {open_best:.0} rays/s, rimmed {} surf {rimmed_best:.0} rays/s, walls cost {:+.1} % ({hits} hits)",
        open.len(),
        rimmed.len(),
        (open_best / rimmed_best - 1.0) * 100.0
    );

    let config = TraceConfig::deterministic();
    let mut open_best = 0.0_f64;
    let mut rimmed_best = 0.0_f64;
    let mut open_hits = 0;
    let mut rimmed_hits = 0;
    for _ in 0..5 {
        let (open_rate, hits) = rate(&open, &rays, &config)?;
        let (rimmed_rate, rim_hits) = rate(&rimmed, &rays, &config)?;
        open_best = open_best.max(open_rate);
        rimmed_best = rimmed_best.max(rimmed_rate);
        open_hits = hits;
        rimmed_hits = rim_hits;
    }
    let count = rays.len() as f64;
    let open_ns = 1e9 / open_best / (open_hits as f64 / count);
    let rimmed_ns = 1e9 / rimmed_best / (rimmed_hits as f64 / count);
    println!(
        "cascade walls, full rim: open {open_best:.0} rays/s ({open_hits} hits, {open_ns:.0} ns/hit),          rimmed {rimmed_best:.0} rays/s ({rimmed_hits} hits, {rimmed_ns:.0} ns/hit),          cost {:+.1} % per ray, {:+.1} % per hit",
        (open_best / rimmed_best - 1.0) * 100.0,
        (rimmed_ns / open_ns - 1.0) * 100.0
    );
    Ok(())
}
