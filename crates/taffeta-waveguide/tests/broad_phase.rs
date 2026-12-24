//! The broad phase: a BVH must answer exactly what the linear scan answers.
//!
//! Three groups of checks. First, the two searches run over the same random rays
//! on every fixture of the crate — the expansion plate, the rimmed plate, the
//! partial-mirror cascade, the light pipe and a pair of curved refracting faces —
//! and must agree on the surface index, the hit and the whole energy ledger, bit
//! for bit, at four values of `t_min`. Second, the box of a surface must cover
//! the surface it bounds, for every geometry kind a surface can be built from.
//! Third, the cost: what the hierarchy actually buys, measured linear against BVH
//! on the same rays.
//!
//! The cost tests are `#[ignore]`d; run them with
//! `cargo test --release -p taffeta-waveguide --test broad_phase -- --ignored --nocapture`.

mod support;

use std::sync::Arc;
use std::time::Instant;

use support::{LAMBDA_NM, N_PLATE, THICKNESS, air, n_glass, table};

use taffeta_core::geometry::{
    Asphere, Biconic, Conic, ForbesQbfs, ForbesQcon, Toroidal, XyPolynomial, XyTerm, Zernike,
};
use taffeta_core::interaction::Absorbing;
use taffeta_core::{Aperture, Coating, Frame, Geometry, Ray, Surface, Vec3};
#[cfg(feature = "obvhs")]
use taffeta_waveguide::ObvhsBroadPhase;
use taffeta_waveguide::{
    Aabb, BoundKind, Bvh, CascadeBuilder, DEFAULT_MIN_SURFACES, EdgeWalls, Error, MirrorSpec, Plate, PupilGrid, Rng,
    Scene, SceneSurface, SlabBuilder, SurfaceRole, TraceConfig, TraceResult, Tracer, WideBvh, surface_bounds,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The `t_min` every comparison traces with.
const T_MIN: f64 = 1e-9;

/// Normalization radius of the Forbes fixtures, mm.
///
/// Their departure is defined only up to `r_max`, so it has to reach past the
/// furthest corner of the widest aperture below (13.04 mm) — a Forbes surface
/// whose aperture runs outside its own domain is a surface with no sound box,
/// which `a_surface_with_no_bound_goes_on_the_always_test_list` covers.
const FORBES_R_MAX: f64 = 15.0;

/// A random batch of rays aimed at the scene's own surfaces.
///
/// Each ray is aimed at a uniform point of a randomly chosen surface box, from
/// a random direction, at a random distance outside the scene — so the batch
/// probes the geometry rather than the empty space around it, and the thin box
/// of a face is crossed at every angle the fixture can offer. One ray in five
/// also loses a direction component: the grazing and axis-parallel rays a thin
/// box and an exact slab test have to get right are the ones a random direction
/// reaches with probability zero.
fn random_rays(seed: u64, count: usize, scene: &Scene) -> Vec<Ray> {
    let boxes: Vec<Aabb> = scene
        .surfaces()
        .iter()
        .filter_map(|surface| surface_bounds(surface).aabb)
        .collect();
    let Some(whole) = boxes.iter().copied().reduce(|union, next| union.union(next)) else {
        return Vec::new();
    };
    let diagonal = whole.extent().norm().max(1.0);
    let mut rng = Rng::new(seed);
    let mut rays = Vec::with_capacity(count);
    while rays.len() < count {
        let target_box = boxes[(rng.next_u64() % boxes.len() as u64) as usize];
        let center = target_box.center();
        let half = target_box.extent() / 2.0;
        let target = Vec3::new(
            center.x + (rng.next_f64() * 2.0 - 1.0) * half.x,
            center.y + (rng.next_f64() * 2.0 - 1.0) * half.y,
            center.z + (rng.next_f64() * 2.0 - 1.0) * half.z,
        );
        let polar = rng.next_f64() * 2.0 - 1.0;
        let azimuth = rng.next_f64() * core::f64::consts::TAU;
        let radius = (1.0 - polar * polar).max(0.0).sqrt();
        let mut direction = Vec3::new(radius * azimuth.cos(), radius * azimuth.sin(), polar);
        if rng.next_f64() < 0.2 {
            let axis = (rng.next_u64() % 3) as usize;
            direction[axis] = 0.0;
        }
        if direction.norm() < 0.1 {
            direction = Vec3::z();
        }
        let distance = diagonal * (0.5 + rng.next_f64());
        if let Ok(ray) = Ray::new(target - direction * distance, direction, LAMBDA_NM, 1.0) {
            rays.push(ray);
        }
    }
    rays
}

/// The union of the boxes of the surfaces that have one.
fn scene_box(scene: &Scene) -> Option<Aabb> {
    scene
        .surfaces()
        .iter()
        .filter_map(|surface| surface_bounds(surface).aabb)
        .reduce(|union, next| union.union(next))
}

/// A beam straight up +z through a stack of 45° mirrors, the
/// `tests/partial_mirror.rs` launch.
fn cascade_rays(seed: u64, count: usize, half_width_mm: f64, half_height_mm: f64) -> TestResult2<Vec<Ray>> {
    let mut rng = Rng::new(seed);
    let mut rays = Vec::with_capacity(count);
    for _ in 0..count {
        let x = (rng.next_f64() * 2.0 - 1.0) * half_width_mm;
        let y = (rng.next_f64() * 2.0 - 1.0) * half_height_mm;
        rays.push(Ray::new(Vec3::new(x, y, 0.5), Vec3::z(), LAMBDA_NM, 1.0)?);
    }
    Ok(rays)
}

/// The result alias the fixtures use, spelled out so `?` can carry a string.
type TestResult2<T> = core::result::Result<T, Box<dyn std::error::Error>>;

/// A cascade of `mirrors` 45° plates with the partial-mirror fixture's
/// geometry, plus the detector plane the reflected beams land on.
fn cascade_scene(mirrors: usize) -> TestResult2<Scene> {
    let splitter: Arc<dyn Coating> = Arc::new(taffeta_core::coating::IdealCoating::splitter(0.25));
    let thickness = 4.0 * mirrors as f64 + 10.0;
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), thickness)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.0)));
    for k in 0..mirrors {
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * k as f64),
            2.0,
            8.0,
            (0.0, 45.0, 0.0),
            splitter.clone(),
        )?);
    }
    let mut cascade = builder.build()?;
    cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(-50.0, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok(cascade.scene)
}

/// The TIR light pipe of `tests/light_pipe.rs`, with a detector across its end.
fn pipe_with_detector() -> core::result::Result<(Plate, usize), Error> {
    let mut plate = SlabBuilder::new(n_glass(1.5), air(), THICKNESS)?
        .size(20.5, 5.0)?
        .walls(EdgeWalls::open())
        .build()?;
    let detector = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(20.5, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(5.0, 5.0)),
            air(),
            air(),
        )
        .detector()
        .named("far_end"),
    );
    Ok((plate, detector))
}

/// Curved faces, so the search is compared on boxes that are not thin planes.
///
/// Two spherical refracting faces of a glass plate and a detector behind them:
/// every hit is a graph intersection found through a sampled box.
fn lens_scene() -> TestResult2<Scene> {
    let glass: Arc<dyn taffeta_core::Material> = Arc::new(taffeta_core::material::Constant::real("glass", 1.5));
    let mut scene = Scene::new();
    scene.push(SceneSurface::new(
        Surface::new(
            Arc::new(Conic::sphere(30.0)?),
            Arc::new(taffeta_core::interaction::Refractive { branching: true }),
        )
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 0.0))?)
        .with_aperture(Aperture::circular(12.0)),
        air(),
        glass.clone(),
    ));
    scene.push(SceneSurface::new(
        Surface::new(
            Arc::new(Conic::sphere(-30.0)?),
            Arc::new(taffeta_core::interaction::Refractive { branching: true }),
        )
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 3.0))?)
        .with_aperture(Aperture::circular(12.0)),
        glass,
        air(),
    ));
    // A tilted, absorbing detector, so the ledger catches a different surface.
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(0.0, 0.0, 40.0), 10.0, 0.0, 0.0)?)
                .with_aperture(Aperture::circular(20.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok(scene)
}

/// A cascade of `mirrors` 45° plates inside an absorbing rim: four walls whose
/// boxes span the whole cascade, so the hierarchy keeps them out of its tree.
fn rimmed_cascade_scene(mirrors: usize) -> TestResult2<Scene> {
    let splitter: Arc<dyn Coating> = Arc::new(taffeta_core::coating::IdealCoating::splitter(0.25));
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), 4.0 * mirrors as f64 + 10.0)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.0)))
        .walls(EdgeWalls::absorbing());
    for k in 0..mirrors {
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * k as f64),
            2.0,
            8.0,
            (0.0, 45.0, 0.0),
            splitter.clone(),
        )?);
    }
    let mut cascade = builder.build()?;
    cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(-50.0, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok(cascade.scene)
}

/// The fixture scenes and the rays each is probed with.
fn fixtures() -> TestResult2<Vec<(&'static str, Scene, Vec<Ray>)>> {
    let mut out = Vec::new();
    let mut push = |label: &'static str, scene: Scene, seed: u64| -> TestResult2<()> {
        let rays = random_rays(seed, 2000, &scene);
        assert_eq!(rays.len(), 2000, "{label}: the ray generator stalled");
        out.push((label, scene, rays));
        Ok(())
    };

    // The expansion fixture: three surfaces (two faces and the detector).
    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    push("expansion (3)", plate.scene, 11)?;

    // The same plate with its default absorbing rim: seven surfaces.
    let (rimmed, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    push("rimmed plate (7)", rimmed.scene, 12)?;

    // A four-mirror cascade with a detector, the partial-mirror fixture's shape.
    push("cascade (7)", cascade_scene(4)?, 13)?;

    // The same cascade inside a rim long enough that its boxes span the scene,
    // so this one is searched with the walls outside the tree.
    push("rimmed cascade (27)", rimmed_cascade_scene(20)?, 16)?;

    // The light pipe: two faces and a far-end detector.
    let (pipe, _) = pipe_with_detector()?;
    push("light pipe (3)", pipe.scene, 14)?;

    // Two curved refracting faces: the boxes here are not thin.
    push("spherical lens (3)", lens_scene()?, 15)?;

    Ok(out)
}

/// Installs a hierarchy that indexes the scene whatever its size, so the two
/// searches really are compared and not both left on the scan.
fn force_bvh(scene: &mut Scene) {
    scene.set_broad_phase(Box::new(Bvh::with_min_surfaces(scene.surfaces(), 0)));
    assert_eq!(
        scene.broad_phase().name(),
        "bvh",
        "the hierarchy has to be the search under test"
    );
}

/// Installs the wide tree walked by entry distance, whatever the scene's size.
fn force_wide<const N: usize>(scene: &mut Scene) {
    scene.set_broad_phase(Box::new(WideBvh::<N>::with_min_surfaces(scene.surfaces(), 0)));
    assert_eq!(scene.broad_phase().name(), "wide bvh", "the wide tree under test");
}

/// Puts one search on a scene.
type Install = fn(&mut Scene);

/// The trees every build of the crate has, and how each is installed. Three
/// children at a node is not a sensible choice; it is here because it leaves
/// nodes partly filled in other places than four and eight do.
const TREES: [(&str, Install); 4] = [
    ("bvh", force_bvh),
    ("wide 3", force_wide::<3>),
    ("wide 4", force_wide::<4>),
    ("wide 8", force_wide::<8>),
];

/// Installs the `obvhs` wide tree over the scene whatever its size, so the
/// comparison is against that search and not against the scan either way.
#[cfg(feature = "obvhs")]
fn force_obvhs(scene: &mut Scene) {
    scene.set_broad_phase(Box::new(ObvhsBroadPhase::with_min_surfaces(scene.surfaces(), 0)));
    assert_eq!(
        scene.broad_phase().name(),
        "obvhs",
        "the wide tree has to be the search under test"
    );
}

/// Installs the wide tree with [`ObvhsBroadPhase::with_span_split`], which keeps
/// the boxes that span the scene out of the tree and tests them afterwards. Both
/// recipes have to answer exactly what the scan answers; they differ only in which
/// boxes the tree holds.
#[cfg(feature = "obvhs")]
fn force_obvhs_split(scene: &mut Scene) {
    scene.set_broad_phase(Box::new(ObvhsBroadPhase::with_span_split(scene.surfaces(), 0)));
    assert_eq!(scene.broad_phase().name(), "obvhs", "the wide tree under test");
}

#[test]
fn the_hierarchy_answers_exactly_what_the_linear_scan_answers() -> TestResult {
    // `t_min` is part of the contract: the geometry prefers a root at or beyond
    // it, the scene drops a hit before it, and the hierarchy prunes a box whose
    // far side is behind it. So the comparison runs at a negative `t_min` (hits
    // behind the origin count), at zero, at the tracer's `1e-9`, and at 2 mm
    // (surfaces closer than that are refused).
    for t_min in [-5.0, 0.0, T_MIN, 2.0] {
        for (label, mut scene, rays) in fixtures()? {
            let mut scratch = Vec::new();
            scene.use_linear_scan();
            let scanned: Vec<_> = rays
                .iter()
                .map(|ray| scene.nearest(ray, t_min, &mut scratch))
                .collect::<core::result::Result<Vec<_>, _>>()?;
            for (tree, install) in TREES {
                install(&mut scene);
                let mut hits = 0;
                for (index, ray) in rays.iter().enumerate() {
                    let found = scene.nearest(ray, t_min, &mut scratch)?;
                    let expected = &scanned[index];
                    match (expected, &found) {
                        (None, None) => {}
                        (Some((want_id, want_hit)), Some((got_id, got_hit))) => {
                            assert_eq!(
                                *want_id, *got_id,
                                "{label}, {tree} at t_min {t_min}: ray {index} met a different surface"
                            );
                            assert_eq!(
                                want_hit.global.t.to_bits(),
                                got_hit.global.t.to_bits(),
                                "{label}, {tree} at t_min {t_min}: ray {index} met surface {want_id} at a different t"
                            );
                            assert_eq!(
                                want_hit, got_hit,
                                "{label}, {tree} at t_min {t_min}: ray {index} hit differs"
                            );
                            hits += 1;
                        }
                        (want, got) => {
                            panic!(
                                "{label}, {tree} at t_min {t_min}: ray {index} disagreed: scan {want:?}, hierarchy {got:?}"
                            )
                        }
                    }
                }
                // The fixture must actually exercise the search, not just escape.
                assert!(
                    hits > rays.len() / 2,
                    "{label}, {tree} at t_min {t_min}: only {hits} of {} rays hit",
                    rays.len()
                );
            }
        }
    }
    Ok(())
}

#[test]
fn the_ledger_of_a_trace_is_bitwise_the_same_either_way() -> TestResult {
    let config = TraceConfig::deterministic();
    for (label, mut scene, rays) in fixtures()? {
        let rays: Vec<Ray> = rays.into_iter().take(400).collect();
        scene.use_linear_scan();
        let scanned = Tracer::new(&scene, &config).trace(&rays)?;
        for (name, install) in TREES {
            install(&mut scene);
            let traced = Tracer::new(&scene, &config).trace(&rays)?;
            assert_eq!(scanned.len(), traced.len());
            for (index, (linear, tree)) in scanned.iter().zip(&traced).enumerate() {
                assert_eq!(
                    ledger(linear),
                    ledger(tree),
                    "{label}, {name}: ray {index} booked a different ledger\n{linear:?}\n{tree:?}"
                );
                assert_eq!(
                    linear.detector_hits, tree.detector_hits,
                    "{label}, {name}: ray {index} detector hits"
                );
                assert_eq!(
                    linear.interactions, tree.interactions,
                    "{label}, {name}: ray {index} interactions"
                );
                assert_eq!(linear.tir_count, tree.tir_count, "{label}, {name}: ray {index} TIRs");
                assert_eq!(linear.max_depth, tree.max_depth, "{label}, {name}: ray {index} depth");
            }
            // And something did reach a detector: an empty ledger agrees with itself.
            let delivered: f64 = traced.iter().map(|result| result.delivered).sum();
            assert!(delivered > 0.0, "{label}, {name}: nothing reached a detector");
        }
    }
    Ok(())
}

/// The `obvhs` wide tree must answer exactly what the scan and our own tree
/// answer, on every fixture and at every `t_min` — the same gate the hierarchy
/// itself is held to.
///
/// The wide tree is `f32`, eight-wide and compressed, which is why it needs the
/// gate: its boxes are padded, the ray is shifted back along itself past the
/// tree's own parameter floor, and the walk is cut short against a loosened copy
/// of the best hit in hand — three places where a rounding error would show up as
/// a different surface, a different `t`, or a lost tie.
#[cfg(feature = "obvhs")]
#[test]
fn the_wide_tree_answers_exactly_what_the_linear_scan_answers() -> TestResult {
    for t_min in [-5.0, 0.0, T_MIN, 2.0] {
        for (label, mut scene, rays) in fixtures()? {
            let mut scratch = Vec::new();
            scene.use_linear_scan();
            let scanned: Vec<_> = rays
                .iter()
                .map(|ray| scene.nearest(ray, t_min, &mut scratch))
                .collect::<core::result::Result<Vec<_>, _>>()?;
            for (search, install) in [
                ("bvh", force_bvh as fn(&mut Scene)),
                ("obvhs", force_obvhs as fn(&mut Scene)),
                ("obvhs with the span split", force_obvhs_split as fn(&mut Scene)),
            ] {
                install(&mut scene);
                let mut hits = 0;
                for (index, ray) in rays.iter().enumerate() {
                    let found = scene.nearest(ray, t_min, &mut scratch)?;
                    match (&scanned[index], &found) {
                        (None, None) => {}
                        (Some((want_id, want_hit)), Some((got_id, got_hit))) => {
                            assert_eq!(
                                *want_id, *got_id,
                                "{label} at t_min {t_min}: {search} met a different surface on ray {index}"
                            );
                            assert_eq!(
                                want_hit.global.t.to_bits(),
                                got_hit.global.t.to_bits(),
                                "{label} at t_min {t_min}: {search} met surface {want_id} at a different t"
                            );
                            assert_eq!(
                                want_hit, got_hit,
                                "{label} at t_min {t_min}: {search} hit differs on ray {index}"
                            );
                            hits += 1;
                        }
                        (want, got) => panic!(
                            "{label} at t_min {t_min}: {search} disagreed on ray {index}: scan {want:?}, tree {got:?}"
                        ),
                    }
                }
                assert!(
                    hits > rays.len() / 2,
                    "{label} at t_min {t_min}: {search} only hit {hits} of {} rays",
                    rays.len()
                );
            }
        }
    }
    Ok(())
}

/// The ledger of a trace has to be bitwise the same under the wide tree too.
#[cfg(feature = "obvhs")]
#[test]
fn the_ledger_is_bitwise_the_same_under_the_wide_tree() -> TestResult {
    let config = TraceConfig::deterministic();
    for (label, mut scene, rays) in fixtures()? {
        let rays: Vec<Ray> = rays.into_iter().take(400).collect();
        scene.use_linear_scan();
        let scanned = Tracer::new(&scene, &config).trace(&rays)?;
        force_obvhs_split(&mut scene);
        let traced = Tracer::new(&scene, &config).trace(&rays)?;
        assert_eq!(scanned.len(), traced.len());
        for (index, (linear, wide)) in scanned.iter().zip(&traced).enumerate() {
            assert_eq!(
                ledger(linear),
                ledger(wide),
                "{label}: ray {index} booked a different ledger under the wide tree\n{linear:?}\n{wide:?}"
            );
            assert_eq!(
                linear.detector_hits, wide.detector_hits,
                "{label}: ray {index} detector hits"
            );
            assert_eq!(
                linear.interactions, wide.interactions,
                "{label}: ray {index} interactions"
            );
            assert_eq!(linear.tir_count, wide.tir_count, "{label}: ray {index} TIRs");
            assert_eq!(linear.max_depth, wide.max_depth, "{label}: ray {index} depth");
        }
        // And something did reach a detector: an empty ledger agrees with itself.
        let delivered: f64 = traced.iter().map(|result| result.delivered).sum();
        assert!(delivered > 0.0, "{label}: nothing reached a detector");
    }
    Ok(())
}

/// Installs the search called `search` — the scan, our tree, or the wide tree on
/// either of its two recipes.
#[cfg(feature = "obvhs")]
fn install(scene: &mut Scene, search: &str) {
    match search {
        "scan" => {
            scene.use_linear_scan();
        }
        "bvh" => force_bvh(scene),
        "obvhs-wide" => force_obvhs_split(scene),
        _ => force_obvhs(scene),
    }
}

/// A tie is the wide tree's hardest case: the walk prunes against the hit in hand,
/// and a tie sits exactly at that parameter, so a prune a rounding error too eager
/// loses the lower id.
#[cfg(feature = "obvhs")]
#[test]
fn the_wide_tree_keeps_a_tie_for_the_lower_surface_id() -> TestResult {
    let coincident = |z: f64| -> TestResult2<SceneSurface> {
        Ok(SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
                .with_aperture(Aperture::circular(3.0)),
            air(),
            air(),
        ))
    };
    let ray = Ray::new(Vec3::zeros(), Vec3::z(), LAMBDA_NM, 1.0)?;
    let mut scratch = Vec::new();
    // Three coincident surfaces: the answer is the lowest id.
    let mut scene = Scene::new();
    for _ in 0..3 {
        scene.push(coincident(2.0)?);
    }
    for search in ["scan", "bvh", "obvhs", "obvhs-wide"] {
        install(&mut scene, search);
        assert_eq!(scene.nearest_id(&ray, T_MIN, &mut scratch)?, Some(0), "{search}");
    }
    // Two of them behind a nearer one: the near one wins and not the tie.
    let mut scene = Scene::new();
    scene.push(coincident(4.0)?);
    scene.push(coincident(4.0)?);
    scene.push(coincident(1.0)?);
    for search in ["scan", "bvh", "obvhs", "obvhs-wide"] {
        install(&mut scene, search);
        assert_eq!(scene.nearest_id(&ray, T_MIN, &mut scratch)?, Some(2), "{search}");
    }
    Ok(())
}

/// A direction component in the band the wide tree refuses is answered by the
/// reference scan and gives the same answer; an exactly axial ray, which the tree
/// does accept, does too.
#[cfg(feature = "obvhs")]
#[test]
fn the_wide_tree_leaves_a_hairline_direction_to_the_scan() -> TestResult {
    let mut scene = Scene::new();
    scene.push(SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 2.0))?)
            .with_aperture(Aperture::circular(3.0)),
        air(),
        air(),
    ));
    for _ in 0..8 {
        scene.push(SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 20.0))?)
                .with_aperture(Aperture::circular(3.0)),
            air(),
            air(),
        ));
    }
    let mut scratch = Vec::new();
    // Almost axial: the x component is in the band the wide tree refuses.
    let hairline = Ray::new(Vec3::zeros(), Vec3::new(5e-7, 0.0, 1.0), LAMBDA_NM, 1.0)?;
    // And an exactly axial ray, which it accepts: a zero component is not in the
    // band, it is the case the slab test answers exactly.
    let axial = Ray::new(Vec3::new(1e-9, 0.0, 0.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    for ray in [hairline, axial] {
        scene.use_linear_scan();
        let scanned = scene.nearest(&ray, T_MIN, &mut scratch)?;
        force_obvhs(&mut scene);
        let found = scene.nearest(&ray, T_MIN, &mut scratch)?;
        assert_eq!(scanned.as_ref().map(|(id, _)| *id), found.as_ref().map(|(id, _)| *id));
        assert_eq!(
            scanned.map(|(_, hit)| hit.global.t.to_bits()),
            found.map(|(_, hit)| hit.global.t.to_bits())
        );
    }
    Ok(())
}

/// The energy buckets of a result, as the bit patterns they are.
fn ledger(result: &TraceResult) -> [u64; 6] {
    [
        result.input.to_bits(),
        result.delivered.to_bits(),
        result.absorbed.to_bits(),
        result.edge.to_bits(),
        result.cutoff.to_bits(),
        result.escaped.to_bits(),
    ]
}

/// One geometry, named so a failure says which one broke.
struct Shape {
    /// The name used in a failure message.
    name: &'static str,
    /// The shape.
    geometry: Arc<dyn Geometry>,
}

/// Every geometry kind a Taffeta surface can be built from.
fn shapes() -> TestResult2<Vec<Shape>> {
    Ok(vec![
        Shape {
            name: "Conic::plane",
            geometry: Arc::new(Conic::plane()),
        },
        Shape {
            name: "Conic::sphere(50)",
            geometry: Arc::new(Conic::sphere(50.0)?),
        },
        Shape {
            name: "Conic::sphere(-80)",
            geometry: Arc::new(Conic::sphere(-80.0)?),
        },
        Shape {
            name: "Conic::paraboloid",
            geometry: Arc::new(Conic::from_radius(90.0, -1.0)?),
        },
        Shape {
            name: "Asphere",
            geometry: Arc::new(Asphere::from_radius(-120.0, 0.0, vec![2e-5, 1e-8])?.with_odd_terms(vec![1e-5])?),
        },
        Shape {
            name: "Biconic",
            geometry: Arc::new(Biconic::from_radii(60.0, 0.0, 40.0, 0.0)?),
        },
        Shape {
            name: "Toroidal",
            geometry: Arc::new(Toroidal::from_radii(30.0, 80.0, 0.0)?),
        },
        Shape {
            name: "XyPolynomial",
            geometry: Arc::new(XyPolynomial::from_radius(80.0, 0.0, vec![XyTerm::new(1, 1, 1e-3)])?),
        },
        Shape {
            name: "Zernike",
            geometry: Arc::new(Zernike::from_radius(70.0, 0.0, 10.0, vec![(4, 1e-3), (11, 5e-4)])?),
        },
        Shape {
            name: "ForbesQcon",
            geometry: Arc::new(ForbesQcon::from_radius(60.0, 0.0, FORBES_R_MAX, vec![1e-3])?),
        },
        Shape {
            name: "ForbesQbfs",
            geometry: Arc::new(ForbesQbfs::from_radius(60.0, FORBES_R_MAX, vec![1e-3])?),
        },
    ])
}

/// The apertures a surface can be bounded by.
fn apertures() -> Vec<Aperture> {
    vec![
        Aperture::circular(10.0),
        Aperture::rectangular(10.0, 6.0),
        Aperture::elliptical(9.0, 4.0),
        Aperture::annular(3.0, 10.0),
        Aperture::polygon(vec![(-8.0, -5.0), (9.0, -4.0), (7.0, 6.0), (-6.0, 3.0)]),
        Aperture::rectangular(6.0, 4.0).decentered(5.0, -3.0),
    ]
}

#[test]
fn a_box_covers_the_sag_of_every_geometry_kind() -> TestResult {
    let steps = 65;
    let mut checked = 0_usize;
    for shape in shapes()? {
        for aperture in apertures() {
            // A tilted, decentred frame: the box has to survive the rotation.
            let frame = Frame::from_tilts_deg(Vec3::new(1.5, -2.5, 0.75), 12.0, -25.0, 40.0)?;
            let surface = Surface::new(Arc::clone(&shape.geometry), Arc::new(Absorbing))
                .with_frame(frame)
                .with_aperture(aperture.clone());
            let bound = surface_bounds(&SceneSurface::new(surface, air(), air()));
            let Some(box_) = bound.aabb else {
                panic!("{} has no box", shape.name)
            };
            assert_ne!(bound.kind, BoundKind::Unbounded, "{}", shape.name);
            if shape.name.starts_with("Conic::plane") {
                assert_eq!(bound.kind, BoundKind::Flat, "a plane is a thin box");
            } else {
                assert_eq!(bound.kind, BoundKind::Sampled, "{} is curved", shape.name);
            }
            // A far denser sample than the box was built from, restricted to the
            // aperture the surface is actually defined on.
            for iy in 0..steps {
                for ix in 0..steps {
                    let x = -11.0 + 22.0 * f64::from(ix) / f64::from(steps - 1);
                    let y = -11.0 + 22.0 * f64::from(iy) / f64::from(steps - 1);
                    if !aperture.contains(x, y) {
                        continue;
                    }
                    let Some(sag) = shape.geometry.sag(x, y) else { continue };
                    let point = frame.to_global_point(Vec3::new(x, y, sag));
                    assert!(
                        box_.contains(point),
                        "{} under {aperture:?} at ({x:.4}, {y:.4}): {point:?} is outside {box_:?}",
                        shape.name
                    );
                    checked += 1;
                }
            }
            // And the rim, where a curved surface's sag is largest.
            for step in 0..128 {
                let angle = core::f64::consts::TAU * f64::from(step) / 128.0;
                for radius in [0.5, 4.0, 8.0, 10.0] {
                    let x = radius * angle.cos() + aperture.decenter_x_mm;
                    let y = radius * angle.sin() + aperture.decenter_y_mm;
                    if !aperture.contains(x, y) {
                        continue;
                    }
                    let Some(sag) = shape.geometry.sag(x, y) else { continue };
                    let point = frame.to_global_point(Vec3::new(x, y, sag));
                    assert!(
                        box_.contains(point),
                        "{} rim at ({x:.4}, {y:.4}): {point:?} outside {box_:?}",
                        shape.name
                    );
                    checked += 1;
                }
            }
        }
    }
    println!("bounds: {checked} surface points checked");
    assert!(checked > 20_000, "only {checked} points were checked");
    Ok(())
}

#[test]
fn a_surface_with_no_bound_goes_on_the_always_test_list() -> TestResult {
    // No aperture at all: nothing says where it ends.
    let unbounded = SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing)),
        air(),
        air(),
    );
    let bound = surface_bounds(&unbounded);
    assert_eq!(bound.kind, BoundKind::Unbounded);
    assert!(bound.aabb.is_none());

    // A sphere of radius 10 cannot be saged at radius 20: the aperture reaches
    // past the shape's own edge, so no box could be sound.
    let over_reaching = SceneSurface::new(
        Surface::new(Arc::new(Conic::sphere(10.0)?), Arc::new(Absorbing)).with_aperture(Aperture::circular(20.0)),
        air(),
        air(),
    );
    assert_eq!(surface_bounds(&over_reaching).kind, BoundKind::Unbounded);

    // A scene of both plus two detectors: the always-test surface is reported,
    // and the search still finds the bounded ones.
    let mut scene = Scene::new();
    scene.push(unbounded);
    let detector = scene.push(SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::circular(2.0)),
        air(),
        air(),
    ));
    scene.push(SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 9.0))?)
            .with_aperture(Aperture::circular(2.0)),
        air(),
        air(),
    ));
    let tree = Bvh::with_min_surfaces(scene.surfaces(), 0);
    assert_eq!(tree.always_tested(), [0]);
    assert!(tree.node_count() > 0);
    scene.set_broad_phase(Box::new(tree));
    let ray = Ray::new(Vec3::zeros(), Vec3::z(), LAMBDA_NM, 1.0)?;
    let mut scratch = Vec::new();
    assert_eq!(scene.nearest_id(&ray, T_MIN, &mut scratch)?, Some(detector));
    Ok(())
}

#[test]
fn a_rim_that_spans_the_scene_is_tested_outside_the_tree() -> TestResult {
    // A rim's box is the whole side of the plate: on a 90 mm cascade it encloses
    // every mirror, so a tree that held it could prune nothing above it and every
    // query would walk that whole arm. It is kept out of the tree instead, and
    // tested on its own after the walk.
    let open = cascade_scene(20)?;
    let rimmed = rimmed_cascade_scene(20)?;
    assert_eq!(rimmed.len(), open.len() + 4, "the rim is four walls");

    let spanned = Bvh::with_min_surfaces(rimmed.surfaces(), 0);
    let plain = Bvh::with_min_surfaces(open.surfaces(), 0);
    assert!(spanned.is_built() && plain.is_built());
    // The rim is what the rule is for: every wall spans the whole cascade and is
    // outside the tree. The plate's own faces and the eye span most of the plate
    // too, so they leave with it — a handful of surfaces, not the scene.
    let wide = spanned.wide_tested();
    for wall in [22_usize, 23, 24, 25] {
        assert!(wide.contains(&wall), "wall {wall} is outside the tree: {wide:?}");
        assert_eq!(
            rimmed.surface(wall).map(|surface| surface.role),
            Some(SurfaceRole::Edge),
            "surface {wall} is a wall"
        );
    }
    assert!(
        wide.len() < rimmed.len() / 2,
        "{} surfaces outside the tree",
        wide.len()
    );
    // The tree itself is the one the open cascade builds: the rim costs it no
    // node, which is what keeps the walls off the cost of a query.
    assert_eq!(spanned.node_count(), plain.node_count());
    assert_eq!(
        plain.wide_tested(),
        [0, 1, 22],
        "the open cascade spans with its faces and eye"
    );

    // A compact rim does not span its scene, so nothing leaves the tree: the
    // seven-surface plate keeps the hierarchy it was measured with.
    let (plate, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    let compact = Bvh::with_min_surfaces(plate.scene.surfaces(), 0);
    assert!(compact.wide_tested().is_empty(), "{:?}", compact.wide_tested());

    // And a wall that is only reachable through the wide list is still found:
    // a probe 0.1 mm from the +x wall of the cascade, aimed at it.
    let mut scene = rimmed;
    scene.set_broad_phase(Box::new(spanned));
    let mut scratch = Vec::new();
    let wall = scene
        .surfaces()
        .iter()
        .position(|surface| {
            surface.role == SurfaceRole::Edge && (surface.surface.frame.axis() - Vec3::x()).norm() < 1e-12
        })
        .ok_or("the cascade has a +x wall")?;
    let thickness = 4.0 * 20.0 + 10.0;
    // The plate is 20 mm half-width, so its +x wall is at x = 20.
    let probe = Ray::new(Vec3::new(20.0 - 0.1, 0.0, thickness / 2.0), Vec3::x(), LAMBDA_NM, 1.0)?;
    let found = scene
        .nearest(&probe, T_MIN, &mut scratch)?
        .map(|(id, hit)| (id, hit.global.t));
    let (id, t) = found.ok_or("the probe meets the wall")?;
    assert_eq!(id, wall);
    assert!((t - 0.1).abs() < 1e-9, "the wall is 0.1 mm away: t = {t}");
    Ok(())
}

#[test]
fn the_thin_box_of_a_plane_keeps_a_ray_running_along_it() -> TestResult {
    // A ray lying exactly in the plane of the surface never meets it, and one a
    // hair off it does; the slab test has to tell those apart without dividing
    // by a zero direction component.
    let mut scene = Scene::new();
    for z in [3.0, 6.0] {
        scene.push(SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
                .with_aperture(Aperture::rectangular(5.0, 5.0)),
            air(),
            air(),
        ));
    }
    let mut scratch = Vec::new();
    scene.use_linear_scan();
    let grazing = Ray::new(Vec3::new(-4.0, 0.0, 3.0), Vec3::x(), LAMBDA_NM, 1.0)?;
    let scanned = scene.nearest(&grazing, T_MIN, &mut scratch)?;
    force_bvh(&mut scene);
    assert_eq!(scene.nearest(&grazing, T_MIN, &mut scratch)?, scanned);
    // A ray parallel to the plane but off it misses both ways.
    let off = Ray::new(Vec3::new(-4.0, 0.0, 3.5), Vec3::x(), LAMBDA_NM, 1.0)?;
    assert!(scene.nearest(&off, T_MIN, &mut scratch)?.is_none());
    // And one crossing the thin box is still found.
    let crossing = Ray::new(Vec3::new(0.0, 0.0, 0.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let (id, hit) = scene
        .nearest(&crossing, T_MIN, &mut scratch)?
        .ok_or("the crossing ray missed")?;
    assert_eq!(id, 0);
    assert!((hit.global.t - 3.0).abs() < 1e-12);
    Ok(())
}

#[test]
fn a_tie_goes_to_the_lower_surface_id_whichever_search_finds_it() -> TestResult {
    // Coincident surfaces with the same aperture: the answer is the lowest id,
    // however the search orders its candidates.
    let coincident = |z: f64| -> TestResult2<SceneSurface> {
        Ok(SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
                .with_aperture(Aperture::circular(3.0)),
            air(),
            air(),
        ))
    };
    let mut scene = Scene::new();
    for _ in 0..3 {
        scene.push(coincident(2.0)?);
    }
    let ray = Ray::new(Vec3::zeros(), Vec3::z(), LAMBDA_NM, 1.0)?;
    let mut scratch = Vec::new();
    scene.use_linear_scan();
    assert_eq!(scene.nearest_id(&ray, T_MIN, &mut scratch)?, Some(0));
    for (tree, install) in TREES {
        install(&mut scene);
        assert_eq!(scene.nearest_id(&ray, T_MIN, &mut scratch)?, Some(0), "{tree}");
    }

    // Two of them, at a different z, and a nearer one in front: the front one
    // wins and not the tie.
    let mut scene = Scene::new();
    scene.push(coincident(4.0)?);
    scene.push(coincident(4.0)?);
    scene.push(coincident(1.0)?);
    scene.use_linear_scan();
    assert_eq!(scene.nearest_id(&ray, T_MIN, &mut scratch)?, Some(2));
    for (tree, install) in TREES {
        install(&mut scene);
        assert_eq!(scene.nearest_id(&ray, T_MIN, &mut scratch)?, Some(2), "{tree}");
    }
    Ok(())
}

#[test]
fn a_small_scene_keeps_the_linear_scan_and_a_big_one_builds_the_tree() -> TestResult {
    // Two faces and nothing else: below the crossover, so the scan answers and no
    // tree is built.
    let slab = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(10.0, 5.0)?
        .walls(EdgeWalls::open())
        .build()?;
    assert_eq!(slab.scene.len(), 2);
    let small = Bvh::new(slab.scene.surfaces());
    assert!(!small.is_built());
    assert_eq!(small.node_count(), 0);
    // Forcing one on indexes both boxes: one node, the leaf they share.
    let forced = Bvh::with_min_surfaces(slab.scene.surfaces(), 0);
    assert!(forced.is_built());
    assert_eq!(forced.node_count(), 1);
    assert!(forced.always_tested().is_empty());
    // At the crossover and above it a scene is indexed without being asked.
    let (plate, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    assert!(plate.scene.len() >= DEFAULT_MIN_SURFACES);
    let plate_tree = Bvh::new(plate.scene.surfaces());
    assert!(plate_tree.is_built(), "{} surfaces", plate.scene.len());
    assert_eq!(Bvh::new(slab.scene.surfaces()).node_count(), 0);
    // A bigger one too, and with more than a leaf's worth of nodes.
    let cascade = cascade_scene(10)?;
    let large = Bvh::new(cascade.surfaces());
    assert!(large.is_built(), "{} surfaces", cascade.len());
    assert!(large.node_count() >= 3);
    // A scene toggles between the two searches without changing its surfaces.
    let mut scene = cascade;
    let count = scene.len();
    scene.build_bvh();
    assert_eq!(scene.len(), count);
    scene.use_linear_scan();
    assert_eq!(scene.len(), count);
    Ok(())
}

#[test]
fn the_hierarchy_narrows_the_candidates_of_a_cascade() -> TestResult {
    // What a broad phase is for: the candidate list of a 43-surface cascade has
    // to be a fraction of the scene, or the search has gained nothing.
    let mut scene = cascade_scene(40)?;
    assert!(scene_box(&scene).is_some(), "the cascade is bounded");
    let rays = random_rays(77, 200, &scene);
    let mut scratch = Vec::new();
    scene.use_linear_scan();
    scene.broad_phase().candidates(scene.len(), &rays[0], &mut scratch);
    assert_eq!(scratch.len(), scene.len(), "the scan offers every surface");
    scene.build_bvh();
    let mut total = 0_usize;
    for ray in &rays {
        scene.broad_phase().candidates(scene.len(), ray, &mut scratch);
        total += scratch.len();
    }
    let mean = total as f64 / rays.len() as f64;
    println!(
        "candidates: {} surfaces, mean {mean:.1} per ray ({} rays)",
        scene.len(),
        rays.len()
    );
    assert!(
        mean < 0.75 * scene.len() as f64,
        "mean {mean} of {} surfaces",
        scene.len()
    );
    Ok(())
}

#[test]
fn the_hierarchy_is_the_default_above_the_threshold() -> TestResult {
    // No call needed: a scene large enough gets the tree at its first query,
    // and a small one keeps the scan.
    let cascade = cascade_scene(10)?;
    assert!(cascade.len() >= DEFAULT_MIN_SURFACES);
    assert_eq!(cascade.broad_phase().name(), "wide bvh");
    // The crossover is six surfaces: the three-surface fixtures keep the scan,
    // which is where they were measured, and a seven-surface one is indexed.
    let (plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    assert!(
        plate.scene.len() < DEFAULT_MIN_SURFACES,
        "{} surfaces",
        plate.scene.len()
    );
    assert_eq!(plate.scene.broad_phase().name(), "linear scan");
    let (rimmed, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    assert!(rimmed.scene.len() >= DEFAULT_MIN_SURFACES);
    assert_eq!(rimmed.scene.broad_phase().name(), "wide bvh");
    let slab = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(10.0, 5.0)?
        .walls(EdgeWalls::open())
        .build()?;
    assert!(slab.scene.len() < DEFAULT_MIN_SURFACES);
    assert_eq!(slab.scene.broad_phase().name(), "linear scan");
    Ok(())
}

#[test]
fn a_surface_pushed_after_the_build_is_indexed_by_a_rebuilt_tree() -> TestResult {
    // The hierarchy indexes the ids it saw; a surface added afterwards must be
    // found, so `push` drops the tree and the next query builds a new one over
    // the grown scene, rather than answer for a scene it no longer describes.
    let mut scene = cascade_scene(10)?;
    let built = scene.len();
    scene.build_bvh();
    assert_eq!(scene.broad_phase().name(), "wide bvh");
    let detector = scene.push(SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 60.0))?)
            .with_aperture(Aperture::rectangular(4.0, 4.0)),
        air(),
        air(),
    ));
    assert_eq!(detector, built);
    assert_eq!(scene.broad_phase().name(), "wide bvh", "rebuilt, not dropped");
    let mut scratch = Vec::new();
    let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let (id, _) = scene.nearest(&ray, T_MIN, &mut scratch)?.ok_or("the ray met nothing")?;
    assert!(id < built, "the first surface the ray meets is part of the cascade");
    // The rebuilt tree offers the new surface to a ray that can reach it.
    let rays = random_rays(5, 200, &scene);
    let mut offered = false;
    for ray in &rays {
        scene.broad_phase().candidates(scene.len(), ray, &mut scratch);
        offered |= scratch.contains(&detector);
    }
    assert!(offered, "no ray was offered the pushed detector");
    // And it answers what the scan answers, ray for ray.
    let tree: Vec<_> = rays
        .iter()
        .map(|r| scene.nearest_id(r, T_MIN, &mut scratch))
        .collect::<Result<_, _>>()?;
    scene.use_linear_scan();
    let scan: Vec<_> = rays
        .iter()
        .map(|r| scene.nearest_id(r, T_MIN, &mut scratch))
        .collect::<Result<_, _>>()?;
    assert_eq!(tree, scan);
    Ok(())
}

#[test]
fn a_box_test_is_exact_at_its_own_faces() -> TestResult {
    let box_ =
        Aabb::from_points([Vec3::new(-1.0, -2.0, -3.0), Vec3::new(1.0, 2.0, 3.0)]).ok_or("a box needs points")?;
    assert!(box_.contains(Vec3::new(1.0, 2.0, 3.0)));
    assert!(!box_.contains(Vec3::new(1.0, 2.0, 3.001)));
    assert_eq!(box_.center(), Vec3::zeros());
    assert_eq!(box_.extent(), Vec3::new(2.0, 4.0, 6.0));
    assert!(!box_.is_empty());
    assert!(Aabb::from_points([]).is_none());
    assert!(Aabb::from_points([Vec3::new(f64::NAN, 0.0, 0.0)]).is_none());

    // A ray finding the box, one running along a face, one outside it.
    let through = Ray::new(Vec3::new(0.0, 0.0, -10.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let along = Ray::new(Vec3::new(0.0, 0.0, 3.0), Vec3::x(), LAMBDA_NM, 1.0)?;
    let outside = Ray::new(Vec3::new(5.0, 0.0, 0.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let entry = box_.ray_entry(&through, 0.0).ok_or("the ray meets the box")?;
    assert!((entry - 7.0).abs() < 1e-12, "entry {entry}");
    // Nothing of the box is at or beyond t = 100.
    assert!(box_.ray_entry(&through, 100.0).is_none());
    // A ray running along the top face is inside the box, not outside it: a
    // zero direction component constrains nothing when the origin is in the
    // slab. The box is entered before `t_min`, so the entry reports `t_min`.
    let entry = box_
        .ray_entry(&along, 0.0)
        .ok_or("a ray along a face is still in the box")?;
    assert!((entry - 0.0).abs() < 1e-12, "entry {entry}");
    // The same ray one millimetre up misses.
    let above = Ray::new(Vec3::new(0.0, 0.0, 4.0), Vec3::x(), LAMBDA_NM, 1.0)?;
    assert!(box_.ray_entry(&above, 0.0).is_none());
    assert!(box_.ray_entry(&outside, 0.0).is_none());
    Ok(())
}

/// Best of five of a ray batch through one scene, in seconds, with the
/// interactions it took.
fn best_of_five(scene: &Scene, rays: &[Ray], config: &TraceConfig) -> TestResult2<(f64, u64)> {
    let tracer = Tracer::new(scene, config);
    let warm = tracer.trace(rays)?;
    let interactions: u64 = warm.iter().map(|result| u64::from(result.interactions)).sum();
    let mut best = f64::INFINITY;
    for _ in 0..5 {
        let start = Instant::now();
        let _ = tracer.trace(rays)?;
        best = best.min(start.elapsed().as_secs_f64());
    }
    Ok((best, interactions))
}

/// The linear scan against both trees on one scene and one batch: prints a row.
///
/// The searches are *interleaved* rather than run one after the other, and each
/// keeps its own best, because this machine is shared: a run that drifts for a
/// moment would otherwise be charged to whichever search happened to be running.
fn ab_row(label: &str, scene: &mut Scene, rays: &[Ray]) -> TestResult {
    // One thread gets an eighth of the rays, to take about as long.
    let rays = if rayon::current_num_threads() == 1 {
        &rays[..rays.len() / 8]
    } else {
        rays
    };
    let config = TraceConfig::deterministic();
    let searches: [Install; 3] = [
        |scene| {
            scene.use_linear_scan();
        },
        force_bvh,
        force_wide::<4>,
    ];
    let mut best = [f64::INFINITY; 3];
    let mut hits = None;
    for round in 0..6 {
        for turn in 0..searches.len() {
            let at = (round + turn) % searches.len();
            searches[at](scene);
            let (time, seen) = best_of_five(scene, rays, &config)?;
            assert_eq!(
                *hits.get_or_insert(seen),
                seen,
                "{label}: the searches did different work"
            );
            best[at] = best[at].min(time);
        }
    }
    let [scan, bvh, wide] = best.map(|time| rays.len() as f64 / time);
    println!(
        "{label:<26} {:>2} surf {:>6} rays: scan {scan:>10.0} rays/s, bvh/scan {:>5.2}x, wide/scan {:>5.2}x, wide/bvh {:>5.2}x",
        scene.len(),
        rays.len(),
        bvh / scan,
        wide / scan,
        wide / bvh,
    );
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn throughput_of_the_fixtures_linear_against_the_hierarchy() -> TestResult {
    // 1. The expansion fixture, as `tests/pupil_expansion.rs` measures it.
    let (mut plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(0.2, 0.2, 5, 5)?)?;
    let photo = source.rays()?;
    let rays: Vec<Ray> = (0..2000).flat_map(|_| photo.iter().map(|ray| ray.ray)).collect();
    ab_row("expansion (3)", &mut plate.scene, &rays)?;

    // 2. The same plate with its absorbing rim: seven surfaces.
    let (mut rimmed, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    ab_row("rimmed plate (7)", &mut rimmed.scene, &rays)?;

    // 3. A 40-mirror cascade: 42 surfaces, and the beam meets every mirror.
    let mut cascade = cascade_scene(40)?;
    let cascade_rays = cascade_rays(21, 2000, 1.8, 7.0)?;
    ab_row("40-mirror cascade (42)", &mut cascade, &cascade_rays)?;

    // 4. The uncoated slab of `tests/fresnel_slab.rs`: two surfaces.
    let mut slab = SlabBuilder::new(n_glass(1.5), air(), 1.0)?
        .size(20.0, 20.0)?
        .walls(EdgeWalls::open())
        .build()?;
    let n = 20_000_usize;
    let mut fresnel = Vec::with_capacity(n);
    for i in 0..n {
        let theta = (5.0 + 30.0 * (i as f64) / (n as f64)).to_radians();
        let phi = (i as f64) * 2.399_963;
        fresnel.push(Ray::new(
            Vec3::new(0.0, 0.0, 0.5),
            Vec3::new(theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos()),
            LAMBDA_NM,
            1.0,
        )?);
    }
    ab_row("fresnel slab (2)", &mut slab.scene, &fresnel)?;

    // 5. The two curved faces the boxes are loosest on, and the light pipe: the
    //    small scenes the threshold has to be safe for.
    let lens_rays = random_rays(19, 4000, &lens_scene()?);
    ab_row("spherical lens (3)", &mut lens_scene()?, &lens_rays)?;
    let (mut pipe, _) = pipe_with_detector()?;
    let pipe_rays = random_rays(20, 4000, &pipe.scene);
    ab_row("light pipe (3)", &mut pipe.scene, &pipe_rays)?;
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn crossover_between_the_scan_and_the_hierarchy() -> TestResult {
    // Three to sixty-three surfaces, every second size from three to thirteen so
    // the crossover can be read off directly, plus the real fixtures the
    // threshold has to serve: the expansion plate (three surfaces) and the same
    // plate with its rim (seven).
    let (mut plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(0.2, 0.2, 5, 5)?)?;
    let photo = source.rays()?;
    let rays: Vec<Ray> = (0..2000).flat_map(|_| photo.iter().map(|ray| ray.ray)).collect();
    ab_row("expansion (3)", &mut plate.scene, &rays)?;
    let (mut rimmed, _) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    ab_row("rimmed plate (7)", &mut rimmed.scene, &rays)?;

    for mirrors in [0_usize, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 18, 22, 30, 40, 60] {
        let mut cascade = cascade_scene(mirrors)?;
        let rays = cascade_rays(31 + mirrors as u64, 4000, 1.8, 7.0)?;
        ab_row(&format!("cascade ({mirrors} mirrors)"), &mut cascade, &rays)?;
    }
    Ok(())
}

/// The search as it was written before the seam moved: a static loop in
/// `Scene::nearest` with no trait object in the way.
fn inline_scan(scene: &Scene, ray: &Ray, t_min: f64) -> Option<(usize, taffeta_core::SurfaceHit)> {
    let mut best: Option<(usize, taffeta_core::SurfaceHit)> = None;
    for (id, scene_surface) in scene.surfaces().iter().enumerate() {
        let hit = scene_surface.surface.intersect(ray, t_min).ok()??;
        if hit.vignetted || hit.global.t < t_min {
            continue;
        }
        if best.as_ref().is_none_or(|(_, other)| hit.global.t < other.global.t) {
            best = Some((id, hit));
        }
    }
    best
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn cost_of_the_seam_against_the_old_inline_loop() -> TestResult {
    // The linear scan now reaches the surfaces through `Box<dyn BroadPhase>`, so
    // the loop can no longer be inlined into the tracer. On a bare query loop
    // that costs about a quarter; end to end it is inside the run-to-run spread,
    // because the interaction and the branch bookkeeping dominate — removing the
    // indirection by hand gave 1.91 Mrays/s against 1.94 Mrays/s on
    // `throughput_of_the_expansion_fixture`, i.e. no measurable difference.
    let (mut plate, _) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    plate.scene.use_linear_scan();
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(0.2, 0.2, 5, 5)?)?;
    let photo = source.rays()?;
    let rays: Vec<Ray> = (0..2000).flat_map(|_| photo.iter().map(|ray| ray.ray)).collect();
    let mut scratch = Vec::new();
    let mut seam_best = f64::INFINITY;
    let mut inline_best = f64::INFINITY;
    let mut answers = 0_usize;
    for _ in 0..5 {
        let start = Instant::now();
        let mut found = 0_usize;
        for ray in &rays {
            if plate.scene.nearest(ray, T_MIN, &mut scratch)?.is_some() {
                found += 1;
            }
        }
        seam_best = seam_best.min(start.elapsed().as_secs_f64());
        let start = Instant::now();
        let mut checked = 0_usize;
        for ray in &rays {
            if inline_scan(&plate.scene, ray, T_MIN).is_some() {
                checked += 1;
            }
        }
        inline_best = inline_best.min(start.elapsed().as_secs_f64());
        assert_eq!(found, checked);
        answers += found;
    }
    assert!(answers > 0);
    let count = rays.len() as f64;
    println!(
        "seam: {:>10.0} queries/s, inline loop {:>10.0} queries/s, {:>6.2}x",
        count / seam_best,
        count / inline_best,
        seam_best / inline_best
    );
    // A bare query is where the indirection shows; it must not be much worse.
    assert!(seam_best < 2.0 * inline_best, "the seam lost more than half the loop");
    Ok(())
}
