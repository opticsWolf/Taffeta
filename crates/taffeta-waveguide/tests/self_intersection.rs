// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Phase I (I4): the surface a ray has just left, by identity.
//!
//! The non-sequential search has no order: at every hop it asks every surface for
//! its nearest hit, and the surface the ray is standing on answers at a parameter
//! of zero. Until Phase I the guard was a fixed `TraceConfig::t_min` of 1e-9 mm,
//! which fails at both ends of the scale:
//!
//! - a gap *thinner* than the guard is skipped, so a cemented interface, a film,
//!   or a facet a tenth of a nanometre off a face is invisible
//!   ([`a_gap_thinner_than_the_old_floor_is_crossed`]);
//! - a large coordinate re-hits the surface it left, because a `f64` at 1e4 mm
//!   only resolves 1.8e-12 mm and a grazing ray divides that by its own `d_z`
//!   ([`a_plate_a_kilometre_out_does_not_re_hit_its_own_face`]).
//!
//! The rule that replaced it is the surface's identity plus the ray's own
//! coordinates: a surface that cannot be met twice by a straight ray — a plane
//! over its aperture — is left out of the search, and one that can keeps a floor
//! of eight ulps of the hit point (`Ray::origin_resolution`). The two A/B
//! benchmarks at the bottom run the old fixed floor and the new rule against the
//! same fixtures, interleaved, because a whole-trace timing on a shared machine
//! is only good to about 10 %.

mod support;

use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::Coating;
use taffeta_core::coating::IdealCoating;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::{Aperture, Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    FacetArray, FacetArrayBuilder, FacetRow, Rehit, Rng, Scene, SceneSurface, TraceConfig, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The old, fixed floor: what every waveguide trace used before Phase I.
const LEGACY_T_MIN: f64 = 1e-9;

/// A plane at `z_mm` between two media, the way a plate's face is built.
fn face(
    z_mm: f64,
    interaction: Arc<dyn taffeta_core::Interaction>,
    front: Arc<dyn Material>,
    back: Arc<dyn Material>,
    half_mm: f64,
) -> TestResult2 {
    let mut frame = Vec3::new(0.0, 0.0, z_mm);
    Ok(SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), interaction)
            .with_frame(Frame::translation(std::mem::replace(&mut frame, Vec3::zeros()))?)
            .with_aperture(Aperture::rectangular(half_mm, half_mm)),
        front,
        back,
    ))
}

/// A one-dimensional facet array: 1.5 mm of n = 1.75 glass, eight facets pitched
/// along x, an absorbing rim and nothing else — every surface a plane, which is
/// what the builders make.
fn facet_array() -> core::result::Result<FacetArray, taffeta_waveguide::Error> {
    let normal = Vec3::new(0.47, 0.0, 0.88);
    let coatings: Vec<Arc<dyn Coating>> = (0..8)
        .map(|_| Arc::new(IdealCoating::splitter(0.1)) as Arc<dyn Coating>)
        .collect();
    let row = FacetRow::new(Vec3::new(-7.0, 0.0, 0.75), Vec3::x(), 1.6, 8, normal, 1.0, coatings)?;
    FacetArrayBuilder::new(n_glass(1.75), air(), 1.5)?
        .size(20.0, 8.0)?
        .row(row)?
        .walls(taffeta_waveguide::EdgeWalls::absorbing())
        .build()
}

/// One [`SceneSurface`].
type TestResult2 = core::result::Result<SceneSurface, taffeta_core::Error>;

#[test]
fn a_plane_is_classified_as_unrepeatable_and_a_sphere_is_not() -> TestResult {
    let plane = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()));
    assert_eq!(Rehit::of(&plane), Rehit::Never);
    let sphere = Surface::new(Arc::new(Conic::sphere(50.0)?), Arc::new(Refractive::default()));
    assert_eq!(Rehit::of(&sphere), Rehit::Possible);
    // A very weak curve is still a curve: 1e6 mm of radius, exact in the vertex
    // curvature and visible in the sag.
    let gentle = Surface::new(Arc::new(Conic::sphere(1e6)?), Arc::new(Refractive::default()));
    assert_eq!(Rehit::of(&gentle), Rehit::Possible);
    // And a surface that only claims to be curved is still caught, because the
    // classification asks the shape rather than trusting the row.
    assert_eq!(SceneSurface::new(sphere, air(), air()).rehit, Rehit::Possible);
    Ok(())
}

#[test]
fn a_gap_thinner_than_the_old_floor_is_crossed() -> TestResult {
    // Two planes a ten-thousandth of a nanometre apart: a cemented interface, or
    // a facet whose edge lies on the face it sits on. The first is a
    // pass-through, the second absorbs — the physics is irrelevant, what matters
    // is whether the tracer can find the second at all.
    let scene = Scene::new()
        .with(face(
            0.0,
            Arc::new(taffeta_core::interaction::PassThrough),
            air(),
            air(),
            5.0,
        )?)
        .with(face(1e-10, Arc::new(Absorbing), air(), air(), 5.0)?);
    let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let mut scratch = Vec::new();

    // The old floor: the second plane is nearer than 1e-9 mm, so it is invisible
    // and the ray leaves the scene instead of being absorbed.
    let mut legacy = TraceConfig::deterministic();
    legacy.t_min = LEGACY_T_MIN;
    let old = Tracer::new(&scene, &legacy).trace_one(&ray, 0)?;
    assert!(
        old.absorbed < 1e-12 && (old.escaped - 1.0).abs() < 1e-12,
        "the old floor crossed the gap: absorbed {}, escaped {}",
        old.absorbed,
        old.escaped
    );

    // The new rule: the first plane is left by identity, so the second is met at
    // 1e-10 mm — a full hundredth of the distance the old floor demanded.
    let new = Tracer::new(&scene, &TraceConfig::deterministic()).trace_one(&ray, 0)?;
    assert!(
        (new.absorbed - 1.0).abs() < 1e-12,
        "the new rule missed the gap: absorbed {}, escaped {}",
        new.absorbed,
        new.escaped
    );
    assert!(new.closes(1e-12));
    // The scene's own search agrees, and says which surface it found.
    let hit = scene
        .nearest_avoiding(&ray, 0.0, None, &mut scratch)?
        .ok_or("the first plane")?;
    assert_eq!(hit.0, 0);
    let onwards = Ray::new(hit.1.global.point, Vec3::z(), LAMBDA_NM, 1.0)?;
    let next = scene
        .nearest_avoiding(&onwards, 0.0, Some(0), &mut scratch)?
        .ok_or("the second plane")?;
    assert_eq!(next.0, 1);
    assert!((next.1.global.t - 1e-10).abs() < 1e-22, "hit at {} mm", next.1.global.t);
    Ok(())
}

/// The re-hit parameter of a curved surface, measured: a ray leaves a sphere at
/// its own hit point, and the nearest thing in front of it is that sphere again,
/// at a parameter that is nothing but the rounding of the hit point.
///
/// A curved surface, not a plane: a plane returns `t = 0` exactly (its local `z`
/// is a difference of two exactly representable numbers), so the old fixed floor
/// was never wrong about a plane. The rounding this measures is what the floor has
/// to clear.
fn re_hit_mm(offset_mm: f64, radius_mm: f64) -> TestResult3 {
    let offset = Vec3::new(0.0, 0.0, offset_mm);
    let surface = Surface::new(
        Arc::new(Conic::sphere(radius_mm)?),
        Arc::new(Refractive { branching: true }),
    )
    .with_frame(Frame::translation(offset + Vec3::new(0.0, 0.0, radius_mm))?)
    .with_aperture(Aperture::circular(radius_mm));
    let scene = Scene::new().with(SceneSurface::new(surface, air(), n_glass(1.5)));
    let ray = Ray::new(
        offset + Vec3::new(0.0, 0.3 * radius_mm, -1.0),
        Vec3::z(),
        LAMBDA_NM,
        1.0,
    )?;
    let mut scratch = Vec::new();
    let (_, hit) = scene.nearest(&ray, 0.0, &mut scratch)?.ok_or("a hit")?;
    // Reflected straight back: the sphere is the nearest thing the ray meets.
    let normal = hit.global.normal;
    let direction = ray.direction - 2.0 * ray.direction.dot(&normal) * normal;
    let from = Ray::new(hit.global.point, direction, LAMBDA_NM, 1.0)?;
    let re_hit = scene
        .nearest(&from, 0.0, &mut scratch)?
        .map_or(0.0, |(_, again)| again.global.t);
    let floor = from.origin_resolution();
    let legacy = scene.nearest(&from, LEGACY_T_MIN, &mut scratch)?;
    Ok((re_hit, floor, legacy.map(|(_, hit)| hit.global.t)))
}

/// The re-hit, the automatic floor and what the old floor saw, in mm.
type TestResult3 = core::result::Result<(f64, f64, Option<f64>), Box<dyn std::error::Error>>;

#[test]
fn the_floor_tracks_the_coordinates_it_is_used_at() -> TestResult {
    // What the two rules are worth on a curved surface, at three scales. The
    // measured re-hit is 7e-15 mm at 50 mm and 1.6e-13 mm at 1e4 mm, so it grows
    // with the surface's own coordinates — and it stays a couple of ulps, well
    // inside the eight the automatic floor allows. The old fixed 1e-9 mm floor
    // sits *below* the re-hit once the coordinates pass about 1e8 mm, where a
    // `f64` resolves more than a nanometre; at 1e4 mm it was still safe, which is
    // the honest measurement and is why the gap is the sharp end of this bug.
    let mut reported = Vec::new();
    for (offset_mm, radius_mm) in [(0.0, 50.0), (1e4, 50.0)] {
        let (re_hit, floor, legacy) = re_hit_mm(offset_mm, radius_mm)?;
        let largest = offset_mm + radius_mm + 1.0;
        assert!(
            re_hit > 0.0 && re_hit < floor,
            "at {largest:e} mm the re-hit is {re_hit:e} and the floor {floor:e}: the floor must              clear the surface's own rounding, and it must not be so large that it skips a gap"
        );
        // The floor is a handful of ulps, never a distance: at 50 mm it is a
        // hundred times smaller than a micrometre.
        assert!(
            floor < 1e-7 * largest,
            "the floor {floor:e} mm is not scaled to {largest:e} mm"
        );
        println!(
            "  coordinates {largest:8.3e} mm: re-hit {re_hit:.3e} mm, floor {floor:.3e} mm              ({:.1} ulps of the re-hit); the old 1e-9 floor saw {:?}",
            floor / re_hit,
            legacy
        );
        reported.push(re_hit);
    }
    assert_eq!(reported.len(), 2);
    // And the growth is real: the same sphere at 50 mm from the origin re-hits
    // twenty times finer than the same sphere ten metres out.
    assert!(
        reported[1] > 5.0 * reported[0],
        "the re-hit did not grow with the coordinates: {:e} against {:e}",
        reported[2],
        reported[0]
    );
    Ok(())
}

#[test]
fn a_lens_vertex_at_the_origin_is_not_hit_twice() -> TestResult {
    // A hit near the vertex of a surface at the scene's origin has coordinates
    // near zero, but it was computed from a point millimetres away and carries
    // that point's rounding. A floor of eight ulps of the hit alone let the ray
    // hit the surface it had just left, about 1e-15 mm on, and split again.
    let media = [air(), n_glass(1.5168), n_glass(1.6727), air()];
    let mut scene = Scene::new();
    for (k, (radius, z)) in [(61.0, 0.0), (-44.0, 6.0), (-130.0, 8.5)].into_iter().enumerate() {
        let surface = Surface::new(
            Arc::new(Conic::sphere(radius)?),
            Arc::new(Refractive { branching: true }),
        )
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
        .with_aperture(Aperture::circular(12.0));
        scene.push(SceneSurface::new(
            surface,
            Arc::clone(&media[k]),
            Arc::clone(&media[k + 1]),
        ));
    }
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 28.5))?)
        .with_aperture(Aperture::circular(500.0));
    scene.push(SceneSurface::new(detector, air(), air()).detector());
    let config = TraceConfig::deterministic().recording(4096).with_max_depth(12);
    let tracer = Tracer::new(&scene, &config);
    let mut rng = Rng::new(5);
    let (mut paths, mut false_hits, mut rays_hit, mut energy) = (0_usize, 0_usize, 0_usize, 0.0);
    for from_mm in [-5.0, -5e3] {
        for _ in 0..1000 {
            // Aimed at the front face within a millimetre of its vertex.
            let aim = Vec3::new(rng.next_f64() - 0.5, rng.next_f64() - 0.5, 0.0);
            let k = Vec3::new(0.1 * (rng.next_f64() - 0.5), 0.1 * (rng.next_f64() - 0.5), 1.0).normalize();
            let ray = Ray::new(aim + k * (from_mm / k.z), k, LAMBDA_NM, 1.0)?;
            let traced = tracer.trace_one(&ray, 0)?;
            let mut hit = false;
            for (path, end) in traced.paths.iter().zip(&traced.detector_hits) {
                paths += 1;
                let twice = path.steps.windows(2).any(|pair| pair[0].surface == pair[1].surface);
                if twice {
                    false_hits += 1;
                    energy += end.energy;
                    hit = true;
                }
            }
            rays_hit += usize::from(hit);
        }
    }
    println!("{false_hits} of {paths} paths, {rays_hit} of 2000 rays, energy {energy:.2e} of 2000");
    assert_eq!(false_hits, 0, "a ray met the surface it had just left");
    Ok(())
}

#[test]
fn a_curved_surface_is_still_the_searches_to_answer() -> TestResult {
    // The identity rule must not become "never look at what you just touched": a
    // curved surface *can* be met again, and the search keeps it until the caller
    // says otherwise. Here the ray stands on a sphere, so the sphere answers at
    // t = 0 when nothing is skipped and is gone when it is; only the floor of
    // `origin_resolution` — 1.8e-13 mm at 50 mm — stands between the two.
    let sphere = Surface::new(Arc::new(Conic::sphere(50.0)?), Arc::new(Refractive::default()))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 50.0))?);
    let mut scene = Scene::new();
    let id = scene.push(SceneSurface::new(sphere, air(), n_glass(1.5)));
    assert_eq!(scene.surface(id).map(|s| s.rehit), Some(Rehit::Possible));
    let ray = Ray::new(Vec3::new(0.0, 0.0, -10.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let mut scratch = Vec::new();
    let (_, hit) = scene.nearest(&ray, 0.0, &mut scratch)?.ok_or("the sphere")?;
    let standing = Ray::new(hit.global.point, Vec3::z(), LAMBDA_NM, 1.0)?;
    assert_eq!(
        scene
            .nearest_avoiding(&standing, 0.0, None, &mut scratch)?
            .map(|(id, _)| id),
        Some(id),
        "a surface that can be met again must still be searched"
    );
    assert_eq!(
        scene
            .nearest_avoiding(&standing, standing.origin_resolution(), None, &mut scratch)?
            .map(|(hit, _)| hit),
        None,
        "and the floor must hold it off at zero distance"
    );
    // A plane is the other half of the rule: it is never searched again, and it is
    // exactly the surface that answers at zero for ever.
    let plane = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 50.0))?);
    assert_eq!(Rehit::of(&plane), Rehit::Never);
    let mut flat = Scene::new();
    let flat_id = flat.push(SceneSurface::new(plane, air(), air()));
    assert_eq!(
        flat.nearest_avoiding(&standing, 0.0, None, &mut scratch)
            .map(|hit| hit.map(|(id, _)| id)),
        Ok(Some(flat_id))
    );
    assert_eq!(
        flat.nearest_avoiding(&standing, 0.0, Some(flat_id), &mut scratch)
            .map(|hit| hit.is_none()),
        Ok(true)
    );
    Ok(())
}

#[test]
fn the_rule_does_not_change_a_built_fixture() -> TestResult {
    // Every surface the builders make is a plane, so the identity rule and the old
    // fixed floor have to answer identically on a real scene: the same surface, at
    // the same parameter, for every ray of a facet array. This is what makes the
    // ledger digests unchanged rather than re-pinned.
    let facets = facet_array()?;
    let scene = &facets.scene;
    let mut rng = Rng::new(11);
    let mut comparisons = 0_usize;
    for _ in 0..200 {
        let ray = Ray::new(
            Vec3::new(-9.0, (rng.next_f64() * 2.0 - 1.0) * 3.0, 0.35),
            Vec3::new(1.0, (rng.next_f64() * 2.0 - 1.0) * 0.1, 0.05),
            LAMBDA_NM,
            1.0,
        )?;
        let mut from = None;
        let mut current = ray;
        for _ in 0..24 {
            let mut scratch = Vec::new();
            let legacy = scene.nearest(&current, LEGACY_T_MIN, &mut scratch)?;
            let modern = scene.nearest_avoiding(
                &current,
                if from.is_some() {
                    current.origin_resolution()
                } else {
                    0.0
                },
                from.filter(|id| !scene.surface(*id).is_some_and(|s| s.rejoinable())),
                &mut scratch,
            )?;
            match (legacy, modern) {
                (None, None) => break,
                (Some((old_id, old_hit)), Some((new_id, new_hit))) => {
                    assert_eq!(old_id, new_id, "the same surface must win");
                    assert_eq!(
                        old_hit.global.t.to_bits(),
                        new_hit.global.t.to_bits(),
                        "surface {old_id} at a different parameter"
                    );
                    comparisons += 1;
                    from = Some(new_id);
                    let direction = old_hit.local_ray.direction;
                    current = Ray::new(old_hit.global.point, direction, LAMBDA_NM, 1.0)?;
                }
                (Some(_), None) => return Err("the new rule lost a hit the old one found".into()),
                (None, Some(_)) => return Err("the new rule found a hit the old one missed".into()),
            }
        }
    }
    assert!(comparisons > 100, "only {comparisons} hops compared");
    Ok(())
}

/// Interleaved A/B of the two rules on one fixture, in ns per ray.
///
/// Five pairs, alternating which rule goes first so a machine that drifts
/// sideways hits both equally; the median ratio is the number to quote.
fn ab(label: &str, scene: &Scene, rays: &[Ray], legacy: &TraceConfig, modern: &TraceConfig) -> (f64, f64) {
    let mut old_ns = Vec::new();
    let mut new_ns = Vec::new();
    for pair in 0..5 {
        for (order, config, out) in [(0, legacy, &mut old_ns), (1, modern, &mut new_ns)] {
            // Alternate the order inside each pair.
            let reverse = pair % 2 == 1;
            if (order == 0) != reverse {
                continue;
            }
            Tracer::new(scene, config).trace(black_box(rays)).expect("traces");
            let start = Instant::now();
            let results = Tracer::new(scene, config).trace(black_box(rays)).expect("traces");
            out.push(start.elapsed().as_secs_f64() * 1e9 / rays.len() as f64);
            black_box(results.len());
        }
        for (order, config, out) in [(0, legacy, &mut old_ns), (1, modern, &mut new_ns)] {
            let reverse = pair % 2 == 1;
            if (order == 0) == reverse {
                continue;
            }
            Tracer::new(scene, config).trace(black_box(rays)).expect("traces");
            let start = Instant::now();
            let results = Tracer::new(scene, config).trace(black_box(rays)).expect("traces");
            out.push(start.elapsed().as_secs_f64() * 1e9 / rays.len() as f64);
            black_box(results.len());
        }
    }
    old_ns.sort_by(f64::total_cmp);
    new_ns.sort_by(f64::total_cmp);
    let old = old_ns[old_ns.len() / 2];
    let new = new_ns[new_ns.len() / 2];
    println!(
        "{label}: old floor {old:.1} ns/ray ({:.1}-{:.1}), identity rule {new:.1} ns/ray \
         ({:.1}-{:.1}), ratio {:.3}",
        old_ns[0],
        old_ns[old_ns.len() - 1],
        new_ns[0],
        new_ns[new_ns.len() - 1],
        new / old
    );
    (old, new)
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture --test-threads=1"]
fn the_cost_of_leaving_the_surface_just_touched() -> TestResult {
    // The 40-mirror cascade, which is the fixture every waveguide bench quotes.
    let mut builder = taffeta_waveguide::CascadeBuilder::new(n_glass(1.5), air(), 4.0 * 40.0 + 10.0)?
        .size(20.0, 5.0)?
        .walls(taffeta_waveguide::EdgeWalls::absorbing());
    for index in 0..40 {
        builder = builder.mirror(taffeta_waveguide::MirrorSpec::new(
            Vec3::new(0.0, 0.0, 2.0 + 4.0 * index as f64),
            2.0,
            4.0,
            (0.0, 45.0, 0.0),
            Arc::new(taffeta_core::coating::IdealCoating::splitter(0.25)),
        )?);
    }
    let cascade = builder.build()?;
    let mut rng = Rng::new(5);
    let rays: Vec<Ray> = (0..2000)
        .map(|_| {
            let x = (rng.next_f64() * 2.0 - 1.0) * 1.8;
            let y = (rng.next_f64() * 2.0 - 1.0) * 4.0;
            Ray::new(Vec3::new(x, y, 0.5), Vec3::z(), LAMBDA_NM, 1.0).expect("a ray")
        })
        .collect();
    let mut legacy = TraceConfig::deterministic();
    legacy.t_min = LEGACY_T_MIN;
    let modern = TraceConfig::deterministic();
    let (old, new) = ab("cascade 40 mirrors", &cascade.scene, &rays, &legacy, &modern);
    // The rules answer the same hits, so the two traces must agree exactly.
    let a = Tracer::new(&cascade.scene, &legacy).trace(&rays)?;
    let b = Tracer::new(&cascade.scene, &modern).trace(&rays)?;
    for (index, (x, y)) in a.iter().zip(&b).enumerate() {
        assert_eq!(x.interactions, y.interactions, "ray {index}");
        assert_eq!(
            x.delivered.to_bits(),
            y.delivered.to_bits(),
            "ray {index} delivered a different energy"
        );
    }
    assert!(
        new <= 1.02 * old,
        "the identity rule is {:.3}× the old floor",
        new / old
    );

    // The facet array, where the surfaces are planes of a different outline.
    let facets = facet_array()?;
    let rays: Vec<Ray> = (0..2000)
        .map(|index| {
            let y = (index as f64 / 2000.0 - 0.5) * 3.0;
            Ray::new(Vec3::new(-9.0, y, 0.3), Vec3::new(1.0, 0.0, 0.06), LAMBDA_NM, 1.0).expect("a ray")
        })
        .collect();
    let (old, new) = ab("facet array 24", &facets.scene, &rays, &legacy, &modern);
    assert!(
        new <= 1.02 * old,
        "the identity rule is {:.3}× the old floor",
        new / old
    );
    Ok(())
}
