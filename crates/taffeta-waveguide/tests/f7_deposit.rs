//! F7 benches of the point-hit deposits:
//! the projecting sensor against the ordinary eyebox, with its film solved per hit
//! or read from a table, and on a flat or a curved detector; and the eyebox Stokes
//! rotation when the direction or the bin changes with every hit.
//!
//! `cargo test --release -p taffeta-waveguide --test f7_deposit -- --ignored --nocapture --test-threads=1`
//!
//! Every deposit runs on one thread, as the library's accumulation loops do.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::sync::Arc;

use support::bench::{Variant, interleave, time_ms};
use support::{LAMBDA_NM, air, n_glass};

use taffeta_coatings::{EntranceLut, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::irradiance::{MapGrid, SubBin};
use taffeta_core::material::Constant;
use taffeta_core::polarization::{JonesVector, Stokes};
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    Analyzer, DetectorHit, Eyebox, ProjectingSensor, Rng, Scene, SceneSurface, SensorCoordinates, SensorMap,
    SensorResponse, TraceConfig, TraceResult, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

const BINS: usize = 32;
const EXTENT: (f64, f64) = (-5.0, 5.0);

fn detector_scene(shape: Conic) -> (Scene, usize) {
    let mut scene = Scene::new();
    let id = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(shape), Arc::new(Absorbing))
                .with_frame(Frame::identity())
                .with_aperture(Aperture::rectangular(10.0, 10.0)),
            air(),
            air(),
        )
        .detector(),
    );
    (scene, id)
}

/// `count` polarized traces onto the detector. Each arrives within `cone_rad`
/// of the normal at a random point within 4 mm of the axis.
fn hits(scene: &Scene, count: usize, cone_rad: f64) -> Result<Vec<TraceResult>, taffeta_waveguide::Error> {
    let mut rng = Rng::new(17);
    let rays: Vec<Ray> = (0..count)
        .map(|_| {
            let target = Vec3::new(8.0 * rng.next_f64() - 4.0, 8.0 * rng.next_f64() - 4.0, 0.0);
            let theta = cone_rad * rng.next_f64().sqrt();
            let phi = std::f64::consts::TAU * rng.next_f64();
            let k = Vec3::new(theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos());
            Ray::new(target - k * 3.0, k, LAMBDA_NM, 1.0).expect("ray")
        })
        .collect();
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(scene, &config).trace_polarized(&rays, &JonesVector::linear_45())?;
    let traced: Vec<TraceResult> = traced.into_iter().map(|r| r.trace).collect();
    assert!(traced.iter().all(|r| r.detector_hits.len() == 1), "every ray must land");
    Ok(traced)
}

fn eyebox(id: usize) -> Eyebox {
    Eyebox::new(id, BINS, BINS, EXTENT, EXTENT, 1, 1).expect("eyebox")
}

fn fill_eyebox(scene: &Scene, mut eye: Eyebox, traced: &[TraceResult]) -> Eyebox {
    for result in traced {
        eye.accumulate(scene, result, 0, 0).expect("accumulate");
    }
    eye
}

fn fill_sensor(scene: &Scene, mut map: SensorMap, traced: &[TraceResult]) -> SensorMap {
    for result in traced {
        map.accumulate(scene, result, LAMBDA_NM).expect("accumulate");
    }
    map
}

#[track_caller]
fn close(got: f64, want: f64, tol: f64, what: &str) {
    assert!((got - want).abs() <= tol, "{what}: {got:.17} vs {want:.17}");
}

#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_projecting_sensor_against_the_eyebox() -> TestResult {
    let (scene, id) = detector_scene(Conic::plane());
    let grid = MapGrid::new(EXTENT, EXTENT, BINS, BINS)?;
    let film: Arc<dyn Material> = Arc::new(Constant::real("film", 2.0));
    let registry = Arc::new(MaterialRegistry::new().with(film));
    let stack = LayerStack::new(vec![LayerSpec::new("film", 70.0)]);
    let build_table = || {
        EntranceLut::build(stack.clone(), Arc::clone(&registry), &*air(), &*n_glass(1.5), |grid| {
            grid.wavelength_range_nm(LAMBDA_NM - 10.0, LAMBDA_NM + 10.0, 2.0)
                .angle_intervals(128)
        })
        .expect("a table")
    };
    let table = build_table();
    let coating = NavetteCoating::new(stack.clone(), Arc::clone(&registry));
    let bare = ProjectingSensor::new();
    let pixel = ProjectingSensor::new()
        .with_response(SensorResponse::new(Arc::new(coating), n_glass(1.5)))
        .with_analyzer_mosaic(2, Analyzer::linear_set().to_vec())?;
    let table_pixel = pixel
        .clone()
        .with_response(SensorResponse::new(Arc::new(table), n_glass(1.5)));

    // What a table costs before the first hit, on its own.
    let build: Vec<Variant<'_>> = vec![("entrance_lut_build".into(), Box::new(|| time_ms(build_table).0))];
    interleave("sensor_film_table intervals=128", 9, build);

    for (case, cone_deg) in [("normal", 0.0_f64), ("cone30", 30.0)] {
        let traced = hits(&scene, 100_000, cone_deg.to_radians())?;
        for sub_bin in [SubBin::Nearest, SubBin::CloudInCell] {
            let stokes_eye = eyebox(id).with_sub_bin(sub_bin).with_stokes();
            let scalar_eye = eyebox(id).with_sub_bin(sub_bin);
            let bare_map = SensorMap::new(id, grid, bare.clone())?.with_sub_bin(sub_bin);
            let pixel_map = SensorMap::new(id, grid, pixel.clone())?.with_sub_bin(sub_bin);
            let table_map = SensorMap::new(id, grid, table_pixel.clone())?.with_sub_bin(sub_bin);

            // The same answer, or the expected one, before anything is timed.
            let eye = fill_eyebox(&scene, stokes_eye.clone(), &traced);
            let sensor = fill_sensor(&scene, bare_map.clone(), &traced);
            let energy: f64 = eye.map(0, 0)?.iter().sum();
            let signal: f64 = sensor.signal_map().iter().sum();
            let ledger = sensor.ledger();
            close(ledger.accounted(), ledger.incident, 1e-6, "sensor ledger");
            if cone_deg == 0.0 {
                for (signal, energy) in sensor.signal_map().iter().zip(eye.map(0, 0)?) {
                    close(*signal, *energy, 1e-9, "signal against energy");
                }
                let rotated = eye.stokes_map(0, 0)?.expect("stokes");
                for (a, b) in sensor.stokes_map().iter().zip(rotated) {
                    close(a.s1, b.s1, 1e-9, "S1");
                    close(a.s2, b.s2, 1e-9, "S2");
                    close(a.s3, b.s3, 1e-9, "S3");
                }
            } else {
                // Projection on the detector plane only removes power.
                assert!(signal < energy && signal > 0.8 * energy, "{signal} vs {energy}");
            }

            let solved = fill_sensor(&scene, pixel_map.clone(), &traced);
            let read = fill_sensor(&scene, table_map.clone(), &traced);
            let brightest = solved.signal_map().iter().copied().fold(0.0, f64::max);
            for (a, b) in solved.signal_map().iter().zip(read.signal_map()) {
                close(*b, *a, 1e-3 * brightest, "film from the table");
            }

            let label = format!("sensor_{case}_{sub_bin:?} hits={}", traced.len());
            let (scene, traced) = (&scene, &traced);
            let variants: Vec<Variant<'_>> = vec![
                (
                    "eyebox_scalar".into(),
                    Box::new(move || time_ms(|| fill_eyebox(scene, scalar_eye.clone(), traced)).0),
                ),
                (
                    "eyebox_stokes".into(),
                    Box::new(move || time_ms(|| fill_eyebox(scene, stokes_eye.clone(), traced)).0),
                ),
                (
                    "sensor_bare".into(),
                    Box::new(move || time_ms(|| fill_sensor(scene, bare_map.clone(), traced)).0),
                ),
                (
                    "sensor_film_and_mosaic".into(),
                    Box::new(move || time_ms(|| fill_sensor(scene, pixel_map.clone(), traced)).0),
                ),
                (
                    "sensor_film_table_and_mosaic".into(),
                    Box::new(move || time_ms(|| fill_sensor(scene, table_map.clone(), traced)).0),
                ),
            ];
            interleave(&label, 9, variants);
        }
    }
    curved_against_flat(grid, &bare)
}

/// The bare sensor on a sphere, in projected and in arc-length coordinates, against
/// the flat one. Each detector has its own traces, of the same rays.
fn curved_against_flat(grid: MapGrid, bare: &ProjectingSensor) -> TestResult {
    let (flat, id) = detector_scene(Conic::plane());
    let (sphere, _) = detector_scene(Conic::sphere(-20.0)?);
    let cone = 30.0_f64.to_radians();
    let on_flat = hits(&flat, 100_000, cone)?;
    let on_sphere = hits(&sphere, 100_000, cone)?;
    for sub_bin in [SubBin::Nearest, SubBin::CloudInCell] {
        let map = || Ok::<_, taffeta_waveguide::Error>(SensorMap::new(id, grid, bare.clone())?.with_sub_bin(sub_bin));
        let (flat_map, projected) = (map()?, map()?);
        // A trace without hits makes the map follow the meridian now, so that only
        // the deposits are timed.
        let mut nothing = on_sphere[0].clone();
        nothing.detector_hits.clear();
        let mut arc = map()?.with_coordinates(SensorCoordinates::ArcLength)?;
        arc.accumulate(&sphere, &nothing, LAMBDA_NM)?;

        // The coordinates move power between cells, not into or out of the map.
        let total = |map: &SensorMap| -> f64 {
            let filled = fill_sensor(&sphere, map.clone(), &on_sphere);
            close(filled.ledger().outside, 0.0, 0.0, "power outside");
            filled.signal_map().iter().sum()
        };
        close(total(&arc), total(&projected), 1e-6, "arc length against projected");

        let (flat, sphere, on_flat, on_sphere) = (&flat, &sphere, &on_flat, &on_sphere);
        let variants: Vec<Variant<'_>> = vec![
            (
                "sensor_flat".into(),
                Box::new(move || time_ms(|| fill_sensor(flat, flat_map.clone(), on_flat)).0),
            ),
            (
                "sensor_sphere_projected".into(),
                Box::new(move || time_ms(|| fill_sensor(sphere, projected.clone(), on_sphere)).0),
            ),
            (
                "sensor_sphere_arc_length".into(),
                Box::new(move || time_ms(|| fill_sensor(sphere, arc.clone(), on_sphere)).0),
            ),
        ];
        interleave(
            &format!("sensor_curved_{sub_bin:?} hits={}", on_sphere.len()),
            9,
            variants,
        );
    }
    Ok(())
}

/// Hits built from one traced hit. `direction` and `point` choose what changes
/// from one hit to the next; the incidence-basis Stokes vector varies too.
fn synthetic(
    template: &TraceResult,
    count: usize,
    direction: impl Fn(usize) -> Vec3,
    point: impl Fn(usize) -> Vec3,
) -> TraceResult {
    let base: &DetectorHit = &template.detector_hits[0];
    let mut result = template.clone();
    #[allow(clippy::cast_precision_loss)]
    let list = (0..count)
        .map(|i| {
            let mut hit = base.clone();
            hit.direction = direction(i);
            hit.point = point(i);
            let turn = 0.001 * (i % 1000) as f64;
            hit.stokes = Some(Stokes {
                s0: 1.0,
                s1: 0.6 * turn.cos(),
                s2: 0.6 * turn.sin(),
                s3: 0.3,
            });
            hit.energy = 1.0;
            hit
        })
        .collect();
    result.detector_hits = list;
    result
}

/// Unit directions on a spiral within 20 degrees of the normal.
fn directions(count: usize) -> Vec<Vec3> {
    #[allow(clippy::cast_precision_loss)]
    (0..count)
        .map(|i| {
            let theta = 0.35 * ((i as f64 + 0.5) / count as f64).sqrt();
            let phi = 2.399_963_229_728_653 * i as f64;
            Vec3::new(theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos())
        })
        .collect()
}

#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_stokes_rotation_when_direction_or_bin_changes() -> TestResult {
    let (scene, id) = detector_scene(Conic::plane());
    let template = hits(&scene, 1, 0.0)?.remove(0);
    let count = 1_000_000;
    let (one, eight, many) = (directions(1), directions(8), directions(4096));
    // Two points in two cells.
    let points = [Vec3::new(-1.0, 0.1, 0.0), Vec3::new(1.0, 0.1, 0.0)];
    let cases: [(&str, &[Vec3], usize); 5] = [
        ("same_direction_same_bin", &one, 1),
        ("same_direction_new_bin", &one, 2),
        ("8_directions_same_bin", &eight, 1),
        ("8_directions_new_bin", &eight, 2),
        // More than the 16 cached rotations: every hit computes its own.
        ("4096_directions_new_bin", &many, 2),
    ];
    let lists: Vec<TraceResult> = cases
        .iter()
        .map(|&(_, dirs, bins)| synthetic(&template, count, |i| dirs[i % dirs.len()], |i| points[i % bins]))
        .collect();

    // The run-length deposit must give what one call per hit gives, which
    // closes a sum and rotates at every hit. A shorter list keeps it quick.
    let stokes_eye = eyebox(id).with_stokes();
    for (name, list) in cases.iter().map(|c| c.0).zip(&lists) {
        let mut short = list.clone();
        short.detector_hits.truncate(8192);
        let mut whole = stokes_eye.clone();
        whole.accumulate(&scene, &short, 0, 0)?;
        let mut single = stokes_eye.clone();
        for hit in &short.detector_hits {
            let mut alone = short.clone();
            alone.detector_hits = vec![hit.clone()];
            single.accumulate(&scene, &alone, 0, 0)?;
        }
        for (a, b) in whole
            .stokes_map(0, 0)?
            .expect("stokes")
            .iter()
            .zip(single.stokes_map(0, 0)?.expect("stokes"))
        {
            for (x, y) in [(a.s0, b.s0), (a.s1, b.s1), (a.s2, b.s2), (a.s3, b.s3)] {
                close(x, y, 1e-9, name);
            }
        }
    }

    let scene = &scene;
    let scalar_eye = eyebox(id);
    let mut variants: Vec<Variant<'_>> = Vec::new();
    for (&(name, _, _), list) in cases.iter().zip(&lists) {
        for (kind, eye) in [("stokes", &stokes_eye), ("scalar", &scalar_eye)] {
            let eye = eye.clone();
            variants.push((
                format!("{name}_{kind}"),
                Box::new(move || time_ms(|| fill_eyebox(scene, eye.clone(), std::slice::from_ref(list))).0),
            ));
        }
    }
    interleave(&format!("o1_rotation hits={count}"), 9, variants);
    Ok(())
}
