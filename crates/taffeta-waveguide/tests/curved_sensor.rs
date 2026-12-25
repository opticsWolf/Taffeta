//! The projecting sensor on a curved detector, against closed forms and an
//! independent vector calculation.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::coating::FresnelCoating;
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::{Asphere, Axicon, Biconic, Conic, Geometry};
use taffeta_core::interaction::Absorbing;
use taffeta_core::irradiance::MapGrid;
use taffeta_core::nalgebra::Rotation3;
use taffeta_core::polarization::{ComplexField, Stokes, as_complex};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    Analyzer, BeamConfig, BeamLaunch, BeamTracer, CoherenceDetector, CoherenceMode, Eyebox, MergePolicy, Obliquity,
    ProjectingSensor, Scene, SceneSurface, SensorCoordinates, SensorMap, SensorResponse, SubBin, TraceConfig, Tracer,
    sensor_cell_areas_mm2,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;
type Fallible<T> = core::result::Result<T, Box<dyn std::error::Error>>;

const PROJECTED: SensorCoordinates = SensorCoordinates::Projected;
const ARC: SensorCoordinates = SensorCoordinates::ArcLength;

fn angle_from(from_z_mm: f64) -> SensorCoordinates {
    SensorCoordinates::FieldAngle { from_z_mm }
}

fn scene_in(geometry: Arc<dyn Geometry>, frame: Frame) -> Scene {
    let mut scene = Scene::new();
    let surface = Surface::new(geometry, Arc::new(Absorbing))
        .with_frame(frame)
        .with_aperture(Aperture::circular(1e3));
    scene.push(SceneSurface::new(surface, air(), air()).detector());
    scene
}

fn scene(geometry: impl Geometry + 'static) -> Scene {
    scene_in(Arc::new(geometry), Frame::identity())
}

fn square(half: f64, n: usize) -> MapGrid {
    MapGrid::new((-half, half), (-half, half), n, n).unwrap()
}

#[track_caller]
fn close(got: f64, want: f64, tol: f64, what: &str) {
    assert!((got - want).abs() <= tol, "{what}: {got:.17} vs {want:.17}");
}

/// Sends one ray of field `e` along `k` to the point `at`, from 1e-3 mm before
/// it, so that no other part of the surface is in the way.
fn hit(map: &mut SensorMap, scene: &Scene, at: Vec3, k: Vec3, e: &ComplexField) -> TestResult {
    let power: f64 = e.iter().map(|z| z.norm_sqr()).sum();
    let ray = Ray::new(at - k * 1e-3, k, LAMBDA_NM, power)?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(scene, &config).trace_one_polarized_field(&ray, e, 1)?;
    assert_eq!(traced.trace.detector_hits.len(), 1, "at {at}");
    Ok(map.accumulate(scene, &traced.trace, LAMBDA_NM)?)
}

/// Any unit vector across `k`.
fn across(k: &Vec3) -> Vec3 {
    let other = if k.x.abs() < 0.8 { Vec3::x() } else { Vec3::y() };
    k.cross(&other).normalize()
}

fn assert_ledger(map: &SensorMap) {
    let ledger = map.ledger();
    close(ledger.accounted() / ledger.incident, 1.0, 1e-12, "ledger");
    close(
        map.signal_map().iter().sum::<f64>() / ledger.incident,
        ledger.recorded / ledger.incident,
        1e-12,
        "recorded",
    );
}

// ------------------------------------------------------------------- areas

/// `∬ R/√(R² − x² − y²)` from the origin to `(x, y)`.
fn sphere_corner(r: f64, x: f64, y: f64) -> f64 {
    let depth = (r * r - x * x - y * y).sqrt();
    let turned = |a: f64, b: f64| a * (b / (r * r - a * a).sqrt()).asin();
    r * (turned(x, y) + turned(y, x) - r * (x * y / (r * depth)).atan())
}

#[test]
fn the_cells_of_a_sphere_have_their_closed_form_areas() -> TestResult {
    let r = 12.0;
    let hemisphere = TAU * r * r;
    for sign in [1.0, -1.0] {
        let scene = scene(Conic::sphere(sign * r)?);
        let areas = |grid: &MapGrid, coordinates| sensor_cell_areas_mm2(&scene, 0, grid, coordinates);

        // Cells inside the rim, not centred on the vertex.
        let grid = MapGrid::new((-5.0, 8.5), (-7.0, 4.0), 9, 11)?;
        let got = areas(&grid, PROJECTED)?;
        for iy in 0..grid.ny {
            for ix in 0..grid.nx {
                let c = grid.cell_center(ix, iy);
                let (x, y) = (
                    [c.x - 0.5 * grid.dx(), c.x + 0.5 * grid.dx()],
                    [c.y - 0.5 * grid.dy(), c.y + 0.5 * grid.dy()],
                );
                let want = sphere_corner(r, x[1], y[1]) - sphere_corner(r, x[0], y[1]) - sphere_corner(r, x[1], y[0])
                    + sphere_corner(r, x[0], y[0]);
                close(got[iy * grid.nx + ix] / want, 1.0, 1e-11, "a projected cell");
            }
        }

        // Maps that hold the whole hemisphere, rim included.
        for (grid, coordinates, rim) in [
            (square(13.0, 26), PROJECTED, r),
            (square(20.0, 25), ARC, r * FRAC_PI_2),
            (square(100.0, 24), angle_from(-sign * -r), 90.0),
            // From the antipode the hemisphere spans 45°.
            (square(50.0, 24), angle_from(2.0 * sign * r), 45.0),
        ] {
            let got = areas(&grid, coordinates)?;
            close(got.iter().sum::<f64>() / hemisphere, 1.0, 1e-12, "the hemisphere");
            for (cell, area) in got.iter().enumerate() {
                let c = grid.cell_center(cell % grid.nx, cell / grid.nx);
                let reach = 0.5 * grid.dx().hypot(grid.dy());
                assert!(c.norm() < rim + reach || *area == 0.0, "a cell past the rim: {area}");
            }
        }

        // The equidistant projection of a sphere: dA = sin(ψ)/ψ du dv, brute force
        // over a cell inside and one cut by the rim.
        let grid = square(20.0, 25);
        let got = areas(&grid, ARC)?;
        for (ix, iy) in [(17, 9), (3, 6), (12, 12), (24, 12)] {
            let (c, n) = (grid.cell_center(ix, iy), 800);
            let mut sum = 0.0;
            for i in 0..n * n {
                #[allow(clippy::cast_precision_loss)]
                let offset = |k: usize| (k as f64 + 0.5) / n as f64 - 0.5;
                let s = (c.x + grid.dx() * offset(i % n)).hypot(c.y + grid.dy() * offset(i / n));
                let psi = s / r;
                if psi < FRAC_PI_2 {
                    sum += if psi > 0.0 { psi.sin() / psi } else { 1.0 };
                }
            }
            #[allow(clippy::cast_precision_loss)]
            let want = sum * grid.cell_area() / (n * n) as f64;
            // The brute force resolves the cut only to about its own step.
            let tol = if ix == 24 { 2e-3 } else { 1e-6 };
            close(
                got[iy * grid.nx + ix],
                want,
                tol * want.max(1e-3),
                "an equidistant cell",
            );
        }
    }
    Ok(())
}

#[test]
fn half_ellipsoids_have_their_closed_form_areas() -> TestResult {
    let radius = 9.0;
    for k in [-0.6_f64, -0.2, 0.7, 3.0] {
        // Semi-axes across and along the detector's axis.
        let (a, b) = (radius / (1.0 + k).sqrt(), radius / (1.0 + k));
        let half = if k > 0.0 {
            let e = (1.0 - b * b / (a * a)).sqrt();
            PI * a * a * (1.0 + (1.0 - e * e) / e * e.atanh())
        } else {
            let e = (1.0 - a * a / (b * b)).sqrt();
            PI * a * a * (1.0 + b / (a * e) * e.asin())
        };
        let scene = scene(Conic::from_radius(-radius, k)?);
        let reach = 1.6 * a.max(b);
        for (grid, coordinates) in [
            (square(1.1 * a, 16), PROJECTED),
            (square(reach, 16), ARC),
            (square(95.0, 16), angle_from(-b)),
        ] {
            let total: f64 = sensor_cell_areas_mm2(&scene, 0, &grid, coordinates)?.iter().sum();
            close(total / half, 1.0, 1e-11, &format!("k = {k}, {coordinates:?}"));
        }
    }
    Ok(())
}

#[test]
fn a_rim_that_touches_a_cell_border_is_not_lost() -> TestResult {
    for (radius, half, nx, ny) in [
        (12.0, 13.0, 13, 26),
        (12.0, 13.0, 26, 13),
        (12.0, 12.0, 1, 1),
        (12.0, 12.0, 5, 6),
        (7.3, 7.3, 7, 4),
        (0.3, 0.9, 9, 3),
    ] {
        let scene = scene(Conic::sphere(-radius)?);
        let grid = MapGrid::new((-half, half), (-half, half), nx, ny)?;
        let total: f64 = sensor_cell_areas_mm2(&scene, 0, &grid, PROJECTED)?.iter().sum();
        close(
            total / (2.0 * PI * radius * radius),
            1.0,
            1e-11,
            &format!("radius {radius}, {nx} × {ny}"),
        );
    }
    Ok(())
}

#[test]
fn two_ways_to_the_same_area_agree() -> TestResult {
    // A biconic of equal meridians is integrated over its cells in two
    // dimensions; the conic is integrated along the cell borders.
    let grid = MapGrid::new((-3.0, 4.0), (-2.5, 3.5), 7, 5)?;
    for (c, k) in [(0.1, 0.0), (-0.12, -1.0), (0.09, -2.3)] {
        let border = sensor_cell_areas_mm2(&scene(Conic::from_curvature(c, k)?), 0, &grid, PROJECTED)?;
        let inside = sensor_cell_areas_mm2(&scene(Biconic::from_curvature(c, k, c, k)?), 0, &grid, PROJECTED)?;
        for (a, b) in border.iter().zip(&inside) {
            close(a / b, 1.0, 1e-11, "border against inside");
        }
    }
    // An asphere against a plain sum over the cell, and its arc length against a
    // polyline: a hit at a known place lands where the polyline says.
    let asphere = Asphere::from_radius(-15.0, -0.4, vec![0.0, 2e-4, -1e-6])?;
    let scene = scene(asphere.clone());
    let got = sensor_cell_areas_mm2(&scene, 0, &grid, PROJECTED)?;
    let (n, c) = (600, grid.cell_center(6, 4));
    let mut sum = 0.0;
    #[allow(clippy::cast_precision_loss)]
    let offset = |k: usize| (k as f64 + 0.5) / n as f64 - 0.5;
    for i in 0..n * n {
        let (x, y) = (c.x + grid.dx() * offset(i % n), c.y + grid.dy() * offset(i / n));
        let h = 1e-5;
        let sag = |x: f64, y: f64| asphere.sag(x, y).unwrap();
        let (zx, zy) = (
            (sag(x + h, y) - sag(x - h, y)) / (2.0 * h),
            (sag(x, y + h) - sag(x, y - h)) / (2.0 * h),
        );
        sum += (1.0 + zx * zx + zy * zy).sqrt();
    }
    #[allow(clippy::cast_precision_loss)]
    let want = sum * grid.cell_area() / (n * n) as f64;
    close(got[4 * 7 + 6] / want, 1.0, 1e-6, "an asphere's cell");

    let rho = 5.0;
    let steps = 200_000;
    let mut length = 0.0;
    let mut last = (0.0, 0.0);
    for i in 1..=steps {
        let x = rho * f64::from(i) / f64::from(steps);
        let z = asphere.sag(x, 0.0).unwrap();
        length += (x - last.0).hypot(z - last.1);
        last = (x, z);
    }
    let half_cell = 1e-6;
    let grid = MapGrid::new((length - half_cell, length + half_cell), (-1e-6, 1e-6), 1, 1)?;
    let mut map = SensorMap::new(0, grid, ProjectingSensor::new())?.with_coordinates(ARC)?;
    let at = Vec3::new(rho, 0.0, last.1);
    hit(&mut map, &scene, at, Vec3::z(), &as_complex(&Vec3::y()))?;
    close(map.ledger().recorded, 1.0, 1e-12, "the arc length of an asphere");
    Ok(())
}

// ------------------------------------------------------------ closed forms

/// `n` nearly even points of a disc's radius squared and azimuth, both in `[0, 1)`.
#[allow(clippy::cast_precision_loss)]
fn spiral(n: usize) -> impl Iterator<Item = (f64, f64)> {
    (0..n).map(move |i| {
        (
            (i as f64 + 0.5) / n as f64,
            (i as f64 * 0.618_033_988_749_894_9).fract(),
        )
    })
}

/// The irradiance of whole cells, and their mean.
fn full_cells(map: &SensorMap, scene: &Scene) -> Fallible<(Vec<f64>, f64)> {
    let areas = map.cell_areas_mm2(scene)?;
    let typical = areas.iter().copied().fold(0.0, f64::max);
    let cells: Vec<f64> = map
        .irradiance_map(scene)?
        .into_iter()
        .zip(&areas)
        .filter(|(_, area)| **area > 0.5 * typical)
        .map(|(value, _)| value)
        .collect();
    #[allow(clippy::cast_precision_loss)]
    let mean = cells.iter().sum::<f64>() / cells.len() as f64;
    Ok((cells, mean))
}

#[test]
fn a_point_source_at_the_centre_of_a_sphere() -> TestResult {
    let (r, n) = (20.0, 60_000);
    for sign in [1.0, -1.0] {
        let scene = scene(Conic::sphere(sign * r)?);
        let centre = Vec3::new(0.0, 0.0, sign * r);
        // Any angular weighting that is not one at normal incidence would show.
        let sensor = ProjectingSensor::new().with_obliquity(Obliquity::CosinePower(400.0))?;
        for (coordinates, half) in [(PROJECTED, 21.0), (ARC, 32.0), (angle_from(sign * r), 92.0)] {
            let mut map = SensorMap::new(0, square(half, 13), sensor.clone())?.with_coordinates(coordinates)?;
            for (cos, turn) in spiral(n) {
                // Even in the solid angle of the hemisphere around the vertex.
                let (sin, phi) = ((1.0 - cos * cos).sqrt(), TAU * turn);
                let k = Vec3::new(sin * phi.cos(), sin * phi.sin(), -sign * cos);
                hit(&mut map, &scene, centre + k * r, k, &as_complex(&across(&k)))?;
            }
            assert_ledger(&map);
            let ledger = map.ledger();
            #[allow(clippy::cast_precision_loss)]
            let rays = n as f64;
            close(ledger.recorded / rays, 1.0, 1e-11, "normal incidence everywhere");
            let want = rays / (TAU * r * r);
            let (cells, mean) = full_cells(&map, &scene)?;
            close(mean / want, 1.0, 2e-3, "the irradiance I/R²");
            let worst = cells.iter().map(|e| (e / want - 1.0).abs()).fold(0.0, f64::max);
            println!(
                "{coordinates:?}: {} cells, worst {worst:.4}, mean {:.5}",
                cells.len(),
                mean / want
            );
            assert!(worst < 0.04, "uneven: {worst}");
        }
    }
    Ok(())
}

#[test]
fn the_wall_of_an_integrating_sphere_is_evenly_lit() -> TestResult {
    // A Lambertian patch on the wall of a sphere lights the whole wall evenly, at
    // Φ/(4πR²). The detector is the hemisphere opposite the patch.
    let (r, n) = (15.0, 60_000);
    let scene = scene(Conic::sphere(-r)?);
    let patch = Vec3::new(0.0, 0.0, -2.0 * r);
    for (coordinates, half) in [(ARC, 24.0), (angle_from(-2.0 * r), 46.0)] {
        let mut map = SensorMap::new(0, square(half, 13), ProjectingSensor::new())?.with_coordinates(coordinates)?;
        for (share, turn) in spiral(n) {
            // Lambert: even in sin². Half of the light goes past 45°, to the other
            // hemisphere, and is not traced.
            let (sin2, phi) = (0.5 * share, TAU * turn);
            let k = Vec3::new(sin2.sqrt() * phi.cos(), sin2.sqrt() * phi.sin(), (1.0 - sin2).sqrt());
            let at = patch + k * (2.0 * r * k.z);
            // Across the plane of incidence, so the projection keeps all of it.
            let s = Vec3::new(-phi.sin(), phi.cos(), 0.0);
            hit(&mut map, &scene, at, k, &as_complex(&s))?;
        }
        assert_ledger(&map);
        #[allow(clippy::cast_precision_loss)]
        let want = 2.0 * n as f64 / (4.0 * PI * r * r);
        let (cells, mean) = full_cells(&map, &scene)?;
        close(mean / want, 1.0, 2e-3, "the irradiance of the wall");
        let worst = cells.iter().map(|e| (e / want - 1.0).abs()).fold(0.0, f64::max);
        println!("{coordinates:?}: worst {worst:.4}, mean {:.5}", mean / want);
        assert!(worst < 0.04, "uneven: {worst}");
    }
    Ok(())
}

#[test]
fn a_collimated_beam_on_a_sphere_follows_the_cosine_law() -> TestResult {
    let r = 10.0;
    for sign in [1.0, -1.0] {
        for side in [1.0, -1.0] {
            // Concave or convex to the light, from the front or from behind.
            let scene = scene(Conic::sphere(sign * r)?);
            let k = Vec3::new(0.0, 0.0, side);
            for (x, y) in [(0.0, 0.0), (6.0, 0.0), (0.0, 8.0), (-5.0, 6.0), (7.0, -7.0)] {
                let cos = (1.0_f64 - (x * x + y * y) / (r * r)).sqrt();
                let at = Vec3::new(x, y, sign * r * (1.0 - cos));
                let read = |sensor: ProjectingSensor| -> Fallible<SensorMap> {
                    let mut map = SensorMap::new(0, square(10.0, 1), sensor)?;
                    hit(&mut map, &scene, at, k, &as_complex(&Vec3::x()))?;
                    Ok(map)
                };
                // The part of x̂ along the normal (x, y, …)/R is not read.
                let bare = read(ProjectingSensor::new())?;
                close(bare.ledger().recorded, 1.0 - (x / r).powi(2), 1e-12, "projection");
                let weighted = read(ProjectingSensor::new().with_obliquity(Obliquity::Cosine)?)?;
                close(
                    weighted.ledger().recorded,
                    cos * bare.ledger().recorded,
                    1e-12,
                    "local incidence angle",
                );
            }
            // Even light in the projection falls on the slope cos θ: E = E₀ cos θ.
            let mut map = SensorMap::new(0, square(8.0, 8), ProjectingSensor::new())?;
            let grid = *map.grid();
            for cell in 0..grid.len() {
                let c = grid.cell_center(cell % grid.nx, cell / grid.nx);
                let cos2 = 1.0 - c.norm_squared() / (r * r);
                if cos2 <= 0.0 {
                    continue;
                }
                let at = Vec3::new(c.x, c.y, sign * r * (1.0 - cos2.sqrt()));
                // Across the plane of incidence.
                let s = Vec3::new(-c.y, c.x, 0.0).normalize();
                hit(&mut map, &scene, at, k, &as_complex(&s))?;
            }
            let irradiance = map.irradiance_map(&scene)?;
            let centre = grid.cell_center(4, 4);
            let near = (1.0 - centre.norm_squared() / (r * r)).sqrt();
            close(
                irradiance[4 * 8 + 4] / (near / grid.cell_area()),
                1.0,
                2e-2,
                "near the vertex",
            );
            let out = grid.cell_center(6, 4);
            let far = (1.0 - out.norm_squared() / (r * r)).sqrt();
            // The mean over a cell of 2 mm against its centre.
            close(
                irradiance[4 * 8 + 6] / (far / grid.cell_area()),
                1.0,
                3e-2,
                "cosine law",
            );
        }
    }
    Ok(())
}

#[test]
fn hits_land_at_their_arc_length_and_field_angle() -> TestResult {
    let r = 12.0;
    let scene = scene(Conic::sphere(-r)?);
    let nodal = -17.0;
    for (psi, phi) in [(0.3_f64, 0.4_f64), (1.2, 2.5), (1.57, -2.0)] {
        let at = Vec3::new(
            r * psi.sin() * phi.cos(),
            r * psi.sin() * phi.sin(),
            -r * (1.0 - psi.cos()),
        );
        let angle = (r * psi.sin()).atan2(at.z - nodal).to_degrees();
        for (coordinates, m) in [(ARC, r * psi), (angle_from(nodal), angle)] {
            // A cell of a nanometre, or a nanodegree, around the expected place.
            let (u, v, h) = (m * phi.cos(), m * phi.sin(), 1e-6);
            let grid = MapGrid::new((u - h, u + h), (v - h, v + h), 1, 1)?;
            let mut map = SensorMap::new(0, grid, ProjectingSensor::new())?.with_coordinates(coordinates)?;
            hit(&mut map, &scene, at, Vec3::z(), &as_complex(&Vec3::y()))?;
            assert!(map.ledger().recorded > 0.0, "{coordinates:?} at {psi} rad");
        }
    }
    Ok(())
}

// ------------------------------------------------------------------ limits

/// A sensor with everything on it.
fn full_sensor() -> Fallible<ProjectingSensor> {
    Ok(ProjectingSensor::new()
        .with_response(SensorResponse::new(Arc::new(FresnelCoating), n_glass(1.9)))
        .with_obliquity(Obliquity::CosinePower(1.3))?
        .with_analyzer_mosaic(3, Analyzer::full_set().to_vec())?)
}

/// Skew polarized rays to places over a 6 mm square, from both sides.
fn shots() -> Vec<(f64, f64, Vec3, ComplexField)> {
    spiral(60)
        .enumerate()
        .map(|(i, (a, b))| {
            let side = if i % 2 == 0 { 1.0 } else { -1.0 };
            let (tilt, phi) = (0.7 * a, TAU * (7.0 * a + b).fract());
            let k = Vec3::new(tilt.sin() * phi.cos(), tilt.sin() * phi.sin(), side * tilt.cos());
            let s = across(&k);
            let e = as_complex(&s) * Index::new(0.6, 0.1) + as_complex(&k.cross(&s)) * Index::from_polar(0.7, 9.0 * b);
            (6.0 * b - 3.0, 6.0 * (3.0 * a + b).fract() - 3.0, k, e)
        })
        .collect()
}

fn expose(
    scene: &Scene,
    geometry: &dyn Geometry,
    frame: &Frame,
    coordinates: SensorCoordinates,
) -> Fallible<SensorMap> {
    let half = if matches!(coordinates, SensorCoordinates::FieldAngle { .. }) {
        35.0
    } else {
        3.5
    };
    let mut map = SensorMap::new(0, square(half, 6), full_sensor()?)?
        .with_sub_bin(SubBin::CloudInCell)
        .with_coordinates(coordinates)?;
    let turn = |e: &ComplexField| {
        let part = |f: fn(&Index) -> f64| frame.to_global_direction(Vec3::new(f(&e.x), f(&e.y), f(&e.z)));
        as_complex(&part(|z| z.re)) + as_complex(&part(|z| z.im)) * Index::new(0.0, 1.0)
    };
    for (x, y, k, e) in shots() {
        let at = Vec3::new(x, y, geometry.sag(x, y).unwrap());
        hit(
            &mut map,
            scene,
            frame.to_global_point(at),
            frame.to_global_direction(k),
            &turn(&e),
        )?;
    }
    assert_ledger(&map);
    Ok(map)
}

/// The largest difference of two maps' Stokes parameters and signals.
fn difference(a: &SensorMap, b: &SensorMap) -> f64 {
    let stokes = a
        .stokes_map()
        .iter()
        .zip(b.stokes_map())
        .flat_map(|(a, b)| [a.s0 - b.s0, a.s1 - b.s1, a.s2 - b.s2, a.s3 - b.s3]);
    let signal = a.signal_map().iter().zip(b.signal_map()).map(|(a, b)| a - b);
    stokes.chain(signal).map(f64::abs).fold(0.0, f64::max)
}

#[test]
fn a_very_large_radius_is_the_flat_sensor() -> TestResult {
    let plane = Conic::plane();
    let flat = expose(&scene(plane), &plane, &Frame::identity(), PROJECTED)?;
    for coordinates in [PROJECTED, ARC] {
        let error = |radius: f64| -> Fallible<f64> {
            let sphere = Conic::sphere(radius)?;
            Ok(difference(
                &expose(&scene(sphere), &sphere, &Frame::identity(), coordinates)?,
                &flat,
            ))
        };
        let (near, far) = (error(1e4)?, error(-1e6)?);
        println!("{coordinates:?}: {near:.2e} at 10 m, {far:.2e} at 1 km");
        assert!(near < 1e-2 && far < 1e-4 && near / far > 50.0, "{near:e} {far:e}");
        let grid = square(3.5, 6);
        for area in sensor_cell_areas_mm2(&scene(Conic::sphere(1e6)?), 0, &grid, coordinates)? {
            close(area / grid.cell_area(), 1.0, 1e-10, "cell area");
        }
    }
    // On the flat detector itself, arc length and (x, y) are the same thing.
    let arc = expose(&scene(plane), &plane, &Frame::identity(), ARC)?;
    assert!(difference(&arc, &flat) < 1e-12);
    Ok(())
}

#[test]
fn turning_the_scene_with_the_detector_changes_nothing() -> TestResult {
    let conic = Conic::from_radius(-9.0, -0.35)?;
    let frame = Frame::from_tilts_deg(Vec3::new(12.0, -7.0, 31.0), 38.0, -64.0, 115.0)?;
    let turned = scene_in(Arc::new(conic), frame);
    for coordinates in [PROJECTED, ARC, angle_from(-8.0)] {
        let here = expose(&scene(conic), &conic, &Frame::identity(), coordinates)?;
        let there = expose(&turned, &conic, &frame, coordinates)?;
        assert!(here.ledger().recorded > 1.0);
        let error = difference(&here, &there);
        // The turned coordinates carry about 1e-14 mm of round-off.
        assert!(error < 1e-11, "{coordinates:?}: {error:e}");
    }
    Ok(())
}

// ------------------------------------------------------------ polarization

/// The in-plane Stokes vector of one hit, written out from vectors: the normal
/// from finite differences of the sag, the axes from a rotation matrix, the
/// bare interface from the textbook.
fn by_hand(sag: &dyn Fn(f64, f64) -> f64, x: f64, y: f64, k: &Vec3, e: &ComplexField, n2: f64) -> Stokes {
    let h = 1e-4;
    // Fourth-order differences.
    let slope = |f: &dyn Fn(f64) -> f64| (8.0 * (f(h) - f(-h)) - (f(2.0 * h) - f(-2.0 * h))) / (12.0 * h);
    let normal = Vec3::new(-slope(&|d| sag(x + d, y)), -slope(&|d| sag(x, y + d)), 1.0).normalize();
    let carry = Rotation3::rotation_between(&Vec3::z(), &normal).unwrap();
    let (ax, ay) = (carry * Vec3::x(), carry * Vec3::y());

    let cos1 = k.dot(&normal).abs();
    let s = k.cross(&normal).normalize();
    // The part of the refracted p field in the plane lies along the plane of
    // incidence, as the incident one does.
    let tangent = (k - normal * k.dot(&normal)).normalize();
    let p = tangent * cos1 - normal * (k.dot(&normal).signum() * (1.0 - cos1 * cos1).sqrt());
    let sin2 = (1.0 - cos1 * cos1).sqrt() / n2;
    let cos2 = (1.0 - sin2 * sin2).sqrt();
    let flux = n2 * cos2 / cos1;
    let ts = 2.0 * cos1 / (cos1 + n2 * cos2) * flux.sqrt();
    let tp = 2.0 * cos1 / (n2 * cos1 + cos2) * flux.sqrt();
    let along = |v: &Vec3| e.x * v.x + e.y * v.y + e.z * v.z;
    let (es, et) = (along(&s) * ts, along(&p) * tp * cos2);
    let (ex, ey) = (
        es * s.dot(&ax) + et * tangent.dot(&ax),
        es * s.dot(&ay) + et * tangent.dot(&ay),
    );
    let cross = ex.conj() * ey;
    Stokes {
        s0: ex.norm_sqr() + ey.norm_sqr(),
        s1: ex.norm_sqr() - ey.norm_sqr(),
        s2: 2.0 * cross.re,
        s3: 2.0 * cross.im,
    }
}

#[test]
fn polarization_on_a_conic_matches_a_vector_calculation() -> TestResult {
    let mut worst = 0.0_f64;
    for (radius, k) in [
        (7.0, 0.0),
        (-7.0, 0.0),
        (-6.0, -0.5),
        (5.0, -1.0),
        (-4.0, -2.2),
        (8.0, 1.4),
    ] {
        let sag = move |x: f64, y: f64| {
            let (c, r2) = (1.0 / radius, x * x + y * y);
            c * r2 / (1.0 + (1.0 - (1.0 + k) * c * c * r2).sqrt())
        };
        let scene = scene(Conic::from_radius(radius, k)?);
        let response = SensorResponse::new(Arc::new(FresnelCoating), n_glass(1.9));
        for (x, y, direction, e) in shots() {
            let mut map = SensorMap::new(
                0,
                square(4.0, 1),
                ProjectingSensor::new().with_response(response.clone()),
            )?;
            hit(&mut map, &scene, Vec3::new(x, y, sag(x, y)), direction, &e)?;
            let (got, want) = (map.stokes_map()[0], by_hand(&sag, x, y, &direction, &e, 1.9));
            for (got, want) in [
                (got.s0, want.s0),
                (got.s1, want.s1),
                (got.s2, want.s2),
                (got.s3, want.s3),
            ] {
                worst = worst.max((got - want).abs());
            }
        }
    }
    println!("worst Stokes error {worst:.2e}");
    assert!(worst < 1e-9, "{worst:e}");
    Ok(())
}

#[test]
fn the_eyebox_reads_arriving_light_the_same_on_any_surface() -> TestResult {
    // Its Stokes map turns the field from the ray to the detector's axis; the
    // surface in between must not matter.
    let sphere = Conic::sphere(-5.0)?;
    for (x, y, k, e) in shots().into_iter().filter(|shot| shot.2.z > 0.0) {
        let at = Vec3::new(x, y, sphere.sag(x, y).unwrap());
        for sub_bin in [SubBin::Nearest, SubBin::CloudInCell] {
            let scene = scene(sphere);
            let mut eyebox = Eyebox::new(0, 1, 1, (-4.0, 4.0), (-4.0, 4.0), 1, 1)?
                .with_sub_bin(sub_bin)
                .with_stokes();
            let power: f64 = e.iter().map(|z| z.norm_sqr()).sum();
            let ray = Ray::new(at - k * 1e-3, k, LAMBDA_NM, power)?;
            let config = TraceConfig::deterministic();
            let traced = Tracer::new(&scene, &config).trace_one_polarized_field(&ray, &e, 1)?;
            eyebox.accumulate(&scene, &traced.trace, 0, 0)?;
            let turn = Rotation3::rotation_between(&k, &Vec3::z()).unwrap();
            let (re, im) = (turn * e.map(|z| z.re), turn * e.map(|z| z.im));
            let (ex, ey) = (Index::new(re.x, im.x), Index::new(re.y, im.y));
            let cross = ex.conj() * ey;
            let got = eyebox.stokes_map(0, 0)?.unwrap()[0];
            close(got.s0, ex.norm_sqr() + ey.norm_sqr(), 1e-12, "S0");
            close(got.s1, ex.norm_sqr() - ey.norm_sqr(), 1e-12, "S1");
            close(got.s2, 2.0 * cross.re, 1e-12, "S2");
            close(got.s3, 2.0 * cross.im, 1e-12, "S3");
        }
    }
    Ok(())
}

#[test]
fn an_analyzer_follows_the_axes_of_the_surface() -> TestResult {
    // On the meridian through x, a polarizer along x' passes light polarized in
    // the plane of incidence and one along y' passes the other, at any slope.
    let r = 10.0;
    let scene = scene(Conic::sphere(-r)?);
    let centre = Vec3::new(0.0, 0.0, -r);
    for psi in [0.2_f64, 0.9, 1.4] {
        let k = Vec3::new(psi.sin(), 0.0, psi.cos());
        let in_plane = Vec3::new(psi.cos(), 0.0, -psi.sin());
        for (e, angle) in [(in_plane, 0.0), (Vec3::y(), FRAC_PI_2)] {
            let mut map = SensorMap::new(
                0,
                square(11.0, 1),
                ProjectingSensor::new().with_analyzer(Analyzer::linear(angle)?),
            )?;
            hit(&mut map, &scene, centre + k * r, k, &as_complex(&e))?;
            close(map.ledger().recorded, 1.0, 1e-12, "passed");
            close(map.stokes_map()[0].s0, 1.0, 1e-12, "exposed");
        }
        // Half of it at 45° to both.
        let e = (in_plane + Vec3::y()) * FRAC_1_SQRT_2;
        let mut map = SensorMap::new(
            0,
            square(11.0, 1),
            ProjectingSensor::new().with_analyzer(Analyzer::linear(0.0)?),
        )?;
        hit(&mut map, &scene, centre + k * r, k, &as_complex(&e))?;
        close(map.ledger().recorded, 0.5, 1e-12, "half");
    }
    Ok(())
}

// ---------------------------------------------------------------- refusals

#[test]
fn unsupported_detectors_are_refused() -> TestResult {
    let grid = square(2.0, 2);
    let refused = |scene: &Scene, coordinates: SensorCoordinates, words: &str| -> TestResult {
        let error = sensor_cell_areas_mm2(scene, 0, &grid, coordinates).expect_err(words);
        assert!(error.to_string().contains(words), "{error}");
        let mut map = SensorMap::new(0, grid, ProjectingSensor::new())?.with_coordinates(coordinates)?;
        let ray = Ray::new(Vec3::new(0.5, 0.4, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
        let config = TraceConfig::deterministic();
        let traced = Tracer::new(scene, &config).trace_one_polarized_field(&ray, &as_complex(&Vec3::x()), 1)?;
        let error = map.accumulate(scene, &traced.trace, LAMBDA_NM).expect_err(words);
        assert!(error.to_string().contains(words), "{error}");
        assert_eq!(map.ledger().incident, 0.0);
        Ok(())
    };
    // A cone has no normal at its tip.
    refused(&scene(Axicon::new(0.1, 0.0)?), PROJECTED, "smooth built-in shape")?;
    // Only a surface of revolution has one arc length per radius.
    let toric = scene(Biconic::from_radii(20.0, 0.0, 30.0, 0.0)?);
    refused(&toric, ARC, "surface of revolution")?;
    refused(&toric, angle_from(-20.0), "surface of revolution")?;
    // Seen from close behind the rim side, a deep bowl folds over.
    refused(&scene(Conic::sphere(-10.0)?), angle_from(3.0), "folds over")?;
    // A freeform that ends inside the map.
    let small = scene(Biconic::from_radii(2.2, 0.0, 2.2, 0.0)?);
    let error = sensor_cell_areas_mm2(&small, 0, &grid, PROJECTED).expect_err("it ends at 2.2 mm");
    assert!(error.to_string().contains("not defined"), "{error}");

    let map = SensorMap::new(0, grid, ProjectingSensor::new())?;
    for from in [0.0, f64::NAN, f64::INFINITY] {
        assert!(map.clone().with_coordinates(angle_from(from)).is_err());
    }
    let mut used = map;
    let sphere = scene(Conic::sphere(10.0)?);
    hit(&mut used, &sphere, Vec3::zeros(), Vec3::z(), &as_complex(&Vec3::x()))?;
    assert!(used.with_coordinates(ARC).is_err(), "the hits are already binned");
    Ok(())
}

#[test]
fn coherent_sums_refuse_a_curved_detector() -> TestResult {
    let flat = scene(Conic::plane());
    let launch = BeamLaunch::new(
        vec![
            Vec3::new(-1.0, -1.0, -5.0),
            Vec3::new(1.0, -1.0, -5.0),
            Vec3::new(1.0, 1.0, -5.0),
            Vec3::new(-1.0, 1.0, -5.0),
        ],
        Vec3::z(),
        LAMBDA_NM,
        1.0,
    )?
    .with_field(as_complex(&Vec3::x()));
    let config = BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
        .with_polarized(true);
    let trace = BeamTracer::new(&flat, &config)?.trace_field_with_phase(&launch)?;
    let curved = scene(Conic::sphere(50.0)?);
    assert!(BeamTracer::new(&curved, &config).is_err());
    for mode in [CoherenceMode::Incoherent, CoherenceMode::Coherent] {
        let detector = CoherenceDetector::new(0, 2, 2, (-1.0, 1.0), (-1.0, 1.0), mode)?;
        assert!(detector.clone().accumulate(&flat, &trace, 0, 0).is_ok());
        let error = detector.clone().accumulate(&curved, &trace, 0, 0).expect_err("curved");
        assert!(error.to_string().contains("curved"), "{error}");
        let mut sensed = detector.with_sensor(ProjectingSensor::new())?;
        assert!(sensed.accumulate(&curved, &trace, 0, 0).is_err());
    }
    Ok(())
}
