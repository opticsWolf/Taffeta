//! A tabulated sensor film against the film solved for every angle.
//!
//! The solved film ([`NavetteCoating`]) is the reference: `tests/sensor.rs`
//! checks it against the Airy formula. Here the same rays are read through both,
//! and the difference is measured against the table's resolution.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::f64::consts::TAU;
use std::sync::Arc;

use support::air;

use taffeta_coatings::{CoatingLut, EntranceLut, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::Coating;
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::irradiance::MapGrid;
use taffeta_core::material::Constant;
use taffeta_core::polarization::{ComplexField, as_complex};
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    Analyzer, ProjectingSensor, Scene, SceneSurface, SensorLedger, SensorMap, SensorResponse, TraceConfig, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;
type Fallible<T> = core::result::Result<T, Box<dyn std::error::Error>>;

/// Off every wavelength node of the tables below.
const WAVELENGTHS_NM: [f64; 4] = [451.3, 512.7, 586.9, 643.1];
const RAYS: usize = 400;

/// A silicon-like medium: dispersive, and absorbing if `k` is not zero.
#[derive(Debug)]
struct Silicon {
    k: f64,
}

impl Material for Silicon {
    fn nk(&self, wavelength_nm: f64) -> Index {
        let blue = (550.0 / wavelength_nm).powi(2);
        Index::new(3.6 + 0.45 * blue, self.k * blue)
    }

    fn name(&self) -> &str {
        "silicon-like"
    }
}

fn registry() -> MaterialRegistry {
    let absorber = Constant {
        name: "Cr".to_string(),
        index: Index::new(3.1, 3.3),
    };
    MaterialRegistry::new()
        .with(Arc::new(Constant::real("SiO2", 1.46)))
        .with(Arc::new(Constant::real("TiO2", 2.35)))
        .with(Arc::new(absorber))
}

/// Three films that read differently in reverse order.
fn dielectric() -> LayerStack {
    LayerStack::new(vec![
        LayerSpec::new("SiO2", 95.0),
        LayerSpec::new("TiO2", 60.0),
        LayerSpec::new("SiO2", 30.0),
    ])
}

fn absorbing() -> LayerStack {
    LayerStack::new(vec![
        LayerSpec::new("TiO2", 48.0),
        LayerSpec::new("Cr", 7.0),
        LayerSpec::new("SiO2", 90.0),
    ])
}

fn detector_scene() -> (Scene, usize) {
    let mut scene = Scene::new();
    let surface =
        Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing)).with_aperture(Aperture::rectangular(10.0, 10.0));
    let id = scene.push(SceneSurface::new(surface, air(), air()).detector());
    (scene, id)
}

/// The cone, read through `coating`: every direction is new, and the field has
/// a phase between s and p.
fn read(
    coating: Arc<dyn Coating>,
    medium: Arc<dyn Material>,
    half_angle_deg: f64,
    side: f64,
    wavelength_nm: f64,
) -> Fallible<SensorMap> {
    let (scene, id) = detector_scene();
    let sensor = ProjectingSensor::new()
        .with_response(SensorResponse::new(coating, medium))
        .with_analyzer_mosaic(2, Analyzer::linear_set().to_vec())?;
    let mut map = SensorMap::new(id, MapGrid::new((-2.0, 2.0), (-2.0, 2.0), 4, 4)?, sensor)?;
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config);
    let edge = half_angle_deg.to_radians().cos();
    #[allow(clippy::cast_precision_loss)]
    for i in 0..RAYS {
        let step = i as f64 + 0.5;
        // Three incommensurate sequences: angle, azimuth and place.
        let cos = 1.0 - (1.0 - edge) * step / RAYS as f64;
        let phi = TAU * (step * 0.618_033_988_75).fract();
        let at = |golden: f64| 3.8 * (step * golden).fract() - 1.9;
        let target = Vec3::new(at(0.754_877_666_2), at(0.569_840_290_99), 0.0);
        let sin = (1.0 - cos * cos).sqrt();
        let k = Vec3::new(sin * phi.cos(), sin * phi.sin(), side * cos);
        let s = Vec3::new(-phi.sin(), phi.cos(), 0.0);
        let p = k.cross(&s);
        let field: ComplexField = as_complex(&s) * Index::new(0.6, 0.0) + as_complex(&p) * Index::from_polar(0.8, 1.1);
        let ray = Ray::new(target - k * 3.0, k, wavelength_nm, 1.0)?;
        let traced = tracer.trace_one_polarized_field(&ray, &field, 1)?;
        map.accumulate(&scene, &traced.trace, wavelength_nm)?;
    }
    Ok(map)
}

fn destinations(ledger: &SensorLedger) -> [f64; 5] {
    [
        ledger.incident,
        ledger.response_loss,
        ledger.projected_away,
        ledger.analyzer_loss,
        ledger.recorded,
    ]
}

/// The largest differences between two maps, each over the mean power a cell
/// receives: signal, Stokes parameters, ledger entry over the incident power.
fn difference(got: &SensorMap, want: &SensorMap) -> [f64; 3] {
    let incident = want.ledger().incident;
    #[allow(clippy::cast_precision_loss)]
    let cell = incident / want.signal_map().len() as f64;
    let worst = |pairs: &mut dyn Iterator<Item = (f64, f64)>| pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    let signal = worst(&mut got.signal_map().iter().copied().zip(want.signal_map().iter().copied()));
    let stokes = worst(
        &mut got
            .stokes_map()
            .iter()
            .zip(want.stokes_map())
            .flat_map(|(a, b)| [(a.s0, b.s0), (a.s1, b.s1), (a.s2, b.s2), (a.s3, b.s3)]),
    );
    let ledger = worst(&mut destinations(got.ledger()).into_iter().zip(destinations(want.ledger())));
    assert!((got.ledger().accounted() - incident).abs() < 1e-10 * incident);
    [signal / cell, stokes / cell, ledger / incident]
}

/// The largest error of one hit's plane field up to `half_angle_deg`, phases
/// included, for unit incident power.
fn worst_hit(
    solved: &Arc<NavetteCoating>,
    table: &Arc<EntranceLut>,
    medium: &Arc<dyn Material>,
    half_angle_deg: f64,
    wavelength_nm: f64,
) -> Fallible<f64> {
    let film = |coating: Arc<dyn Coating>| {
        ProjectingSensor::new().with_response(SensorResponse::new(coating, Arc::clone(medium)))
    };
    let (exact, tabulated) = (film(solved.clone()), film(table.clone()));
    let mut worst = 0.0_f64;
    for i in 0..=300 {
        let (sin, cos) = (half_angle_deg * f64::from(i) / 300.0).to_radians().sin_cos();
        for side in [1.0, -1.0] {
            let k = Vec3::new(sin, 0.0, side * cos);
            let field = as_complex(&Vec3::y()) * Index::new(0.6, 0.0)
                + as_complex(&k.cross(&Vec3::y())) * Index::from_polar(0.8, 1.1);
            let read = |sensor: &ProjectingSensor| {
                sensor.expose(&Frame::identity(), &field, k, Index::new(1.0, 0.0), wavelength_nm)
            };
            let (want, got) = (read(&exact)?.field, read(&tabulated)?.field);
            let error = (want.ex - got.ex).norm_sqr() + (want.ey - got.ey).norm_sqr();
            worst = worst.max(error.sqrt());
        }
    }
    Ok(worst)
}

fn table(stack: LayerStack, medium: &dyn Material, intervals: usize, step_nm: f64) -> Fallible<EntranceLut> {
    let outside = Constant::real("air", 1.0);
    Ok(EntranceLut::build(stack, registry(), &outside, medium, |grid| {
        grid.wavelength_range_nm(440.0, 660.0, step_nm)
            .angle_intervals(intervals)
    })?)
}

/// Dielectric film on a transparent and on an absorbing medium, and an absorbing
/// film on an absorbing one.
fn cases() -> [(&'static str, LayerStack, f64); 3] {
    [
        ("dielectric film, clear medium", dielectric(), 0.0),
        ("dielectric film, absorbing medium", dielectric(), 0.05),
        ("absorbing film, absorbing medium", absorbing(), 0.05),
    ]
}

#[test]
fn a_tabulated_film_reads_like_the_solved_one() -> TestResult {
    // (angle intervals, wavelength step in nm, bound on the 30° cone)
    let grids = [(32, 8.0, 1e-3), (64, 4.0, 2e-4), (128, 2.0, 6e-5)];
    for (name, stack, k) in cases() {
        let medium: Arc<dyn Material> = Arc::new(Silicon { k });
        let tables = grids
            .iter()
            .map(|&(intervals, step, _)| Ok(Arc::new(table(stack.clone(), medium.as_ref(), intervals, step)?)))
            .collect::<Fallible<Vec<_>>>()?;
        for half_angle in [30.0, 80.0] {
            let mut worst = [[0.0_f64; 3]; 3];
            let mut hit = [0.0_f64; 3];
            for side in [1.0, -1.0] {
                for wavelength in WAVELENGTHS_NM {
                    let solved = Arc::new(NavetteCoating::new(stack.clone(), registry()));
                    let want = read(solved.clone(), Arc::clone(&medium), half_angle, side, wavelength)?;
                    // One film solve per new angle, none of them refused.
                    assert_eq!((solved.cache_len(), solved.errors()), (RAYS, 0));
                    for (worst, table) in worst.iter_mut().zip(&tables) {
                        let got = read(table.clone(), Arc::clone(&medium), half_angle, side, wavelength)?;
                        for (w, d) in worst.iter_mut().zip(difference(&got, &want)) {
                            *w = w.max(d);
                        }
                    }
                }
            }
            for wavelength in WAVELENGTHS_NM {
                let solved = Arc::new(NavetteCoating::new(stack.clone(), registry()));
                for (hit, table) in hit.iter_mut().zip(&tables) {
                    *hit = hit.max(worst_hit(&solved, table, &medium, half_angle, wavelength)?);
                }
            }
            for (((intervals, step, bound), [signal, stokes, ledger]), hit) in grids.iter().zip(worst).zip(hit) {
                println!(
                    "{name}, {half_angle} deg, {intervals} intervals, {step} nm: signal {signal:.1e}, stokes {stokes:.1e}, ledger {ledger:.1e}, one hit's field {hit:.1e}"
                );
                if half_angle == 30.0 {
                    assert!(
                        signal.max(stokes).max(ledger) < *bound && hit < 2.0 * bound,
                        "{name}, {intervals} intervals"
                    );
                }
            }
            // Halving both steps divides the error of a linear blend by four.
            assert!(
                worst[2][1] < worst[1][1] / 2.5 && worst[1][1] < worst[0][1] / 2.5,
                "{name}"
            );
        }
        // Reading solved nothing: the solves are the nodes and cell midpoints
        // of the build, whatever the number of hits.
        for table in tables {
            assert_eq!(table.fallbacks(), 0, "{name}");
            let solves = |front| {
                let (cos, wavelengths) = table.table(front).nodes();
                cos * wavelengths + (cos - 1) * (wavelengths - 1)
            };
            println!(
                "{name}: {} grid points solved to build, power error {:.1e}, amplitude error {:.1e}",
                solves(true) + solves(false),
                table.max_power_error(),
                table.max_error()
            );
        }
    }
    Ok(())
}

#[test]
fn the_two_arrivals_meet_the_films_in_opposite_order() -> TestResult {
    let medium: Arc<dyn Material> = Arc::new(Silicon { k: 0.05 });
    let table = Arc::new(table(dielectric(), medium.as_ref(), 128, 2.0)?);
    let front = read(table.clone(), Arc::clone(&medium), 30.0, 1.0, 512.7)?;
    let back = read(table, medium, 30.0, -1.0, 512.7)?;
    let (front, back) = (front.ledger().response_loss, back.ledger().response_loss);
    assert!(
        (front - back).abs() > 0.05 * front,
        "the film must tell the sides apart: {front} {back}"
    );
    Ok(())
}

#[test]
fn a_plain_table_serves_a_sensor_from_the_front_only() -> TestResult {
    let (outside, clear) = (Constant::real("air", 1.0), Silicon { k: 0.0 });
    let grid = |medium: &dyn Material| {
        CoatingLut::builder(dielectric(), registry(), &outside, medium)
            .wavelength_range_nm(500.0, 520.0, 2.0)
            .build()
    };
    let plain: Arc<dyn Coating> = Arc::new(grid(&clear)?);
    let medium: Arc<dyn Material> = Arc::new(clear);
    assert!(read(Arc::clone(&plain), Arc::clone(&medium), 30.0, 1.0, 511.0).is_ok());
    // Its back side is light leaving the sensor medium: refused, not misread.
    let refused = read(plain, medium, 30.0, -1.0, 511.0).expect_err("the media are swapped");
    assert!(refused.to_string().contains("outside the tabulated grid"), "{refused}");
    // An absorbing medium cannot be the start of that light.
    assert!(grid(&Silicon { k: 0.05 }).is_err());
    Ok(())
}

#[test]
fn a_query_outside_the_table_is_an_error_and_leaves_the_map_alone() -> TestResult {
    let outside = Constant::real("air", 1.0);
    let medium: Arc<dyn Material> = Arc::new(Silicon { k: 0.05 });
    // Angles to 30° only.
    let nodes =
        (0..=32).map(|i| 30.0_f64.to_radians().cos() + (1.0 - 30.0_f64.to_radians().cos()) * f64::from(i) / 32.0);
    let cos: Vec<f64> = nodes.map(|c: f64| c.min(1.0)).collect();
    let table = Arc::new(EntranceLut::build(
        dielectric(),
        registry(),
        &outside,
        medium.as_ref(),
        |grid| {
            grid.wavelength_range_nm(500.0, 520.0, 2.0)
                .angles_cos(cos.iter().copied())
        },
    )?);
    let shoot = |map: &mut SensorMap, scene: &Scene, degrees: f64, wavelength: f64| -> Fallible<()> {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let k = Vec3::new(sin, 0.0, cos);
        let ray = Ray::new(-k, k, wavelength, 1.0)?;
        let config = TraceConfig::deterministic();
        let traced = Tracer::new(scene, &config).trace_one_polarized_field(&ray, &as_complex(&Vec3::y()), 1)?;
        Ok(map.accumulate(scene, &traced.trace, wavelength)?)
    };
    let empty = |medium: Arc<dyn Material>| -> Fallible<SensorMap> {
        let sensor = ProjectingSensor::new().with_response(SensorResponse::new(table.clone(), medium));
        Ok(SensorMap::new(
            0,
            MapGrid::new((-1.0, 1.0), (-1.0, 1.0), 1, 1)?,
            sensor,
        )?)
    };
    let (scene, _) = detector_scene();
    let mut map = empty(Arc::clone(&medium))?;
    shoot(&mut map, &scene, 29.9, 511.0)?;
    let before = (map.signal_map().to_vec(), *map.ledger());
    for (degrees, wavelength) in [(30.1, 511.0), (10.0, 499.9), (10.0, 520.1)] {
        assert!(
            shoot(&mut map, &scene, degrees, wavelength).is_err(),
            "{degrees} {wavelength}"
        );
    }
    assert_eq!(before, (map.signal_map().to_vec(), *map.ledger()));

    // Another sensor medium than the tabulated one.
    let mut other = empty(Arc::new(Constant::real("other", 3.9)))?;
    assert!(shoot(&mut other, &scene, 10.0, 511.0).is_err());
    assert_eq!(table.fallbacks(), 0, "a sensor never gets a silent exact solve");
    Ok(())
}
