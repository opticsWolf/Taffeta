//! Acceptance tests for the D1 projecting sensor: parity with the eyebox at
//! normal incidence, closed forms at oblique incidence, a plane-fixed analyzer,
//! the sensor's own interface, and Stokes recovery by a polarimetric pixel.
//!
//! Every expected value is written out here from the geometry and the textbook
//! Fresnel equations, not read back from the sensor.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::{Coating, FresnelCoating, IdealCoating, Reversed};
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::irradiance::{MapGrid, SubBin};
use taffeta_core::material::Constant;
use taffeta_core::polarization::{ComplexField, JonesMatrix, JonesVector, Stokes, as_complex};
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    Analyzer, Eyebox, Obliquity, ProjectingSensor, Scene, SceneSurface, SensorMap, SensorResponse, TraceConfig, Tracer,
    recover_linear_stokes, recover_stokes,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;
type Fallible<T> = core::result::Result<T, Box<dyn std::error::Error>>;

const TOL: f64 = 1e-13;

fn c(re: f64, im: f64) -> Index {
    Index::new(re, im)
}

fn detector_scene(frame: Frame) -> (Scene, usize) {
    let mut scene = Scene::new();
    let id = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(frame)
                .with_aperture(Aperture::rectangular(10.0, 10.0)),
            air(),
            air(),
        )
        .detector(),
    );
    (scene, id)
}

/// One ray to detector-local `(x, y)`, travelling along local `k`, with field
/// `e` in local coordinates.
struct Shot {
    at: [f64; 2],
    k: Vec3,
    e: ComplexField,
}

fn shoot(scene: &Scene, id: usize, shot: &Shot) -> Fallible<taffeta_waveguide::PolarizedTraceResult> {
    let frame = &scene.surface(id).unwrap().surface.frame;
    let power: f64 = shot.e.iter().map(|z| z.norm_sqr()).sum();
    let target = Vec3::new(shot.at[0], shot.at[1], 0.0);
    let ray = Ray::new(
        frame.to_global_point(target - shot.k * 3.0),
        frame.to_global_direction(shot.k),
        LAMBDA_NM,
        power,
    )?;
    let axes = [Vec3::x(), Vec3::y(), Vec3::z()].map(|a| frame.to_global_direction(a));
    let field = as_complex(&axes[0]) * shot.e.x + as_complex(&axes[1]) * shot.e.y + as_complex(&axes[2]) * shot.e.z;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(scene, &config).trace_one_polarized_field(&ray, &field, 1)?;
    assert_eq!(traced.trace.detector_hits.len(), 1);
    Ok(traced)
}

/// Exposes a one-cell sensor to one ray.
fn read(sensor: ProjectingSensor, k: Vec3, e: ComplexField) -> Fallible<SensorMap> {
    let (scene, id) = detector_scene(Frame::identity());
    let mut map = SensorMap::new(id, one_cell()?, sensor)?;
    map.accumulate(
        &scene,
        &shoot(&scene, id, &Shot { at: [0.0; 2], k, e })?.trace,
        LAMBDA_NM,
    )?;
    assert_ledger(&map);
    Ok(map)
}

fn one_cell() -> Fallible<MapGrid> {
    Ok(MapGrid::new((-1.0, 1.0), (-1.0, 1.0), 1, 1)?)
}

fn assert_ledger(map: &SensorMap) {
    let ledger = map.ledger();
    close(ledger.accounted(), ledger.incident, 1e-13, "ledger");
    close(map.signal_map().iter().sum(), ledger.recorded, 1e-13, "recorded");
}

#[track_caller]
fn close(got: f64, want: f64, tol: f64, what: &str) {
    assert!((got - want).abs() <= tol, "{what}: {got:.17} vs {want:.17}");
}

#[track_caller]
fn close_stokes(got: &Stokes, want: &Stokes, tol: f64) {
    close(got.s0, want.s0, tol, "S0");
    close(got.s1, want.s1, tol, "S1");
    close(got.s2, want.s2, tol, "S2");
    close(got.s3, want.s3, tol, "S3");
}

/// Local direction at polar angle `theta` and azimuth `phi`, with its textbook
/// `ŝ` (in the plane) and `p̂` (leaning along `+t̂` in the plane).
fn wave(theta: f64, phi: f64) -> (Vec3, Vec3, Vec3) {
    let (st, ct) = theta.sin_cos();
    let (sp, cp) = phi.sin_cos();
    (
        Vec3::new(st * cp, st * sp, ct),
        Vec3::new(-sp, cp, 0.0),
        Vec3::new(ct * cp, ct * sp, -st),
    )
}

fn mix(s_hat: &Vec3, p_hat: &Vec3, s: Index, p: Index) -> ComplexField {
    as_complex(s_hat) * s + as_complex(p_hat) * p
}

/// Textbook `(T_s, T_p, cos θ₂)` of a bare interface from air.
fn fresnel_t(n: f64, theta: f64) -> (f64, f64, f64) {
    let c1 = theta.cos();
    let c2 = (1.0 - (theta.sin() / n).powi(2)).sqrt();
    let ts = 2.0 * c1 / (c1 + n * c2);
    let tp = 2.0 * c1 / (n * c1 + c2);
    let flux = n * c2 / c1;
    (ts * ts * flux, tp * tp * flux, c2)
}

#[test]
fn normal_incidence_equals_the_rotation_eyebox() -> TestResult {
    let states = [
        JonesVector::linear_horizontal(),
        JonesVector::linear_45(),
        JonesVector::circular_left(),
        JonesVector::new(c(0.7, 0.1), c(-0.2, 0.9)),
    ];
    // A tilted, displaced detector: parity is about the detector's own axes.
    let frame = Frame::from_tilts_deg(Vec3::new(1.0, -2.0, 4.0), 21.0, -34.0, 57.0)?;
    let (scene, id) = detector_scene(frame);
    for sub_bin in [SubBin::Nearest, SubBin::CloudInCell] {
        let mut eyebox = Eyebox::new(id, 5, 4, (-2.0, 2.0), (-2.0, 2.0), 1, 1)?
            .with_sub_bin(sub_bin)
            .with_stokes();
        let grid = MapGrid::new((-2.0, 2.0), (-2.0, 2.0), 5, 4)?;
        // Cosine is one at normal incidence, so it must not change anything.
        let sensor = ProjectingSensor::new().with_obliquity(Obliquity::Cosine)?;
        let mut map = SensorMap::new(id, grid, sensor)?.with_sub_bin(sub_bin);
        for (i, state) in states.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let at = [-1.3 + 0.8 * i as f64, 0.9 - 0.7 * i as f64];
            let e = mix(&Vec3::x(), &Vec3::y(), state.ex, state.ey);
            let traced = shoot(&scene, id, &Shot { at, k: Vec3::z(), e })?;
            eyebox.accumulate(&scene, &traced.trace, 0, 0)?;
            map.accumulate(&scene, &traced.trace, LAMBDA_NM)?;
        }
        assert_ledger(&map);
        let rotated = eyebox.stokes_map(0, 0)?.expect("stokes were requested");
        assert!(rotated.iter().filter(|s| s.s0 > 0.0).count() >= states.len());
        for ((energy, want), (signal, got)) in eyebox
            .map(0, 0)?
            .iter()
            .zip(rotated)
            .zip(map.signal_map().iter().zip(map.stokes_map()))
        {
            close(*signal, *energy, TOL, "signal");
            close_stokes(got, want, TOL);
        }
        close(map.ledger().projected_away, 0.0, TOL, "axial power");
    }
    Ok(())
}

#[test]
fn arrival_from_behind_keeps_the_detector_axes() -> TestResult {
    // +45° in the detector plane is +45° from either side; the eyebox's
    // half-turn frame calls it −45° for light along −z.
    let (scene, id) = detector_scene(Frame::identity());
    let e = mix(
        &Vec3::x(),
        &Vec3::y(),
        c(FRAC_1_SQRT_2, 0.0),
        c(0.0, FRAC_1_SQRT_2) + 0.3,
    );
    let traced = shoot(
        &scene,
        id,
        &Shot {
            at: [0.0; 2],
            k: -Vec3::z(),
            e,
        },
    )?;
    let mut eyebox = Eyebox::new(id, 1, 1, (-1.0, 1.0), (-1.0, 1.0), 1, 1)?.with_stokes();
    eyebox.accumulate(&scene, &traced.trace, 0, 0)?;
    let rotated = eyebox.stokes_map(0, 0)?.expect("stokes were requested")[0];
    let mut map = SensorMap::new(id, one_cell()?, ProjectingSensor::new())?;
    map.accumulate(&scene, &traced.trace, LAMBDA_NM)?;
    let want = JonesVector::new(e.x, e.y).stokes();
    assert!(want.s2.abs() > 0.1 && want.s3.abs() > 0.1);
    close_stokes(&map.stokes_map()[0], &want, TOL);
    close_stokes(
        &rotated,
        &Stokes {
            s2: -want.s2,
            s3: -want.s3,
            ..want
        },
        TOL,
    );
    Ok(())
}

#[test]
fn oblique_projection_and_obliquity_match_the_closed_form() -> TestResult {
    let (s, p) = (c(0.6, 0.2), c(-0.3, 0.7));
    let incident = s.norm_sqr() + p.norm_sqr();
    for deg in [5.0_f64, 30.0, 60.0, 80.0] {
        let theta = deg.to_radians();
        let cos = theta.cos();
        for phi in [0.0, 0.7, FRAC_PI_2, 2.9] {
            let (k, s_hat, p_hat) = wave(theta, phi);
            for (obliquity, factor) in [
                (Obliquity::Uniform, 1.0),
                (Obliquity::Cosine, cos),
                (Obliquity::CosinePower(3.0), cos.powi(3)),
            ] {
                let sensor = ProjectingSensor::new().with_obliquity(obliquity)?;
                let map = read(sensor, k, mix(&s_hat, &p_hat, s, p))?;
                // In the plane: E_s along (−sinφ, cosφ), cosθ·E_p along (cosφ, sinφ).
                let (sp, cp) = phi.sin_cos();
                let plane = JonesVector::new(p * (cos * cp) - s * sp, p * (cos * sp) + s * cp);
                let mut want = plane.stokes();
                want.s0 *= factor;
                want.s1 *= factor;
                want.s2 *= factor;
                want.s3 *= factor;
                close_stokes(&map.stokes_map()[0], &want, TOL);
                let kept = s.norm_sqr() + cos * cos * p.norm_sqr();
                close(map.signal_map()[0], factor * kept, TOL, "signal");
                let ledger = map.ledger();
                close(ledger.incident, incident, TOL, "incident");
                close(
                    ledger.projected_away,
                    theta.sin().powi(2) * p.norm_sqr(),
                    TOL,
                    "axial power",
                );
                close(ledger.obliquity_loss, (1.0 - factor) * kept, TOL, "obliquity loss");
            }
        }
    }
    Ok(())
}

#[test]
fn a_plane_fixed_analyzer_follows_malus_at_oblique_incidence() -> TestResult {
    let theta = 50.0_f64.to_radians();
    // Plane of incidence x–z: p̂ projects on +x, ŝ is +y.
    let (k, s_hat, p_hat) = wave(theta, 0.0);
    let (s, p) = (0.6, 0.8);
    for deg in [0.0_f64, 20.0, 45.0, 90.0, 135.0, 170.0] {
        let alpha = deg.to_radians();
        let sensor = ProjectingSensor::new().with_analyzer(Analyzer::linear(alpha)?);
        let map = read(sensor, k, mix(&s_hat, &p_hat, c(s, 0.0), c(p, 0.0)))?;
        let amplitude = p * theta.cos() * alpha.cos() + s * alpha.sin();
        close(map.signal_map()[0], amplitude.powi(2), TOL, "Malus");
        let kept = s * s + (p * theta.cos()).powi(2);
        close(
            map.ledger().analyzer_loss,
            kept - amplitude.powi(2),
            TOL,
            "analyzer loss",
        );
    }
    Ok(())
}

#[test]
fn a_bare_sensor_interface_matches_textbook_fresnel() -> TestResult {
    let (s, p) = (c(0.6, 0.0), c(0.0, 0.8));
    for n in [1.5, 4.0] {
        for deg in [0.0_f64, 40.0, 75.0] {
            let theta = deg.to_radians();
            let (k, s_hat, p_hat) = wave(theta, 0.4);
            let sensor =
                ProjectingSensor::new().with_response(SensorResponse::new(Arc::new(FresnelCoating), n_glass(n)));
            let map = read(sensor, k, mix(&s_hat, &p_hat, s, p))?;
            let (t_s, t_p, cos_t) = fresnel_t(n, theta);
            // The refracted field is what the plane inside the sensor sees.
            let admitted = t_s * 0.36 + t_p * 0.64;
            let want = t_s * 0.36 + t_p * 0.64 * cos_t * cos_t;
            close(map.signal_map()[0], want, 1e-12, "signal");
            close(map.ledger().response_loss, 1.0 - admitted, 1e-12, "reflected");
            close(map.ledger().projected_away, admitted - want, 1e-12, "axial power");
        }
    }
    // Brewster's angle admits all of p and nothing is reflected.
    let (k, _, p_hat) = wave(1.5_f64.atan(), 0.0);
    let sensor = ProjectingSensor::new().with_response(SensorResponse::new(Arc::new(FresnelCoating), n_glass(1.5)));
    let map = read(sensor, k, as_complex(&p_hat))?;
    close(map.ledger().response_loss, 0.0, 1e-12, "Brewster reflection");
    Ok(())
}

#[test]
fn an_index_matched_interface_is_the_bare_projection() -> TestResult {
    let theta = 65.0_f64.to_radians();
    for phi in [0.0, 1.1, 4.0] {
        let (k, s_hat, p_hat) = wave(theta, phi);
        for k_z in [1.0, -1.0] {
            // Mirror the wave in the detector plane for arrival from behind.
            let flip = |v: Vec3| Vec3::new(v.x, v.y, v.z * k_z);
            let e = mix(&flip(s_hat), &flip(p_hat), c(0.6, 0.2), c(-0.3, 0.7));
            let bare = read(ProjectingSensor::new(), flip(k), e)?;
            let matched = ProjectingSensor::new().with_response(SensorResponse::new(Arc::new(FresnelCoating), air()));
            let matched = read(matched, flip(k), e)?;
            close_stokes(&matched.stokes_map()[0], &bare.stokes_map()[0], 1e-12);
        }
    }
    Ok(())
}

/// A 90 nm n = 2 film on an n = 4 sensor, listed air → sensor.
fn thin_film() -> (NavetteCoating, Arc<dyn Material>) {
    let film: Arc<dyn Material> = Arc::new(Constant::real("film", 2.0));
    let medium: Arc<dyn Material> = Arc::new(Constant::real("sensor", 4.0));
    let registry = MaterialRegistry::new().with(film).with(medium.clone());
    let stack = LayerStack::new(vec![LayerSpec::new("film", 90.0)]);
    (NavetteCoating::new(stack, registry), medium)
}

#[test]
fn a_thin_film_sensor_matches_the_airy_formula() -> TestResult {
    let (coating, medium) = thin_film();
    let coating: Arc<dyn Coating> = Arc::new(coating);
    let sensor = ProjectingSensor::new().with_response(SensorResponse::new(coating, medium));
    for deg in [0.0_f64, 35.0, 70.0] {
        let theta = deg.to_radians();
        let cos_in = |n: f64| (1.0 - (theta.sin() / n).powi(2)).sqrt();
        let (n, cos) = ([1.0, 2.0, 4.0], [theta.cos(), cos_in(2.0), cos_in(4.0)]);
        // Airy sum of a single film from the tilted admittances of each channel.
        let airy = |eta: [f64; 3]| {
            let phase = std::f64::consts::TAU * n[1] * 90.0 * cos[1] / LAMBDA_NM;
            let (t12, t23) = (2.0 * eta[0] / (eta[0] + eta[1]), 2.0 * eta[1] / (eta[1] + eta[2]));
            let (r12, r23) = (
                (eta[0] - eta[1]) / (eta[0] + eta[1]),
                (eta[1] - eta[2]) / (eta[1] + eta[2]),
            );
            let t = Index::from_polar(t12 * t23, phase) / (Index::from_polar(r12 * r23, 2.0 * phase) + 1.0);
            t.norm_sqr() * eta[2] / eta[0]
        };
        let t_s = airy([0, 1, 2].map(|i| n[i] * cos[i]));
        let t_p = airy([0, 1, 2].map(|i| n[i] / cos[i]));
        let (k, s_hat, p_hat) = wave(theta, 1.3);
        let map = read(sensor.clone(), k, as_complex(&s_hat))?;
        close(map.signal_map()[0], t_s, 1e-9, "T_s");
        let map = read(sensor.clone(), k, as_complex(&p_hat))?;
        close(map.signal_map()[0], t_p * cos[2] * cos[2], 1e-9, "T_p cos²θ₂");
        close(map.ledger().response_loss, 1.0 - t_p, 1e-9, "p loss");
        // The s–p phase survives: the plane field stays a pure state.
        let map = read(
            sensor.clone(),
            k,
            mix(&s_hat, &p_hat, c(FRAC_1_SQRT_2, 0.0), c(FRAC_1_SQRT_2, 0.0)),
        )?;
        close(map.stokes_map()[0].degree_of_polarization(), 1.0, 1e-12, "purity");
    }
    Ok(())
}

#[test]
fn a_coating_with_powers_only_and_a_refusal() -> TestResult {
    // A power split without phase contributes its transmittance.
    let half = SensorResponse::new(Arc::new(IdealCoating::splitter(0.5)), air());
    let map = read(
        ProjectingSensor::new().with_response(half),
        Vec3::z(),
        as_complex(&Vec3::x()),
    )?;
    close(map.signal_map()[0], 0.5, TOL, "splitter");

    // A stack naming an unknown material is an error, and leaves the map alone.
    let stack = LayerStack::new(vec![LayerSpec::new("missing", 90.0)]);
    let coating = Arc::new(Reversed::new(Arc::new(NavetteCoating::new(
        stack,
        MaterialRegistry::new(),
    ))));
    let sensor = ProjectingSensor::new().with_response(SensorResponse::new(coating, n_glass(4.0)));
    let (scene, id) = detector_scene(Frame::identity());
    let traced = shoot(
        &scene,
        id,
        &Shot {
            at: [0.0; 2],
            k: Vec3::z(),
            e: as_complex(&Vec3::x()),
        },
    )?;
    let mut map = SensorMap::new(id, one_cell()?, sensor)?;
    let error = map.accumulate(&scene, &traced.trace, LAMBDA_NM).unwrap_err();
    assert!(error.to_string().contains("sensor response"), "{error}");
    close(map.ledger().incident, 0.0, 0.0, "untouched ledger");
    Ok(())
}

/// Lights every cell of a tile with the same incoherent mixture of fields.
fn expose_tile(columns: usize, analyzers: &[Analyzer], k: Vec3, parts: &[ComplexField]) -> Fallible<SensorMap> {
    let rows = analyzers.len() / columns;
    #[allow(clippy::cast_precision_loss)]
    let grid = MapGrid::new((0.0, columns as f64), (0.0, rows as f64), columns, rows)?;
    let (scene, id) = detector_scene(Frame::identity());
    let sensor = ProjectingSensor::new().with_analyzer_mosaic(columns, analyzers.to_vec())?;
    let mut map = SensorMap::new(id, grid, sensor)?;
    for iy in 0..rows {
        for ix in 0..columns {
            for e in parts {
                #[allow(clippy::cast_precision_loss)]
                let at = [ix as f64 + 0.5, iy as f64 + 0.5];
                let traced = shoot(&scene, id, &Shot { at, k, e: *e })?;
                map.accumulate(&scene, &traced.trace, LAMBDA_NM)?;
            }
        }
    }
    assert_ledger(&map);
    Ok(map)
}

#[test]
fn a_polarimetric_pixel_recovers_a_known_stokes_input() -> TestResult {
    // An elliptical state plus an incoherent linear one: partially polarized.
    let a = [c(0.8, 0.0), c(0.1, 0.5)];
    let b = [c(0.3, 0.0), c(-0.4, 0.0)];
    // |a|² etc. by hand: S₂ = 2 Re(E_x E_y*), S₃ = −2 Im(E_x E_y*).
    let want = Stokes {
        s0: (0.64 + 0.26) + (0.09 + 0.16),
        s1: (0.64 - 0.26) + (0.09 - 0.16),
        s2: 2.0 * 0.8 * 0.1 - 2.0 * 0.3 * 0.4,
        s3: 2.0 * 0.8 * 0.5,
    };
    assert!(want.degree_of_polarization() < 0.95);
    let parts = [a, b].map(|[x, y]| mix(&Vec3::x(), &Vec3::y(), x, y));

    let full = expose_tile(3, &Analyzer::full_set(), Vec3::z(), &parts)?;
    let readings: [f64; 6] = full.signal_map().try_into()?;
    close_stokes(&recover_stokes(readings), &want, TOL);

    let linear = expose_tile(2, &Analyzer::linear_set(), Vec3::z(), &parts)?;
    let readings: [f64; 4] = linear.signal_map().try_into()?;
    let [s0, s1, s2] = recover_linear_stokes(readings);
    close(s0, want.s0, TOL, "S0");
    close(s1, want.s1, TOL, "S1");
    close(s2, want.s2, TOL, "S2");

    // The same six channels measured at one place.
    let readings = Analyzer::full_set().map(|analyzer| linear.channel(&analyzer)[0]);
    close_stokes(&recover_stokes(readings), &want, TOL);

    // Tilted by 40° about y, a pixel recovers the in-plane state: E_x → cosθ·E_x.
    let (k, s_hat, p_hat) = wave(40.0_f64.to_radians(), 0.0);
    let tilted = [a, b].map(|[x, y]| mix(&p_hat, &s_hat, x, y));
    let map = expose_tile(3, &Analyzer::full_set(), k, &tilted)?;
    let got = recover_stokes(map.signal_map().try_into()?);
    let cos = 40.0_f64.to_radians().cos();
    let (xx, yy) = (cos * cos * (0.64 + 0.09), 0.26 + 0.16);
    let projected = Stokes {
        s0: xx + yy,
        s1: xx - yy,
        s2: cos * want.s2,
        s3: cos * want.s3,
    };
    close_stokes(&got, &projected, TOL);
    Ok(())
}

#[test]
fn hits_add_as_powers_whatever_their_phase() -> TestResult {
    // The D2 isolation contract: without a coherence detector nothing
    // interferes, so opposite fields double the power instead of cancelling.
    let (scene, id) = detector_scene(Frame::identity());
    let e = as_complex(&Vec3::x());
    let mut map = SensorMap::new(id, one_cell()?, ProjectingSensor::new())?;
    for field in [e, -e, e * c(0.0, 1.0)] {
        let traced = shoot(
            &scene,
            id,
            &Shot {
                at: [0.0; 2],
                k: Vec3::z(),
                e: field,
            },
        )?;
        map.accumulate(&scene, &traced.trace, LAMBDA_NM)?;
    }
    close(map.signal_map()[0], 3.0, TOL, "three unit powers");
    // The two states of unpolarized light add to an unpolarized reading.
    let mut map = SensorMap::new(id, one_cell()?, ProjectingSensor::new())?;
    for axis in [Vec3::x(), Vec3::y()] {
        let shot = Shot {
            at: [0.0; 2],
            k: Vec3::z(),
            e: as_complex(&axis),
        };
        map.accumulate(&scene, &shoot(&scene, id, &shot)?.trace, LAMBDA_NM)?;
    }
    close(map.stokes_map()[0].degree_of_polarization(), 0.0, TOL, "unpolarized");
    Ok(())
}

#[test]
fn invalid_models_and_scalar_hits_are_refused() -> TestResult {
    assert!(
        ProjectingSensor::new()
            .with_obliquity(Obliquity::CosinePower(-1.0))
            .is_err()
    );
    assert!(
        ProjectingSensor::new()
            .with_obliquity(Obliquity::CosinePower(f64::NAN))
            .is_err()
    );
    assert!(Analyzer::linear(f64::NAN).is_err());
    let huge = c(1e300, 0.0);
    assert!(Analyzer::from_jones(JonesMatrix::new(huge, huge, huge, huge)).is_err());
    let huge_grid = MapGrid {
        nx: usize::MAX,
        ny: 2,
        ..one_cell()?
    };
    assert!(SensorMap::new(0, huge_grid, ProjectingSensor::new()).is_err());
    let set = Analyzer::linear_set();
    assert!(ProjectingSensor::new().with_analyzer_mosaic(0, set.to_vec()).is_err());
    assert!(ProjectingSensor::new().with_analyzer_mosaic(3, set.to_vec()).is_err());
    assert!(ProjectingSensor::new().with_analyzer_mosaic(1, Vec::new()).is_err());
    assert!(Analyzer::from_jones(JonesMatrix::from_transmissions(1.1, 0.0)).is_err());
    let leaky = Analyzer::from_jones(JonesMatrix::from_transmissions(0.9, 0.1))?;
    close(leaky.power(&JonesVector::linear_45().stokes()), 0.41, TOL, "leaky");

    let (scene, id) = detector_scene(Frame::identity());
    let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let config = TraceConfig::deterministic();
    let scalar = Tracer::new(&scene, &config).trace_one(&ray, 1)?;
    let mut map = SensorMap::new(id, one_cell()?, ProjectingSensor::new())?;
    assert!(map.accumulate(&scene, &scalar, LAMBDA_NM).is_err());
    assert!(
        SensorMap::new(id + 1, one_cell()?, ProjectingSensor::new())?
            .accumulate(&scene, &scalar, LAMBDA_NM)
            .is_err()
    );

    // A hit off the map is booked outside, not lost.
    let shot = Shot {
        at: [5.0, 0.0],
        k: Vec3::z(),
        e: as_complex(&Vec3::x()),
    };
    map.accumulate(&scene, &shoot(&scene, id, &shot)?.trace, LAMBDA_NM)?;
    close(map.ledger().outside, 1.0, TOL, "outside");
    assert_ledger(&map);
    Ok(())
}
