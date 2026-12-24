//! The D1 projecting sensor on an absorbing sensor medium.
//!
//! Every expected value is written out here from the textbook complex Fresnel
//! equations for light from air onto `n + ik`, not read back from the crate.
//! The convention is that of `docs/d1-sensor-report.md`, sections 2 and 4:
//!
//! * the interface admits the flux `T`, with the phase of the transmission
//!   amplitude, and reflects the rest;
//! * the sensor reads the in-plane part of the refracted field. For p that is
//!   the fraction `cos θ₂ / √(|cos θ₂|² + |sin θ₂|²)` of the normalized
//!   complex p axis, and the axial rest is projected away.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use support::{LAMBDA_NM, air};

use taffeta_core::coating::FresnelCoating;
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::irradiance::MapGrid;
use taffeta_core::polarization::{ComplexField, as_complex};
use taffeta_core::{Aperture, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{ProjectingSensor, Scene, SceneSurface, SensorMap, SensorResponse, TraceConfig, Tracer};

type Fallible<T> = core::result::Result<T, Box<dyn std::error::Error>>;

const TOL: f64 = 1e-12;

/// A sensor medium of constant complex index.
#[derive(Debug)]
struct Absorber(Index);

impl Material for Absorber {
    fn nk(&self, _wavelength_nm: f64) -> Index {
        self.0
    }

    fn name(&self) -> &str {
        "absorber"
    }
}

/// What the textbook says about one hit from air.
struct Textbook {
    reflected: f64,
    admitted: f64,
    /// Coefficient of the plane field along `ŝ`.
    along_s: Index,
    /// Coefficient of the plane field along `t̂`.
    along_t: Index,
    projected_away: f64,
}

fn textbook(n: Index, theta: f64, e_s: Index, e_p: Index) -> Textbook {
    let one = Index::new(1.0, 0.0);
    let cos1 = Index::new(theta.cos(), 0.0);
    let sin2 = Index::new(theta.sin(), 0.0) / n;
    // The principal root is the decaying wave for n + ik with k > 0.
    let cos2 = (one - sin2 * sin2).sqrt();
    assert!((n * cos2).im >= 0.0, "the transmitted wave must decay");

    let r_s = (cos1 - n * cos2) / (cos1 + n * cos2);
    let r_p = (n * cos1 - cos2) / (n * cos1 + cos2);
    let t_s = 2.0 * cos1 / (cos1 + n * cos2);
    let t_p = 2.0 * cos1 / (n * cos1 + cos2);
    let flux_s = t_s.norm_sqr() * (n * cos2).re / cos1.re;
    let flux_p = t_p.norm_sqr() * (n.conj() * cos2).re / cos1.re;
    // The equations must conserve energy on their own.
    assert!((r_s.norm_sqr() + flux_s - 1.0).abs() < 1e-14, "s: R + T");
    assert!((r_p.norm_sqr() + flux_p - 1.0).abs() < 1e-14, "p: R + T");

    let length = (cos2.norm_sqr() + sin2.norm_sqr()).sqrt();
    let amplitude_s = e_s * Index::from_polar(flux_s.sqrt(), t_s.arg());
    let amplitude_p = e_p * Index::from_polar(flux_p.sqrt(), t_p.arg());
    Textbook {
        reflected: r_s.norm_sqr() * e_s.norm_sqr() + r_p.norm_sqr() * e_p.norm_sqr(),
        admitted: flux_s * e_s.norm_sqr() + flux_p * e_p.norm_sqr(),
        along_s: amplitude_s,
        along_t: amplitude_p * cos2 / length,
        projected_away: amplitude_p.norm_sqr() * sin2.norm_sqr() / (length * length),
    }
}

/// The states, as `(E_s, E_p)` of unit power except the last.
fn states() -> [(&'static str, Index, Index); 5] {
    let c = Index::new;
    [
        ("s", c(1.0, 0.0), c(0.0, 0.0)),
        ("p", c(0.0, 0.0), c(1.0, 0.0)),
        ("linear 45", c(FRAC_1_SQRT_2, 0.0), c(FRAC_1_SQRT_2, 0.0)),
        ("circular", c(FRAC_1_SQRT_2, 0.0), c(0.0, FRAC_1_SQRT_2)),
        ("elliptic", c(0.7, 0.1), c(-0.2, 0.9)),
    ]
}

fn detector_scene() -> (Scene, usize) {
    let mut scene = Scene::new();
    let id = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::identity())
                .with_aperture(Aperture::rectangular(10.0, 10.0)),
            air(),
            air(),
        )
        .detector(),
    );
    (scene, id)
}

#[derive(Default)]
struct Worst {
    power: f64,
    field: f64,
    ledger: f64,
}

#[track_caller]
fn check(worst: &mut f64, got: f64, want: f64, what: &str) {
    let error = (got - want).abs();
    *worst = worst.max(error);
    assert!(error <= TOL, "{what}: {got:.17} vs {want:.17}");
}

/// Sweeps 0° to 80° over every state, two azimuths and both sides, through the
/// trace and the map, and directly through `expose`.
fn sweep(n: Index) -> Fallible<()> {
    let (scene, id) = detector_scene();
    let response = SensorResponse::new(Arc::new(FresnelCoating), Arc::new(Absorber(n)));
    let sensor = ProjectingSensor::new().with_response(response);
    let mut worst = Worst::default();
    let config = TraceConfig::deterministic();

    for degrees in (0..=80_u32).step_by(5) {
        let theta = f64::from(degrees).to_radians();
        for phi_deg in [0.0_f64, 37.0] {
            // +1 meets the sensor's front, -1 its back.
            for side in [1.0_f64, -1.0] {
                let (st, ct) = theta.sin_cos();
                let (sp, cp) = phi_deg.to_radians().sin_cos();
                let k = Vec3::new(st * cp, st * sp, side * ct);
                let s_hat = Vec3::new(-sp, cp, 0.0);
                // `p̂` leans along `+t̂` in the plane.
                let p_hat = Vec3::new(ct * cp, ct * sp, -side * st);
                let t_hat = Vec3::new(cp, sp, 0.0);
                for (name, e_s, e_p) in states() {
                    let what = format!("n {n}, {degrees} deg, phi {phi_deg}, side {side}, {name}");
                    let field: ComplexField = as_complex(&s_hat) * e_s + as_complex(&p_hat) * e_p;
                    let power = e_s.norm_sqr() + e_p.norm_sqr();
                    let want = textbook(n, theta, e_s, e_p);
                    let x = want.along_s * s_hat.x + want.along_t * t_hat.x;
                    let y = want.along_s * s_hat.y + want.along_t * t_hat.y;
                    let recorded = x.norm_sqr() + y.norm_sqr();

                    let exposure = sensor.expose(&Frame::identity(), &field, k, Index::new(1.0, 0.0), LAMBDA_NM)?;
                    for (got, expected) in [(exposure.field.ex, x), (exposure.field.ey, y)] {
                        check(&mut worst.field, got.re, expected.re, &what);
                        check(&mut worst.field, got.im, expected.im, &what);
                    }
                    check(&mut worst.power, exposure.incident, power, &what);
                    check(&mut worst.power, exposure.response_loss, want.reflected, &what);
                    check(&mut worst.power, exposure.projected_away, want.projected_away, &what);
                    check(&mut worst.power, exposure.obliquity_loss, 0.0, &what);

                    let ray = Ray::new(-k * 3.0, k, LAMBDA_NM, power)?;
                    let traced = Tracer::new(&scene, &config).trace_one_polarized_field(&ray, &field, 1)?;
                    assert_eq!(traced.trace.detector_hits.len(), 1, "{what}");
                    let grid = MapGrid::new((-1.0, 1.0), (-1.0, 1.0), 1, 1)?;
                    let mut map = SensorMap::new(id, grid, sensor.clone())?;
                    map.accumulate(&scene, &traced.trace, LAMBDA_NM)?;

                    let ledger = *map.ledger();
                    check(&mut worst.power, ledger.response_loss, want.reflected, &what);
                    check(
                        &mut worst.power,
                        ledger.incident - ledger.response_loss,
                        want.admitted,
                        &what,
                    );
                    check(&mut worst.power, ledger.projected_away, want.projected_away, &what);
                    check(&mut worst.power, ledger.recorded, recorded, &what);
                    check(&mut worst.power, map.signal_map()[0], recorded, &what);
                    check(&mut worst.ledger, ledger.accounted(), ledger.incident, &what);
                    check(&mut worst.ledger, ledger.incident, power, &what);

                    // In the detector's (x, y): S3 = 2 Im(x* y).
                    let cross = x.conj() * y;
                    let stokes = map.stokes_map()[0];
                    check(&mut worst.field, stokes.s0, recorded, &what);
                    check(&mut worst.field, stokes.s1, x.norm_sqr() - y.norm_sqr(), &what);
                    check(&mut worst.field, stokes.s2, 2.0 * cross.re, &what);
                    check(&mut worst.field, stokes.s3, 2.0 * cross.im, &what);
                }
            }
        }
    }
    println!(
        "n = {n}: worst power error {:.2e}, field error {:.2e}, ledger error {:.2e}",
        worst.power, worst.field, worst.ledger
    );
    Ok(())
}

#[test]
fn silicon_like_sensor_matches_complex_fresnel() -> Fallible<()> {
    sweep(Index::new(4.15, 0.044))
}

#[test]
fn metal_like_sensor_matches_complex_fresnel() -> Fallible<()> {
    sweep(Index::new(0.6, 3.0))
}
