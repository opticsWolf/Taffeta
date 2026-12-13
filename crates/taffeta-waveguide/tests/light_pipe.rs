//! A total-internal-reflection light pipe: light launched above the critical
//! angle must bounce with no loss at all and leave exactly where the geometry
//! says (the first end-to-end test of the collection, OpticsLab
//! `examples/05_light_pipe_tir.rs`).
//!
//! The prediction is a hand-rolled zig-zag in [`light_pipe`], not the engine's
//! own bookkeeping: the trace has to agree on the number of bounces *and* on
//! the exit point.

mod support;

use std::sync::Arc;

use support::{air, light_pipe, n_glass};

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{EdgeWalls, Error, Plate, SceneSurface, SlabBuilder, TraceConfig, Tracer};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

const THICKNESS: f64 = 1.0;
const HALF_WIDTH: f64 = 20.5;
const SIN_THETA: f64 = 0.8;
const COS_THETA: f64 = 0.6;

/// A glass slab with no gratings at all: every face met from inside is a TIR.
///
/// The rim is deliberately open ([`EdgeWalls::open`]): these tests follow the
/// guided beam bouncing between the two large faces and measure where it
/// exits, so the tube must have no side walls. A plate with its default
/// absorbing rim stops that beam at the edge instead (see
/// `tests/side_walls.rs`).
fn pipe() -> core::result::Result<Plate, Error> {
    SlabBuilder::new(n_glass(1.5), air(), THICKNESS)?
        .size(HALF_WIDTH, 5.0)?
        .walls(EdgeWalls::open())
        .build()
}

/// The same slab with a detector plane across the far end.
fn pipe_with_detector() -> core::result::Result<(Plate, usize), Error> {
    let mut plate = pipe()?;
    let detector = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                // Ry(90°) puts the plane's local +z along global +x, so the
                // plane is the far end wall of the pipe.
                .with_frame(Frame::from_tilts_deg(Vec3::new(HALF_WIDTH, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(5.0, 5.0)),
            air(),
            air(),
        )
        .detector()
        .named("far_end"),
    );
    Ok((plate, detector))
}

#[test]
fn tir_bounces_without_loss_and_exits_where_the_geometry_predicts() -> TestResult {
    let (plate, _detector) = pipe_with_detector()?;
    let ray = Ray::new(
        Vec3::new(0.0, 0.0, THICKNESS / 2.0),
        Vec3::new(SIN_THETA, 0.0, COS_THETA),
        support::LAMBDA_NM,
        1.0,
    )?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&plate.scene, &config).trace_one(&ray, 1)?;

    let (hits, exit) = light_pipe(THICKNESS, HALF_WIDTH, THICKNESS / 2.0, SIN_THETA, COS_THETA);
    assert_eq!(traced.tir_count as usize, hits.len(), "one TIR per face hit");
    assert_eq!(traced.max_depth as usize, hits.len() + 1, "and then the detector");
    assert!(traced.absorbed.abs() < 1e-15, "TIR loses nothing");
    assert!(traced.cutoff.abs() < 1e-15);
    assert!(
        (traced.delivered - 1.0).abs() < 1e-15,
        "all of it arrives: {}",
        traced.delivered
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");

    let hit = traced.detector_hits.first().ok_or("the far end was not reached")?;
    let dx = (hit.point - Vec3::new(exit.0, 0.0, exit.2)).norm();
    assert!(dx < 1e-9, "exit at {:?}, geometry says {exit:?}", hit.point);
    // The hand-rolled predictor says the wall is met 0.125 mm above the axis.
    assert!((exit.2 - 0.125).abs() < 1e-12, "predictor z {}", exit.2);
    Ok(())
}

#[test]
fn a_pipe_without_an_end_wall_lets_everything_escape() -> TestResult {
    let plate = pipe()?;
    let ray = Ray::new(
        Vec3::new(0.0, 0.0, THICKNESS / 2.0),
        Vec3::new(SIN_THETA, 0.0, COS_THETA),
        support::LAMBDA_NM,
        0.75,
    )?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&plate.scene, &config).trace_one(&ray, 1)?;
    let (hits, _) = light_pipe(THICKNESS, HALF_WIDTH, THICKNESS / 2.0, SIN_THETA, COS_THETA);
    assert_eq!(traced.tir_count as usize, hits.len());
    assert!((traced.escaped - 0.75).abs() < 1e-15, "escaped {}", traced.escaped);
    assert!(traced.delivered.abs() < 1e-15 && traced.absorbed.abs() < 1e-15);
    assert!(traced.closes(1e-12));
    Ok(())
}

#[test]
fn a_ray_below_the_critical_angle_leaks_out() -> TestResult {
    // sin θ = 0.5 in n = 1.5: below arcsin(1/1.5) = 41.8°, so every face
    // refracts instead of reflecting. Each bare face reflects its Fresnel part
    // back, so the light leaves over a few bounces, all of it escaping up to
    // the energy cutoff's remainder.
    let plate = pipe()?;
    let ray = Ray::new(
        Vec3::new(0.0, 0.0, THICKNESS / 2.0),
        Vec3::new(0.5, 0.0, (1.0 - 0.25_f64).sqrt()),
        support::LAMBDA_NM,
        1.0,
    )?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&plate.scene, &config).trace_one(&ray, 1)?;
    assert_eq!(traced.tir_count, 0);
    assert!((traced.escaped + traced.cutoff - 1.0).abs() < 1e-12, "{traced:?}");
    assert!(traced.escaped > 1.0 - 1e-9, "{traced:?}");
    assert!(traced.absorbed.abs() < 1e-15, "a reflection is not a loss: {traced:?}");
    assert!(traced.closes(1e-12));
    Ok(())
}
