//! The in-coupler: a normal-incidence ray on a linear grating must launch a
//! guided beam at `sin θ = λ/(nΛ)`, that beam must total-internally reflect,
//! and the order must simply not exist when the grating is too fine for the
//! index.
//!
//! The guided angle is checked against `n·s_x = λ/Λ` — conservation of
//! tangential optical momentum, the property the collected `snell::diffract`
//! is built on — not against a direction the engine produced earlier.

mod support;

use support::{LAMBDA_NM, N_PLATE, PERIOD_MM, air, grating_momentum, guided_sin, n_glass};

use taffeta_core::interaction::BranchKind;
use taffeta_core::snell::Side;
use taffeta_core::{Aperture, Outgoing, Ray, SurfaceHit, Vec3};
use taffeta_waveguide::{EdgeWalls, Error, Face, GratingSpec, Plate, SlabBuilder, TraceConfig, Tracer};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

const THICKNESS: f64 = 1.0;
/// Where the launch ray meets the in-coupler.
const IN_X: f64 = 1.0;

/// A slab with one grating region on the top face and nothing else.
fn plate_with(period_mm: f64, orders: Vec<(i32, f64)>) -> core::result::Result<Plate, Error> {
    let spec = GratingSpec::with_table(
        Aperture::rectangular(0.5, 2.0).decentered(IN_X, 0.0),
        period_mm,
        0.0,
        orders,
    )?;
    SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(12.0, 3.0)?
        .region(Face::Top, spec)
        // The tests here follow the guided beam to the open rim, so the side
        // walls of the default plate are switched off.
        .walls(EdgeWalls::open())
        .build()
}

/// The launch ray of every test here: straight down onto the in-coupler.
fn launch_ray() -> core::result::Result<Ray, taffeta_core::Error> {
    Ray::new(Vec3::new(IN_X, 0.0, 6.0), -Vec3::z(), LAMBDA_NM, 1.0)
}

/// The branches of the first interaction of `ray` with the scene.
fn first_branches(
    scene: &taffeta_waveguide::Scene,
    ray: &Ray,
) -> core::result::Result<(SurfaceHit, Vec<Outgoing>), Box<dyn std::error::Error>> {
    let mut scratch = Vec::new();
    let (id, hit) = scene
        .nearest(ray, 1e-9, &mut scratch)?
        .ok_or("the launch ray hit nothing")?;
    let surface = scene.surface(id).ok_or("bad surface id")?;
    let (n1, n2) = surface.media(hit.global.front_face, ray.wavelength_nm);
    let mut out = Vec::new();
    surface.surface.interact(&hit, n1, n2, &mut out)?;
    Ok((hit, out))
}

#[test]
fn the_in_coupled_beam_carries_the_grating_momentum() -> TestResult {
    let plate = plate_with(PERIOD_MM, vec![(1, 1.0)])?;
    let ray = launch_ray()?;
    let (hit, branches) = first_branches(&plate.scene, &ray)?;

    assert!(!hit.global.front_face, "the ray arrives from above");
    let guided = branches
        .iter()
        .find(|b| {
            matches!(
                b.kind,
                BranchKind::Diffracted {
                    order: 1,
                    side: Side::Transmit
                }
            )
        })
        .ok_or("no +1 order")?;
    // n·s_x = λ/Λ.
    let momentum = N_PLATE * guided.ray.direction.x;
    assert!((momentum - grating_momentum()).abs() < 1e-12, "n sin θ = {momentum}");
    // And the angle itself: sin θ = λ/(nΛ).
    assert!((guided.ray.direction.x - guided_sin()).abs() < 1e-12);
    // That momentum exceeds the outside index, which is the TIR condition.
    assert!(N_PLATE * guided.ray.direction.x > 1.0, "not guided");
    assert!((guided.ray.energy - 1.0).abs() < 1e-15, "unit efficiency");
    // Order 0 continues straight through and carries nothing.
    assert!(branches.iter().all(|b| (b.ray.energy - 1.0).abs() < 1e-15));
    Ok(())
}

#[test]
fn the_in_coupled_beam_is_guided_by_tir() -> TestResult {
    let plate = plate_with(PERIOD_MM, vec![(1, 1.0)])?;
    let ray = launch_ray()?;
    let config = TraceConfig::deterministic().recording(1);
    let traced = Tracer::new(&plate.scene, &config).trace_one(&ray, 1)?;
    // Down the guide, then off the bottom and the top face at least once.
    assert!(traced.tir_count >= 2, "tir_count {}", traced.tir_count);
    assert!(traced.absorbed.abs() < 1e-15, "no loss in the guide");
    assert!(traced.delivered.abs() < 1e-15, "there is no out-coupler here");
    assert!(
        (traced.escaped - 1.0).abs() < 1e-15,
        "it leaves the far end: {}",
        traced.escaped
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    Ok(())
}

#[test]
fn below_cutoff_the_order_is_evanescent_and_absent() -> TestResult {
    // Λ = 200 nm at 532 nm in n = 1.8: λ/Λ = 2.66 > n, so order +1 has no
    // propagating wave on the other side of the interface.
    let plate = plate_with(200e-6, vec![(1, 0.9)])?;
    let ray = launch_ray()?;
    let (_, branches) = first_branches(&plate.scene, &ray)?;
    assert!(
        !branches.iter().any(|b| matches!(b.kind, BranchKind::Diffracted { .. })),
        "an evanescent order must not be emitted"
    );
    // With no order to claim the power, the whole of it stays in order 0.
    assert_eq!(branches.len(), 1);
    assert_eq!(branches[0].kind, BranchKind::Refracted);
    assert!((branches[0].ray.energy - 1.0).abs() < 1e-15);
    assert!(
        (branches[0].ray.direction - -Vec3::z()).norm() < 1e-12,
        "it goes straight through"
    );
    Ok(())
}

#[test]
fn an_evanescent_coupler_leaves_no_guided_light() -> TestResult {
    let plate = plate_with(200e-6, vec![(1, 0.9)])?;
    let ray = launch_ray()?;
    let config = TraceConfig::deterministic();
    let traced = Tracer::new(&plate.scene, &config).trace_one(&ray, 1)?;
    assert_eq!(traced.tir_count, 0, "nothing was coupled in");
    assert!((traced.escaped - 1.0).abs() < 1e-15, "{traced:?}");
    assert!(traced.closes(1e-12));
    Ok(())
}
