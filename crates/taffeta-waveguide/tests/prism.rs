// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Classical prisms: the deviation each one is defined by, against a closed
//! form.
//!
//! The predictions here are ray optics on the section, computed from the
//! vertices alone: minimum deviation `δ = 2·asin(n·sin(A/2)) − A` for the
//! equilateral, a 90° turn for the right-angle prism's 45° hypotenuse, and the
//! down-and-up path through the Dove's long face. The builder only supplies the
//! solid; a disagreement is the geometry's, not the tracer's.
//!
//! Each prism's working faces are left at their default (a real Fresnel split,
//! so the ghosts of the faces exist too). The beam is therefore identified by
//! the *sequence of surfaces* it visited rather than by counting detector hits:
//! exactly one path goes entry → exit, and the ghosts are the paths that do
//! not.

mod support;

use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::interaction::Absorbing;
use taffeta_core::{Aperture, BranchKind, Conic, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    PathRecord, PathStep, Prism, PrismBuilder, PrismSection, Scene, SceneSurface, TraceConfig, TraceResult, Tracer,
    WallBehaviour,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The glass of every fixture: non-dispersive, so a deviation angle is one
/// number and the closed forms are exact.
const N_GLASS: f64 = 1.5;

fn glass() -> Arc<dyn Material> {
    n_glass(N_GLASS)
}

fn prism(section: PrismSection, length_mm: f64) -> core::result::Result<Prism, taffeta_waveguide::Error> {
    PrismBuilder::new(glass(), air(), section).length_mm(length_mm)?.build()
}

/// A detector facing `axis` at `point`: small, because it only has to catch the
/// beam whose path the caller already knows.
fn detector(
    prism: &mut Prism,
    point: Vec3,
    axis: Vec3,
    half_mm: f64,
) -> core::result::Result<(), taffeta_waveguide::Error> {
    prism.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(point, axis)?)
                .with_aperture(Aperture::circular(half_mm)),
            air(),
            air(),
        )
        .detector()
        .named("detector"),
    );
    Ok(())
}

/// One ray, with the paths to its detector hits recorded.
fn trace(scene: &Scene, ray: &Ray) -> core::result::Result<TraceResult, taffeta_waveguide::Error> {
    trace_with_depth(scene, ray, 64)
}

/// The same, with an interaction limit, for fixtures that would otherwise
/// bounce inside a plane-parallel cavity for thousands of hops.
fn trace_with_depth(
    scene: &Scene,
    ray: &Ray,
    max_depth: u32,
) -> core::result::Result<TraceResult, taffeta_waveguide::Error> {
    let mut config = TraceConfig::deterministic();
    config.max_paths = 64;
    config.max_depth = max_depth;
    Tracer::new(scene, &config).trace_one(ray, 1)
}

/// The recorded paths whose steps are exactly this sequence of surfaces.
///
/// Exact, not a prefix: a ghost shares the beam's first faces and differs
/// further on, so a prefix match finds it too.
fn paths_through<'a>(paths: &'a [PathRecord], sequence: &[usize]) -> Vec<&'a PathRecord> {
    paths
        .iter()
        .filter(|path| {
            path.steps.len() == sequence.len()
                && path.steps.iter().map(|step| step.surface).eq(sequence.iter().copied())
        })
        .collect()
}

/// The one path through `sequence`, or a failure naming how many there were.
fn the_path_through<'a>(paths: &'a [PathRecord], sequence: &[usize]) -> &'a PathRecord {
    let found = paths_through(paths, sequence);
    assert_eq!(
        found.len(),
        1,
        "expected exactly one path through {sequence:?}, found {} in {} paths",
        found.len(),
        paths.len()
    );
    found[0]
}

/// The step at `surface` in a recorded path.
fn step(path: &PathRecord, surface: usize) -> &PathStep {
    path.steps
        .iter()
        .find(|step| step.surface == surface)
        .expect("the surface is on the path")
}

fn assert_close(got: Vec3, want: Vec3, what: &str) {
    let delta = (got - want).norm();
    assert!(delta <= 1e-9, "{what}: got {got:?}, want {want:?}, |Δ| = {delta:e}");
}

#[test]
fn an_equilateral_prism_deviates_at_the_minimum_deviation_angle() -> TestResult {
    let side = 40.0;
    let apex = core::f64::consts::FRAC_PI_3;
    let mut prism = prism(PrismSection::equilateral(side)?, 20.0)?;
    // At minimum deviation the internal ray is symmetric about the bisector, so
    // sin θ₁ = n·sin(A/2) with the 60° apex A, and the deviation is 2θ₁ − A.
    let theta1 = (N_GLASS * 0.5).asin();
    let deviation = 2.0 * theta1 - apex;
    let incoming = Vec3::new(theta1.sin(), theta1.cos(), 0.0);
    // The deviation is turned from the incoming beam, which itself runs at
    // `90° − θ₁` from +x, so the exit is at `A/2 + θ₁`.
    let exit_angle = apex / 2.0 + theta1;
    let outgoing = Vec3::new(exit_angle.cos(), exit_angle.sin(), 0.0);
    // That path enters the base at its centre and leaves the right face at that
    // face's own midpoint, which is the symmetry the angle describes.
    let exit = Vec3::new(side / 4.0, side * 3.0_f64.sqrt() / 4.0, 0.0);
    detector(&mut prism, exit + outgoing * 10.0, outgoing, 3.0)?;

    let ray = Ray::new(incoming * -10.0, incoming, LAMBDA_NM, 1.0)?;
    let traced = trace(&prism.scene, &ray)?;
    assert!(traced.closes(1e-12), "ledger: {traced:?}");

    let base = prism.face(0).expect("the base");
    let face = prism.face(1).expect("the right face");
    let path = the_path_through(&traced.paths, &[base, face]);
    let entry_step = step(path, base);
    assert_eq!(entry_step.kind, BranchKind::Refracted);
    // Minimum deviation is the symmetric path: the beam runs inside at exactly
    // half the apex angle from the normal, which is what makes the two faces
    // carry equal internal angles.
    assert_close(
        entry_step.direction,
        Vec3::new((apex / 2.0).sin(), (apex / 2.0).cos(), 0.0),
        "the internal ray is at A/2 to the base normal",
    );
    let exit_step = step(path, face);
    assert_eq!(exit_step.kind, BranchKind::Refracted);
    assert_close(exit_step.point, exit, "the exit point is the face's midpoint");
    assert_close(exit_step.direction, outgoing, "the minimum-deviation direction");
    // The deviation from the incoming direction is the closed form itself.
    let measured = incoming.dot(&exit_step.direction).acos();
    assert!(
        (measured - deviation).abs() < 1e-9,
        "deviation {measured} rad against {deviation} rad"
    );
    Ok(())
}

#[test]
fn a_right_angle_prism_turns_the_beam_ninety_degrees_by_tir() -> TestResult {
    let leg = 30.0;
    let mut prism = prism(PrismSection::right_angle(leg)?, 20.0)?;
    // +y into the x leg, perpendicular, so nothing happens there; 45° on the
    // hypotenuse, past the 41.8° critical angle of n = 1.5; out of the y leg
    // along −x, perpendicular again. Halfway along each face.
    let entry = Vec3::new(leg / 2.0, 0.0, 0.0);
    let turn = Vec3::new(leg / 2.0, leg / 2.0, 0.0);
    let exit = Vec3::new(0.0, leg / 2.0, 0.0);
    detector(&mut prism, exit + Vec3::new(-10.0, 0.0, 0.0), -Vec3::x(), 2.0)?;

    let ray = Ray::new(entry + Vec3::new(0.0, -10.0, 0.0), Vec3::y(), LAMBDA_NM, 1.0)?;
    let traced = trace(&prism.scene, &ray)?;
    assert!(
        traced.tir_count >= 1,
        "the hypotenuse reflects, tir_count {}",
        traced.tir_count
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");

    let x_leg = prism.face(0).expect("the x leg");
    let hypotenuse = prism.face(1).expect("the hypotenuse");
    let y_leg = prism.face(2).expect("the y leg");
    let path = the_path_through(&traced.paths, &[x_leg, hypotenuse, y_leg]);

    let in_step = step(path, x_leg);
    assert_close(in_step.direction, Vec3::y(), "perpendicular entry");
    let reflected = step(path, hypotenuse);
    assert_eq!(reflected.kind, BranchKind::TotalInternalReflection);
    assert_close(reflected.point, turn, "the hypotenuse is met at its midpoint");
    assert_close(reflected.direction, -Vec3::x(), "the turn is 90°");
    let out = step(path, y_leg);
    assert_eq!(out.kind, BranchKind::Refracted);
    assert_close(out.point, exit, "the beam leaves the y leg at its midpoint");
    assert_close(out.direction, -Vec3::x(), "with no further deviation");
    Ok(())
}

/// The angle the beam drops at inside the Dove: `45° − asin(sin 45°/n)` below
/// the horizontal, and therefore a horizontal run of `1/tan` per unit of drop.
fn dove_dip_rad() -> f64 {
    core::f64::consts::FRAC_PI_4 - (core::f64::consts::FRAC_1_SQRT_2 / N_GLASS).asin()
}

fn dove_run() -> f64 {
    1.0 / dove_dip_rad().tan()
}

/// Where a horizontal beam entering the Dove's left 45° face at height `y0`
/// reflects off the long face and where it leaves the right 45° face.
fn dove_path(y0: f64, bottom_mm: f64) -> (f64, f64) {
    let reflection_x = y0 * (1.0 + dove_run());
    let exit_y = (bottom_mm - reflection_x) / (1.0 + dove_run());
    (bottom_mm - exit_y, exit_y)
}

#[test]
fn a_dove_prism_returns_a_beam_parallel_and_inverted() -> TestResult {
    let (bottom, height) = (60.0, 10.0);
    let mut exits = Vec::new();
    for y0 in [5.0, 8.0] {
        let mut prism = prism(PrismSection::dove(bottom, height)?, 20.0)?;
        let (exit_x, exit_y) = dove_path(y0, bottom);
        assert!(
            exit_y > 0.0 && exit_y < height,
            "the fixture must leave through a 45° end, not the short face: y = {exit_y}"
        );
        let exit = Vec3::new(exit_x, exit_y, 0.0);
        detector(&mut prism, exit + Vec3::new(10.0, 0.0, 0.0), Vec3::x(), 2.0)?;

        let left = prism.face(3).expect("the left 45° end");
        let long_face = prism.face(0).expect("the long face");
        let right = prism.face(1).expect("the right 45° end");
        let ray = Ray::new(Vec3::new(-10.0, y0, 0.0), Vec3::x(), LAMBDA_NM, 1.0)?;
        let traced = trace(&prism.scene, &ray)?;
        assert!(traced.tir_count >= 1, "the long face reflects, y₀ = {y0}");
        assert!(traced.closes(1e-12), "ledger: {traced:?}");

        let path = the_path_through(&traced.paths, &[left, long_face, right]);
        let reflected = step(path, long_face);
        assert_eq!(reflected.kind, BranchKind::TotalInternalReflection);
        assert_close(
            reflected.point,
            Vec3::new(y0 * (1.0 + dove_run()), 0.0, 0.0),
            "the reflection point on the long face",
        );
        let out = step(path, right);
        assert_close(out.point, exit, "the exit point");
        assert_close(
            out.direction,
            Vec3::x(),
            "the beam comes out parallel to where it went in",
        );
        exits.push(exit_y);
    }
    // The image is inverted: the higher the beam goes in, the lower it leaves.
    assert!(
        exits[0] > exits[1],
        "a Dove prism inverts: y₀ = 5 left at {}, y₀ = 8 left at {}",
        exits[0],
        exits[1]
    );
    Ok(())
}

#[test]
fn the_ends_absorb_by_default_and_refract_when_polished() -> TestResult {
    let section = PrismSection::right_angle(30.0)?;
    // Along the extrusion, into the section's interior: no working face is in
    // the way, so only the ends can have an opinion.
    let ray = Ray::new(Vec3::new(7.0, 7.0, -30.0), Vec3::z(), LAMBDA_NM, 1.0)?;

    let absorbing = prism(section.clone(), 20.0)?;
    let traced = trace(&absorbing.scene, &ray)?;
    assert!(
        (traced.edge - 1.0).abs() < 1e-12,
        "an absorbing end books the light at the edge, got {}",
        traced.edge
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");

    let polished = PrismBuilder::new(glass(), air(), section)
        .length_mm(20.0)?
        .ends(WallBehaviour::Polished)
        .build()?;
    // Two parallel polished ends are a Fabry–Pérot cavity: the beam leaves on
    // the first pass and the 4 % ghosts keep bouncing, so the limit is generous
    // enough to end the tail and the assertions are about the ledger, not it.
    let traced = trace_with_depth(&polished.scene, &ray, 24)?;
    assert!(traced.edge < 1e-15, "nothing is lost at an edge: {}", traced.edge);
    assert!(
        traced.escaped > 0.96,
        "the beam refracts through, escaped {}",
        traced.escaped
    );
    assert!(traced.closes(1e-12), "ledger: {traced:?}");
    Ok(())
}
