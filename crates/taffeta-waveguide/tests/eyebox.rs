//! Eyebox maps: efficiency against the analytic series, and symmetry.
//!
//! The efficiency check is the strongest statement here: the delivered flux of
//! the one-sided expansion fixture is predicted by `1 − (1 − η)^N` from the
//! geometry alone, and the eyebox has to reproduce it from binned hits. The
//! symmetry check builds a genuinely mirror-symmetric design — an in-coupler
//! that emits both ±1 orders with equal weight, and two out-couplers whose
//! grating vectors are mirrored — and requires the map to mirror about the
//! plate centre bin for bin.

mod support;

use std::sync::Arc;

use support::{DETECTOR_Z, LAMBDA_NM, N_PLATE, PERIOD_MM, THICKNESS, air, n_glass, table};

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::{Aperture, Frame, Interaction, Ray, Surface, Vec3};
use taffeta_waveguide::{
    Error, Eyebox, Face, FieldGrid, GratingSpec, Plate, PupilGrid, SceneSurface, SlabBuilder, SourceGrid, TraceConfig,
    Tracer, Uniformity,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// A detector plane at the eye relief whose local (x, y) is global (x, y).
fn detector(half_width_mm: f64) -> core::result::Result<Surface, taffeta_core::Error> {
    let interaction: Arc<dyn Interaction> = Arc::new(Absorbing);
    Ok(Surface::new(Arc::new(Conic::plane()), interaction)
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, DETECTOR_Z))?)
        .with_aperture(Aperture::rectangular(half_width_mm, 8.0)))
}

#[test]
fn efficiency_reproduces_the_analytic_out_coupler_series() -> TestResult {
    let eta = 0.3;
    let (plate, eye) = support::expansion_plate(table(vec![(-1, eta)]))?;
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(0.2, 0.2, 3, 3)?)?;
    let rays = source.rays()?;
    let reached = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    // The eyebox window covers the out-coupler footprint, so nothing the eye
    // should see falls outside it.
    let mut eyebox = Eyebox::new(eye, 12, 3, (0.0, 12.0), (-3.0, 3.0), 1, 1)?;
    eyebox.accumulate_batch(&plate.scene, &rays, &reached)?;

    let n = support::out_couple_positions().len();
    let expected = support::geometric_total(eta, n);
    let measured = eyebox.efficiency(0, 0)?;
    assert!(
        (measured - expected).abs() < 1e-12,
        "efficiency {measured} vs {expected}"
    );
    assert!((eyebox.efficiency_all() - expected).abs() < 1e-12);
    assert!((eyebox.outside()).abs() < 1e-12, "the eye window catches everything");

    // The binned flux equals what the traces reported delivering.
    let reported: f64 = reached.iter().map(|r| r.delivered).sum();
    assert!(eyebox.closes(1e-12, reported), "bins and traces disagree");

    // One out-coupled beam per bin, decaying as η(1−η)^k.
    let uniformity = eyebox.uniformity(0, 0)?;
    assert_eq!(uniformity.occupied, n, "one bin per out-coupled beam");
    let expected_ratio = (1.0 - eta).powi((n - 1) as i32);
    assert!(
        (uniformity.min_over_max - expected_ratio).abs() < 1e-12,
        "min/max {} vs {expected_ratio}",
        uniformity.min_over_max
    );
    assert_eq!(uniformity.bins, 12 * 3);
    Ok(())
}

/// A slab with a symmetric in-coupler and two mirrored out-couplers.
fn symmetric_plate(out_eta: f64) -> core::result::Result<(Plate, usize), Error> {
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 3.0),
        PERIOD_MM,
        0.0,
        vec![(1, 0.5), (-1, 0.5)],
    )?;
    // The grating vector flips with x, which is what makes the design mirror
    // symmetric: both out-couplers take order −1 of their own vector.
    let right = GratingSpec::with_table(
        Aperture::rectangular(4.5, 3.0).decentered(7.5, 0.0),
        PERIOD_MM,
        0.0,
        vec![(-1, out_eta)],
    )?;
    let left = GratingSpec::with_table(
        Aperture::rectangular(4.5, 3.0).decentered(-7.5, 0.0),
        PERIOD_MM,
        core::f64::consts::PI,
        vec![(-1, out_eta)],
    )?;
    let mut plate = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(12.0, 3.0)?
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, right)
        .region(Face::Top, left)
        .build()?;
    let eye = plate
        .scene
        .push(SceneSurface::new(detector(15.0)?, air(), air()).detector().named("eye"));
    Ok((plate, eye))
}

#[test]
fn a_symmetric_system_gives_a_symmetric_map() -> TestResult {
    let eta = 0.3;
    let (plate, eye) = symmetric_plate(eta)?;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_fields(FieldGrid::axial())?
        .with_pupil(PupilGrid::square(0.5, 0.5, 5, 3)?)?;
    let rays = source.rays()?;
    let reached = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let (nx, ny) = (15, 3);
    let mut eyebox = Eyebox::new(eye, nx, ny, (-15.0, 15.0), (-3.0, 3.0), 1, 1)?;
    eyebox.accumulate_batch(&plate.scene, &rays, &reached)?;

    let map = eyebox.map(0, 0)?;
    let mut worst = 0.0_f64;
    let mut lit = 0;
    for iy in 0..ny {
        for ix in 0..nx {
            let a = map[iy * nx + ix];
            let b = map[iy * nx + (nx - 1 - ix)];
            worst = worst.max((a - b).abs());
            lit += usize::from(a > 0.0);
        }
    }
    assert!(lit > 0, "the map is empty");
    assert!(worst < 1e-12, "the map is not symmetric: worst mismatch {worst}");

    // Both halves out-couple the same number of times; each starts with half
    // the flux, so the eyebox sees the single-sided series.
    let expected = support::geometric_total(eta, 4);
    assert!(
        (eyebox.efficiency(0, 0)? - expected).abs() < 1e-12,
        "efficiency {}",
        eyebox.efficiency(0, 0)?
    );
    let uniformity = eyebox.uniformity(0, 0)?;
    assert!(uniformity.occupied >= 6, "occupied {}", uniformity.occupied);
    assert!(uniformity.min_over_max > 0.0);
    Ok(())
}

#[test]
fn uniformity_metrics_behave_as_documented() {
    let flat = Uniformity::of(&[0.5; 9], 3, 3);
    assert!((flat.min_over_max - 1.0).abs() < 1e-15);
    assert!((flat.nine_point - 1.0).abs() < 1e-15);
    assert_eq!(flat.occupied, 9);

    // A comb: every lit cell has the same energy, so min/max is deaf to the
    // gaps, while the nine-point ratio is not.
    let mut comb = vec![0.0; 9];
    for i in (0..9).step_by(2) {
        comb[i] = 0.5;
    }
    let comb = Uniformity::of(&comb, 3, 3);
    assert!((comb.min_over_max - 1.0).abs() < 1e-15);
    assert!(comb.nine_point < 0.5, "nine point {}", comb.nine_point);
    assert_eq!(comb.occupied, 5);

    let dark = Uniformity::of(&[0.0; 9], 3, 3);
    assert_eq!(dark.occupied, 0);
    assert!((dark.min_over_max).abs() < 1e-15);
}

#[test]
fn wavelength_uniformity_reports_the_colour_spread() -> TestResult {
    let (plate, eye) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?;
    let rays = source.rays()?;
    let reached = Tracer::new(&plate.scene, &TraceConfig::deterministic())
        .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
    let mut eyebox = Eyebox::new(eye, 12, 3, (0.0, 12.0), (-3.0, 3.0), 1, 1)?;
    eyebox.accumulate_batch(&plate.scene, &rays, &reached)?;
    let spread = eyebox.wavelength_uniformity(0)?;
    // One wavelength: the spread is trivially flat.
    assert!((spread.min_over_max - 1.0).abs() < 1e-15);
    assert_eq!(spread.bins, 1);
    // Out-of-range indices are errors, not silent zeros.
    assert!(eyebox.efficiency(1, 0).is_err());
    assert!(eyebox.map(0, 7).is_err());
    Ok(())
}

#[test]
fn the_symmetric_in_coupler_emits_both_orders() -> TestResult {
    let (plate, _eye) = symmetric_plate(0.3)?;
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let mut scratch = Vec::new();
    let (id, hit) = plate.scene.nearest(&ray, 1e-9, &mut scratch)?.ok_or("miss")?;
    let surface = plate.scene.surface(id).ok_or("bad surface id")?;
    let (n1, n2) = surface.media(hit.global.front_face, LAMBDA_NM);
    let mut out = Vec::new();
    surface.surface.interact(&hit, n1, n2, &mut out)?;
    assert_eq!(out.len(), 2);
    let xs: Vec<f64> = out.iter().map(|b| b.ray.direction.x).collect();
    assert!((xs[0] + xs[1]).abs() < 1e-15, "the two orders are mirrored: {xs:?}");
    assert!((out[0].ray.energy - 0.5).abs() < 1e-15);
    assert!((out[1].ray.energy - 0.5).abs() < 1e-15);
    Ok(())
}
