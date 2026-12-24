//! Interference of beams that cross at an angle: cell averages, independence of
//! the cell size, footprints with holes and the limits of partial coherence.
//!
//! Expected values come from the launch geometry. A cell average of a linear
//! phase over a rectangle is a product of two sinc functions.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use support::{LAMBDA_NM, air};

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::polarization::as_complex;
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamTracer, CoherenceDetector, CoherenceMode, MergePolicy, PhasedBeamResult, Scene,
    SceneSurface,
};

type Fallible<T> = core::result::Result<T, Box<dyn std::error::Error>>;

/// Detector plane and launch half-width in mm. Short paths keep the round-off
/// of the expected phase small.
const DETECTOR_Z: f64 = 0.05;
const HALF: f64 = 0.15;

fn scene() -> Fallible<(Scene, usize)> {
    let mut scene = Scene::new();
    let detector = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, DETECTOR_Z))?)
                .with_aperture(Aperture::rectangular(5.0, 5.0)),
            air(),
            air(),
        )
        .detector(),
    );
    Ok((scene, detector))
}

/// Direction with transverse part `sin · (cos azimuth, sin azimuth)`.
fn direction(sin: f64, azimuth: f64) -> Vec3 {
    Vec3::new(sin * azimuth.cos(), sin * azimuth.sin(), (1.0 - sin * sin).sqrt())
}

/// An s-polarized plane wave through `outline` at `z = 0`.
fn wave(
    scene: &Scene,
    outline: &[[f64; 2]],
    holes: &[Vec<[f64; 2]>],
    (sin, azimuth): (f64, f64),
    amplitude: f64,
) -> Fallible<PhasedBeamResult> {
    let lift = |ring: &[[f64; 2]]| ring.iter().map(|p| Vec3::new(p[0], p[1], 0.0)).collect::<Vec<_>>();
    let s_hat = Vec3::new(-azimuth.sin(), azimuth.cos(), 0.0);
    let mut launch = BeamLaunch::new(lift(outline), direction(sin, azimuth), LAMBDA_NM, 1.0)?
        .with_field(as_complex(&(s_hat * amplitude)));
    launch.holes = holes.iter().map(|hole| lift(hole)).collect();
    let config = BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
        .with_polarized(true);
    Ok(BeamTracer::new(scene, &config)?.trace_field_with_phase(&launch)?)
}

fn square() -> Vec<[f64; 2]> {
    vec![[-HALF, -HALF], [HALF, -HALF], [HALF, HALF], [-HALF, HALF]]
}

fn map(
    (scene, detector): &(Scene, usize),
    traces: &[PhasedBeamResult],
    bins: (usize, usize),
    half: f64,
    mode: CoherenceMode,
) -> Fallible<CoherenceDetector> {
    let extent = (-half, half);
    let mut acc = CoherenceDetector::new(*detector, bins.0, bins.1, extent, extent, mode)?;
    acc.accumulate_complete_group(scene, traces, 0, 0)?;
    Ok(acc)
}

fn sinc(x: f64) -> f64 {
    if x == 0.0 { 1.0 } else { x.sin() / x }
}

#[test]
fn crossing_beams_match_the_analytic_cell_average() -> Fallible<()> {
    let setup = scene()?;
    let lambda = LAMBDA_NM * 1e-6;
    let cell = 0.1;
    let mut overall = 0.0_f64;
    for azimuth in [0.0, FRAC_PI_2, 0.7] {
        // Two amplitudes, so the pattern never cancels completely.
        let (e1, e2) = (1.0, 0.8);
        let density = [e1 * e1, e2 * e2].map(|p| p / (4.0 * HALF * HALF));
        let mut worst = 0.0_f64;
        // Up to 100 fringes per cell, densely from 1e-5 to 1e-2.
        let coarse = (0..=90).map(|i| -7.0 + 0.1 * f64::from(i));
        let dense = (0..=150).map(|i| -5.0 + 0.02 * f64::from(i));
        for exponent in coarse.chain(dense) {
            let fringes = 10.0_f64.powf(exponent);
            // Symmetric about the normal, plus a common tilt.
            let half_angle = 0.5 * fringes * lambda / cell;
            let sines = [0.05 + half_angle, 0.05 - half_angle];
            let traces = [
                wave(&setup.0, &square(), &[], (sines[0], azimuth), e1)?,
                wave(&setup.0, &square(), &[], (sines[1], azimuth), e2)?,
            ];
            let acc = map(&setup, &traces, (2, 2), cell, CoherenceMode::Coherent)?;

            // Path of each wave from its first launch vertex to the detector.
            let [d1, d2] = sines.map(|sin| direction(sin, azimuth));
            let slope = d1 - d2;
            let constant = slope.dot(&Vec3::new(HALF, HALF, DETECTOR_Z));
            let area = cell * cell;
            let incoherent = (density[0] + density[1]) * area;
            for (index, &got) in acc.energy_map().iter().enumerate() {
                let x = if index % 2 == 0 { -0.5 * cell } else { 0.5 * cell };
                let y = if index / 2 == 0 { -0.5 * cell } else { 0.5 * cell };
                let phase = TAU * (constant + slope.x * x + slope.y * y) / lambda;
                let average =
                    phase.cos() * sinc(0.5 * TAU * slope.x * cell / lambda) * sinc(0.5 * TAU * slope.y * cell / lambda);
                let want = incoherent + 2.0 * (density[0] * density[1]).sqrt() * area * average;
                worst = worst.max((got - want).abs() / incoherent);
            }
        }
        println!("azimuth {azimuth:.2}: worst {worst:.2e} of the incoherent energy");
        overall = overall.max(worst);
    }
    assert!(overall < 1e-12, "{overall:.3e}");
    Ok(())
}

/// Two crossing groups of footprints that cover the grid only in part: a
/// triangle, and a square with a turned square hole.
fn partial_footprints(setup: &(Scene, usize), sin: f64) -> Fallible<[PhasedBeamResult; 2]> {
    let triangle = [[-0.14, -0.1], [0.13, -0.12], [0.02, 0.14]];
    let hole = vec![[0.0, -0.05], [0.05, 0.0], [0.0, 0.05], [-0.05, 0.0]];
    Ok([
        wave(&setup.0, &triangle, &[], (sin, 0.4), 1.0)?,
        wave(&setup.0, &square(), &[hole], (-0.02, 0.9), 0.7)?,
    ])
}

#[test]
fn total_energy_does_not_depend_on_the_cell_size() -> Fallible<()> {
    let setup = scene()?;
    let modes = [
        CoherenceMode::Coherent,
        CoherenceMode::partially_coherent(1.0)?,
        CoherenceMode::partially_coherent(60.0)?,
    ];
    for sin in [-0.0199, 0.003, 0.1, 0.45] {
        let traces = partial_footprints(&setup, sin)?;
        let incoherent = map(&setup, &traces, (1, 1), 0.2, CoherenceMode::Incoherent)?.total_energy();
        for mode in modes {
            let whole = map(&setup, &traces, (1, 1), 0.2, mode)?.total_energy();
            let mut worst = 0.0_f64;
            for bins in [(2, 2), (3, 5), (16, 9), (40, 40)] {
                let total = map(&setup, &traces, bins, 0.2, mode)?.total_energy();
                worst = worst.max((total - whole).abs() / incoherent);
            }
            println!(
                "sin {sin}, {mode:?}: interference {:.3e}, worst {worst:.2e}",
                whole / incoherent - 1.0
            );
            assert!(worst < 1e-12, "{sin} {mode:?}: {worst:.3e}");
        }
    }
    Ok(())
}

#[test]
fn partial_coherence_tends_to_coherent_and_incoherent_maps() -> Fallible<()> {
    let setup = scene()?;
    // Both waves are in phase at the launch corner, which the grid stays clear
    // of: every path difference on it is more than 30 wavelengths.
    let traces = [
        wave(&setup.0, &square(), &[], (0.03, 0.3), 1.0)?,
        wave(&setup.0, &square(), &[], (0.25, 0.3), 0.9)?,
    ];
    let bins = (3, 3);
    let at = |mode| map(&setup, &traces, bins, 0.06, mode);
    let incoherent = at(CoherenceMode::Incoherent)?;
    let coherent = at(CoherenceMode::Coherent)?;
    let narrow = at(CoherenceMode::partially_coherent(1e-9)?)?;
    let wide = at(CoherenceMode::partially_coherent(500.0)?)?;
    let difference = |a: &CoherenceDetector, b: &CoherenceDetector| {
        let pairs = a.energy_map().iter().zip(b.energy_map()).zip(incoherent.energy_map());
        pairs.map(|((a, b), scale)| (a - b).abs() / scale).fold(0.0, f64::max)
    };
    println!(
        "narrow {:.1e}, wide {:.1e}, coherent against incoherent {:.1e}",
        difference(&narrow, &coherent),
        difference(&wide, &incoherent),
        difference(&coherent, &incoherent)
    );
    assert!(difference(&narrow, &coherent) < 1e-12);
    assert!(difference(&wide, &incoherent) < 1e-12);
    assert!(difference(&coherent, &incoherent) > 1e-4);
    Ok(())
}
