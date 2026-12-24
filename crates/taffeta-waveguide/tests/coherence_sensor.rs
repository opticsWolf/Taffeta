//! A projecting sensor on the coherence detector: parity at normal incidence,
//! fringe contrast against the crossing angle, the power ledger and analyzers.
//!
//! Expected values come from the geometry and the textbook Fresnel equations.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use support::bench::{Variant, interleave, time_ms};
use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::coating::{FresnelCoating, IdealCoating};
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::polarization::{ComplexField, JonesMatrix, Stokes, as_complex};
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_waveguide::{
    Analyzer, BeamConfig, BeamLaunch, BeamTracer, CoherenceDetector, CoherenceLedger, CoherenceMode, MergePolicy,
    Obliquity, PhasedBeamResult, ProjectingSensor, Scene, SceneSurface, SensorResponse,
};

type Fallible<T> = core::result::Result<T, Box<dyn std::error::Error>>;

const MODES: [CoherenceMode; 3] = [
    CoherenceMode::Incoherent,
    CoherenceMode::Coherent,
    CoherenceMode::PartiallyCoherent { spectral_width_nm: 2.0 },
];
/// Distance of the launch planes from the detector, in mm.
const DISTANCE: f64 = 0.05;

fn c(re: f64, im: f64) -> Index {
    Index::new(re, im)
}

fn detector_surface(frame: Frame) -> Surface {
    Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(frame)
        .with_aperture(Aperture::rectangular(5.0, 5.0))
}

fn scene(frame: Frame) -> (Scene, usize) {
    let mut scene = Scene::new();
    let id = scene.push(SceneSurface::new(detector_surface(frame), air(), air()).detector());
    (scene, id)
}

/// A plane wave onto the detector, in detector-local coordinates: the square
/// footprint of half-width `half` centred at `at`, direction `k`, field `e`.
struct Wave {
    at: [f64; 2],
    half: f64,
    k: Vec3,
    e: ComplexField,
}

impl Wave {
    fn trace(&self, (scene, id): &(Scene, usize)) -> Fallible<PhasedBeamResult> {
        let frame = &scene.surface(*id).unwrap().surface.frame;
        let back = self.k * (DISTANCE / self.k.z.abs());
        let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)].map(|(u, v)| {
            let local = Vec3::new(self.at[0] + u * self.half, self.at[1] + v * self.half, 0.0) - back;
            frame.to_global_point(local)
        });
        let axes = [Vec3::x(), Vec3::y(), Vec3::z()].map(|a| frame.to_global_direction(a));
        let field = as_complex(&axes[0]) * self.e.x + as_complex(&axes[1]) * self.e.y + as_complex(&axes[2]) * self.e.z;
        let launch =
            BeamLaunch::new(corners.into(), frame.to_global_direction(self.k), LAMBDA_NM, 1.0)?.with_field(field);
        let config = BeamConfig::default()
            .with_merge(MergePolicy::None)
            .with_piece_cutoff(false)
            .with_polarized(true);
        let trace = BeamTracer::new(scene, &config)?.trace_field_with_phase(&launch)?;
        assert_eq!(trace.detector_beams().len(), 1);
        Ok(trace)
    }
}

/// Unit `(k, ŝ, p̂)` at incidence angle `theta` and azimuth `phi`.
fn triad(theta: f64, phi: f64) -> (Vec3, Vec3, Vec3) {
    let (st, ct) = theta.sin_cos();
    let (sp, cp) = phi.sin_cos();
    (
        Vec3::new(st * cp, st * sp, ct),
        Vec3::new(-sp, cp, 0.0),
        Vec3::new(ct * cp, ct * sp, -st),
    )
}

fn mix(a: &Vec3, b: &Vec3, x: Index, y: Index) -> ComplexField {
    as_complex(a) * x + as_complex(b) * y
}

fn grid(
    id: usize,
    bins: usize,
    half: f64,
    mode: CoherenceMode,
    sensor: Option<&ProjectingSensor>,
) -> Fallible<CoherenceDetector> {
    let empty = CoherenceDetector::new(id, bins, bins, (-half, half), (-half, half), mode)?;
    Ok(match sensor {
        Some(sensor) => empty.with_sensor(sensor.clone())?,
        None => empty,
    })
}

/// Largest absolute difference over the Stokes maps, `sign` applied to S₂, S₃.
fn stokes_difference(a: &[Stokes], b: &[Stokes], sign: f64) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(a, b)| [a.s0 - b.s0, a.s1 - b.s1, a.s2 - sign * b.s2, a.s3 - sign * b.s3])
        .fold(0.0, |worst, d| worst.max(d.abs()))
}

#[test]
fn a_bare_sensor_changes_nothing_at_normal_incidence() -> Fallible<()> {
    let frame = Frame::from_tilts_deg(Vec3::new(1.0, -2.0, 4.0), 21.0, -34.0, 57.0)?;
    let setup = scene(frame);
    // Cosine is one here, so it must not matter.
    let sensor = ProjectingSensor::new().with_obliquity(Obliquity::Cosine)?;
    let mut worst = 0.0_f64;
    for mode in MODES {
        // From the front the axes agree; from behind the rotated y is flipped.
        for (k, sign) in [(Vec3::z(), 1.0), (-Vec3::z(), -1.0)] {
            let mut plain = grid(setup.1, 4, 0.1, mode, None)?;
            let mut sensed = grid(setup.1, 4, 0.1, mode, Some(&sensor))?;
            for (x, e) in [
                (-0.03, (c(0.6, 0.2), c(-0.1, 0.5))),
                (0.02, (c(0.3, -0.4), c(0.7, 0.0))),
            ] {
                let wave = Wave {
                    at: [x, 0.01],
                    half: 0.07,
                    k,
                    e: mix(&Vec3::x(), &Vec3::y(), e.0, e.1),
                };
                let trace = wave.trace(&setup)?;
                plain.accumulate(&setup.0, &trace, 0, 0)?;
                sensed.accumulate(&setup.0, &trace, 0, 0)?;
            }
            assert!(
                plain
                    .stokes_map()
                    .iter()
                    .any(|s| s.s2.abs() > 1e-3 && s.s3.abs() > 1e-3)
            );
            let energy = plain.energy_map().iter().zip(sensed.energy_map());
            worst = energy.map(|(a, b)| (a - b).abs()).fold(worst, f64::max);
            worst = worst.max(stokes_difference(sensed.stokes_map(), plain.stokes_map(), sign));
            assert_eq!(sensed.signal_map(), sensed.energy_map());
        }
    }
    println!("normal incidence: worst {worst:.1e}");
    assert!(worst < 1e-13, "{worst:.3e}");
    Ok(())
}

/// Fringe contrast and mean signal of two waves in one small cell, measured by
/// stepping the phase of the second through four quarters.
fn contrast(setup: &(Scene, usize), sensor: Option<&ProjectingSensor>, waves: [Wave; 2]) -> Fallible<(f64, f64)> {
    let [first, second] = waves;
    let first = first.trace(setup)?;
    let mut signal = [0.0; 4];
    for (step, signal) in (0_i32..).zip(&mut signal) {
        let turned = Wave {
            e: second.e * Index::from_polar(1.0, f64::from(step) * FRAC_PI_2),
            ..second
        };
        let mut acc = grid(setup.1, 1, CELL_HALF, CoherenceMode::Coherent, sensor)?;
        acc.accumulate_complete_group(&setup.0, [&first, &turned.trace(setup)?], 0, 0)?;
        *signal = acc.signal_map()[0];
    }
    let mean = 0.25 * signal.iter().sum::<f64>();
    let amplitude = 0.5 * (signal[0] - signal[2]).hypot(signal[1] - signal[3]);
    Ok((amplitude / mean, mean))
}

/// Half-width in mm of the cell that [`contrast`] reads.
const CELL_HALF: f64 = 1e-4;
const FOOTPRINT_HALF: f64 = 0.02;

#[test]
fn fringe_contrast_against_the_crossing_angle_matches_the_closed_form() -> Fallible<()> {
    let setup = scene(Frame::identity());
    let bare = ProjectingSensor::new();
    let n = 1.5;
    let glass = ProjectingSensor::new().with_response(SensorResponse::new(Arc::new(FresnelCoating), n_glass(n)));
    let mut worst = 0.0_f64;
    println!("angle | p rotated, p projected, p into glass | s projected");
    for degrees in [0.0_f64, 10.0, 30.0, 50.0, 70.0, 80.0] {
        let theta = degrees.to_radians();
        let cos = theta.cos();
        // The first wave arrives along the normal, the second at `theta`. Both
        // have the same irradiance on the detector.
        let measure = |sensor, p: bool| {
            contrast(
                &setup,
                sensor,
                [0.0, theta].map(|angle| {
                    let (k, s_hat, p_hat) = triad(angle, 0.0);
                    Wave {
                        at: [0.0; 2],
                        half: FOOTPRINT_HALF,
                        k,
                        e: as_complex(if p { &p_hat } else { &s_hat }),
                    }
                }),
            )
        };
        // The cell averages the fringes over its own width.
        let x = TAU * theta.sin() * CELL_HALF / (LAMBDA_NM * 1e-6);
        let average = if x == 0.0 { 1.0 } else { (x.sin() / x).abs() };
        // Contrast and mean of two in-plane amplitudes.
        let share = (CELL_HALF / FOOTPRINT_HALF).powi(2);
        let expected = |a: f64, b: f64| (2.0 * a * b / (a * a + b * b) * average, (a * a + b * b) * share);
        // Flux-normalized Fresnel amplitudes into glass, and the angle there.
        let into_glass = |c1: f64| {
            let c2 = (1.0 - (1.0 - c1 * c1) / (n * n)).sqrt();
            let flux = (n * c2 / c1).sqrt();
            (2.0 * c1 / (c1 + n * c2) * flux, 2.0 * c1 / (n * c1 + c2) * flux * c2)
        };
        let (glass_0, glass_t) = (into_glass(1.0), into_glass(cos));
        let cases = [
            (measure(None, true)?, expected(1.0, 1.0)),
            (measure(Some(&bare), true)?, expected(1.0, cos)),
            (measure(Some(&glass), true)?, expected(glass_0.1, glass_t.1)),
            (measure(Some(&bare), false)?, expected(1.0, 1.0)),
            (measure(Some(&glass), false)?, expected(glass_0.0, glass_t.0)),
        ];
        for (index, (got, want)) in cases.iter().enumerate() {
            worst = worst.max((got.0 - want.0).abs()).max((got.1 / want.1 - 1.0).abs());
            assert!(worst < 1e-12, "{degrees} deg, case {index}: {got:?} vs {want:?}");
        }
        println!(
            "{degrees:5} | {:.6}, {:.6}, {:.6} | {:.6}",
            cases[0].0.0 / average,
            cases[1].0.0 / average,
            cases[2].0.0 / average,
            cases[3].0.0 / average
        );
    }
    println!("worst difference from the closed form {worst:.1e}");
    Ok(())
}

#[test]
fn symmetric_p_beams_keep_full_contrast_at_a_lower_signal() -> Fallible<()> {
    // Both in-plane fields shrink by cos θ, so only the level falls.
    let setup = scene(Frame::identity());
    let theta = 40.0_f64.to_radians();
    let waves = [0.0, 2.0 * FRAC_PI_2].map(|phi| {
        let (k, _, p_hat) = triad(theta, phi);
        Wave {
            at: [0.0; 2],
            half: FOOTPRINT_HALF,
            k,
            e: as_complex(&p_hat),
        }
    });
    let (contrast, mean) = contrast(&setup, Some(&ProjectingSensor::new()), waves)?;
    let x = TAU * 2.0 * theta.sin() * CELL_HALF / (LAMBDA_NM * 1e-6);
    assert!((contrast - (x.sin() / x).abs()).abs() < 1e-12, "{contrast}");
    let want = 2.0 * theta.cos().powi(2) * (CELL_HALF / FOOTPRINT_HALF).powi(2);
    assert!((mean / want - 1.0).abs() < 1e-12, "{mean} vs {want}");
    Ok(())
}

#[test]
fn beams_from_opposite_sides_interfere_in_the_detector_axes() -> Fallible<()> {
    // In phase on the detector, whatever their common polarization.
    let setup = scene(Frame::identity());
    for e in [Vec3::x(), Vec3::y()] {
        let traces = [Vec3::z(), -Vec3::z()].map(|k| Wave {
            at: [0.0; 2],
            half: 0.05,
            k,
            e: as_complex(&e),
        });
        let mut acc = grid(setup.1, 1, 0.1, CoherenceMode::Coherent, Some(&ProjectingSensor::new()))?;
        for wave in &traces {
            acc.accumulate(&setup.0, &wave.trace(&setup)?, 0, 0)?;
        }
        assert!((acc.total_energy() - 4.0).abs() < 1e-12, "{}", acc.total_energy());
    }
    Ok(())
}

/// Two crossing elliptical beams; `apart` keeps their footprints separate.
fn elliptical_pair(apart: bool) -> [Wave; 2] {
    let shift = if apart { 0.06 } else { 0.01 };
    [
        (-shift, 0.6, 0.4, c(0.5, 0.3), c(-0.4, 0.6)),
        (shift, 1.0, 2.6, c(0.2, -0.6), c(0.8, 0.1)),
    ]
    .map(|(x, theta, phi, s, p)| {
        let (k, s_hat, p_hat) = triad(theta, phi);
        Wave {
            at: [x, 0.012],
            half: 0.05,
            k,
            e: mix(&s_hat, &p_hat, s, p),
        }
    })
}

fn full_sensor() -> Fallible<ProjectingSensor> {
    Ok(ProjectingSensor::new()
        .with_response(SensorResponse::new(Arc::new(FresnelCoating), n_glass(1.7)))
        .with_obliquity(Obliquity::CosinePower(1.5))?)
}

#[test]
fn separate_beams_equal_the_incoherent_projection() -> Fallible<()> {
    let setup = scene(Frame::identity());
    let traces = elliptical_pair(true).map(|wave| wave.trace(&setup).unwrap());
    let mut worst = 0.0_f64;
    for sensor in [ProjectingSensor::new(), full_sensor()?] {
        let read = |mode| -> Fallible<CoherenceDetector> {
            let mut acc = grid(setup.1, 6, 0.15, mode, Some(&sensor))?;
            acc.accumulate_complete_group(&setup.0, &traces, 0, 0)?;
            Ok(acc)
        };
        let incoherent = read(CoherenceMode::Incoherent)?;
        for mode in &MODES[1..] {
            let got = read(*mode)?;
            worst = worst.max(stokes_difference(got.stokes_map(), incoherent.stokes_map(), 1.0));
            assert_eq!(got.ledger().unwrap().interference, 0.0);
        }
    }
    println!("separate beams: worst {worst:.1e}");
    assert!(worst < 1e-13, "{worst:.3e}");

    // The bare sensor in closed form: |E_s|² + cos²θ |E_p|² per beam.
    let mut acc = grid(
        setup.1,
        6,
        0.15,
        CoherenceMode::Incoherent,
        Some(&ProjectingSensor::new()),
    )?;
    acc.accumulate_complete_group(&setup.0, &traces, 0, 0)?;
    let want = (0.34 + 0.6_f64.cos().powi(2) * 0.52) + (0.40 + 1.0_f64.cos().powi(2) * 0.65);
    let ledger = acc.ledger().unwrap();
    assert!((acc.total_energy() - want).abs() < 1e-13);
    assert!((ledger.power.incident - 1.91).abs() < 1e-13);
    assert!((ledger.power.projected_away - (1.91 - want)).abs() < 1e-13);
    Ok(())
}

fn analyzers() -> Fallible<Vec<Analyzer>> {
    let retarding = JonesMatrix::new(c(0.5, 0.2), c(0.1, -0.3), c(-0.2, 0.1), c(0.0, 0.6));
    let mut tile = Analyzer::full_set()[..5].to_vec();
    tile.push(Analyzer::from_jones(retarding)?);
    Ok(tile)
}

#[test]
fn the_ledger_closes_with_every_loss_and_interference() -> Fallible<()> {
    let setup = scene(Frame::identity());
    let traces = elliptical_pair(false).map(|wave| wave.trace(&setup).unwrap());
    let sensor = full_sensor()?.with_analyzer_mosaic(3, analyzers()?)?;
    let mut worst = 0.0_f64;
    // Large cells, then a grid of a few fringes that the beams overfill.
    for half in [0.2, 0.03, 0.0007] {
        let mut incoherent = grid(setup.1, 6, half, CoherenceMode::Incoherent, Some(&sensor))?;
        incoherent.accumulate_complete_group(&setup.0, &traces, 0, 0)?;
        for mode in MODES {
            let mut acc = grid(setup.1, 6, half, mode, Some(&sensor))?;
            for trace in &traces {
                acc.accumulate(&setup.0, trace, 0, 0)?;
            }
            let CoherenceLedger { power, interference } = acc.ledger().unwrap();
            let closure = (acc.ledger().unwrap().accounted() - power.incident).abs();
            // Interference is the exposure gained over the incoherent map.
            let gained = acc.total_energy() - incoherent.total_energy();
            worst = worst.max(closure).max((interference - gained).abs());
            assert!((power.recorded - acc.signal_map().iter().sum::<f64>()).abs() < 1e-14);
            assert!((power.incident - 1.91).abs() < 1e-12);
            assert!(power.response_loss > 0.01 && power.projected_away > 0.01 && power.obliquity_loss > 0.01);
            assert!(power.analyzer_loss > 0.0 && (half > 0.1 || power.outside > 0.01));
            println!("half {half}, {mode:?}: interference {interference:.2e}, closure {closure:.1e}");
            if mode == CoherenceMode::Incoherent {
                assert_eq!(interference, 0.0);
            } else {
                assert!(interference != 0.0);
            }
        }
    }
    assert!(worst < 1e-12, "{worst:.3e}");
    Ok(())
}

#[test]
fn a_mosaic_equals_single_analyzers_cell_by_cell() -> Fallible<()> {
    let setup = scene(Frame::identity());
    let traces = elliptical_pair(false).map(|wave| wave.trace(&setup).unwrap());
    let tile = analyzers()?;
    let bins = 7;
    for mode in MODES {
        let read = |sensor: ProjectingSensor| -> Fallible<CoherenceDetector> {
            let mut acc = grid(setup.1, bins, 0.001, mode, Some(&sensor))?;
            acc.accumulate_complete_group(&setup.0, &traces, 0, 0)?;
            Ok(acc)
        };
        let mosaic = read(ProjectingSensor::new().with_analyzer_mosaic(3, tile.clone())?)?;
        let open = read(ProjectingSensor::new())?;
        assert_eq!(mosaic.stokes_map(), open.stokes_map(), "in front of the analyzer");
        for (which, analyzer) in tile.iter().enumerate() {
            let single = read(ProjectingSensor::new().with_analyzer(*analyzer))?.signal_map();
            assert_eq!(single, open.channel(analyzer));
            for (cell, (&got, &want)) in mosaic.signal_map().iter().zip(&single).enumerate() {
                let (ix, iy) = (cell % bins, cell / bins);
                if (iy % 2) * 3 + ix % 3 != which {
                    continue;
                }
                assert_eq!(got.to_bits(), want.to_bits(), "cell {cell}");
                // Tr(J C J†), written out from the coherency matrix.
                let s = &open.stokes_map()[cell];
                let c_matrix = [
                    [c(0.5 * (s.s0 + s.s1), 0.0), c(0.5 * s.s2, -0.5 * s.s3)],
                    [c(0.5 * s.s2, 0.5 * s.s3), c(0.5 * (s.s0 - s.s1), 0.0)],
                ];
                let j = analyzer.jones();
                let rows = [[j.a, j.b], [j.c, j.d]];
                let mut trace = c(0.0, 0.0);
                for row in rows {
                    for (a, left) in row.iter().enumerate() {
                        for (b, right) in row.iter().enumerate() {
                            trace += left * c_matrix[a][b] * right.conj();
                        }
                    }
                }
                assert!(
                    (trace.re - got).abs() <= 1e-14 * s.s0,
                    "cell {cell}: {} vs {got}",
                    trace.re
                );
            }
        }
    }
    Ok(())
}

#[test]
fn an_analyzer_makes_orthogonal_beams_interfere() -> Fallible<()> {
    // Crossed fields add no fringes to the exposure, but behind an analyzer at
    // 45° they do. Summing analyzed powers per beam would miss this.
    let setup = scene(Frame::identity());
    let waves = [Vec3::x(), Vec3::y()].map(|e| Wave {
        at: [0.0; 2],
        half: 0.05,
        k: Vec3::z(),
        e: as_complex(&e),
    });
    let sensor = ProjectingSensor::new().with_analyzer(Analyzer::linear(0.5 * FRAC_PI_2)?);
    let mut acc = grid(setup.1, 1, 0.1, CoherenceMode::Coherent, Some(&sensor))?;
    for wave in &waves {
        acc.accumulate(&setup.0, &wave.trace(&setup)?, 0, 0)?;
    }
    assert!((acc.total_energy() - 2.0).abs() < 1e-13);
    assert!((acc.signal_map()[0] - 2.0).abs() < 1e-13);
    Ok(())
}

#[test]
fn unsuitable_detectors_and_late_sensors_are_refused() -> Fallible<()> {
    let sensor = ProjectingSensor::new();
    let good = scene(Frame::identity());
    let [wave, _] = elliptical_pair(false);
    let trace = wave.trace(&good)?;
    let surface = || detector_surface(Frame::identity());
    let coated = surface().with_coating(Arc::new(IdealCoating::splitter(0.0)));
    for mode in MODES {
        // Not a detector, and a detector with a coating of its own.
        for bad in [
            SceneSurface::new(surface(), air(), air()),
            SceneSurface::new(coated.clone(), air(), air()).detector(),
        ] {
            let mut scene = Scene::new();
            let id = scene.push(bad);
            let mut acc = grid(id, 2, 0.1, mode, Some(&sensor))?;
            assert!(acc.accumulate(&scene, &trace, 0, 0).is_err());
            assert!(acc.accumulate_complete_group(&scene, [&trace], 0, 0).is_err());
            assert_eq!(acc.ledger(), Some(CoherenceLedger::default()));
            assert_eq!(acc.total_energy(), 0.0);
            // Without a sensor the same surface is accepted, as before.
            grid(id, 2, 0.1, mode, None)?.accumulate(&scene, &trace, 0, 0)?;
        }

        // A sensor can be set until something was deposited, by either call.
        let mut acc = grid(good.1, 2, 0.1, mode, None)?;
        assert!(acc.ledger().is_none() && acc.sensor().is_none());
        acc.accumulate(&good.0, &trace, 0, 0)?;
        assert!(acc.with_sensor(sensor.clone()).is_err());
        let mut acc = grid(good.1, 2, 0.1, mode, Some(&sensor))?;
        acc.accumulate_complete_group(&good.0, [&trace], 0, 0)?;
        assert!(acc.with_sensor(sensor.clone()).is_err());
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// F7 benches. One thread, as the detector's deposit is.
// `cargo test --release -p taffeta-waveguide --test coherence_sensor -- --ignored --nocapture`
// ---------------------------------------------------------------------------

/// One deposit of `traces` into a fresh `bins`×`bins` detector over `±half` mm.
fn filled(
    setup: &(Scene, usize),
    traces: &[PhasedBeamResult],
    bins: usize,
    half: f64,
    mode: CoherenceMode,
    sensor: Option<&ProjectingSensor>,
) -> CoherenceDetector {
    let mut acc = grid(setup.1, bins, half, mode, sensor).unwrap();
    acc.accumulate_complete_group(&setup.0, traces, 0, 0).unwrap();
    acc
}

/// An s-polarized wave over the square of half-width `half`, tilted by `theta`
/// in the x-z plane. Every such wave has its field along y.
fn s_wave(theta: f64, half: f64) -> Wave {
    let (k, s, _) = triad(theta, 0.0);
    Wave {
        at: [0.0; 2],
        half,
        k,
        e: as_complex(&s),
    }
}

#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_projecting_sensor_on_the_coherence_detector() -> Fallible<()> {
    let setup = scene(Frame::identity());
    let traces = [-0.03, -0.018, -0.006, 0.006, 0.018, 0.03]
        .iter()
        .map(|&theta| s_wave(theta, 0.9).trace(&setup))
        .collect::<Fallible<Vec<_>>>()?;
    let (bins, half) = (128, 0.8);
    let bare = ProjectingSensor::new();
    let modes = [
        ("incoherent", CoherenceMode::Incoherent),
        ("coherent", CoherenceMode::Coherent),
        (
            "partial_2nm",
            CoherenceMode::PartiallyCoherent { spectral_width_nm: 2.0 },
        ),
    ];
    let (setup, traces, bare) = (&setup, &traces, &bare);
    let mut variants: Vec<Variant<'_>> = Vec::new();
    for (name, mode) in modes {
        // A field in the detector plane is not projected away, so the bare
        // sensor reads what the plain detector reads.
        let plain = filled(setup, traces, bins, half, mode, None);
        let sensed = filled(setup, traces, bins, half, mode, Some(bare));
        let peak = plain.energy_map().iter().fold(0.0_f64, |a, &b| a.max(b));
        assert!(peak > 0.0);
        for (a, b) in plain.energy_map().iter().zip(sensed.signal_map()) {
            assert!((a - b).abs() <= 1e-12 * peak, "{name}: {a} vs {b}");
        }
        for (kind, sensor) in [("plain", None), ("sensor", Some(bare))] {
            variants.push((
                format!("{name}_{kind}"),
                Box::new(move || time_ms(|| filled(setup, traces, bins, half, mode, sensor)).0),
            ));
        }
    }
    interleave("coherent_sensor beams=6 cells=128x128", 9, variants);
    Ok(())
}

#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_partial_coherence_against_fringes_per_cell() -> Fallible<()> {
    let setup = scene(Frame::identity());
    let (bins, half) = (32, 1.6);
    let cell = 2.0 * half / 32.0;
    // Narrow enough that the two waves stay coherent across the whole grid.
    let partial = CoherenceMode::PartiallyCoherent { spectral_width_nm: 0.1 };
    let fringes = [0.1, 1.0, 10.0, 100.0];
    let mut cases = Vec::new();
    for m in fringes {
        // `m` fringe periods across one cell, along x.
        let theta = (m * LAMBDA_NM * 1e-6 / cell).asin();
        let traces = [s_wave(0.0, 1.8).trace(&setup)?, s_wave(theta, 1.8).trace(&setup)?];
        let reference = filled(&setup, &traces, bins, half, CoherenceMode::Incoherent, None);
        for (mode, name, allowed) in [
            // A cosine over `m` periods averages to at most 1/(πm) of its
            // amplitude. The envelope of the partial mode may add one more
            // such edge term.
            (CoherenceMode::Coherent, "coherent", 1.0 / (std::f64::consts::PI * m)),
            (partial, "partial", 2.0 / (std::f64::consts::PI * m)),
        ] {
            let got = filled(&setup, &traces, bins, half, mode, None);
            let worst = got
                .energy_map()
                .iter()
                .zip(reference.energy_map())
                .map(|(a, b)| (a - b).abs() / b)
                .fold(0.0_f64, f64::max);
            println!("check: {name} fringes_per_cell={m} worst |I - I_inc| / I_inc = {worst:.3e}");
            assert!(worst <= allowed.min(1.0) + 1e-9, "{name} {m}: {worst}");
            // Below one fringe per cell the fringes are resolved.
            assert!(m >= 1.0 || worst > 0.5, "{name} {m}: {worst}");
        }
        cases.push((m, traces));
    }
    let setup = &setup;
    let mut variants: Vec<Variant<'_>> = Vec::new();
    for (m, traces) in &cases {
        for (name, mode) in [
            ("partial", partial),
            ("coherent", CoherenceMode::Coherent),
            ("incoherent", CoherenceMode::Incoherent),
        ] {
            variants.push((
                format!("{name}_fringes_{m}"),
                Box::new(move || time_ms(|| filled(setup, traces, bins, half, mode, None)).0),
            ));
        }
    }
    interleave("fringes_per_cell beams=2 cells=32x32", 9, variants);
    Ok(())
}
