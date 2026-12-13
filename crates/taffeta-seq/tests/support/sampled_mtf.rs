use std::ops::Range;
use std::time::Instant;

use taffeta_core::nalgebra::Complex;
use taffeta_core::sampling::maps::Spectrum;
use taffeta_seq::analysis::{
    MtfErrorTarget, MtfFieldPatch, MtfSampleDomain, MtfWavelengths, PupilSampling, SampledMtf, SampledMtfResult,
    Sequence, SpotDiagram,
};
use taffeta_seq::field::Pupil;
use taffeta_seq::{BundleOptions, trace_bundle};

use super::{AimingMode, Field, Launcher, Mtf, PRIMARY_NM, PUPIL_RADIUS_MM, ResolvedSystem, common, tutorial};

const FREQUENCIES: [f64; 4] = [5.0, 10.0, 15.0, 25.0];
const BAND: MtfWavelengths<'_> = MtfWavelengths::Band {
    min_nm: 486.1,
    max_nm: 656.3,
};

fn launcher(system: &ResolvedSystem, nm: f64) -> Launcher<'_> {
    Launcher::new(system, nm)
        .unwrap()
        .with_pupil_radius(PUPIL_RADIUS_MM)
        .with_mode(AimingMode::Paraxial)
}

fn settings(points: usize) -> SampledMtf {
    SampledMtf {
        points,
        scrambles: 8,
        sequence: Sequence::Sobol,
    }
}

fn values(result: &SampledMtfResult) -> [f64; 8] {
    std::array::from_fn(|i| {
        if i < 4 {
            result.mtf.sagittal.values[i]
        } else {
            result.mtf.tangential.values[i - 4]
        }
    })
}

fn errors(result: &SampledMtfResult) -> [f64; 8] {
    std::array::from_fn(|i| {
        if i < 4 {
            result.sagittal_standard_error[i]
        } else {
            result.tangential_standard_error[i - 4]
        }
    })
}

// Deterministic tensor quadrature in area radius (r²), azimuth and wavelength.
fn dense_grid(system: &ResolvedSystem, field: Field, pupil_n: usize, wave_n: usize) -> [f64; 8] {
    let mut sum = [Complex::<f64>::default(); 8];
    let mut traces = Vec::new();
    for wi in 0..wave_n {
        let wavelength = if wave_n == 1 {
            PRIMARY_NM
        } else {
            486.1 + (656.3 - 486.1) * (wi as f64 + 0.5) / wave_n as f64
        };
        let launch = launcher(system, wavelength);
        let launch = launch.for_field(field).unwrap();
        let rays: Vec<_> = (0..pupil_n)
            .flat_map(|i| {
                let radius = ((i as f64 + 0.5) / pupil_n as f64).sqrt();
                (0..pupil_n).map(move |j| Pupil::from_polar(radius, std::f64::consts::TAU * j as f64 / pupil_n as f64))
            })
            .map(|p| launch.launch(p).unwrap())
            .collect();
        trace_bundle(system, &rays, BundleOptions::default(), &mut traces).unwrap();
        for trace in &traces {
            assert!(trace.summary.blocked.is_none());
            let p = trace.image.unwrap().local;
            for (i, &f) in FREQUENCIES.iter().enumerate() {
                for (offset, x) in [(0, p.x), (4, p.y)] {
                    let (sin, cos) = (std::f64::consts::TAU * f * x).sin_cos();
                    sum[i + offset] += Complex::new(cos, sin);
                }
            }
        }
    }
    sum.map(|z| z.norm() / (wave_n * pupil_n * pupil_n) as f64)
}

#[test]
fn sampled_mtf_matches_packet_and_scalar_independent_of_thread_count() {
    let system = tutorial(&common::dispersive_catalogue());
    let field = Field::angle_y(10.0);
    let launcher = launcher(&system, PRIMARY_NM);
    let scalar = launcher.clone().with_scalar_bundles(true);
    let spectrum = Spectrum::new(&[(486.1, 0.0), (550.0, 1.0), (656.3, 0.1)]).unwrap();
    for sequence in [Sequence::Sobol, Sequence::Pseudo] {
        for (wavelengths, field_patch) in [
            (MtfWavelengths::Mono, None),
            (BAND, None),
            (
                MtfWavelengths::Mono,
                Some(MtfFieldPatch {
                    half_x: 0.3,
                    half_y: 0.4,
                }),
            ),
            (
                MtfWavelengths::Spectrum(&spectrum),
                Some(MtfFieldPatch {
                    half_x: 0.3,
                    half_y: 0.4,
                }),
            ),
        ] {
            let domain = MtfSampleDomain {
                wavelengths,
                field_patch,
                seed: 348,
            };
            let sampling = SampledMtf {
                points: 64,
                sequence,
                ..settings(64)
            };
            let run = |threads, launcher: &Launcher<'_>| {
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap()
                    .install(|| Mtf::geometric_sampled_with(launcher, field, &FREQUENCIES, &sampling, &domain).unwrap())
            };
            let one = run(1, &launcher);
            let four = run(4, &launcher);
            assert_eq!(one, four);
            assert_eq!(values(&one).map(f64::to_bits), values(&four).map(f64::to_bits));
            assert_eq!(errors(&one).map(f64::to_bits), errors(&four).map(f64::to_bits));
            let scalar = run(1, &scalar);
            assert_eq!(one.image_hits, scalar.image_hits);
            for (x, y) in values(&one)
                .into_iter()
                .chain(errors(&one))
                .zip(values(&scalar).into_iter().chain(errors(&scalar)))
            {
                assert!((x - y).abs() < 5e-12, "{x} vs {y}");
            }
        }
    }
}

#[test]
fn sampled_mtf_target_extends_the_prefix_and_reports_the_cap() {
    let system = tutorial(&common::dispersive_catalogue());
    let launcher = launcher(&system, PRIMARY_NM);
    let field = Field::angle_y(10.0);
    let domain = MtfSampleDomain::default();
    let initial = settings(32);
    let run = |standard_error, max_points| {
        Mtf::geometric_sampled_to_error(
            &launcher,
            field,
            &FREQUENCIES,
            &initial,
            &domain,
            MtfErrorTarget {
                standard_error,
                max_points,
            },
        )
        .unwrap()
    };
    let capped = run(1e-14, 128);
    assert_eq!(capped.points, 128);
    assert_eq!(capped.target_met, Some(false));
    let mut fixed = Mtf::geometric_sampled(&launcher, field, &FREQUENCIES, &settings(128)).unwrap();
    fixed.target_met = Some(false);
    assert_eq!(capped, fixed);
    let converged = run(0.002, 1024);
    assert_eq!(converged.target_met, Some(true));
    assert!(converged.points > initial.points);
    assert!(errors(&converged).iter().all(|&se| se <= 0.002));
    let dc = Mtf::geometric_sampled(&launcher, field, &[0.0], &initial).unwrap();
    assert_eq!(dc.mtf.at(0.0), (1.0, 1.0));
    assert_eq!(dc.sagittal_standard_error, [0.0]);
    assert_eq!(dc.tangential_standard_error, [0.0]);
    assert!(Mtf::geometric_sampled(&launcher, field, &[f64::NAN], &initial).is_err());
    assert!(
        Mtf::geometric_sampled(
            &launcher,
            field,
            &[1.0],
            &SampledMtf {
                scrambles: 1,
                ..initial
            }
        )
        .is_err()
    );
}

#[test]
fn sampled_mtf_agrees_with_histogram_within_binning_error() {
    let system = tutorial(&common::dispersive_catalogue());
    let launcher = launcher(&system, PRIMARY_NM);
    let field = Field::angle_y(10.0);
    let pattern = PupilSampling::Sobol { points: 4096, seed: 0 };
    let spot = SpotDiagram::compute_with(&launcher, field, pattern).unwrap();
    assert_eq!(spot.used(), 4096);
    assert!(spot.chief.is_some());
    assert!(spot.rms_radius_mm.is_finite() && spot.rms_radius_mm > 0.0);
    let bins = 128;
    let binned = Mtf::geometric(&launcher, field, &FREQUENCIES, bins, pattern).unwrap();
    let sampled = Mtf::geometric_sampled(&launcher, field, &FREQUENCIES, &settings(4096)).unwrap();
    let coords = spot.coordinates();
    for (axis, curve, direct, errors) in [
        (
            0,
            binned.sagittal,
            sampled.mtf.sagittal,
            sampled.sagittal_standard_error,
        ),
        (
            1,
            binned.tangential,
            sampled.mtf.tangential,
            sampled.tangential_standard_error,
        ),
    ] {
        let low = coords.iter().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
        let high = coords.iter().map(|p| p[axis]).fold(f64::NEG_INFINITY, f64::max);
        for (i, &f) in FREQUENCIES.iter().enumerate() {
            // Moving a ray to the bin centre changes phase by at most
            // pi*f*bin_width. Use the actual observed mean displacement.
            let width = (high - low) / bins as f64;
            let mean_shift = coords
                .iter()
                .map(|p| {
                    let cell = ((p[axis] - low) / width).floor().min((bins - 1) as f64);
                    (p[axis] - (low + (cell + 0.5) * width)).abs()
                })
                .sum::<f64>()
                / coords.len() as f64;
            let budget = std::f64::consts::TAU * f * mean_shift + 3.0 * errors[i];
            assert!((curve.values[i] - direct.values[i]).abs() <= budget);
        }
    }
}

fn rms(values: impl IntoIterator<Item = f64>) -> f64 {
    let (sum, count) = values
        .into_iter()
        .fold((0.0, 0), |(sum, count), x| (sum + x * x, count + 1));
    (sum / f64::from(count)).sqrt()
}

struct Trial {
    values: [f64; 8],
    errors: [f64; 8],
    seconds: f64,
}

fn trials(
    launch: &Launcher<'_>,
    field: Field,
    wavelengths: MtfWavelengths<'_>,
    sampling: SampledMtf,
    seeds: Range<u64>,
) -> Vec<Trial> {
    seeds
        .map(|seed| {
            let domain = MtfSampleDomain {
                wavelengths,
                seed: 12817 + seed * 10007,
                field_patch: None,
            };
            let time = Instant::now();
            let result = Mtf::geometric_sampled_with(launch, field, &FREQUENCIES, &sampling, &domain).unwrap();
            let seconds = time.elapsed().as_secs_f64();
            assert_eq!(result.image_hits, sampling.points * sampling.scrambles);
            Trial {
                values: values(&result),
                errors: errors(&result),
                seconds,
            }
        })
        .collect()
}

fn relative_rms(values: [f64; 8], reference: [f64; 8]) -> f64 {
    rms(values
        .into_iter()
        .zip(reference)
        .filter(|(_, r)| *r >= 0.05)
        .map(|(x, r)| x / r))
}

fn difference(values: [f64; 8], reference: [f64; 8]) -> [f64; 8] {
    std::array::from_fn(|i| values[i] - reference[i])
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    (values[(values.len() - 1) / 2] + values[values.len() / 2]) * 0.5
}

// Estimate the scale of the errors over disjoint groups of seeds. Comparing
// a single realized deviation to a standard deviation would instead measure
// the median of an absolute standardized error, whose expectation depends on
// correlations across the frequencies.
fn calibration(trials: &[Trial], reference: [f64; 8]) -> f64 {
    median(
        trials
            .as_chunks::<16>()
            .0
            .iter()
            .map(|group| {
                let measured = rms(group
                    .iter()
                    .map(|trial| relative_rms(difference(trial.values, reference), reference)));
                let estimated = rms(group.iter().map(|trial| relative_rms(trial.errors, reference)));
                measured / estimated
            })
            .collect(),
    )
}

#[test]
fn sobol_mtf_bias_and_error_bar_calibration() {
    let system = tutorial(&common::dispersive_catalogue());
    let launcher = launcher(&system, PRIMARY_NM);
    let field = Field::angle_y(10.0);
    let reference = dense_grid(&system, field, 192, 1);
    let trials = trials(&launcher, field, MtfWavelengths::Mono, settings(128), 0..128);
    let calibration = calibration(&trials, reference);
    assert!(
        (0.8..=1.25).contains(&calibration),
        "median measured / estimated = {calibration}"
    );
    for (i, want) in reference.into_iter().enumerate() {
        // The magnitude estimator has finite-sample bias near an OTF null.
        if want < 0.05 {
            continue;
        }
        let n = trials.len() as f64;
        let mean = trials.iter().map(|trial| trial.values[i]).sum::<f64>() / n;
        let measured_se = rms(trials.iter().map(|trial| trial.values[i] - mean)) / (n - 1.0).sqrt();
        assert!(
            (mean - want).abs() < 3.5 * measured_se,
            "frequency {i}: {mean} vs {want}, SE {measured_se}"
        );
    }
}

#[test]
#[ignore = "release ray-count and timing measurement"]
fn sampled_mtf_ray_count() {
    let system = tutorial(&common::dispersive_catalogue());
    let launcher = launcher(&system, PRIMARY_NM);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(8).build().unwrap();
    pool.install(|| {
        for (label, wavelength, waves) in [("mono", MtfWavelengths::Mono, 1), ("band", BAND, 32)] {
            for angle in [0.0, 10.0] {
                let field = Field::angle_y(angle);
                let reference = dense_grid(&system, field, 192, waves);
                let check = dense_grid(&system, field, 96, waves.div_ceil(2));
                let reference_delta = relative_rms(difference(check, reference), reference);
                println!("{label} {angle:>2}: reference {reference:?}, grid refinement {reference_delta:.6}");
                assert!(reference_delta < 0.0004);
                let mut rays = Vec::new();
                for (sequence, start) in [(Sequence::Sobol, 16), (Sequence::Pseudo, 512)] {
                    let mut points = start;
                    loop {
                        let sampling = SampledMtf {
                            sequence,
                            ..settings(points)
                        };
                        let seeds = trials(&launcher, field, wavelength, sampling, 0..64);
                        let measured = rms(seeds
                            .iter()
                            .map(|trial| relative_rms(difference(trial.values, reference), reference)));
                        let ratio = calibration(&seeds, reference);
                        let elapsed = median(seeds.iter().map(|trial| trial.seconds * 1000.0).collect());
                        let count = points * sampling.scrambles;
                        println!(
                            "{sequence:?} {count:>7}: rel RMS {:.4}%, calibration {ratio:.3}, median {elapsed:.3} ms",
                            measured * 100.0
                        );
                        if measured < 0.01 {
                            rays.push(count);
                            if sequence == Sequence::Sobol {
                                let calibration_trials = trials(&launcher, field, wavelength, sampling, 64..576);
                                let ratio = calibration(&calibration_trials, reference);
                                println!("Sobol calibration across 512 seeds at {count} rays: {ratio:.3}");
                                assert!((0.8..=1.25).contains(&ratio), "{label} {angle}: calibration {ratio}");
                            }
                            break;
                        }
                        assert!(points < 65536, "failed to reach 1%");
                        points *= 2;
                    }
                }
                assert!(rays[1] >= 30 * rays[0], "{label} {angle}: {rays:?}");
            }
        }
    });
}
