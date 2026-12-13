//! Phase K3: continuous stochastic sources, uniformity with jackknife error
//! bars, sampled target-error loops, and multi-position eyebox evaluation.

mod support;

use taffeta_core::Vec3;
use taffeta_core::fresnel::Index;
use taffeta_core::polarization::JonesVector;
use taffeta_waveguide::{
    Eyebox, FieldDomain, MapError, PupilDomain, RouletteSampling, Sequence, Spectrum, StochasticSource, StopMetric,
    StopRule, TargetError, TraceConfig, TraceMode, Tracer, Uniformity, UniformityMetric, UniformitySpread,
    WavelengthDomain,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Builds the standard diffractive expansion slab with a 3×3 eyebox and a 5-D
/// continuous stochastic source for fast statistical tests.
fn test_slab()
-> core::result::Result<(taffeta_waveguide::Plate, usize, Eyebox, StochasticSource), Box<dyn std::error::Error>> {
    let (plate, detector) = support::expansion_plate(support::table(vec![(-1, 0.25)]))?;
    let eye = Eyebox::new(detector, 3, 1, (1.0, 11.0), (-2.0, 2.0), 1, 1)?;
    let source = StochasticSource::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), support::LAMBDA_NM)?
        .with_pupil(PupilDomain::Disk { radius_mm: 0.8 })?
        .with_field(FieldDomain::Cone {
            half_angle_rad: 2.0_f64.to_radians(),
        })?
        .with_wavelength(WavelengthDomain::Band {
            min_nm: 520.0,
            max_nm: 544.0,
        })?
        .with_sequence(Sequence::Sobol);
    Ok((plate, detector, eye, source))
}

#[test]
fn stochastic_source_domains_and_validation() -> TestResult {
    // Disk + Cone + Band
    let s1 = StochasticSource::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), 532.0)?
        .with_pupil(PupilDomain::Disk { radius_mm: 2.0 })?
        .with_field(FieldDomain::Cone {
            half_angle_rad: 5.0_f64.to_radians(),
        })?
        .with_wavelength(WavelengthDomain::Band {
            min_nm: 500.0,
            max_nm: 600.0,
        })?
        .with_total_flux(2.5)?;
    let rays = s1.sample_batch(64, 42)?;
    assert_eq!(rays.len(), 64);
    let flux: f64 = rays.iter().map(|r| r.energy).sum();
    assert!((flux - 2.5).abs() < 1e-12);
    for r in &rays {
        assert!(r.origin.x * r.origin.x + r.origin.y * r.origin.y <= 4.0 + 1e-12);
        assert!(r.wavelength_nm >= 500.0 && r.wavelength_nm <= 600.0);
        assert!(r.direction.z >= 5.0_f64.to_radians().cos() - 1e-12);
    }

    // Rectangle pupil + Rectangle field + Tabulated Spectrum + Backoff
    let spec = Spectrum::new(&[(480.0, 0.2), (532.0, 1.0), (620.0, 0.1)])?;
    let s2 = StochasticSource::new(Vec3::new(1.0, 2.0, 0.0), Vec3::z(), 532.0)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 1.0,
            half_y_mm: 0.5,
        })?
        .with_field(FieldDomain::Rectangle {
            half_x_rad: 3.0_f64.to_radians(),
            half_y_rad: 2.0_f64.to_radians(),
        })?
        .with_wavelength(WavelengthDomain::Spectrum(spec))?
        .with_backoff(1.0)?;
    let rays2 = s2.sample_batch(32, 99)?;
    assert_eq!(rays2.len(), 32);
    for r in &rays2 {
        assert!(r.wavelength_nm >= 480.0 && r.wavelength_nm <= 620.0);
        // Backed off by 1 mm along -direction, so origin + direction lies on z = 0.
        let face = r.origin + r.direction;
        assert!(face.z.abs() < 1e-12, "face z = {}", face.z);
        assert!((face.x - 1.0).abs() <= 1.0 + 1e-12);
        assert!((face.y - 2.0).abs() <= 0.5 + 1e-12);
    }

    // Reject non-power-of-two batch for Sobol in trace_to_target_sampled
    let (plate, _, eye, source) = test_slab()?;
    let det_cfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&plate.scene, &det_cfg);
    let bad = TargetError::new(0.05).with_batch_rays(25);
    assert!(tracer.trace_to_target_sampled(&source, &eye, &bad).is_err());
    Ok(())
}

#[test]
fn uniformity_spread_jackknife_matches_closed_form_on_linear_case() -> TestResult {
    // On a 2-bin map [a_b, 1.0], min_over_max = a_b (for a_b < 1.0), which is
    // linear in a_b, so the jackknife SE must equal the ordinary sample SE
    // s / sqrt(B) to machine precision!
    let vals = [0.40, 0.50, 0.60, 0.45, 0.55, 0.48, 0.52, 0.46];
    let mut sp = UniformitySpread::new(2, 1);
    for &a in &vals {
        sp.push(&[a, 1.0])?;
    }
    let est = sp.estimate();
    let mean = vals.iter().sum::<f64>() / vals.len() as f64;
    let var = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (vals.len() - 1) as f64;
    let exact_se = (var / vals.len() as f64).sqrt();
    assert!((est.value.min_over_max - mean).abs() < 1e-14);
    assert!(
        (est.min_over_max_se - exact_se).abs() < 1e-14,
        "jackknife SE {} vs exact SE {exact_se}",
        est.min_over_max_se
    );
    assert_eq!(sp.per_batch().len(), vals.len());
    Ok(())
}

#[test]
fn sampled_trace_is_unbiased_closes_ledger_and_stops_on_uniformity() -> TestResult {
    let (plate, detector, eye, source) = test_slab()?;
    let det_cfg = TraceConfig::deterministic().with_energy_cutoff(1e-6);

    // Dense reference: 16 scrambles × 256 Sobol rays = 4,096 deterministic rays.
    let ref_target = TargetError::sampled(1e-9)
        .with_batch_rays(256)
        .with_min_batches(16)
        .with_max_rays(4_096);
    let reference = Tracer::new(
        &plate.scene,
        &TraceConfig {
            seed: 900_001,
            ..det_cfg.clone()
        },
    )
    .trace_to_target_sampled(&source, &eye, &ref_target)?;

    // Check ledger closure on every ray in both deterministic and roulette modes
    // (scalar and polarized).
    let state = JonesVector::new(Index::new(0.6, 0.0), Index::new(0.48, 0.64));
    let batch = source.sample_batch(64, 1234)?;
    for mode in [TraceMode::Deterministic, TraceMode::RussianRoulette] {
        let cfg = TraceConfig {
            mode,
            energy_cutoff: 1e-4,
            ..TraceConfig::default()
        }
        .with_eyebox(detector)
        .with_roulette_sampling(RouletteSampling::EyeboxAware);
        let tracer = Tracer::new(&plate.scene, &cfg);
        for r in tracer.trace(&batch)? {
            assert!(r.closes(1e-10), "{mode:?} scalar residual {}", r.imbalance());
        }
        for r in tracer.trace_polarized(&batch, &state)? {
            assert!(r.closes(1e-10), "{mode:?} polarized residual {}", r.trace.imbalance());
        }
    }

    // Unbiasedness over 32 independent scrambles for both Sobol and Pseudo.
    for seq in [Sequence::Sobol, Sequence::Pseudo] {
        let src = source.clone().with_sequence(seq);
        let mut sum_map = vec![0.0_f64; reference.map.len()];
        let mut sq_err = 0.0_f64;
        let mut sum_est_rms = 0.0_f64;
        let mut sq_cv = 0.0_f64;
        let mut sum_est_cv = 0.0_f64;
        let runs = 32u64;
        let target = TargetError::sampled(1e-9)
            .with_batch_rays(64)
            .with_min_batches(8)
            .with_max_rays(512);

        for s in 0..runs {
            let cfg = TraceConfig {
                seed: 10_000 + s * 7_919,
                ..det_cfg.clone()
            };
            let traced = Tracer::new(&plate.scene, &cfg).trace_to_target_sampled(&src, &eye, &target)?;
            assert_eq!(traced.batches, 8);
            assert_eq!(traced.rays, 512);
            for (dst, &v) in sum_map.iter_mut().zip(&traced.map) {
                *dst += v;
            }
            let em = MapError::of(&traced.map, &reference.map).rms;
            sq_err += em * em;
            sum_est_rms += traced.rms;
            let e_cv = (traced.uniformity.value.cv - reference.uniformity.value.cv).abs();
            sq_cv += e_cv * e_cv;
            sum_est_cv += traced.uniformity.cv_se;
        }
        #[allow(clippy::cast_precision_loss)]
        let r_f = runs as f64;
        let mean_map: Vec<f64> = sum_map.iter().map(|&v| v / r_f).collect();
        let bias = MapError::of(&mean_map, &reference.map).rms;
        let meas_rms = (sq_err / r_f).sqrt();
        let est_rms = sum_est_rms / r_f;
        let map_cal = meas_rms / est_rms;
        let meas_cv = (sq_cv / r_f).sqrt();
        let est_cv = sum_est_cv / r_f;
        let cv_cal = meas_cv / est_cv;
        let se_mean = ((meas_rms * meas_rms) / r_f + reference.rms * reference.rms).sqrt();
        let z = bias / se_mean;
        println!(
            "K3 {seq:?} (32 runs x 512 rays): bias={:.3}% ({z:.2} SE), map cal={map_cal:.3} (meas={:.3}%, est={:.3}%), cv cal={cv_cal:.3}",
            bias * 100.0,
            meas_rms * 100.0,
            est_rms * 100.0,
        );
        assert!(z < 4.0, "{seq:?} bias too large: {bias:.4} ({z:.2} SE)");
        assert!(
            (0.75..=1.30).contains(&map_cal),
            "{seq:?} map calibration out of band: {map_cal:.3}"
        );
        assert!(
            (0.75..=1.35).contains(&cv_cal),
            "{seq:?} cv calibration out of band: {cv_cal:.3}"
        );
    }

    // Stopping on a uniformity target (relative CV error <= 5%) enforces at
    // least MIN_UNIFORMITY_BATCHES (8) batches and meets target.
    let u_target = TargetError::sampled(0.05)
        .with_batch_rays(64)
        .with_min_batches(4)
        .with_max_rays(4_096)
        .with_stop_metric(StopMetric::UniformityRelative(UniformityMetric::Cv))
        .with_stop_rule(StopRule::Estimate);
    assert!(u_target.min_batches >= taffeta_waveguide::MIN_UNIFORMITY_BATCHES);
    let u_traced = Tracer::new(&plate.scene, &det_cfg).trace_to_target_sampled(&source, &eye, &u_target)?;
    assert!(u_traced.met(), "expected uniformity target to be met");
    assert!(u_traced.batches >= taffeta_waveguide::MIN_UNIFORMITY_BATCHES);
    assert!(u_traced.uniformity.relative_se(UniformityMetric::Cv) <= 0.05);
    assert_eq!(u_traced.per_batch_uniformity.len(), u_traced.batches);
    Ok(())
}

#[test]
fn sampled_trace_and_positions_are_thread_count_independent() -> TestResult {
    let (plate, detector, eye, source) = test_slab()?;
    let positions = Eyebox::at_positions(detector, &[(3.0, 0.0), (6.0, 0.0), (9.0, 0.0)], 1.5, 1.5, 2, 2)?;
    let state = JonesVector::new(Index::new(0.6, 0.0), Index::new(0.48, 0.64));
    let cfg = TraceConfig {
        mode: TraceMode::RussianRoulette,
        energy_cutoff: 1e-4,
        seed: 55_123,
        ..TraceConfig::default()
    }
    .with_eyebox(detector);
    let target = TargetError::sampled(0.05)
        .with_batch_rays(64)
        .with_min_batches(4)
        .with_max_rays(256);

    let run_with = |threads: usize| -> core::result::Result<_, Box<dyn std::error::Error>> {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
        let res = pool.install(|| -> taffeta_waveguide::Result<_> {
            let tracer = Tracer::new(&plate.scene, &cfg);
            let s = tracer.trace_to_target_sampled(&source, &eye, &target)?;
            let sp = tracer.trace_to_target_sampled_polarized(&source, &eye, &state, &target)?;
            let pos = tracer.trace_sampled_positions(&source, &positions, 64, 4)?;
            Ok((s, sp, pos))
        })?;
        Ok(res)
    };

    let (s1, sp1, p1) = run_with(1)?;
    let (s4, sp4, p4) = run_with(4)?;

    assert_eq!(s1.map, s4.map);
    assert_eq!(s1.rms.to_bits(), s4.rms.to_bits());
    assert_eq!(s1.uniformity, s4.uniformity);
    assert_eq!(sp1.map, sp4.map);
    assert_eq!(sp1.rms.to_bits(), sp4.rms.to_bits());
    assert_eq!(p1.len(), p4.len());
    for (a, b) in p1.iter().zip(&p4) {
        assert_eq!(a.map, b.map);
        assert_eq!(a.rms.to_bits(), b.rms.to_bits());
        assert_eq!(a.uniformity, b.uniformity);
        assert_eq!(a.efficiency.to_bits(), b.efficiency.to_bits());
    }
    Ok(())
}

#[test]
fn multi_position_helper_matches_separate_runs_bit_for_bit() -> TestResult {
    let (plate, detector, _, source) = test_slab()?;
    let positions = Eyebox::at_positions(detector, &[(3.0, -0.5), (6.0, 0.0), (9.0, 0.5)], 1.5, 1.5, 2, 2)?;
    let cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        energy_cutoff: 1e-6,
        seed: 88_001,
        ..TraceConfig::default()
    };
    let tracer = Tracer::new(&plate.scene, &cfg);
    let shared = tracer.trace_sampled_positions(&source, &positions, 64, 4)?;
    assert_eq!(shared.len(), positions.len());

    // Compare each position against a separate `trace_to_target_sampled` run
    // with the exact same batch_rays, batches, and seed.
    let fixed_target = TargetError::sampled(1e-12)
        .with_batch_rays(64)
        .with_min_batches(4)
        .with_max_rays(256);
    for (idx, (pos_res, eye)) in shared.iter().zip(&positions).enumerate() {
        let separate = tracer.trace_to_target_sampled(&source, eye, &fixed_target)?;
        assert_eq!(pos_res.map, separate.map, "position {idx} map mismatch");
        assert_eq!(
            pos_res.rms.to_bits(),
            separate.rms.to_bits(),
            "position {idx} rms mismatch"
        );
        assert_eq!(
            pos_res.uniformity, separate.uniformity,
            "position {idx} uniformity mismatch"
        );
        let expected_eff: f64 = separate.map.iter().sum::<f64>() / source.total_flux;
        assert_eq!(pos_res.efficiency.to_bits(), expected_eff.to_bits());
        assert_eq!(
            pos_res.uniformity.value,
            Uniformity::of(&separate.map, eye.bins_x, eye.bins_y)
        );
    }

    // Polarized multi-position also matches separate runs bit-for-bit.
    let state = JonesVector::new(Index::new(0.6, 0.0), Index::new(0.48, 0.64));
    let shared_pol = tracer.trace_sampled_positions_polarized(&source, &positions, &state, 64, 4)?;
    for (idx, (pos_res, eye)) in shared_pol.iter().zip(&positions).enumerate() {
        let separate = tracer.trace_to_target_sampled_polarized(&source, eye, &state, &fixed_target)?;
        assert_eq!(pos_res.map, separate.map, "polarized position {idx} map mismatch");
        assert_eq!(pos_res.uniformity, separate.uniformity);
    }
    Ok(())
}
