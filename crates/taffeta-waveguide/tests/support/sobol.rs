use taffeta_core::Ray;
use taffeta_waveguide::{
    DEFAULT_SOBOL_DIMS, Eyebox, MapError, RouletteSampling, Sampling, Scene, StopRule, TargetError,
    TraceConfig, Tracer,
};

fn median_and_range_usize(values: &mut [usize]) -> (usize, usize, usize) {
    values.sort_unstable();
    let mid = values.len() / 2;
    (values[mid], values[0], values[values.len() - 1])
}

fn median_and_range_f64(values: &mut [f64]) -> (f64, f64, f64) {
    values.sort_by(f64::total_cmp);
    let mid = values.len() / 2;
    (values[mid], values[0], values[values.len() - 1])
}

fn max_rays_for_fixed_batches(batch_rays: usize, batches: usize, guided: bool) -> usize {
    let main = batch_rays * batches;
    if !guided {
        return main;
    }
    let cap = batch_rays.saturating_mul(2).max(64);
    let mut pilot = (main / 32).min(cap);
    for _ in 0..4 {
        pilot = ((main + pilot) / 32).min(cap);
    }
    main + pilot
}

/// Prints the Phase J2 go/no-go table (24 seeds, Phase H configuration) and
/// fixed-batch calibration table (16, 32, 64 batches) for one fixture.
#[allow(dead_code)]
pub fn go_no_go_rows(
    label: &str,
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    config: &TraceConfig,
    reference: &[f64],
) -> Result<(), taffeta_waveguide::Error> {
    let seeds = 24_u64;
    let sobol = Sampling::ScrambledSobol { dims: DEFAULT_SOBOL_DIMS };

    println!(
        "\n# J2 fixed-batch calibration ({seeds} seeds, Sobol dims={DEFAULT_SOBOL_DIMS}): {label}\n\
         | fixture | sequence | proposal | batches | declared rms % | measured rms % | ratio (decl/meas) | median meas % | max meas % |"
    );
    for (seq_name, seq) in [("pseudo", Sampling::Pseudo), ("sobol8", sobol)] {
        for (prop_name, proposal) in [
            ("aware", RouletteSampling::EyeboxAware),
            ("guided", RouletteSampling::Guided),
        ] {
            let is_guided = proposal == RouletteSampling::Guided;
            for batches in [16_usize, 32, 64] {
                let max_rays = max_rays_for_fixed_batches(rays.len(), batches, is_guided);
                let target = TargetError::new(1e-12)
                    .with_batch_rays(rays.len())
                    .with_min_batches(batches)
                    .with_max_rays(max_rays);
                let mut declared = Vec::with_capacity(seeds as usize);
                let mut measured = Vec::with_capacity(seeds as usize);
                for seed in 0..seeds {
                    let cfg = TraceConfig {
                        seed: 2000 + seed * 7_919,
                        ..config
                            .clone()
                            .with_roulette_sampling(proposal)
                            .with_sampling(seq)
                    };
                    let traced = Tracer::new(scene, &cfg).trace_to_target(rays, eye, &target)?;
                    assert_eq!(traced.batches, batches, "{label} {seq_name} {prop_name} batches");
                    declared.push(traced.rms);
                    measured.push(MapError::of(&traced.map, reference).rms);
                }
                let qmean = |vals: &[f64]| {
                    (vals.iter().map(|v| v * v).sum::<f64>() / vals.len() as f64).sqrt()
                };
                let d_rms = qmean(&declared);
                let m_rms = qmean(&measured);
                let mut sorted = measured.clone();
                let (m_med, _, m_hi) = median_and_range_f64(&mut sorted);
                println!(
                    "| {label} | {seq_name} | {prop_name} | {batches} | {:.3} | {:.3} | {:.3} | {:.3} | {:.3} |",
                    d_rms * 100.0,
                    m_rms * 100.0,
                    d_rms / m_rms,
                    m_med * 100.0,
                    m_hi * 100.0,
                );
            }
        }
    }

    println!(
        "\n# J2 stopped 1% target ({seeds} seeds, Sobol dims={DEFAULT_SOBOL_DIMS}): {label}\n\
         | fixture | rule | sequence | proposal | rays median [range] | ms median [range] | met | <=1.0% | <=1.1% | declared med % | measured med % [range] |"
    );
    for (rule_name, rule) in [
        ("estimate", StopRule::Estimate),
        ("conservative", StopRule::Conservative),
    ] {
        let target = TargetError::default()
            .with_batch_rays(rays.len())
            .with_stop_rule(rule);
        for (prop_name, proposal) in [
            ("aware", RouletteSampling::EyeboxAware),
            ("guided", RouletteSampling::Guided),
        ] {
            if rule == StopRule::Conservative && proposal == RouletteSampling::Guided {
                continue;
            }
            for (seq_name, seq) in [("pseudo", Sampling::Pseudo), ("sobol8", sobol)] {
                let mut counts = Vec::with_capacity(seeds as usize);
                let mut times = Vec::with_capacity(seeds as usize);
                let mut declared = Vec::with_capacity(seeds as usize);
                let mut measured = Vec::with_capacity(seeds as usize);
                let mut met = 0_usize;
                let mut under_10 = 0_usize;
                let mut under_11 = 0_usize;
                for seed in 0..seeds {
                    let cfg = TraceConfig {
                        seed: 2000 + seed * 7_919,
                        ..config
                            .clone()
                            .with_roulette_sampling(proposal)
                            .with_sampling(seq)
                    };
                    let traced = Tracer::new(scene, &cfg).trace_to_target(rays, eye, &target)?;
                    let err = MapError::of(&traced.map, reference).rms;
                    counts.push(traced.rays);
                    times.push(traced.seconds * 1e3);
                    declared.push(traced.rms * 100.0);
                    measured.push(err * 100.0);
                    met += usize::from(traced.met());
                    under_10 += usize::from(err <= 0.01);
                    under_11 += usize::from(err <= 0.011);
                }
                let (c_med, c_lo, c_hi) = median_and_range_usize(&mut counts);
                let (t_med, t_lo, t_hi) = median_and_range_f64(&mut times);
                let (d_med, _, _) = median_and_range_f64(&mut declared);
                let (m_med, m_lo, m_hi) = median_and_range_f64(&mut measured);
                println!(
                    "| {label} | {rule_name} | {seq_name} | {prop_name} | {c_med} [{c_lo}–{c_hi}] | {t_med:.2} [{t_lo:.2}–{t_hi:.2}] | {met}/{seeds} | {under_10}/{seeds} | {under_11}/{seeds} | {d_med:.3} | {m_med:.3} [{m_lo:.3}–{m_hi:.3}] |",
                );
            }
        }
    }
    Ok(())
}

/// Measures single-batch RMS error vs batch ray count `N` (powers of 2 times
/// the bundle size, or exact powers of 2 for single-ray / replicated batches)
/// over 32 independent scrambles to fit the log-log convergence slope
/// `RMS ~ N^alpha` (standard MC has `alpha = -0.5`, variance slope `-1.0`).
#[allow(dead_code)]
pub fn variance_vs_n_rows(
    label: &str,
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    config: &TraceConfig,
    reference: &[f64],
) -> Result<(), taffeta_waveguide::Error> {
    let scrambles = 32_u64;
    let multipliers = [1_usize, 2, 4, 8, 16];
    let sobol = Sampling::ScrambledSobol { dims: DEFAULT_SOBOL_DIMS };

    println!(
        "\n# J2 variance vs batch size N ({scrambles} independent scrambles): {label}\n\
         | fixture | sequence | mult | N (rays) | rms_error % | variance (rms^2) |"
    );
    for (seq_name, seq) in [("pseudo", Sampling::Pseudo), ("sobol8", sobol)] {
        let mut xs = Vec::with_capacity(multipliers.len());
        let mut ys_var = Vec::with_capacity(multipliers.len());
        for &mult in &multipliers {
            let n_rays = rays.len() * mult;
            let batch: Vec<Ray> = rays.iter().copied().cycle().take(n_rays).collect();
            let mut sq_err_sum = 0.0_f64;
            for s in 0..scrambles {
                let cfg = TraceConfig {
                    seed: 5000 + s * 10_007,
                    ..config
                        .clone()
                        .with_roulette_sampling(RouletteSampling::EyeboxAware)
                        .with_sampling(seq)
                };
                let mut acc = eye.clone();
                for res in Tracer::new(scene, &cfg).trace(&batch)? {
                    acc.accumulate(scene, &res, 0, 0)?;
                }
                #[allow(clippy::cast_precision_loss)]
                let scale = 1.0 / mult as f64;
                let scaled: Vec<f64> = acc.bins().iter().map(|v| v * scale).collect();
                let err = MapError::of(&scaled, reference).rms;
                sq_err_sum += err * err;
            }
            #[allow(clippy::cast_precision_loss)]
            let var = sq_err_sum / scrambles as f64;
            let rms = var.sqrt();
            println!(
                "| {label} | {seq_name} | {mult}x | {n_rays} | {:.3} | {:.3e} |",
                rms * 100.0,
                var,
            );
            #[allow(clippy::cast_precision_loss)]
            xs.push((n_rays as f64).ln());
            ys_var.push(var.ln());
        }
        // Ordinary least squares slope of ln(variance) vs ln(N).
        // Standard Monte Carlo has variance slope = -1.0 (RMS slope = -0.5).
        #[allow(clippy::cast_precision_loss)]
        let n = xs.len() as f64;
        let mx = xs.iter().sum::<f64>() / n;
        let my = ys_var.iter().sum::<f64>() / n;
        let num: f64 = xs.iter().zip(&ys_var).map(|(x, y)| (x - mx) * (y - my)).sum();
        let den: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
        let var_slope = num / den;
        let rms_slope = var_slope * 0.5;
        println!(
            "  slope ({label}, {seq_name}): variance ~ N^({var_slope:.3}), RMS ~ N^({rms_slope:.3})"
        );
    }
    Ok(())
}
