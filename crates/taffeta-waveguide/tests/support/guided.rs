use taffeta_core::Ray;
use taffeta_waveguide::{
    Eyebox, MapError, RouletteSampling, Scene, StopRule, TargetError, TraceConfig, Tracer,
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

pub fn target_rows(
    label: &str,
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    config: &TraceConfig,
    reference: &[f64],
) -> Result<(), taffeta_waveguide::Error> {
    println!(
        "| fixture | rule | proposal | rays median [range] | pilot | ms median [range] | declared % | measured % [range] | met |"
    );
    let seeds = [1007_u64, 1008, 1009, 1010, 1011];
    for (rule_name, rule) in [
        ("estimate", StopRule::Estimate),
        ("conservative", StopRule::Conservative),
    ] {
        let target = TargetError::default()
            .with_batch_rays(rays.len())
            .with_stop_rule(rule);
        for (name, sampling) in [
            ("plain", RouletteSampling::Plain),
            ("aware", RouletteSampling::EyeboxAware),
            ("guided", RouletteSampling::Guided),
        ] {
            if rule == StopRule::Conservative && sampling == RouletteSampling::Plain {
                continue;
            }
            let mut counts = Vec::with_capacity(seeds.len());
            let mut times = Vec::with_capacity(seeds.len());
            let mut declared = Vec::with_capacity(seeds.len());
            let mut measured = Vec::with_capacity(seeds.len());
            let mut pilot = 0;
            let mut met = 0;
            for seed in seeds {
                let config = TraceConfig {
                    seed,
                    ..config.clone().with_roulette_sampling(sampling)
                };
                let traced = Tracer::new(scene, &config).trace_to_target(rays, eye, &target)?;
                counts.push(traced.rays);
                times.push(traced.seconds * 1e3);
                declared.push(traced.rms * 100.0);
                measured.push(MapError::of(&traced.map, reference).rms * 100.0);
                pilot = traced.pilot_rays;
                met += usize::from(traced.met());
            }
            let (c_med, c_lo, c_hi) = median_and_range_usize(&mut counts);
            let (t_med, t_lo, t_hi) = median_and_range_f64(&mut times);
            let (d_med, _, _) = median_and_range_f64(&mut declared);
            let (m_med, m_lo, m_hi) = median_and_range_f64(&mut measured);
            println!(
                "| {label} | {rule_name} | {name} | {c_med} [{c_lo}–{c_hi}] | {pilot} | {t_med:.2} [{t_lo:.2}–{t_hi:.2}] | {d_med:.3} | {m_med:.3} [{m_lo:.3}–{m_hi:.3}] | {met}/{} |",
                seeds.len(),
            );
        }
    }
    Ok(())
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

#[allow(dead_code)]
pub fn calibration_rows(
    label: &str,
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    config: &TraceConfig,
    reference: &[f64],
) -> Result<(), taffeta_waveguide::Error> {
    let seeds = 24_u64;
    println!(
        "\n# calibration (fixed batches, {seeds} seeds): {label}\n\
         | fixture | proposal | batches | declared rms % | measured rms % | ratio (decl/meas) | median meas % | max meas % |"
    );
    for (name, sampling) in [
        ("aware", RouletteSampling::EyeboxAware),
        ("guided", RouletteSampling::Guided),
    ] {
        let is_guided = sampling == RouletteSampling::Guided;
        for batches in [16_usize, 32, 64] {
            let max_rays = max_rays_for_fixed_batches(rays.len(), batches, is_guided);
            let target = TargetError::new(1e-12)
                .with_batch_rays(rays.len())
                .with_min_batches(batches)
                .with_max_rays(max_rays);
            let mut declared = Vec::with_capacity(seeds as usize);
            let mut measured = Vec::with_capacity(seeds as usize);
            for seed in 0..seeds {
                let config = TraceConfig {
                    seed: 2000 + seed * 7_919,
                    ..config.clone().with_roulette_sampling(sampling)
                };
                let traced = Tracer::new(scene, &config).trace_to_target(rays, eye, &target)?;
                assert_eq!(traced.batches, batches, "{label} {name} batches");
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
                "| {label} | {name} | {batches} | {:.3} | {:.3} | {:.3} | {:.3} | {:.3} |",
                d_rms * 100.0,
                m_rms * 100.0,
                d_rms / m_rms,
                m_med * 100.0,
                m_hi * 100.0,
            );
        }
    }
    println!(
        "\n# stopped 1% target ({seeds} seeds): {label}\n\
         | fixture | rule | proposal | rays median [range] | ms median [range] | met | <=1.0% | <=1.1% | declared med % | measured med % [range] |"
    );
    for (rule_name, rule) in [
        ("estimate", StopRule::Estimate),
        ("conservative", StopRule::Conservative),
    ] {
        let target = TargetError::default()
            .with_batch_rays(rays.len())
            .with_stop_rule(rule);
        for (name, sampling) in [
            ("aware", RouletteSampling::EyeboxAware),
            ("guided", RouletteSampling::Guided),
        ] {
            let mut counts = Vec::with_capacity(seeds as usize);
            let mut times = Vec::with_capacity(seeds as usize);
            let mut declared = Vec::with_capacity(seeds as usize);
            let mut measured = Vec::with_capacity(seeds as usize);
            let mut met = 0_usize;
            let mut under_10 = 0_usize;
            let mut under_11 = 0_usize;
            for seed in 0..seeds {
                let config = TraceConfig {
                    seed: 2000 + seed * 7_919,
                    ..config.clone().with_roulette_sampling(sampling)
                };
                let traced = Tracer::new(scene, &config).trace_to_target(rays, eye, &target)?;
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
                "| {label} | {rule_name} | {name} | {c_med} [{c_lo}–{c_hi}] | {t_med:.2} [{t_lo:.2}–{t_hi:.2}] | {met}/{seeds} | {under_10}/{seeds} | {under_11}/{seeds} | {d_med:.3} | {m_med:.3} [{m_lo:.3}–{m_hi:.3}] |",
            );
        }
    }
    Ok(())
}
