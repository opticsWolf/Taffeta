//! J2b: demanding RQMC experiments (A: high-N roulette, B: continuous stochastic
//! source uniformity).

use std::time::{Duration, Instant};

use taffeta_core::{Ray, Vec3};
use taffeta_waveguide::qmc::sobol_scrambled;
use taffeta_waveguide::rng::Rng;
use taffeta_waveguide::{
    Eyebox, MapError, MapSpread, REPORT_THRESHOLD, RouletteSampling, Sampling, Scene, StopRule,
    TargetError, TargetOutcome, TraceConfig, TraceMode, Tracer,
};

/// Fits `ln(y) = intercept + slope * ln(x)` by ordinary least squares.
#[must_use]
pub fn fit_log_log(xs: &[usize], ys: &[f64]) -> (f64, f64) {
    #[allow(clippy::cast_precision_loss)]
    let lx: Vec<f64> = xs.iter().map(|&x| (x as f64).ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.ln()).collect();
    #[allow(clippy::cast_precision_loss)]
    let n = lx.len() as f64;
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let num: f64 = lx.iter().zip(&ly).map(|(x, y)| (x - mx) * (y - my)).sum();
    let den: f64 = lx.iter().map(|x| (x - mx) * (x - mx)).sum();
    let slope = num / den;
    let intercept = my - slope * mx;
    (slope, intercept)
}

/// Solves `exp(intercept + slope * ln(N)) = target` without extrapolating beyond
/// `[n_min, n_max]`.
#[must_use]
pub fn rays_for_target(
    slope: f64,
    intercept: f64,
    target: f64,
    n_min: usize,
    n_max: usize,
) -> Option<f64> {
    if !slope.is_finite() || slope >= -1e-9 {
        return None;
    }
    let ln_n = (target.ln() - intercept) / slope;
    let n = ln_n.exp();
    #[allow(clippy::cast_precision_loss)]
    let (lo, hi) = (n_min as f64, n_max as f64);
    if n >= lo && n <= hi { Some(n) } else { None }
}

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

/// Computes the exact deterministic `1e-9` reference map for each individual ray
/// in `rays`, so any cycled batch of length `N` has an exact, zero-composition-bias
/// reference map.
pub fn per_ray_references(
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    det_config: &TraceConfig,
) -> Result<Vec<Vec<f64>>, taffeta_waveguide::Error> {
    let tracer = Tracer::new(scene, det_config);
    let results = tracer.trace(rays)?;
    let mut maps = Vec::with_capacity(rays.len());
    for res in &results {
        let mut acc = eye.clone();
        acc.accumulate(scene, res, 0, 0)?;
        maps.push(acc.bins().to_vec());
    }
    Ok(maps)
}

/// Builds the exact deterministic reference map for `(0..n_rays).map(|i| rays[i % m])`.
#[must_use]
pub fn reference_for_cycled_batch(per_ray: &[Vec<f64>], n_rays: usize) -> Vec<f64> {
    let m = per_ray.len();
    let bins = per_ray[0].len();
    let full = n_rays / m;
    let rem = n_rays % m;
    let mut out = vec![0.0_f64; bins];
    for (idx, map) in per_ray.iter().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let copies = (full + usize::from(idx < rem)) as f64;
        for (slot, &val) in out.iter_mut().zip(map) {
            *slot += copies * val;
        }
    }
    out
}

/// Experiment A.1: fixed-N sweep for pseudo vs Sobol dims in {8, 16, 32} at
/// `N = 2^8 .. 2^15`, `R = 32` independent scrambles per N, plus calibration
/// and best-dims Guided+Sobol check.
///
/// Returns the best Sobol `dims` (lowest RMS error at `N = 2^15`).
#[allow(dead_code)]
pub fn exp_a_fixed_n(
    label: &str,
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    config: &TraceConfig,
    per_ray_ref: &[Vec<f64>],
) -> Result<usize, taffeta_waveguide::Error> {
    const SCRAMBLES: u64 = 32;
    const NS: [usize; 8] = [256, 512, 1024, 2048, 4096, 8192, 16384, 32768];
    let sequences = [
        ("pseudo", Sampling::Pseudo),
        ("sobol8", Sampling::ScrambledSobol { dims: 8 }),
        ("sobol16", Sampling::ScrambledSobol { dims: 16 }),
        ("sobol32", Sampling::ScrambledSobol { dims: 32 }),
    ];

    let refs: Vec<Vec<f64>> =
        NS.iter().map(|&n| reference_for_cycled_batch(per_ray_ref, n)).collect();
    let batches: Vec<Vec<Ray>> =
        NS.iter().map(|&n| rays.iter().copied().cycle().take(n).collect()).collect();

    println!(
        "\n=== Experiment A.1: fixed-N sweep ({label}, R={SCRAMBLES}, EyeboxAware) ===\n\
         | sequence | N | meas_rms % | decl_per_scr % | decl/meas | var_ratio_vs_pseudo | ms/scr |"
    );

    let mut all_rms: Vec<(&str, Vec<f64>)> = Vec::new();
    let mut pseudo_rms: Vec<f64> = Vec::new();

    for &(seq_name, seq) in &sequences {
        let mut seq_rms = Vec::with_capacity(NS.len());
        for (i, &n_rays) in NS.iter().enumerate() {
            let batch = &batches[i];
            let reference = &refs[i];
            let mut sq_err_sum = 0.0_f64;
            let mut spread = MapSpread::new(eye.bins().len());
            let started = Instant::now();
            for s in 0..SCRAMBLES {
                let cfg = TraceConfig {
                    seed: 10_000 + s * 10_007,
                    ..config
                        .clone()
                        .with_roulette_sampling(RouletteSampling::EyeboxAware)
                        .with_sampling(seq)
                };
                let mut acc = eye.clone();
                for res in Tracer::new(scene, &cfg).trace(batch)? {
                    acc.accumulate(scene, &res, 0, 0)?;
                }
                let err = MapError::of(acc.bins(), reference).rms;
                sq_err_sum += err * err;
                spread.push(acc.bins())?;
            }
            let elapsed_ms = started.elapsed().as_secs_f64() * 1e3 / SCRAMBLES as f64;
            #[allow(clippy::cast_precision_loss)]
            let rms = (sq_err_sum / SCRAMBLES as f64).sqrt();
            // `spread.rms()` is the standard error of the R-scramble mean, so
            // `spread.rms() * sqrt(R)` is the declared per-scramble RMS spread.
            #[allow(clippy::cast_precision_loss)]
            let decl_per_scr = spread.rms() * (SCRAMBLES as f64).sqrt();
            let ratio_str = if seq_name == "pseudo" {
                "—".to_string()
            } else {
                let pr = pseudo_rms[i];
                format!("{:.2}x", (pr / rms).powi(2))
            };
            println!(
                "| {seq_name} | {n_rays} | {:.4} | {:.4} | {:.3} | {ratio_str} | {elapsed_ms:.1} |",
                rms * 100.0,
                decl_per_scr * 100.0,
                decl_per_scr / rms,
            );
            seq_rms.push(rms);
        }
        if seq_name == "pseudo" {
            pseudo_rms = seq_rms.clone();
        }
        all_rms.push((seq_name, seq_rms));
    }

    // Fit slopes and interpolated rays to 1%, 0.3%, 0.1%.
    println!("\n--- Fitted slopes & rays to target ({label}, N in [256, 32768]) ---");
    let (p_slope, p_int) = fit_log_log(&NS, &pseudo_rms);
    println!("  pseudo : slope = {p_slope:.4}, intercept = {p_int:.4}");
    let mut best_dims = 8_usize;
    let mut best_last_rms = f64::INFINITY;
    for (seq_name, rms_vec) in &all_rms[1..] {
        let (s_slope, s_int) = fit_log_log(&NS, rms_vec);
        println!("  {seq_name:7}: slope = {s_slope:.4}, intercept = {s_int:.4}");
        let last = *rms_vec.last().unwrap_or(&f64::INFINITY);
        let dims = match *seq_name {
            "sobol8" => 8,
            "sobol16" => 16,
            "sobol32" => 32,
            _ => 8,
        };
        if last < best_last_rms {
            best_last_rms = last;
            best_dims = dims;
        }
        for target in [0.01, 0.003, 0.001] {
            let np = rays_for_target(p_slope, p_int, target, NS[0], *NS.last().unwrap_or(&32768));
            let ns = rays_for_target(s_slope, s_int, target, NS[0], *NS.last().unwrap_or(&32768));
            match (np, ns) {
                (Some(rp), Some(rs)) => {
                    // Nearest measured N for direct check.
                    let idx_p = NS
                        .iter()
                        .enumerate()
                        .min_by(|(_, a), (_, b)| {
                            ((**a as f64).ln() - rp.ln())
                                .abs()
                                .total_cmp(&((**b as f64).ln() - rp.ln()).abs())
                        })
                        .map_or(0, |(i, _)| i);
                    let idx_s = NS
                        .iter()
                        .enumerate()
                        .min_by(|(_, a), (_, b)| {
                            ((**a as f64).ln() - rs.ln())
                                .abs()
                                .total_cmp(&((**b as f64).ln() - rs.ln()).abs())
                        })
                        .map_or(0, |(i, _)| i);
                    println!(
                        "    target {:4.1}%: pseudo={rp:.0} (direct N={} -> {:.3}%), {seq_name}={rs:.0} (direct N={} -> {:.3}%), ratio={:.2}x",
                        target * 100.0,
                        NS[idx_p],
                        pseudo_rms[idx_p] * 100.0,
                        NS[idx_s],
                        rms_vec[idx_s] * 100.0,
                        rp / rs,
                    );
                }
                _ => {
                    println!(
                        "    target {:4.1}%: outside measured N range [256, 32768] (pseudo={np:?}, {seq_name}={ns:?})",
                        target * 100.0,
                    );
                }
            }
        }
    }

    // Guided + Sobol at best_dims (fixed-N subset for speed: 2^8..2^15).
    println!(
        "\n--- Guided + Sobol (dims={best_dims}) fixed-N check ({label}, R={SCRAMBLES}) ---\n\
         | sequence | N | meas_rms % | decl_per_scr % | decl/meas | var_ratio_vs_pseudo |"
    );
    let mut guided_rms = Vec::with_capacity(NS.len());
    for (i, &n_rays) in NS.iter().enumerate() {
        let batch = &batches[i];
        let reference = &refs[i];
        let mut sq_err_sum = 0.0_f64;
        let mut spread = MapSpread::new(eye.bins().len());
        for s in 0..SCRAMBLES {
            let cfg = TraceConfig {
                seed: 10_000 + s * 10_007,
                ..config
                    .clone()
                    .with_roulette_sampling(RouletteSampling::Guided)
                    .with_sampling(Sampling::ScrambledSobol { dims: best_dims })
            };
            let mut acc = eye.clone();
            for res in Tracer::new(scene, &cfg).trace(batch)? {
                acc.accumulate(scene, &res, 0, 0)?;
            }
            let err = MapError::of(acc.bins(), reference).rms;
            sq_err_sum += err * err;
            spread.push(acc.bins())?;
        }
        #[allow(clippy::cast_precision_loss)]
        let rms = (sq_err_sum / SCRAMBLES as f64).sqrt();
        #[allow(clippy::cast_precision_loss)]
        let decl_per_scr = spread.rms() * (SCRAMBLES as f64).sqrt();
        println!(
            "| guided+sobol{best_dims} | {n_rays} | {:.4} | {:.4} | {:.3} | {:.2}x |",
            rms * 100.0,
            decl_per_scr * 100.0,
            decl_per_scr / rms,
            (pseudo_rms[i] / rms).powi(2),
        );
        guided_rms.push(rms);
    }
    let (g_slope, g_int) = fit_log_log(&NS, &guided_rms);
    println!("  guided+sobol{best_dims}: slope = {g_slope:.4}, intercept = {g_int:.4}");

    Ok(best_dims)
}

/// Experiment A.2: target loop at tight targets (1%, 0.3%, 0.1%) with
/// `batch_rays = 512`, `min_batches = 4`, 16 seeds, `StopRule::Estimate` +
/// `StopRule::Conservative`, capped at 120 s / 4M rays per single run.
#[allow(dead_code)]
pub fn exp_a_target_loop(
    label: &str,
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    config: &TraceConfig,
    per_ray_ref: &[Vec<f64>],
    best_dims: usize,
) -> Result<(), taffeta_waveguide::Error> {
    const SEEDS: u64 = 16;
    const BATCH_RAYS: usize = 512;
    const MIN_BATCHES: usize = 4;
    const MAX_RAYS: usize = 4_000_000;
    const MAX_TIME: Duration = Duration::from_secs(120);

    let ref_512 = reference_for_cycled_batch(per_ray_ref, BATCH_RAYS);
    let sobol = Sampling::ScrambledSobol { dims: best_dims };

    println!(
        "\n=== Experiment A.2: target loop ({label}, batch_rays={BATCH_RAYS}, min_batches={MIN_BATCHES}, seeds={SEEDS}, best_dims={best_dims}) ===\n\
         | rule | target % | seq | proposal | rays med [range] | ms med | met | cap | <=1.1x | decl med % | meas med % [range] |"
    );

    let configs_to_run: Vec<(&str, StopRule, &[f64])> = vec![
        ("estimate", StopRule::Estimate, &[0.01, 0.003, 0.001]),
        ("conservative", StopRule::Conservative, &[0.01, 0.003]),
    ];

    for (rule_name, rule, targets) in configs_to_run {
        for &target_rms in targets {
            let target = TargetError::new(target_rms)
                .with_batch_rays(BATCH_RAYS)
                .with_min_batches(MIN_BATCHES)
                .with_max_rays(MAX_RAYS)
                .with_max_time(MAX_TIME)
                .with_stop_rule(rule);

            let modes: Vec<(&str, &str, Sampling, RouletteSampling)> = if rule == StopRule::Estimate
            {
                vec![
                    ("pseudo", "aware", Sampling::Pseudo, RouletteSampling::EyeboxAware),
                    ("sobol", "aware", sobol, RouletteSampling::EyeboxAware),
                    ("sobol", "guided", sobol, RouletteSampling::Guided),
                ]
            } else {
                vec![
                    ("pseudo", "aware", Sampling::Pseudo, RouletteSampling::EyeboxAware),
                    ("sobol", "aware", sobol, RouletteSampling::EyeboxAware),
                ]
            };

            for (seq_name, prop_name, seq, proposal) in modes {
                let mut counts = Vec::with_capacity(SEEDS as usize);
                let mut times = Vec::with_capacity(SEEDS as usize);
                let mut declared = Vec::with_capacity(SEEDS as usize);
                let mut measured = Vec::with_capacity(SEEDS as usize);
                let mut met = 0_usize;
                let mut ray_cap = 0_usize;
                let mut time_cap = 0_usize;
                let mut within_11 = 0_usize;

                for s in 0..SEEDS {
                    let cfg = TraceConfig {
                        seed: 20_000 + s * 7_919,
                        ..config
                            .clone()
                            .with_roulette_sampling(proposal)
                            .with_sampling(seq)
                    };
                    let traced = Tracer::new(scene, &cfg).trace_to_target(rays, eye, &target)?;
                    let err = MapError::of(&traced.map, &ref_512).rms;
                    counts.push(traced.rays);
                    times.push(traced.seconds * 1e3);
                    declared.push(traced.rms * 100.0);
                    measured.push(err * 100.0);
                    match traced.outcome {
                        TargetOutcome::Met => met += 1,
                        TargetOutcome::RayCap => ray_cap += 1,
                        TargetOutcome::TimeCap => time_cap += 1,
                    }
                    within_11 += usize::from(err <= 1.1 * target_rms);
                }

                let (c_med, c_lo, c_hi) = median_and_range_usize(&mut counts);
                let (t_med, _, _) = median_and_range_f64(&mut times);
                let (d_med, _, _) = median_and_range_f64(&mut declared);
                let (m_med, m_lo, m_hi) = median_and_range_f64(&mut measured);
                let cap_str = if ray_cap == 0 && time_cap == 0 {
                    "none".to_string()
                } else {
                    format!("R:{ray_cap}/T:{time_cap}")
                };
                println!(
                    "| {rule_name} | {:.1} | {seq_name} | {prop_name} | {c_med} [{c_lo}–{c_hi}] | {t_med:.1} | {met}/{SEEDS} | {cap_str} | {within_11}/{SEEDS} | {d_med:.4} | {m_med:.4} [{m_lo:.4}–{m_hi:.4}] |",
                    target_rms * 100.0,
                );
            }
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Experiment B: continuous 5D stochastic source (pupil 2D + field 2D + lambda)
// ---------------------------------------------------------------------------

/// Specification of a continuous 5D stochastic source on a waveguide coupling face.
#[derive(Debug, Clone, Copy)]
pub struct StochasticSourceSpec {
    /// Center of the circular entrance pupil on the coupling face, world mm.
    pub pupil_center: Vec3,
    /// Radius of the circular entrance pupil, mm.
    pub pupil_radius_mm: f64,
    /// Nominal launch direction (unit vector, inside the coupling prism).
    pub nominal_dir: Vec3,
    /// Back-off distance along `-dir` from the coupling face, mm.
    pub backoff_mm: f64,
    /// Half-angle of the 2D field cone (square in `(d_alpha, d_beta)`), degrees.
    pub field_half_deg: f64,
    /// Wavelength band `(min_nm, max_nm)`.
    pub lambda_band_nm: (f64, f64),
}

#[derive(Debug, Clone, Copy)]
enum SourceSeq {
    Pseudo,
    Sobol,
    Grid,
}

/// Shirley-Chiu area-preserving concentric disk mapping `[0, 1)^2 -> unit disk`.
#[inline]
fn concentric_disk(u1: f64, u2: f64) -> (f64, f64) {
    let a = 2.0 * u1 - 1.0;
    let b = 2.0 * u2 - 1.0;
    if a == 0.0 && b == 0.0 {
        return (0.0, 0.0);
    }
    let (r, phi) = if a.abs() > b.abs() {
        (a, core::f64::consts::FRAC_PI_4 * (b / a))
    } else {
        (b, core::f64::consts::FRAC_PI_2 - core::f64::consts::FRAC_PI_4 * (a / b))
    };
    let (sin, cos) = phi.sin_cos();
    (r * cos, r * sin)
}

fn grid_extents_5d(n: usize) -> [usize; 5] {
    let k = n.trailing_zeros() as usize;
    assert_eq!(1usize << k, n, "grid N must be a power of two");
    let base = k / 5;
    let rem = k % 5;
    let mut out = [1usize; 5];
    for (d, slot) in out.iter_mut().enumerate() {
        *slot = 1usize << (base + usize::from(d < rem));
    }
    out
}

/// Generates `n` launch rays (each with `energy = 1.0`) from the 5D continuous
/// source using `seq` and `seed`.
fn sample_source_rays(
    spec: &StochasticSourceSpec,
    seq: SourceSeq,
    n: usize,
    seed: u64,
) -> Result<Vec<Ray>, taffeta_waveguide::Error> {
    let d0 = spec.nominal_dir.normalize();
    // Orthonormal basis `(e_y, e_p)` perpendicular to `d0`.
    let e_y = Vec3::y();
    let e_p = e_y.cross(&d0).normalize();
    let e_y = d0.cross(&e_p).normalize();
    let half_rad = spec.field_half_deg.to_radians();
    let (l_min, l_max) = spec.lambda_band_nm;

    let mut rng = Rng::new(seed);
    let extents = if matches!(seq, SourceSeq::Grid) {
        grid_extents_5d(n)
    } else {
        [1; 5]
    };

    let mut rays = Vec::with_capacity(n);
    for i in 0..n {
        let u: [f64; 5] = match seq {
            SourceSeq::Pseudo => [
                rng.next_f64(),
                rng.next_f64(),
                rng.next_f64(),
                rng.next_f64(),
                rng.next_f64(),
            ],
            SourceSeq::Sobol => {
                #[allow(clippy::cast_possible_truncation)]
                let idx = i as u32;
                [
                    sobol_scrambled(idx, 0, seed),
                    sobol_scrambled(idx, 1, seed),
                    sobol_scrambled(idx, 2, seed),
                    sobol_scrambled(idx, 3, seed),
                    sobol_scrambled(idx, 4, seed),
                ]
            }
            SourceSeq::Grid => {
                let mut idx = i;
                let mut pt = [0.0_f64; 5];
                for (d, &ext) in extents.iter().enumerate() {
                    let c = idx % ext;
                    idx /= ext;
                    #[allow(clippy::cast_precision_loss)]
                    {
                        pt[d] = (c as f64 + 0.5) / ext as f64;
                    }
                }
                pt
            }
        };

        let (px, py) = concentric_disk(u[0], u[1]);
        let face_pt = Vec3::new(
            spec.pupil_center.x,
            spec.pupil_center.y + spec.pupil_radius_mm * px,
            spec.pupil_center.z + spec.pupil_radius_mm * py,
        );
        let da = (2.0 * u[2] - 1.0) * half_rad;
        let db = (2.0 * u[3] - 1.0) * half_rad;
        let dir = (d0 + e_p * da.tan() + e_y * db.tan()).normalize();
        let origin = face_pt - dir * spec.backoff_mm;
        let lambda = l_min + u[4] * (l_max - l_min);
        rays.push(Ray::new(origin, dir, lambda, 1.0)?);
    }
    Ok(rays)
}

/// Computes nonlinear uniformity figures `(min_over_max, cv)` over the reported
/// bins (those with `reference[b] >= REPORT_THRESHOLD * sum(reference)`).
fn uniformity_figures(map: &[f64], reference: &[f64]) -> (f64, f64) {
    let total: f64 = reference.iter().sum();
    let threshold = REPORT_THRESHOLD * total;
    let mut vals = Vec::new();
    for (&v, &r) in map.iter().zip(reference) {
        if r >= threshold {
            vals.push(v);
        }
    }
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
    let max = vals.iter().copied().fold(0.0_f64, f64::max);
    let min_over_max = if max > 0.0 { min / max } else { 0.0 };
    #[allow(clippy::cast_precision_loss)]
    let mean = vals.iter().sum::<f64>() / vals.len() as f64;
    #[allow(clippy::cast_precision_loss)]
    let var = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / vals.len() as f64;
    let cv = if mean > 0.0 { var.sqrt() / mean } else { 0.0 };
    (min_over_max, cv)
}

/// Traces `rays` (each energy 1.0) and returns the per-ray normalized eyebox map.
fn trace_normalized_map(
    scene: &Scene,
    rays: &[Ray],
    eye: &Eyebox,
    config: &TraceConfig,
) -> Result<Vec<f64>, taffeta_waveguide::Error> {
    let mut acc = eye.clone();
    for res in Tracer::new(scene, config).trace(rays)? {
        acc.accumulate(scene, &res, 0, 0)?;
    }
    #[allow(clippy::cast_precision_loss)]
    let inv = 1.0 / rays.len() as f64;
    Ok(acc.bins().iter().map(|&v| v * inv).collect())
}

/// Runs Experiment B (B1 deterministic + B2 eyebox-aware roulette) on one
/// waveguide fixture with a 5D continuous stochastic source.
#[allow(dead_code, clippy::too_many_arguments)]
pub fn exp_b_stochastic_source(
    label: &str,
    scene: &Scene,
    eye: &Eyebox,
    spec: &StochasticSourceSpec,
    det_base: &TraceConfig,
    det_cutoff: f64,
    ns_b1: &[usize],
    ns_b2: &[usize],
    ref_scrambles: u64,
    ref_n_per_scramble: usize,
) -> Result<(), taffeta_waveguide::Error> {
    const SCRAMBLES: u64 = 32;

    // 1. Verify deterministic cutoff bias (< 0.1% against det_cutoff * 1e-2) on 128 rays.
    let probe_rays = sample_source_rays(spec, SourceSeq::Sobol, 128, 777)?;
    let det_cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        energy_cutoff: det_cutoff,
        ..det_base.clone()
    };
    let tight_cfg = TraceConfig {
        mode: TraceMode::Deterministic,
        energy_cutoff: det_cutoff * 1e-2,
        ..det_base.clone()
    };
    let probe_det = trace_normalized_map(scene, &probe_rays, eye, &det_cfg)?;
    let probe_tight = trace_normalized_map(scene, &probe_rays, eye, &tight_cfg)?;
    let cutoff_bias = MapError::of(&probe_det, &probe_tight).rms;

    // 2. Compute converged deterministic reference: `ref_scrambles * ref_n_per_scramble` rays.
    let t_ref = Instant::now();
    let mut ref_spread = MapSpread::new(eye.bins().len());
    let mut ref_maps = Vec::with_capacity(ref_scrambles as usize);
    for s in 0..ref_scrambles {
        let seed = 900_000 + s * 10_007;
        let rays = sample_source_rays(spec, SourceSeq::Sobol, ref_n_per_scramble, seed)?;
        let map = trace_normalized_map(scene, &rays, eye, &det_cfg)?;
        ref_spread.push(&map)?;
        ref_maps.push(map);
    }
    let ref_map = ref_spread.mean().to_vec();
    let ref_se = ref_spread.rms();
    let (ref_minmax, ref_cv) = uniformity_figures(&ref_map, &ref_map);
    let total_ref_rays = ref_scrambles as usize * ref_n_per_scramble;
    let populated = ref_map
        .iter()
        .filter(|&&v| v >= REPORT_THRESHOLD * ref_map.iter().sum::<f64>())
        .count();

    println!(
        "\n================================================================\n\
         Experiment B ({label}): 5D continuous source, {populated}/{} reported bins\n\
         det_cutoff={det_cutoff:.0e} (bias vs {:.0e}: {:.4}%), ref={total_ref_rays} rays in {:.2}s, ref_SE={:.4}%\n\
         ref uniformity: min/max={ref_minmax:.4}, CV={ref_cv:.4}\n\
         ================================================================",
        ref_map.len(),
        det_cutoff * 1e-2,
        cutoff_bias * 100.0,
        t_ref.elapsed().as_secs_f64(),
        ref_se * 100.0,
    );

    // Helper to run one sweep (B1 or B2).
    let run_sweep = |tag: &str,
                     ns: &[usize],
                     trace_cfg_fn: &dyn Fn(u64) -> TraceConfig|
     -> Result<(), taffeta_waveguide::Error> {
        println!(
            "\n--- {tag} ({label}, R={SCRAMBLES}) ---\n\
             | seq | N | map_rms % | map_decl % | decl/meas | minmax_err % | cv_err % | cv_decl/meas | ms/scr |"
        );
        struct SweepErrors {
            map: Vec<f64>,
            minmax: Vec<f64>,
            cv: Vec<f64>,
        }
        let mut results: Vec<SweepErrors> = Vec::new();
        for &(seq_name, seq) in &[
            ("pseudo", SourceSeq::Pseudo),
            ("sobol5", SourceSeq::Sobol),
            ("grid5", SourceSeq::Grid),
        ] {
            let runs = if matches!(seq, SourceSeq::Grid) && tag.starts_with("B1") {
                1_u64
            } else {
                SCRAMBLES
            };
            let mut map_errs = Vec::with_capacity(ns.len());
            let mut mm_errs = Vec::with_capacity(ns.len());
            let mut cv_errs = Vec::with_capacity(ns.len());

            for &n in ns {
                let mut sq_map = 0.0_f64;
                let mut sq_mm = 0.0_f64;
                let mut sq_cv = 0.0_f64;
                let mut spread = MapSpread::new(eye.bins().len());
                let mut cvs = Vec::with_capacity(runs as usize);
                let started = Instant::now();
                for s in 0..runs {
                    let src_seed = 40_000 + s * 10_007;
                    let trace_seed = 70_000 + s * 13_007;
                    let rays = sample_source_rays(spec, seq, n, src_seed)?;
                    let cfg = trace_cfg_fn(trace_seed);
                    let map = trace_normalized_map(scene, &rays, eye, &cfg)?;
                    let em = MapError::of(&map, &ref_map).rms;
                    let (mm, cv) = uniformity_figures(&map, &ref_map);
                    let e_mm = (mm - ref_minmax).abs() / ref_minmax;
                    let e_cv = (cv - ref_cv).abs() / ref_cv;
                    sq_map += em * em;
                    sq_mm += e_mm * e_mm;
                    sq_cv += e_cv * e_cv;
                    spread.push(&map)?;
                    cvs.push(cv);
                }
                let ms = started.elapsed().as_secs_f64() * 1e3 / runs as f64;
                #[allow(clippy::cast_precision_loss)]
                let r_f = runs as f64;
                let map_rms = (sq_map / r_f).sqrt();
                let mm_rms = (sq_mm / r_f).sqrt();
                let cv_rms = (sq_cv / r_f).sqrt();
                let (map_decl_str, map_cal_str, cv_cal_str) = if runs > 1 {
                    let decl_map = spread.rms() * r_f.sqrt();
                    let mean_cv = cvs.iter().sum::<f64>() / r_f;
                    let var_cv = cvs.iter().map(|v| (v - mean_cv).powi(2)).sum::<f64>() / (r_f - 1.0);
                    let decl_cv = var_cv.sqrt() / mean_cv;
                    (
                        format!("{:.4}", decl_map * 100.0),
                        format!("{:.3}", decl_map / map_rms),
                        format!("{:.3}", decl_cv / cv_rms),
                    )
                } else {
                    ("—".to_string(), "—".to_string(), "—".to_string())
                };
                println!(
                    "| {seq_name:6} | {n:5} | {:.4} | {map_decl_str:>8} | {map_cal_str:>6} | {:.4} | {:.4} | {cv_cal_str:>6} | {ms:.1} |",
                    map_rms * 100.0,
                    mm_rms * 100.0,
                    cv_rms * 100.0,
                );
                map_errs.push(map_rms);
                mm_errs.push(mm_rms);
                cv_errs.push(cv_rms);
            }
            results.push(SweepErrors { map: map_errs, minmax: mm_errs, cv: cv_errs });
        }

        // Fit slopes & interpolated ray counts for map RMS and CV error.
        let (n_min, n_max) = (ns[0], *ns.last().unwrap_or(&ns[0]));
        for (metric_name, idx) in [("map_rms", 0usize), ("minmax_err", 1), ("cv_err", 2)] {
            println!("  [{tag} {metric_name} slopes & rays to target, N in [{n_min}, {n_max}]]");
            let slice_of = |row_idx: usize| -> &[f64] {
                match idx {
                    0 => &results[row_idx].map,
                    1 => &results[row_idx].minmax,
                    _ => &results[row_idx].cv,
                }
            };
            let (ps, pi) = fit_log_log(ns, slice_of(0));
            let (ss, si) = fit_log_log(ns, slice_of(1));
            let (gs, gi) = fit_log_log(ns, slice_of(2));
            println!("    slopes: pseudo={ps:.4}, sobol5={ss:.4}, grid5={gs:.4}");
            for target in [0.01, 0.003, 0.001] {
                let np = rays_for_target(ps, pi, target, n_min, n_max);
                let ns_r = rays_for_target(ss, si, target, n_min, n_max);
                let ng = rays_for_target(gs, gi, target, n_min, n_max);
                let r_ps = match (np, ns_r) {
                    (Some(a), Some(b)) => format!("{:.2}x", a / b),
                    _ => "out-of-range".to_string(),
                };
                let r_gs = match (ng, ns_r) {
                    (Some(a), Some(b)) => format!("{:.2}x", a / b),
                    _ => "out-of-range".to_string(),
                };
                println!(
                    "    target {:4.1}%: pseudo={np:?}, sobol5={ns_r:?}, grid5={ng:?} | P/S={r_ps}, G/S={r_gs}",
                    target * 100.0,
                );
            }
        }
        Ok(())
    };

    // B1: deterministic trace
    run_sweep("B1-deterministic", ns_b1, &|_seed| det_cfg.clone())?;

    // B2: eyebox-aware roulette (source on pseudo/sobol5/grid5, roulette on PRNG)
    let roul_base = TraceConfig {
        mode: TraceMode::RussianRoulette,
        energy_cutoff: det_cutoff,
        ..det_base.clone()
    }
    .with_eyebox(eye.detector)
    .with_roulette_sampling(RouletteSampling::EyeboxAware)
    .with_sampling(Sampling::Pseudo);
    run_sweep("B2-roulette", ns_b2, &|seed| TraceConfig { seed, ..roul_base.clone() })?;

    Ok(())
}
