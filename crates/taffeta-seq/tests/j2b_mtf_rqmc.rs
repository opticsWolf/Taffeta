//! J2b Experiment C: geometric MTF as a smooth, low-dimensional pupil integral
//! (2D pupil, 3D pupil + wavelength band, 5D pupil + wavelength + small field
//! patch) on the Cooke triplet fixture.
//!
//! Run with:
//! `cargo test --release -p taffeta-seq --test j2b_mtf_rqmc -- --ignored --nocapture --test-threads=1`

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod common;

use std::time::Instant;

use rayon::prelude::*;
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::field::{Field, Pupil};
use taffeta_seq::system::ResolvedSystem;
use taffeta_seq::trace::trace;

/// Primary wavelength of the Cooke triplet prescription (d-line), nm.
const PRIMARY_NM: f64 = 587.6;
/// Entrance pupil semi-diameter (EPD = 10 mm).
const PUPIL_RADIUS_MM: f64 = 5.0;
/// Wavelength band for 3D and 5D variants (F-line to C-line), nm.
const LAMBDA_MIN_NM: f64 = 486.1;
const LAMBDA_MAX_NM: f64 = 656.3;
/// Half-width of the small field patch for the 5D variant, degrees.
const FIELD_PATCH_HALF_DEG: f64 = 0.5;
/// Spatial frequencies evaluated (cycles/mm): covers the Cooke triplet's useful
/// geometric MTF passband (~0.10–0.95) for both on-axis and 10 deg off-axis.
const FREQS_CPMM: [f64; 4] = [5.0, 10.0, 15.0, 25.0];

/// Cooke triplet prescription (Optiland Tutorial 3d, same as `tests/psf_mtf.rs`).
const TUTORIAL: [(f64, f64, &str); 6] = [
    (19.2459, 4.0, "sk16"),
    (-991.597, 2.48561, ""),
    (-35.6705, 4.0, "f2"),
    (23.7161, 1.0, ""),
    (995.722, 4.0, "sk16"),
    (-22.5734, 39.0944, ""),
];
const STOP: usize = 3;

fn cooke_triplet() -> ResolvedSystem {
    let catalogue = common::dispersive_catalogue();
    let mut builder = SystemBuilder::new();
    for (index, (radius, thickness, glass)) in TUTORIAL.into_iter().enumerate() {
        let mut row = Row::new(radius, thickness);
        if !glass.is_empty() {
            row = row.glass(glass);
        }
        if index != STOP {
            row = row.solve_semi_diameter();
        }
        builder = builder.row(row);
    }
    let mut system = builder
        .with_stop(STOP)
        .build(&catalogue)
        .expect("Cooke triplet builds")
        .with_image_plane(39.0944, Some(40.0))
        .expect("image plane added");
    // Unvignetted nominal pupil disc, matching `tests/psf_mtf.rs::tutorial`.
    for surface in &mut system.surfaces {
        surface.surface.aperture = None;
    }
    system.resolve().expect("Cooke triplet resolves")
}

// ---------------------------------------------------------------------------
// Minimal self-contained Owen-scrambled 5D Sobol (Joe-Kuo D6) + xoshiro256**
// ---------------------------------------------------------------------------

const MAX_DIMS: usize = 5;
const INV_2_POW_32: f64 = 1.0 / 4_294_967_296.0;

const JOE_KUO_5D: [(usize, u32, [u32; 3]); MAX_DIMS - 1] = [
    (1, 0, [1, 0, 0]),
    (2, 1, [1, 3, 0]),
    (3, 1, [1, 3, 1]),
    (3, 2, [1, 1, 1]),
];

const fn build_directions() -> [[u32; 32]; MAX_DIMS] {
    let mut table = [[0u32; 32]; MAX_DIMS];
    let mut bit = 0;
    while bit < 32 {
        table[0][bit] = 1u32 << (31 - bit);
        bit += 1;
    }
    let mut d = 1;
    while d < MAX_DIMS {
        let (s, a, init) = JOE_KUO_5D[d - 1];
        let mut m = [0u32; 32];
        let mut i = 0;
        while i < s {
            m[i] = init[i];
            i += 1;
        }
        while i < 32 {
            let mut val = (m[i - s] << s) ^ m[i - s];
            let mut j = 1;
            while j < s {
                if ((a >> (s - 1 - j)) & 1) != 0 {
                    val ^= m[i - j] << j;
                }
                j += 1;
            }
            m[i] = val;
            i += 1;
        }
        let mut b = 0;
        while b < 32 {
            table[d][b] = m[b] << (31 - b);
            b += 1;
        }
        d += 1;
    }
    table
}

static DIRS: [[u32; 32]; MAX_DIMS] = build_directions();

#[inline]
const fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline]
#[allow(clippy::cast_possible_truncation)]
const fn dim_seed(scramble_seed: u64, dim: usize) -> u32 {
    (splitmix64(scramble_seed ^ (dim as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as u32
}

#[inline]
const fn laine_karras(mut x: u32, seed: u32) -> u32 {
    x = x.wrapping_add(seed);
    x ^= x.wrapping_mul(0x6c50_b47c);
    x ^= x.wrapping_mul(0xb82f_1e52);
    x ^= x.wrapping_mul(0xc7af_e638);
    x ^= x.wrapping_mul(0x8d22_f6e6);
    x
}

#[inline]
fn sobol_scrambled(index: u32, dim: usize, scramble_seed: u64) -> f64 {
    let dir = &DIRS[dim];
    let mut raw = 0u32;
    let mut i = index;
    while i != 0 {
        let tz = i.trailing_zeros() as usize;
        raw ^= dir[tz];
        i &= i - 1;
    }
    let scr = laine_karras(raw.reverse_bits(), dim_seed(scramble_seed, dim)).reverse_bits();
    f64::from(scr) * INV_2_POW_32
}

struct Xoshiro {
    s: [u64; 4],
}

impl Xoshiro {
    fn new(seed: u64) -> Self {
        let mut z = seed;
        let mut s = [0u64; 4];
        for slot in &mut s {
            z = splitmix64(z);
            *slot = z;
        }
        Self { s }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let res = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        res
    }

    #[inline]
    #[allow(clippy::cast_precision_loss)]
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

/// Shirley-Chiu area-preserving concentric mapping from `[0, 1)^2` to the unit
/// disk `px^2 + py^2 <= 1`, with no rejection sampling.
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

#[derive(Clone, Copy)]
enum Variant {
    Pupil2D,
    Polychromatic3D,
    FieldPatch5D,
}

impl Variant {
    const fn name(self) -> &'static str {
        match self {
            Self::Pupil2D => "2D pupil",
            Self::Polychromatic3D => "3D pupil+lambda",
            Self::FieldPatch5D => "5D pupil+lambda+field",
        }
    }

    const fn dims(self) -> usize {
        match self {
            Self::Pupil2D => 2,
            Self::Polychromatic3D => 3,
            Self::FieldPatch5D => 5,
        }
    }
}

#[derive(Clone, Copy)]
enum Sequence {
    Pseudo,
    Sobol,
    Grid,
}

/// Factors `n = 2^k` into `dims` balanced powers of two whose product is `n`.
fn grid_extents(n: usize, dims: usize) -> Vec<usize> {
    let k = n.trailing_zeros() as usize;
    assert_eq!(1usize << k, n, "grid N must be a power of two");
    let base = k / dims;
    let rem = k % dims;
    (0..dims).map(|d| 1usize << (base + usize::from(d < rem))).collect()
}

/// Evaluates the geometric MTF vector `[sag(f0..f3), tan(f0..f3)]` (length 8)
/// for `n` samples using `seq` and `seed`.
fn eval_mtf(
    system: &ResolvedSystem,
    base_field_y_deg: f64,
    variant: Variant,
    seq: Sequence,
    n: usize,
    seed: u64,
) -> [f64; 8] {
    // Precompute chief ray at primary wavelength for 2D/3D.
    let fixed_launcher = Launcher::new(system, PRIMARY_NM)
        .expect("launcher builds")
        .with_pupil_radius(PUPIL_RADIUS_MM)
        .with_mode(AimingMode::Paraxial);
    let base_field = Field::angle(0.0, base_field_y_deg);
    let chief_fixed = {
        let r = fixed_launcher.launch(base_field, Pupil::new(0.0, 0.0)).expect("chief ray");
        let t = trace(system, &r).expect("chief trace");
        let hit = t.image_record().expect("chief hits image");
        (hit.local.x, hit.local.y)
    };

    let dims = variant.dims();
    let extents = if matches!(seq, Sequence::Grid) {
        grid_extents(n, dims)
    } else {
        Vec::new()
    };

    // Build point coordinates `[u0, u1, u2, u3, u4]` for each sample in parallel
    // (for Pseudo, generate sequentially first so order is deterministic).
    let points: Vec<[f64; 5]> = match seq {
        Sequence::Pseudo => {
            let mut rng = Xoshiro::new(seed);
            (0..n)
                .map(|_| {
                    let mut p = [0.5; 5];
                    for slot in p.iter_mut().take(dims) {
                        *slot = rng.next_f64();
                    }
                    p
                })
                .collect()
        }
        Sequence::Sobol => (0..n)
            .into_par_iter()
            .map(|i| {
                #[allow(clippy::cast_possible_truncation)]
                let idx = i as u32;
                let mut p = [0.5; 5];
                for (d, slot) in p.iter_mut().take(dims).enumerate() {
                    *slot = sobol_scrambled(idx, d, seed);
                }
                p
            })
            .collect(),
        Sequence::Grid => (0..n)
            .into_par_iter()
            .map(|mut idx| {
                let mut p = [0.5; 5];
                for (d, &ext) in extents.iter().enumerate() {
                    let coord = idx % ext;
                    idx /= ext;
                    #[allow(clippy::cast_precision_loss)]
                    {
                        p[d] = (coord as f64 + 0.5) / ext as f64;
                    }
                }
                p
            })
            .collect(),
    };

    // Trace all rays in parallel and accumulate Re/Im of exp(i 2 pi f dx) and exp(i 2 pi f dy).
    let (re_s, im_s, re_t, im_t, count) = points
        .par_iter()
        .fold(
            || ([0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4], 0usize),
            |(mut rs, mut is, mut rt, mut it, mut cnt), u| {
                let (px, py) = concentric_disk(u[0], u[1]);
                let pupil = Pupil::new(px, py);
                let (dx, dy) = match variant {
                    Variant::Pupil2D => {
                        let ray = fixed_launcher.launch(base_field, pupil).expect("launch 2D");
                        let tr = trace(system, &ray).expect("trace 2D");
                        let Some(hit) = tr.image_record() else {
                            return (rs, is, rt, it, cnt);
                        };
                        (hit.local.x - chief_fixed.0, hit.local.y - chief_fixed.1)
                    }
                    Variant::Polychromatic3D => {
                        let lambda = LAMBDA_MIN_NM + u[2] * (LAMBDA_MAX_NM - LAMBDA_MIN_NM);
                        let launcher = Launcher::new(system, lambda)
                            .expect("launcher 3D")
                            .with_pupil_radius(PUPIL_RADIUS_MM)
                            .with_mode(AimingMode::Paraxial);
                        let ray = launcher.launch(base_field, pupil).expect("launch 3D");
                        let tr = trace(system, &ray).expect("trace 3D");
                        let Some(hit) = tr.image_record() else {
                            return (rs, is, rt, it, cnt);
                        };
                        (hit.local.x - chief_fixed.0, hit.local.y - chief_fixed.1)
                    }
                    Variant::FieldPatch5D => {
                        let lambda = LAMBDA_MIN_NM + u[2] * (LAMBDA_MAX_NM - LAMBDA_MIN_NM);
                        let fx = (2.0 * u[3] - 1.0) * FIELD_PATCH_HALF_DEG;
                        let fy = base_field_y_deg + (2.0 * u[4] - 1.0) * FIELD_PATCH_HALF_DEG;
                        let field = Field::angle(fx, fy);
                        // Chief ray at primary wavelength for this field point.
                        let chief_r = fixed_launcher.launch(field, Pupil::new(0.0, 0.0)).expect("chief 5D");
                        let chief_tr = trace(system, &chief_r).expect("chief trace 5D");
                        let chief_hit = chief_tr.image_record().expect("chief hit 5D");
                        let launcher = Launcher::new(system, lambda)
                            .expect("launcher 5D")
                            .with_pupil_radius(PUPIL_RADIUS_MM)
                            .with_mode(AimingMode::Paraxial);
                        let ray = launcher.launch(field, pupil).expect("launch 5D");
                        let tr = trace(system, &ray).expect("trace 5D");
                        let Some(hit) = tr.image_record() else {
                            return (rs, is, rt, it, cnt);
                        };
                        (hit.local.x - chief_hit.local.x, hit.local.y - chief_hit.local.y)
                    }
                };
                for (k, &f) in FREQS_CPMM.iter().enumerate() {
                    let (ss, cs) = (core::f64::consts::TAU * f * dx).sin_cos();
                    let (st, ct) = (core::f64::consts::TAU * f * dy).sin_cos();
                    rs[k] += cs;
                    is[k] += ss;
                    rt[k] += ct;
                    it[k] += st;
                }
                cnt += 1;
                (rs, is, rt, it, cnt)
            },
        )
        .reduce(
            || ([0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4], [0.0_f64; 4], 0usize),
            |mut a, b| {
                for k in 0..4 {
                    a.0[k] += b.0[k];
                    a.1[k] += b.1[k];
                    a.2[k] += b.2[k];
                    a.3[k] += b.3[k];
                }
                a.4 += b.4;
                a
            },
        );

    assert_eq!(count, n, "all rays must transmit on the unvignetted Cooke triplet");
    #[allow(clippy::cast_precision_loss)]
    let inv = 1.0 / count as f64;
    let mut out = [0.0_f64; 8];
    for k in 0..4 {
        out[k] = (re_s[k] * inv).hypot(im_s[k] * inv);
        out[k + 4] = (re_t[k] * inv).hypot(im_t[k] * inv);
    }
    out
}

/// Relative RMS error over all MTF entries whose reference value >= 0.05.
fn rel_rms(est: &[f64; 8], reference: &[f64; 8]) -> f64 {
    let mut sum_sq = 0.0;
    let mut cnt = 0usize;
    for (&e, &r) in est.iter().zip(reference) {
        if r >= 0.05 {
            let rel = (e - r) / r;
            sum_sq += rel * rel;
            cnt += 1;
        }
    }
    assert!(cnt > 0, "no MTF entries >= 0.05");
    #[allow(clippy::cast_precision_loss)]
    (sum_sq / cnt as f64).sqrt()
}

fn fit_log_log(xs: &[usize], ys: &[f64]) -> (f64, f64) {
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

fn rays_for_target(slope: f64, intercept: f64, target: f64, n_min: usize, n_max: usize) -> Option<f64> {
    if !slope.is_finite() || slope >= -1e-9 {
        return None;
    }
    let n = ((target.ln() - intercept) / slope).exp();
    #[allow(clippy::cast_precision_loss)]
    let (lo, hi) = (n_min as f64, n_max as f64);
    if n >= lo && n <= hi { Some(n) } else { None }
}

#[test]
#[ignore = "J2b Experiment C; run with --release -- --ignored --nocapture --test-threads=1"]
fn j2b_experiment_c_geometric_mtf() {
    const SCRAMBLES: u64 = 32;
    const NS: [usize; 9] = [256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536];
    const REF_SCRAMBLES: u64 = 16;
    const REF_N: usize = 1 << 17; // 16 * 2^17 = 2^21 = 2,097,152 rays (32x max N)

    let system = cooke_triplet();
    let fields = [("on-axis (0 deg)", 0.0_f64), ("off-axis (10 deg)", 10.0_f64)];
    let variants = [Variant::Pupil2D, Variant::Polychromatic3D, Variant::FieldPatch5D];

    for (field_name, field_y) in fields {
        for variant in variants {
            let t0 = Instant::now();
            // Compute high-precision reference from 16 independent 2^17 Sobol runs.
            let mut ref_runs = Vec::with_capacity(REF_SCRAMBLES as usize);
            for s in 0..REF_SCRAMBLES {
                let seed = 0x517C_C1B7_2722_0A95_u64.wrapping_add(s * 0x9E37_79B9_7F4A_7C15);
                ref_runs.push(eval_mtf(&system, field_y, variant, Sequence::Sobol, REF_N, seed));
            }
            let mut reference = [0.0_f64; 8];
            for run in &ref_runs {
                for (slot, &v) in reference.iter_mut().zip(run) {
                    *slot += v / REF_SCRAMBLES as f64;
                }
            }
            // Reference standard error (relative RMS).
            let mut ref_se_sq = 0.0;
            let mut valid = 0usize;
            for k in 0..8 {
                if reference[k] >= 0.05 {
                    let var = ref_runs.iter().map(|r| (r[k] - reference[k]).powi(2)).sum::<f64>()
                        / (REF_SCRAMBLES - 1) as f64;
                    let se = (var / REF_SCRAMBLES as f64).sqrt() / reference[k];
                    ref_se_sq += se * se;
                    valid += 1;
                }
            }
            #[allow(clippy::cast_precision_loss)]
            let ref_se = (ref_se_sq / valid as f64).sqrt();
            println!(
                "\n=== Experiment C: {field_name}, {} (ref = 2^21 rays in {:.2}s, ref SE = {:.5}%, valid={valid}/8) ===",
                variant.name(),
                t0.elapsed().as_secs_f64(),
                ref_se * 100.0,
            );
            println!(
                "  ref MTF sag [5,10,15,25]: [{:.5}, {:.5}, {:.5}, {:.5}]",
                reference[0], reference[1], reference[2], reference[3],
            );
            println!(
                "  ref MTF tan [5,10,15,25]: [{:.5}, {:.5}, {:.5}, {:.5}]",
                reference[4], reference[5], reference[6], reference[7],
            );
            println!(
                "| N | pseudo_rms % | sobol_rms % | sobol_decl % | decl/meas | grid_err % | ratio(P/S) | ratio(G/S) |"
            );

            let mut pseudo_errs = Vec::with_capacity(NS.len());
            let mut sobol_errs = Vec::with_capacity(NS.len());
            let mut grid_errs = Vec::with_capacity(NS.len());

            for &n in &NS {
                // Pseudo (R = 32)
                let mut p_sq = 0.0;
                for s in 0..SCRAMBLES {
                    let seed = 10_000 + s * 10_007;
                    let est = eval_mtf(&system, field_y, variant, Sequence::Pseudo, n, seed);
                    let e = rel_rms(&est, &reference);
                    p_sq += e * e;
                }
                let p_rms = (p_sq / SCRAMBLES as f64).sqrt();

                // Sobol (R = 32) + calibration
                let mut s_runs = Vec::with_capacity(SCRAMBLES as usize);
                let mut s_sq = 0.0;
                for s in 0..SCRAMBLES {
                    let seed = 30_000 + s * 10_007;
                    let est = eval_mtf(&system, field_y, variant, Sequence::Sobol, n, seed);
                    let e = rel_rms(&est, &reference);
                    s_sq += e * e;
                    s_runs.push(est);
                }
                let s_rms = (s_sq / SCRAMBLES as f64).sqrt();
                let mut mean_s = [0.0_f64; 8];
                for run in &s_runs {
                    for (slot, &v) in mean_s.iter_mut().zip(run) {
                        *slot += v / SCRAMBLES as f64;
                    }
                }
                let mut decl_sq = 0.0;
                let mut vcnt = 0usize;
                for k in 0..8 {
                    if reference[k] >= 0.05 {
                        let var = s_runs.iter().map(|r| (r[k] - mean_s[k]).powi(2)).sum::<f64>()
                            / (SCRAMBLES - 1) as f64;
                        decl_sq += var / (mean_s[k] * mean_s[k]);
                        vcnt += 1;
                    }
                }
                #[allow(clippy::cast_precision_loss)]
                let s_decl = (decl_sq / vcnt as f64).sqrt();

                // Fixed tensor grid of equal N
                let g_est = eval_mtf(&system, field_y, variant, Sequence::Grid, n, 0);
                let g_err = rel_rms(&g_est, &reference);

                println!(
                    "| {n} | {:.5} | {:.5} | {:.5} | {:.3} | {:.5} | {:.2}x | {:.2}x |",
                    p_rms * 100.0,
                    s_rms * 100.0,
                    s_decl * 100.0,
                    s_decl / s_rms,
                    g_err * 100.0,
                    p_rms / s_rms,
                    g_err / s_rms,
                );
                pseudo_errs.push(p_rms);
                sobol_errs.push(s_rms);
                grid_errs.push(g_err);
            }

            let (ps, pi) = fit_log_log(&NS, &pseudo_errs);
            let (ss, si) = fit_log_log(&NS, &sobol_errs);
            let (gs, gi) = fit_log_log(&NS, &grid_errs);
            println!("  slopes: pseudo={ps:.4}, sobol={ss:.4}, grid={gs:.4}");
            let (n_min, n_max) = (NS[0], *NS.last().unwrap());
            for target in [0.01, 0.003, 0.001] {
                let np = rays_for_target(ps, pi, target, n_min, n_max);
                let ns = rays_for_target(ss, si, target, n_min, n_max);
                let ng = rays_for_target(gs, gi, target, n_min, n_max);
                let ratio_ps = match (np, ns) {
                    (Some(a), Some(b)) => format!("{:.2}x", a / b),
                    _ => "out-of-range".to_string(),
                };
                let ratio_gs = match (ng, ns) {
                    (Some(a), Some(b)) => format!("{:.2}x", a / b),
                    _ => "out-of-range".to_string(),
                };
                println!(
                    "    target {:4.1}%: pseudo={np:?}, sobol={ns:?}, grid={ng:?} | P/S={ratio_ps}, G/S={ratio_gs}",
                    target * 100.0,
                );
            }
        }
    }
}
