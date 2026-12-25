//! Control variates for stochastic waveguide runs (M2).
//!
//! Some waveguide runs must stay stochastic — polarized roulette on deep
//! facet arrays, curved or freeform plates where exact planar beams do not
//! apply, or scattering. Control variates write the target quantity as
//!
//! ```text
//! f = β · g + (f − β · g),
//! ```
//!
//! where `g` is a model whose per-cell expectation `E[g]` is known exactly
//! from a deterministic solver (M1 [`BeamTracer`](crate::BeamTracer) for
//! planar plates, L3 [`RayTubes`](taffeta_core::irradiance::RayTubes) for
//! scenes M1 refuses, or a deterministic scalar ray trace for a fixed ray
//! bundle). Monte Carlo then estimates only `E[f − β · g]` and adds back
//! `β · E[g]`. Because `E[g]` is exact, the estimator is unbiased for any
//! fixed (or pilot-estimated) `β`, and its variance is `Var(f − β · g)`,
//! which is small whenever `g` is strongly correlated with `f`.
//!
//! # Two tiers
//!
//! 1. **Shared-path control variate** ([`Tracer::trace_one_cv`],
//!    [`Tracer::trace_to_target_cv`], [`Tracer::trace_to_target_sampled_cv`]).
//!    Each sampled path is traced once. Along it, the tracer carries both the
//!    target polarized field `E` (power `f = |E|²`) and the scalar control
//!    weight `g`, evaluating every intersection, coating, and look-ahead query
//!    once and dividing both weights by the exact same sampling probabilities.
//!    Branch draws over undetermined (`Worth::Draw`) children consume the same
//!    per-ray RNG stream and polarized-power-proportional probabilities
//!    `p_i = f_i / F_draw` as [`Tracer::trace_one_polarized`], falling back to
//!    a 50/50 defensive mixture `½ (f_i / F_draw + g_i / G_draw)` only when a
//!    drawable branch has `f_i = 0 < g_i` (e.g. Brewster's angle) so both
//!    weights remain strictly unbiased. Below-cutoff survival roulette
//!    ([`crate::CutoffPolicy::Roulette`]) uses `p = f / energy_cutoff` (or
//!    `g / energy_cutoff` when `f = 0 < g`) and divides both `f` and `g` by `p`.
//! 2. **Common random numbers (CRN)** ([`Tracer::trace_to_target_sampled_crn`]).
//!    For pairs whose paths cannot be shared (for example a curved plate
//!    paired with its planar idealization), both scenes are traced with
//!    identical [`StochasticSource`] Sobol/pseudo points and identical per-ray
//!    roulette seeds.

use std::cell::RefCell;
use std::time::Instant;

use rayon::prelude::*;

use taffeta_core::interaction::{Branch, Context};
use taffeta_core::irradiance::{IrradianceMap, SubBin, deposit_with};
use taffeta_core::polarization::{BeamFrame, ComplexField, JonesVector, Stokes};
use taffeta_core::{Ray, Vec2, Vec3};

use crate::beam::eyebox::cell_map as beam_cell_map;
use crate::beam::{BeamResult, DetectorBeam};
use crate::error::{Error, Result};
use crate::eyebox::{Eyebox, MIN_UNIFORMITY_BATCHES, MapSpread, UniformityEstimate, UniformitySpread};
use crate::rng::Rng;
use crate::scene::{Scene, SurfaceRole};
use crate::source::StochasticSource;
use crate::trace::{
    ChildState, Forward, Handed, StopMetric, StopRule, TargetError, TargetOutcome, TraceConfig, TraceMode, Tracer,
    Worth, WwState, batch_of, check_indices, cutoff_survives, plan_roulette, roulette_pick_child, stopping_rms,
};
use crate::weight_window::{ImportanceQuery, SplitStats, WindowDecision};

/// Domain separator for decorrelated per-ray roulette seeds in sampled runs.
const TRACE_SEED_DOMAIN: u64 = 0xA5A5_5A5A_D3C3_B2A1;

/// Domain separator for pilot batches used by [`CvCoefficient::PilotOptimal`].
const PILOT_SEED_DOMAIN: u64 = 0x51A7_C0DE_9E37_79B9;

/// Exact per-cell control expectation `E[g]` on an [`Eyebox`] grid.
///
/// The control model must match the stochastic `g` weight exactly — same
/// coatings, cutoffs, walls, detector grid, and [`SubBin`] deposition rule.
/// Any mismatch introduces a bias equal to `β · (E[g_sampled] − E[g_map])`.
#[derive(Debug, Clone, PartialEq)]
pub struct ControlMap {
    /// Exact expected energy per cell, row-major `[iy * bins_x + ix]`.
    pub values: Vec<f64>,
    /// Number of cells along detector local x.
    pub bins_x: usize,
    /// Number of cells along detector local y.
    pub bins_y: usize,
    /// Sum of [`Self::values`] (total expected energy inside the eyebox).
    pub total: f64,
    /// Binning rule this control map matches.
    ///
    /// M1 exact polygon beams and L3 ray-tube maps integrate cell rectangles
    /// directly and therefore match [`SubBin::Nearest`]. A deterministic ray
    /// trace matches whichever [`SubBin`] the eyebox used.
    pub sub_bin: SubBin,
}

impl ControlMap {
    /// Builds a control map from M1 exact polygon [`DetectorBeam`]s on
    /// `eyebox`'s detector and cell grid.
    ///
    /// Exact for a uniform [`StochasticSource`] matching the beam launch
    /// polygon when `eyebox.sub_bin == SubBin::Nearest`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `eyebox` has multiple field/wavelength
    /// slots or uses [`SubBin::CloudInCell`].
    pub fn from_beams(detector_beams: &[DetectorBeam], eyebox: &Eyebox) -> Result<Self> {
        check_single_slot(eyebox)?;
        if eyebox.sub_bin != SubBin::Nearest {
            return Err(Error::InvalidParameter(
                "beam cell_map integrates cell rectangles and requires SubBin::Nearest on the eyebox".into(),
            ));
        }
        let filtered: Vec<DetectorBeam> = detector_beams
            .iter()
            .filter(|b| b.surface == eyebox.detector)
            .cloned()
            .collect();
        let values = beam_cell_map(
            &filtered,
            eyebox.extent_x_mm,
            eyebox.extent_y_mm,
            eyebox.bins_x,
            eyebox.bins_y,
        );
        Self::from_bins(values, eyebox.bins_x, eyebox.bins_y, SubBin::Nearest)
    }

    /// Builds a control map from an M1 [`BeamResult`] on `eyebox`.
    ///
    /// # Errors
    /// See [`Self::from_beams`].
    pub fn from_beam_result(result: &BeamResult, eyebox: &Eyebox) -> Result<Self> {
        Self::from_beams(&result.detector_beams, eyebox)
    }

    /// Builds a control map from an L3 [`IrradianceMap`] (for example from
    /// [`Eyebox::irradiance_map`] with [`RayTubes`](taffeta_core::irradiance::RayTubes))
    /// by multiplying each cell's irradiance by `cell_area = dx * dy`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `eyebox` has multiple slots or uses
    /// [`SubBin::CloudInCell`], or [`Error::ShapeMismatch`] if the irradiance
    /// grid does not match `eyebox`.
    pub fn from_irradiance_map(map: &IrradianceMap, eyebox: &Eyebox) -> Result<Self> {
        check_single_slot(eyebox)?;
        if eyebox.sub_bin != SubBin::Nearest {
            return Err(Error::InvalidParameter(
                "irradiance-map control variates integrate cell areas and require SubBin::Nearest on the eyebox".into(),
            ));
        }
        let grid = eyebox.grid();
        if map.grid.nx != grid.nx || map.grid.ny != grid.ny {
            return Err(Error::ShapeMismatch(format!(
                "irradiance map is {}x{}, expected {}x{}",
                map.grid.nx, map.grid.ny, grid.nx, grid.ny
            )));
        }
        let extent_tol = 1e-9;
        if (map.grid.x_mm.0 - grid.x_mm.0).abs() > extent_tol
            || (map.grid.x_mm.1 - grid.x_mm.1).abs() > extent_tol
            || (map.grid.y_mm.0 - grid.y_mm.0).abs() > extent_tol
            || (map.grid.y_mm.1 - grid.y_mm.1).abs() > extent_tol
        {
            return Err(Error::ShapeMismatch(format!(
                "irradiance map extent ({:?}, {:?}) does not match eyebox ({:?}, {:?})",
                map.grid.x_mm, map.grid.y_mm, grid.x_mm, grid.y_mm
            )));
        }
        let cell_area = map.grid.cell_area();
        let values: Vec<f64> = map.values.iter().map(|&irr| irr * cell_area).collect();
        Self::from_bins(values, eyebox.bins_x, eyebox.bins_y, SubBin::Nearest)
    }

    /// Builds an exact control map for a fixed discrete ray bundle `rays` by
    /// running a deterministic scalar trace and accumulating into `eyebox`.
    ///
    /// `config` supplies the deterministic limits (`energy_cutoff`, `max_depth`,
    /// `max_interactions`, `t_min`); its [`TraceConfig::mode`] is forced to
    /// [`TraceMode::Deterministic`].
    ///
    /// # Errors
    /// Propagates eyebox validation or tracing errors.
    pub fn from_deterministic_trace(
        scene: &Scene,
        rays: &[Ray],
        eyebox: &Eyebox,
        config: &TraceConfig,
    ) -> Result<Self> {
        check_single_slot(eyebox)?;
        let mut det_cfg = config.clone();
        det_cfg.mode = TraceMode::Deterministic;
        let results = Tracer::new(scene, &det_cfg).trace(rays)?;
        let mut acc = eyebox.clone();
        acc.clear();
        for res in &results {
            acc.accumulate(scene, res, 0, 0)?;
        }
        Self::from_bins(acc.bins().to_vec(), eyebox.bins_x, eyebox.bins_y, eyebox.sub_bin)
    }

    /// Wraps a precomputed row-major cell-energy map of length
    /// `bins_x * bins_y`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `bins_x == 0`, `bins_y == 0`, or any
    /// entry is non-finite; [`Error::ShapeMismatch`] if `values.len() != bins_x * bins_y`.
    pub fn from_bins(values: Vec<f64>, bins_x: usize, bins_y: usize, sub_bin: SubBin) -> Result<Self> {
        if bins_x == 0 || bins_y == 0 {
            return Err(Error::InvalidParameter(
                "control map needs at least one bin per axis".into(),
            ));
        }
        let expected = bins_x.saturating_mul(bins_y);
        if values.len() != expected {
            return Err(Error::ShapeMismatch(format!(
                "control map has {} bins, expected {} ({}x{})",
                values.len(),
                expected,
                bins_x,
                bins_y
            )));
        }
        if !values.iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidParameter("control map values must be finite".into()));
        }
        let total = values.iter().sum();
        Ok(Self {
            values,
            bins_x,
            bins_y,
            total,
            sub_bin,
        })
    }

    /// Checks that this control map matches `eyebox`'s grid and deposition rule.
    fn validate_against(&self, eyebox: &Eyebox) -> Result<()> {
        check_single_slot(eyebox)?;
        if self.bins_x != eyebox.bins_x || self.bins_y != eyebox.bins_y {
            return Err(Error::ShapeMismatch(format!(
                "control map is {}x{}, eyebox is {}x{}",
                self.bins_x, self.bins_y, eyebox.bins_x, eyebox.bins_y
            )));
        }
        if self.sub_bin != eyebox.sub_bin {
            return Err(Error::InvalidParameter(format!(
                "control map uses {:?} binning, but eyebox uses {:?}",
                self.sub_bin, eyebox.sub_bin
            )));
        }
        Ok(())
    }
}

/// Checks that `eyebox` has a single `(field, wavelength)` slot.
fn check_single_slot(eyebox: &Eyebox) -> Result<()> {
    if eyebox.n_fields != 1 || eyebox.n_wavelengths != 1 {
        return Err(Error::InvalidParameter(format!(
            "control-variate eyebox expects 1x1 field/wavelength slot, got {}x{}",
            eyebox.n_fields, eyebox.n_wavelengths
        )));
    }
    Ok(())
}

/// How the control-variate coefficient `β` is chosen per cell.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub enum CvCoefficient {
    /// Fixed `β = 1.0` for every cell (zero pilot overhead, unbiased).
    #[default]
    Unit,
    /// Fixed scalar `β` for every cell (zero pilot overhead, unbiased).
    Fixed(f64),
    /// Per-cell optimal `β_c = Cov(f_c, g_c) / Var(g_c)` estimated from an
    /// independent pilot pass of `pilot_batches` batches that are discarded
    /// before the main estimate (strictly unbiased). Cells with zero control
    /// variance in the pilot fall back to `1.0`.
    PilotOptimal {
        /// Number of independent pilot batches (must be at least 2).
        pilot_batches: usize,
    },
}

impl CvCoefficient {
    /// Validates the coefficient policy.
    fn validate(self) -> Result<()> {
        match self {
            Self::Unit => Ok(()),
            Self::Fixed(b) => {
                if !b.is_finite() {
                    return Err(Error::InvalidParameter("control-variate beta must be finite".into()));
                }
                Ok(())
            }
            Self::PilotOptimal { pilot_batches } => {
                if pilot_batches < 2 {
                    return Err(Error::InvalidParameter(format!(
                        "PilotOptimal needs at least 2 pilot batches, got {pilot_batches}"
                    )));
                }
                Ok(())
            }
        }
    }
}

/// One detector hit produced by a shared-path control-variate ray trace.
#[derive(Debug, Clone, PartialEq)]
pub struct CvDetectorHit {
    /// Surface id of the detector in the scene.
    pub surface: usize,
    /// Global hit point in mm.
    pub point: Vec3,
    /// Target (polarized) energy delivered at this hit.
    pub target_energy: f64,
    /// Control (scalar) energy delivered along the exact same path.
    pub control_energy: f64,
    /// Stokes parameters of the target field in the hit's `(ŝ, p̂)` pair.
    pub stokes: Option<Stokes>,
}

/// Result of tracing one ray along a shared path carrying both target
/// (polarized) and control (scalar) weights.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CvRayResult {
    /// Input ray energy.
    pub input: f64,
    /// Total target (polarized) energy delivered to detector surfaces.
    pub target_delivered: f64,
    /// Target energy removed at optical surfaces.
    pub target_absorbed: f64,
    /// Target energy removed at plate edge walls.
    pub target_edge: f64,
    /// Target energy dropped below the cutoff, depth limit, or interaction cap.
    pub target_cutoff: f64,
    /// Target energy that left the scene.
    pub target_escaped: f64,
    /// Signed roulette adjustment for the target ledger (from
    /// [`crate::CutoffPolicy::Roulette`]), keeping the target ledger closed.
    pub target_roulette_adjustment: f64,
    /// Total control (scalar) energy delivered to detector surfaces.
    pub control_delivered: f64,
    /// Every detector hit along the shared path.
    pub detector_hits: Vec<CvDetectorHit>,
    /// Total surface interactions performed.
    pub interactions: u32,
    /// Splitting and weight-window diagnostics (all zeros unless
    /// [`Tracer::with_weight_window`] is enabled).
    pub split_stats: SplitStats,
}

impl CvRayResult {
    /// Sum of the target energy buckets and roulette adjustment.
    #[must_use]
    pub fn target_accounted(&self) -> f64 {
        self.target_delivered
            + self.target_absorbed
            + self.target_edge
            + self.target_cutoff
            + self.target_escaped
            + self.target_roulette_adjustment
    }
}

/// Variance ratios `Var(plain) / Var(cv) = (SE_plain / SE_cv)²` at equal
/// batch/ray count. Values greater than `1.0` mean the control variate reduced
/// variance.
#[derive(Debug, Clone, PartialEq)]
pub struct CvVarianceRatio {
    /// Ratio of squared energy-weighted relative map RMS errors
    /// `(plain_rms / cv_rms)²`.
    pub map_rms: f64,
    /// Ratio of eyebox efficiency variances `(plain_efficiency_se / cv_efficiency_se)²`.
    pub efficiency: f64,
    /// Ratio of `min / max` uniformity jackknife variances.
    pub min_over_max: f64,
    /// Ratio of nine-point uniformity jackknife variances.
    pub nine_point: f64,
    /// Ratio of coefficient-of-variation (`cv`) jackknife variances.
    pub cv: f64,
    /// Per-cell variance ratio `(SE_plain[c] / SE_cv[c])²`.
    pub per_bin: Vec<f64>,
}

/// Output of a control-variate target-error trace
/// ([`Tracer::trace_to_target_cv`], [`Tracer::trace_to_target_sampled_cv`],
/// [`Tracer::trace_to_target_sampled_crn`]).
#[derive(Debug, Clone, PartialEq)]
pub struct CvTrace {
    /// Control-variate-corrected mean eyebox map, row-major `[iy * bins_x + ix]`.
    pub map: Vec<f64>,
    /// Estimated standard error of [`Self::map`], bin by bin.
    pub error: Vec<f64>,
    /// Relative standard error of [`Self::map`], bin by bin.
    pub relative: Vec<f64>,
    /// Energy-weighted relative RMS error of [`Self::map`] over reported bins.
    pub rms: f64,
    /// Number of reported bins (carrying at least 1 % of the mean map).
    pub bins: usize,
    /// Control-variate eyebox efficiency (`Σ map / launched_flux`).
    pub efficiency: f64,
    /// Standard error (equal to the leave-one-batch-out jackknife SE) of
    /// [`Self::efficiency`].
    pub efficiency_se: f64,
    /// Plain (uncontrolled) eyebox efficiency from the same batches.
    pub plain_efficiency: f64,
    /// Standard error of [`Self::plain_efficiency`] at equal ray count.
    pub plain_efficiency_se: f64,
    /// Pooled-map uniformity on [`Self::map`] with K3 leave-one-batch-out
    /// jackknife standard errors.
    pub uniformity: UniformityEstimate,
    /// Pooled-map uniformity on the plain (uncontrolled) map with K3 jackknife
    /// standard errors at equal ray count.
    pub plain_uniformity: UniformityEstimate,
    /// Plain (uncontrolled) energy-weighted relative RMS error at equal ray count.
    pub plain_rms: f64,
    /// Variance ratios `Var(plain) / Var(cv)` at equal ray count.
    pub variance_ratio: CvVarianceRatio,
    /// Per-cell Pearson correlation between the target and control batch maps.
    pub correlation: Vec<f64>,
    /// Per-cell control-variate coefficient `β` actually applied.
    pub beta: Vec<f64>,
    /// Mean of the sampled control batches `Ḡ` (for mismatch / unbiasedness checks).
    pub control_mean: Vec<f64>,
    /// Standard error of [`Self::control_mean`], bin by bin.
    pub control_error: Vec<f64>,
    /// Total rays traced across all batches, including pilot rays.
    pub rays: usize,
    /// Pilot rays spent estimating `β` under [`CvCoefficient::PilotOptimal`]
    /// (excluded from the main estimate; `0` otherwise).
    pub pilot_rays: usize,
    /// Independent main batches folded into the estimate.
    pub batches: usize,
    /// Why the loop stopped.
    pub outcome: TargetOutcome,
    /// Wall-clock time of the loop, seconds.
    pub seconds: f64,
}

impl CvTrace {
    /// Whether the target error was met before either cap bit.
    #[must_use]
    pub fn met(&self) -> bool {
        self.outcome.met()
    }
}

/// One pending ray in the shared-path control-variate stack.
#[derive(Debug, Clone)]
struct CvPending {
    /// Ray carrying the target (polarized) energy `f = |field|²`.
    ray: Ray,
    /// World-frame electric field for the target weight.
    field: ComplexField,
    /// Carried readout basis along the beam.
    beam: Option<BeamFrame>,
    /// Scalar control weight `g` along the exact same path.
    control_energy: f64,
    /// Interaction depth.
    depth: u32,
    /// Surface just left, for identity self-intersection avoidance.
    from: Option<usize>,
}

/// Per-thread scratch buffers for the shared-path control-variate loop, kept
/// separate from [`crate::trace`]'s scratch so plain/deterministic paths are
/// untouched.
#[derive(Debug, Default)]
struct CvScratch {
    candidates: Vec<usize>,
    branches: Vec<Branch>,
    children: Vec<ChildState>,
    control_powers: Vec<f64>,
    plans: Vec<Worth>,
    probs: Vec<f64>,
    pending: Vec<CvPending>,
    pending_ww: Vec<WwState>,
}

thread_local! {
    static CV_SCRATCH: RefCell<CvScratch> = RefCell::new(CvScratch::default());
}

fn with_cv_scratch<T>(body: impl FnOnce(&mut CvScratch) -> T) -> T {
    CV_SCRATCH.with(|cell| body(&mut cell.borrow_mut()))
}

/// Computes the variance ratio `(plain_se / cv_se)²` safely without panicking.
fn var_ratio(plain_se: f64, cv_se: f64) -> f64 {
    if !plain_se.is_finite() || !cv_se.is_finite() {
        return 1.0;
    }
    if cv_se <= 0.0 {
        if plain_se > 0.0 { f64::INFINITY } else { 1.0 }
    } else {
        let r = plain_se / cv_se;
        r * r
    }
}

/// Sample standard error `s / sqrt(B)` of a slice of batch scalars (equal to
/// the leave-one-out jackknife SE for a linear sample mean).
fn scalar_se(values: &[f64]) -> f64 {
    let n = values.len();
    if n < 2 {
        return 0.0;
    }
    #[allow(clippy::cast_precision_loss)]
    let nf = n as f64;
    let mean = values.iter().sum::<f64>() / nf;
    let ss: f64 = values.iter().map(|&x| (x - mean).powi(2)).sum();
    (ss / (nf * (nf - 1.0))).sqrt()
}

/// Accumulates batch-level target `F_b`, control `G_b`, and CV-corrected
/// `C_b = F_b - β (G_b - E[g])` statistics.
struct CvStats {
    n_bins: usize,
    launched_flux: f64,
    beta: Vec<f64>,
    expected: Vec<f64>,
    cv_spread: MapSpread,
    cv_u_spread: UniformitySpread,
    plain_spread: MapSpread,
    plain_u_spread: UniformitySpread,
    control_spread: MapSpread,
    cv_eff: Vec<f64>,
    plain_eff: Vec<f64>,
    // Per-cell Welford co-moment state for Pearson correlation corr(F, G).
    corr_count: usize,
    mean_f: Vec<f64>,
    mean_g: Vec<f64>,
    m2_f: Vec<f64>,
    m2_g: Vec<f64>,
    c_fg: Vec<f64>,
    // Scratch buffer for C_b.
    corrected: Vec<f64>,
}

impl CvStats {
    fn new(eyebox: &Eyebox, control: &ControlMap, beta: Vec<f64>, launched_flux: f64) -> Self {
        let n_bins = eyebox.bins().len();
        Self {
            n_bins,
            launched_flux,
            beta,
            expected: control.values.clone(),
            cv_spread: MapSpread::new(n_bins),
            cv_u_spread: UniformitySpread::new(eyebox.bins_x, eyebox.bins_y),
            plain_spread: MapSpread::new(n_bins),
            plain_u_spread: UniformitySpread::new(eyebox.bins_x, eyebox.bins_y),
            control_spread: MapSpread::new(n_bins),
            cv_eff: Vec::new(),
            plain_eff: Vec::new(),
            corr_count: 0,
            mean_f: vec![0.0; n_bins],
            mean_g: vec![0.0; n_bins],
            m2_f: vec![0.0; n_bins],
            m2_g: vec![0.0; n_bins],
            c_fg: vec![0.0; n_bins],
            corrected: vec![0.0; n_bins],
        }
    }

    fn push(&mut self, target_map: &[f64], control_map: &[f64]) -> Result<()> {
        for i in 0..self.n_bins {
            self.corrected[i] = target_map[i] - self.beta[i] * (control_map[i] - self.expected[i]);
        }
        self.cv_spread.push(&self.corrected)?;
        self.cv_u_spread.push(&self.corrected)?;
        self.plain_spread.push(target_map)?;
        self.plain_u_spread.push(target_map)?;
        self.control_spread.push(control_map)?;

        let inv_flux = if self.launched_flux > 0.0 {
            1.0 / self.launched_flux
        } else {
            0.0
        };
        self.cv_eff.push(self.corrected.iter().sum::<f64>() * inv_flux);
        self.plain_eff.push(target_map.iter().sum::<f64>() * inv_flux);

        // Online Welford update for per-cell covariance and variances.
        self.corr_count += 1;
        #[allow(clippy::cast_precision_loss)]
        let n = self.corr_count as f64;
        for i in 0..self.n_bins {
            let f = target_map[i];
            let g = control_map[i];
            let df = f - self.mean_f[i];
            let dg = g - self.mean_g[i];
            self.mean_f[i] += df / n;
            self.mean_g[i] += dg / n;
            let df2 = f - self.mean_f[i];
            let dg2 = g - self.mean_g[i];
            self.m2_f[i] += df * df2;
            self.m2_g[i] += dg * dg2;
            self.c_fg[i] += df * dg2;
        }
        Ok(())
    }

    fn stop_error(&self, metric: StopMetric) -> f64 {
        match metric {
            StopMetric::MapRms => self.cv_spread.rms(),
            StopMetric::UniformityRelative(m) => self.cv_u_spread.estimate().relative_se(m),
            StopMetric::UniformityAbsolute(m) => self.cv_u_spread.estimate().absolute_se(m),
        }
    }

    fn finish(self, rays: usize, pilot_rays: usize, batches: usize, outcome: TargetOutcome, seconds: f64) -> CvTrace {
        let cv_err = self.cv_spread.standard_error();
        let plain_err = self.plain_spread.standard_error();
        let cv_rms = self.cv_spread.rms();
        let plain_rms = self.plain_spread.rms();
        let uniformity = self.cv_u_spread.estimate();
        let plain_uniformity = self.plain_u_spread.estimate();

        #[allow(clippy::cast_precision_loss)]
        let inv_b = if batches > 0 { 1.0 / batches as f64 } else { 0.0 };
        let efficiency = self.cv_eff.iter().sum::<f64>() * inv_b;
        let efficiency_se = scalar_se(&self.cv_eff);
        let plain_efficiency = self.plain_eff.iter().sum::<f64>() * inv_b;
        let plain_efficiency_se = scalar_se(&self.plain_eff);

        let per_bin: Vec<f64> = plain_err.iter().zip(&cv_err).map(|(&p, &c)| var_ratio(p, c)).collect();

        let variance_ratio = CvVarianceRatio {
            map_rms: var_ratio(plain_rms, cv_rms),
            efficiency: var_ratio(plain_efficiency_se, efficiency_se),
            min_over_max: var_ratio(plain_uniformity.min_over_max_se, uniformity.min_over_max_se),
            nine_point: var_ratio(plain_uniformity.nine_point_se, uniformity.nine_point_se),
            cv: var_ratio(plain_uniformity.cv_se, uniformity.cv_se),
            per_bin,
        };

        let correlation: Vec<f64> = (0..self.n_bins)
            .map(|i| {
                let denom = (self.m2_f[i] * self.m2_g[i]).sqrt();
                if denom > 1e-30 {
                    (self.c_fg[i] / denom).clamp(-1.0, 1.0)
                } else {
                    0.0
                }
            })
            .collect();

        CvTrace {
            map: self.cv_spread.mean().to_vec(),
            error: cv_err,
            relative: self.cv_spread.relative(),
            rms: cv_rms,
            bins: self.cv_spread.reported_bins(),
            efficiency,
            efficiency_se,
            plain_efficiency,
            plain_efficiency_se,
            uniformity,
            plain_uniformity,
            plain_rms,
            variance_ratio,
            correlation,
            beta: self.beta,
            control_mean: self.control_spread.mean().to_vec(),
            control_error: self.control_spread.standard_error(),
            rays,
            pilot_rays,
            batches,
            outcome,
            seconds,
        }
    }
}

/// Estimates per-cell optimal `β_c = Cov(F_c, G_c) / Var(G_c)` from pilot
/// `(F_b, G_b)` batch pairs.
struct PilotBeta {
    n_bins: usize,
    count: usize,
    mean_f: Vec<f64>,
    mean_g: Vec<f64>,
    m2_g: Vec<f64>,
    c_fg: Vec<f64>,
}

impl PilotBeta {
    fn new(n_bins: usize) -> Self {
        Self {
            n_bins,
            count: 0,
            mean_f: vec![0.0; n_bins],
            mean_g: vec![0.0; n_bins],
            m2_g: vec![0.0; n_bins],
            c_fg: vec![0.0; n_bins],
        }
    }

    fn push(&mut self, f_map: &[f64], g_map: &[f64]) {
        self.count += 1;
        #[allow(clippy::cast_precision_loss)]
        let n = self.count as f64;
        for i in 0..self.n_bins {
            let f = f_map[i];
            let g = g_map[i];
            let df = f - self.mean_f[i];
            let dg = g - self.mean_g[i];
            self.mean_f[i] += df / n;
            self.mean_g[i] += dg / n;
            let dg2 = g - self.mean_g[i];
            self.m2_g[i] += dg * dg2;
            self.c_fg[i] += df * dg2;
        }
    }

    fn finish(&self) -> Vec<f64> {
        (0..self.n_bins)
            .map(|i| {
                if self.m2_g[i] > 1e-30 {
                    self.c_fg[i] / self.m2_g[i]
                } else {
                    1.0
                }
            })
            .collect()
    }
}

/// Accumulates a slice of [`CvRayResult`]s into paired `(target_bins, control_bins)`
/// slices in a single pass, localizing each detector hit once.
fn accumulate_cv_results(
    scene: &Scene,
    eyebox: &Eyebox,
    results: &[CvRayResult],
    scale: f64,
    target_bins: &mut [f64],
    control_bins: &mut [f64],
) -> Result<()> {
    let Some(det_surface) = scene.surface(eyebox.detector) else {
        return Err(Error::InvalidParameter(format!(
            "no surface with id {}",
            eyebox.detector
        )));
    };
    let frame = &det_surface.surface.frame;
    let grid = eyebox.grid();
    let sub_bin = eyebox.sub_bin;
    target_bins.fill(0.0);
    control_bins.fill(0.0);
    for res in results {
        for hit in &res.detector_hits {
            if hit.surface != eyebox.detector {
                continue;
            }
            let local = frame.to_local_point(hit.point);
            let pt = Vec2::new(local.x, local.y);
            let f_e = hit.target_energy * scale;
            let g_e = hit.control_energy * scale;
            deposit_with(&grid, sub_bin, pt, |cell, weight| {
                target_bins[cell] += f_e * weight;
                control_bins[cell] += g_e * weight;
            });
        }
    }
    Ok(())
}

/// Checks the stopping rule for one completed batch, updating `streak`.
fn check_stop(
    err_val: f64,
    batches: usize,
    effective_min_batches: usize,
    target: &TargetError,
    streak: &mut usize,
) -> bool {
    if batches < effective_min_batches {
        return false;
    }
    match target.stop_rule {
        StopRule::Estimate => err_val <= target.rms,
        StopRule::Conservative => {
            let sequential = batches > effective_min_batches;
            if stopping_rms(err_val, batches, sequential) <= target.rms {
                *streak += 1;
                !sequential || *streak >= 3
            } else {
                *streak = 0;
                false
            }
        }
    }
}

impl Tracer<'_> {
    /// Traces one ray along a shared path carrying both the polarized target
    /// field (`input`) and the scalar control weight, using the same branch
    /// choices and sampling probabilities for both.
    ///
    /// # Sampling model
    /// In [`TraceMode::RussianRoulette`], undetermined (`Worth::Draw`) branches
    /// consume the same RNG stream and polarized-power-proportional
    /// probabilities `p_i = f_i / F_draw` as [`Tracer::trace_one_polarized`],
    /// falling back to the 50/50 defensive mixture
    /// `p_i = ½ (f_i / F_draw + g_i / G_draw)` only when a drawable branch has
    /// `f_i = 0 < g_i` (such as p-polarized reflection at Brewster's angle).
    /// Below-cutoff roulette ([`crate::CutoffPolicy::Roulette`]) tests
    /// `f < cutoff` with `p = f / cutoff` (or `g / cutoff` when `f = 0 < g`)
    /// and divides both `f` and `g` by `p`. Both estimators are strictly
    /// unbiased, and when `f > 0` the target ledger and detector hits agree
    /// bit-for-bit with [`Tracer::trace_one_polarized`].
    ///
    /// # Errors
    /// Propagates surface intersection, interaction, and ray construction
    /// errors from `taffeta-core`.
    pub fn trace_one_cv(&self, ray: &Ray, input: &JonesVector, seed: u64) -> Result<CvRayResult> {
        self.refuse_gain()?;
        with_cv_scratch(
            |scratch| match (self.config.roulette_cutoff(), self.has_weight_window()) {
                (true, false) => self.trace_one_cv_loop::<true, false>(scratch, ray, input, seed),
                (false, false) => self.trace_one_cv_loop::<false, false>(scratch, ray, input, seed),
                (true, true) => self.trace_one_cv_loop::<true, true>(scratch, ray, input, seed),
                (false, true) => self.trace_one_cv_loop::<false, true>(scratch, ray, input, seed),
            },
        )
    }

    /// Traces a batch of rays in parallel with shared-path polarized target
    /// and scalar control weights, in input order.
    ///
    /// # Errors
    /// Fails with the first ray's error; see [`Self::trace_one_cv`].
    pub fn trace_cv(&self, rays: &[Ray], input: &JonesVector) -> Result<Vec<CvRayResult>> {
        self.refuse_gain()?;
        rays.par_iter()
            .enumerate()
            .map(|(index, ray)| {
                #[allow(clippy::cast_possible_truncation)]
                let index = index as u64;
                self.trace_one_cv(ray, input, Rng::stream_seed(self.config.seed, index))
            })
            .collect()
    }

    /// Refuses a pumped scene. The expectation of the control comes from a beam
    /// trace or a map that knows nothing of gain, so the corrected estimate would
    /// be biased. Bulk absorption acts on the target and the control alike; the
    /// control map must then come from a trace with absorption as well.
    fn refuse_gain(&self) -> Result<()> {
        if self.gain.is_some() {
            return Err(taffeta_gain::GainError::Unsupported(
                "control variates do not carry gain; use the plain or polarized trace".into(),
            )
            .into());
        }
        Ok(())
    }

    // Drift guard: mirrors `trace::Tracer::trace_polarized_loop` so the target
    // weight matches `trace_one_polarized` bit-for-bit (pinned by
    // `tests/control_variates.rs::cv_loop_matches_polarized_loop_bit_for_bit`).
    // Keep both loops in sync when editing ray-tracing physics or roulette logic.
    fn trace_one_cv_loop<const ROULETTE_CUTOFF: bool, const WEIGHT_WINDOW: bool>(
        &self,
        scratch: &mut CvScratch,
        ray: &Ray,
        input: &JonesVector,
        seed: u64,
    ) -> Result<CvRayResult> {
        let cfg = self.config;
        let cutoff = cfg.cutoff_floor(ray.energy);
        let ww_cfg = if WEIGHT_WINDOW { self.weight_window } else { None };
        let mut rng = Rng::new(seed);
        let CvScratch {
            candidates,
            branches,
            children,
            control_powers,
            plans,
            probs,
            pending,
            pending_ww,
        } = scratch;
        pending.clear();
        if WEIGHT_WINDOW {
            pending_ww.clear();
            pending_ww.push(WwState {
                sample_id: seed,
                rng: Rng::new(seed),
                path_splits: 0,
            });
        }
        pending.push(CvPending {
            ray: *ray,
            field: ComplexField::zeros(),
            beam: None,
            control_energy: ray.energy,
            depth: 0,
            from: None,
        });
        let mut out = CvRayResult {
            input: ray.energy,
            ..CvRayResult::default()
        };
        if WEIGHT_WINDOW {
            out.split_stats.peak_pending = 1;
        }
        let mut launched = Some(*input);

        while let Some(item) = pending.pop() {
            let mut item_ww = if WEIGHT_WINDOW { pending_ww.pop() } else { None };
            let parent_sample_id = item_ww.as_ref().map_or(seed, |st| st.sample_id);
            let parent_path_splits = item_ww.as_ref().map_or(0, |st| st.path_splits);
            let active_rng: &mut Rng = if WEIGHT_WINDOW {
                if let Some(ref mut st) = item_ww {
                    &mut st.rng
                } else {
                    &mut rng
                }
            } else {
                &mut rng
            };
            let mut f_energy = item.ray.energy;
            let mut g_energy = item.control_energy;
            let mut field = item.field;
            if f_energy < cutoff {
                let f_negligible_vs_g = g_energy > 0.0 && f_energy < 1e-12 * g_energy;
                if f_energy > 0.0 && !f_negligible_vs_g {
                    if ROULETTE_CUTOFF {
                        if item.depth > cfg.max_depth
                            || out.interactions as usize >= cfg.max_interactions
                            || !cutoff_survives(active_rng, f_energy, cutoff)
                        {
                            out.target_cutoff += f_energy;
                            continue;
                        }
                        let scale = (cutoff / f_energy).sqrt();
                        for z in field.iter_mut() {
                            *z *= scale;
                        }
                        out.target_roulette_adjustment += f_energy - cutoff;
                        g_energy *= cutoff / f_energy;
                        f_energy = cutoff;
                    } else {
                        out.target_cutoff += f_energy;
                        continue;
                    }
                } else if g_energy > 0.0 && g_energy < cutoff {
                    // Only reachable on a zero-f / near-zero-f defensive branch (e.g. Brewster).
                    if ROULETTE_CUTOFF {
                        if item.depth > cfg.max_depth
                            || out.interactions as usize >= cfg.max_interactions
                            || !cutoff_survives(active_rng, g_energy, cutoff)
                        {
                            out.target_cutoff += f_energy;
                            continue;
                        }
                        let inv_p = cutoff / g_energy;
                        let scale = inv_p.sqrt();
                        for z in field.iter_mut() {
                            *z *= scale;
                        }
                        out.target_roulette_adjustment += f_energy - f_energy * inv_p;
                        f_energy *= inv_p;
                        g_energy = cutoff;
                    } else {
                        out.target_cutoff += f_energy;
                        continue;
                    }
                } else if g_energy <= 0.0 {
                    out.target_cutoff += f_energy;
                    continue;
                }
            }
            let capped = out.interactions as usize >= cfg.max_interactions;
            if item.depth > cfg.max_depth || capped {
                out.target_cutoff += f_energy;
                continue;
            }
            let forward = Forward::of(self.scene, cfg, item.from, &item.ray);
            let Some((id, hit)) = self
                .scene
                .nearest_avoiding(&item.ray, forward.t_min, forward.skip, candidates)?
            else {
                out.target_escaped += f_energy;
                continue;
            };
            if cfg.bulk_absorption
                && let Some((pass, _)) = self.medium_pass(
                    id,
                    hit.global.front_face,
                    (&item.ray.origin, &hit.global.point),
                    item.ray.wavelength_nm,
                    0.0,
                )?
            {
                // The arithmetic of the polarized loop, so that both draw alike.
                let booked = pass.apply(f_energy);
                out.target_absorbed += booked.absorbed;
                f_energy = booked.energy;
                g_energy *= pass.factor();
                field *= taffeta_core::fresnel::Index::new(pass.factor().sqrt(), 0.0);
            }
            let scene_surface = &self.scene.surfaces()[id];
            let (n1, n2) = scene_surface.media(hit.global.front_face, item.ray.wavelength_nm);
            check_indices(n1, n2)?;
            let surface = &scene_surface.surface;
            let coating = surface.interaction.coating().or(surface.coating.as_deref());
            let ctx = Context::new(
                hit.local_ray.direction,
                &hit.local,
                n1,
                n2,
                item.ray.wavelength_nm,
                coating,
            )
            .with_amplitudes();
            branches.clear();
            let (kind, region) = if scene_surface.is_regional() {
                surface.interaction.interact_with_region(&ctx, branches)
            } else {
                surface.interaction.interact(&ctx, branches);
                (scene_surface.interaction_kind, 0)
            };
            out.interactions += 1;

            let basis_in = taffeta_core::polarization::sp_basis_of_unit(&item.ray.direction, &hit.global.normal);
            let mut incident = field;
            if let Some(started) = launched.take() {
                let scale = f_energy.max(0.0).sqrt();
                incident = started.to_field(&basis_in.0, &basis_in.1);
                for z in incident.iter_mut() {
                    *z *= scale;
                }
            }

            let handed = Handed {
                ctx: &ctx,
                kind,
                pair_in: &basis_in,
                beam: item.beam,
                frame: &surface.frame,
                incident: &incident,
            };

            let mut carried_f = 0.0_f64;
            let mut carried_g = 0.0_f64;
            let (mut split_f, mut dropped_f, mut drawable_f) = (0.0_f64, 0.0_f64, 0.0_f64);
            let mut drawable_g = 0.0_f64;
            children.clear();
            control_powers.clear();
            plans.clear();

            match cfg.mode {
                TraceMode::Deterministic => {
                    for branch in branches.iter() {
                        let child = handed.of(branch);
                        let pf = child.power();
                        let pg = g_energy * branch.weight;
                        carried_f += pf;
                        carried_g += pg;
                        let mut next = Ray::new(hit.global.point, child.direction, item.ray.wavelength_nm, pf)?;
                        next.energy = pf;
                        pending.push(CvPending {
                            ray: next,
                            field: child.field,
                            beam: Some(child.beam),
                            control_energy: pg,
                            depth: item.depth + 1,
                            from: Some(id),
                        });
                    }
                }
                TraceMode::RussianRoulette => {
                    for branch in branches.iter() {
                        let child = handed.of(branch);
                        let pf = child.power();
                        let pg = g_energy * branch.weight;
                        carried_f += pf;
                        carried_g += pg;
                        let plan = if cfg.look_ahead() {
                            let probe = Ray {
                                origin: hit.global.point,
                                direction: child.direction,
                                ..item.ray
                            };
                            let plan = plan_roulette(self.scene, cfg, &probe, id, candidates, None)?;
                            if cfg.bulk_absorption {
                                plan.with_gain::<true>()
                            } else {
                                plan
                            }
                        } else {
                            Worth::Draw
                        };
                        plans.push(plan);
                        match plan {
                            Worth::Split => split_f += pf,
                            Worth::Edge | Worth::Escape => dropped_f += pf,
                            Worth::Draw => {
                                drawable_f += pf;
                                drawable_g += pg;
                            }
                        }
                        children.push(child);
                        control_powers.push(pg);
                    }
                }
            }

            let removed_f = (f_energy - carried_f).max(0.0);
            let removed_g = (g_energy - carried_g).max(0.0);
            if WEIGHT_WINDOW {
                out.target_roulette_adjustment += (f_energy - carried_f).min(0.0);
            }
            if removed_f > 0.0 || (scene_surface.role == SurfaceRole::Detector && removed_g > 0.0) {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        let stokes = Some(Stokes::from_field(&incident, &basis_in.0, &basis_in.1));
                        out.target_delivered += removed_f;
                        out.control_delivered += removed_g;
                        out.detector_hits.push(CvDetectorHit {
                            surface: id,
                            point: hit.global.point,
                            target_energy: removed_f,
                            control_energy: removed_g,
                            stokes,
                        });
                    }
                    SurfaceRole::Optical => out.target_absorbed += removed_f,
                    SurfaceRole::Edge => out.target_edge += removed_f,
                }
            }

            if children.is_empty() {
                continue;
            }

            let full_f = f_energy - removed_f;

            if WEIGHT_WINDOW && let Some(ww) = ww_cfg {
                for (index, (child, &pg)) in children.iter().zip(control_powers.iter()).enumerate() {
                    let plan = plans[index];
                    let power = child.power();
                    if matches!(plan, Worth::Edge | Worth::Escape) {
                        if item.depth >= cfg.max_depth || capped {
                            out.target_cutoff += power;
                        } else if power < cutoff {
                            if ROULETTE_CUTOFF && cutoff_survives(active_rng, power, cutoff) {
                                out.target_roulette_adjustment += power - cutoff;
                                if plan == Worth::Edge {
                                    out.target_edge += cutoff;
                                } else {
                                    out.target_escaped += cutoff;
                                }
                            } else {
                                out.target_cutoff += power;
                            }
                        } else if plan == Worth::Edge {
                            out.target_edge += power;
                        } else {
                            out.target_escaped += power;
                        }
                        continue;
                    }
                    let branch = &branches[index];
                    let mut child_field = child.field;
                    let mut child_f = power;
                    let mut child_g = pg;
                    let mut copies = 1_usize;
                    let mut next_path_splits = parent_path_splits;
                    if plan == Worth::Draw && branches.len() > 1 {
                        let query = ImportanceQuery {
                            surface: id,
                            front_face: hit.global.front_face,
                            outgoing_front: branch.direction.z >= 0.0,
                            incident_cos: ctx.direction.dot(&hit.local.normal),
                            direction: child.direction,
                            kind: branch.kind,
                            region,
                        };
                        let ww_weight = if child_f < 1e-12 * child_g && child_g > 0.0 {
                            child_g
                        } else {
                            child_f
                        };
                        match ww.decide(ww_weight, out.input, &query, active_rng) {
                            WindowDecision::Keep => {}
                            WindowDecision::Kill => {
                                out.target_roulette_adjustment += child_f;
                                continue;
                            }
                            WindowDecision::Survive { inv_p } => {
                                let scale = inv_p.sqrt();
                                for z in child_field.iter_mut() {
                                    *z *= scale;
                                }
                                let weighted_f = child_f * inv_p;
                                out.target_roulette_adjustment += child_f - weighted_f;
                                child_f = weighted_f;
                                child_g *= inv_p;
                            }
                            WindowDecision::Split {
                                copies: n,
                                capped: hit_cap,
                            } => {
                                copies = n;
                                out.split_stats.split_events += 1;
                                #[allow(clippy::cast_possible_truncation)]
                                {
                                    out.split_stats.copies_spawned += (n - 1) as u32;
                                }
                                if hit_cap {
                                    out.split_stats.cap_hits += 1;
                                }
                                next_path_splits = parent_path_splits.saturating_add(1);
                                out.split_stats.max_splits_on_path =
                                    out.split_stats.max_splits_on_path.max(next_path_splits);
                                #[allow(clippy::cast_precision_loss)]
                                let inv_n = 1.0 / n as f64;
                                let amp_scale = inv_n.sqrt();
                                for z in child_field.iter_mut() {
                                    *z *= amp_scale;
                                }
                                child_f *= inv_n;
                                child_g *= inv_n;
                            }
                        }
                    }
                    let mut next = Ray::new(hit.global.point, child.direction, item.ray.wavelength_nm, child_f)?;
                    next.energy = child_f;
                    let event_id = u64::from(item.depth);
                    #[allow(clippy::cast_possible_truncation)]
                    let branch_idx = index as u64;
                    for copy_idx in 0..copies {
                        #[allow(clippy::cast_possible_truncation)]
                        let copy_id = Rng::split_seed(parent_sample_id, event_id, branch_idx, copy_idx as u64);
                        pending.push(CvPending {
                            ray: next,
                            field: child_field,
                            beam: Some(child.beam),
                            control_energy: child_g,
                            depth: item.depth + 1,
                            from: Some(id),
                        });
                        pending_ww.push(WwState {
                            sample_id: copy_id,
                            rng: Rng::new(copy_id),
                            path_splits: next_path_splits,
                        });
                    }
                    out.split_stats.peak_pending = out.split_stats.peak_pending.max(pending.len());
                }
                continue;
            }

            // Consume RNG identically to `trace_polarized_loop`.
            let u = active_rng.next_f64();
            let needs_defensive = children
                .iter()
                .zip(control_powers.iter())
                .enumerate()
                .any(|(i, (c, &pg))| plans[i] == Worth::Draw && pg > 0.0 && c.power() < 1e-12 * pg);

            let drawn_f = (full_f - split_f - dropped_f).max(0.0);
            let (chosen_legacy, chosen_defensive) = if !needs_defensive {
                let pick = roulette_pick_child(children, plans, u, carried_f - split_f - dropped_f);
                (pick, None)
            } else {
                // Defensive 50/50 mixture fallback when a drawable branch has f = 0 < g.
                probs.clear();
                let mut total_p = 0.0_f64;
                let both = drawable_f > 0.0 && drawable_g > 0.0;
                for (i, (child, &pg)) in children.iter().zip(control_powers.iter()).enumerate() {
                    let p = if plans[i] == Worth::Draw {
                        let pf = child.power();
                        if both {
                            0.5 * (pf / drawable_f + pg / drawable_g)
                        } else if drawable_g > 0.0 {
                            pg / drawable_g
                        } else {
                            pf / drawable_f
                        }
                    } else {
                        0.0
                    };
                    probs.push(p);
                    total_p += p;
                }
                let picked = if total_p > 0.0 {
                    let target = u * total_p;
                    let mut acc = 0.0_f64;
                    let mut res = None;
                    for (i, &p) in probs.iter().enumerate() {
                        if p <= 0.0 {
                            continue;
                        }
                        acc += p;
                        res = Some((i, p / total_p));
                        if target < acc {
                            break;
                        }
                    }
                    res
                } else {
                    None
                };
                (None, picked)
            };

            for (index, (child, &pg)) in children.iter().zip(control_powers.iter()).enumerate() {
                let plan = plans[index];
                let power = child.power();
                if matches!(plan, Worth::Edge | Worth::Escape) {
                    if item.depth >= cfg.max_depth || capped {
                        out.target_cutoff += power;
                    } else if power < cutoff {
                        if ROULETTE_CUTOFF && cutoff_survives(&mut rng, power, cutoff) {
                            out.target_roulette_adjustment += power - cutoff;
                            if plan == Worth::Edge {
                                out.target_edge += cutoff;
                            } else {
                                out.target_escaped += cutoff;
                            }
                        } else {
                            out.target_cutoff += power;
                        }
                    } else if plan == Worth::Edge {
                        out.target_edge += power;
                    } else {
                        out.target_escaped += power;
                    }
                    continue;
                }
                let mut child_field = child.field;
                let mut child_f = power;
                let mut child_g = pg;
                if plan == Worth::Draw {
                    if !needs_defensive {
                        let Some(pick) = chosen_legacy else {
                            continue;
                        };
                        if pick != index {
                            continue;
                        }
                        if child_f > f64::MIN_POSITIVE {
                            let scale = (drawn_f / child_f).sqrt();
                            for z in child_field.iter_mut() {
                                *z *= scale;
                            }
                            child_f = drawn_f;
                            child_g = pg * (drawable_f / power);
                        }
                    } else {
                        let Some((pick, probability)) = chosen_defensive else {
                            continue;
                        };
                        if pick != index {
                            continue;
                        }
                        if probability < 1.0 && probability > 0.0 {
                            let inv_p = 1.0 / probability;
                            let amp_scale = inv_p.sqrt();
                            for z in child_field.iter_mut() {
                                *z *= amp_scale;
                            }
                            child_f *= inv_p;
                            child_g *= inv_p;
                            out.target_roulette_adjustment += drawable_f - child_f;
                        }
                    }
                }
                let mut next = Ray::new(hit.global.point, child.direction, item.ray.wavelength_nm, child_f)?;
                next.energy = child_f;
                pending.push(CvPending {
                    ray: next,
                    field: child_field,
                    beam: Some(child.beam),
                    control_energy: child_g,
                    depth: item.depth + 1,
                    from: Some(id),
                });
            }
        }

        Ok(out)
    }

    /// Shared-path polarized-vs-scalar control-variate target-error loop on a
    /// fixed ray bundle `rays`.
    ///
    /// Each batch traces `target.batch_rays` rays (cycled from `rays`, normalized
    /// to `rays`' total energy so `E[g]` matches `control`) with
    /// [`Self::trace_cv`], forms the corrected batch map
    /// `C_b = F_b − β (G_b − E[g])`, and tracks both the CV and plain
    /// (uncontrolled) spreads, K3 jackknife uniformity errors, and variance
    /// ratios.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `target`, `control`, or `coeff` is invalid
    /// or `self.config.mode != TraceMode::RussianRoulette`;
    /// [`Error::ShapeMismatch`] if `control` does not match `eyebox`; plus any
    /// tracing error.
    pub fn trace_to_target_cv(
        &self,
        rays: &[Ray],
        eyebox: &Eyebox,
        state: &JonesVector,
        target: &TargetError,
        control: &ControlMap,
        coeff: CvCoefficient,
    ) -> Result<CvTrace> {
        self.refuse_gain()?;
        target.validate()?;
        if let Some(ww) = self.weight_window {
            ww.validate()?;
        }
        control.validate_against(eyebox)?;
        coeff.validate()?;
        if self.config.mode != TraceMode::RussianRoulette {
            return Err(Error::InvalidParameter(format!(
                "trace_to_target_cv requires TraceMode::RussianRoulette, got {:?}",
                self.config.mode
            )));
        }
        let started = Instant::now();
        let batch = batch_of(rays, target)?;
        let rays_flux: f64 = rays.iter().map(|r| r.energy).sum();
        let batch_flux: f64 = batch.iter().map(|r| r.energy).sum();
        let batch_scale = if batch_flux > 0.0 { rays_flux / batch_flux } else { 1.0 };

        let n_bins = eyebox.bins().len();
        let mut f_buf = vec![0.0_f64; n_bins];
        let mut g_buf = vec![0.0_f64; n_bins];
        let mut config = self.config.clone();

        // Optional independent pilot pass for optimal per-cell beta.
        let (beta, pilot_rays) = match coeff {
            CvCoefficient::Unit => (vec![1.0_f64; n_bins], 0_usize),
            CvCoefficient::Fixed(b) => (vec![b; n_bins], 0_usize),
            CvCoefficient::PilotOptimal { pilot_batches } => {
                let needed = pilot_batches.saturating_mul(target.batch_rays);
                if needed + target.batch_rays > target.max_rays {
                    return Err(Error::InvalidParameter(format!(
                        "pilot_batches ({pilot_batches}) * batch_rays ({}) leaves no budget under max_rays ({})",
                        target.batch_rays, target.max_rays
                    )));
                }
                let mut pilot = PilotBeta::new(n_bins);
                for pb in 0..pilot_batches {
                    #[allow(clippy::cast_possible_truncation)]
                    let seed = Rng::stream_seed(self.config.seed ^ PILOT_SEED_DOMAIN, pb as u64);
                    config.seed = seed;
                    let res = Tracer::new(self.scene, &config)
                        .with_weight_window_opt(self.weight_window)
                        .trace_cv(&batch, state)?;
                    accumulate_cv_results(self.scene, eyebox, &res, batch_scale, &mut f_buf, &mut g_buf)?;
                    pilot.push(&f_buf, &g_buf);
                }
                (pilot.finish(), needed)
            }
        };

        let effective_min_batches = match target.stop_metric {
            StopMetric::MapRms => target.min_batches,
            StopMetric::UniformityRelative(_) | StopMetric::UniformityAbsolute(_) => {
                target.min_batches.max(MIN_UNIFORMITY_BATCHES)
            }
        };
        let mut stats = CvStats::new(eyebox, control, beta, rays_flux);
        let mut traced_rays = pilot_rays;
        let mut batches = 0_usize;
        let mut streak = 0_usize;

        let outcome = loop {
            if batches > 0
                && let Some(limit) = target.max_time
                && started.elapsed() >= limit
            {
                break TargetOutcome::TimeCap;
            }
            if target.batch_rays > target.max_rays - traced_rays {
                break TargetOutcome::RayCap;
            }
            #[allow(clippy::cast_possible_truncation)]
            let seed = Rng::stream_seed(self.config.seed, batches as u64);
            config.seed = seed;
            let res = Tracer::new(self.scene, &config)
                .with_weight_window_opt(self.weight_window)
                .trace_cv(&batch, state)?;
            accumulate_cv_results(self.scene, eyebox, &res, batch_scale, &mut f_buf, &mut g_buf)?;
            stats.push(&f_buf, &g_buf)?;
            batches += 1;
            traced_rays += target.batch_rays;

            let err_val = stats.stop_error(target.stop_metric);
            if check_stop(err_val, batches, effective_min_batches, target, &mut streak) {
                break TargetOutcome::Met;
            }
        };

        Ok(stats.finish(
            traced_rays,
            pilot_rays,
            batches,
            outcome,
            started.elapsed().as_secs_f64(),
        ))
    }

    /// Shared-path polarized-vs-scalar control-variate target-error loop on a
    /// continuous [`StochasticSource`].
    ///
    /// Works with [`ControlMap::from_beam_result`] (M1 exact polygon beams on
    /// planar plates) or [`ControlMap::from_irradiance_map`] (L3 ray tubes on
    /// curved plates or point sources). Each batch `b` draws `target.batch_rays`
    /// points from scramble `b`, traces each ray once with [`Self::trace_cv`],
    /// and accumulates both the corrected and plain maps.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `target`, `control`, or `coeff` is invalid,
    /// or `batch_rays` is not a power of two for Sobol; [`Error::ShapeMismatch`]
    /// if `control` does not match `eyebox`; plus any tracing error.
    pub fn trace_to_target_sampled_cv(
        &self,
        source: &StochasticSource,
        eyebox: &Eyebox,
        state: &JonesVector,
        target: &TargetError,
        control: &ControlMap,
        coeff: CvCoefficient,
    ) -> Result<CvTrace> {
        self.refuse_gain()?;
        target.validate()?;
        if let Some(ww) = self.weight_window {
            ww.validate()?;
        }
        control.validate_against(eyebox)?;
        coeff.validate()?;
        if source.sequence == taffeta_core::sampling::Sequence::Sobol && !target.batch_rays.is_power_of_two() {
            return Err(Error::InvalidParameter(format!(
                "sampled Sobol CV trace requires power-of-two batch_rays, got {} (use TargetError::sampled)",
                target.batch_rays
            )));
        }

        let started = Instant::now();
        let n_bins = eyebox.bins().len();
        let mut f_buf = vec![0.0_f64; n_bins];
        let mut g_buf = vec![0.0_f64; n_bins];
        #[allow(clippy::cast_precision_loss)]
        let inv_batch = 1.0 / target.batch_rays as f64;
        let mut config = self.config.clone();

        let (beta, pilot_rays) = match coeff {
            CvCoefficient::Unit => (vec![1.0_f64; n_bins], 0_usize),
            CvCoefficient::Fixed(b) => (vec![b; n_bins], 0_usize),
            CvCoefficient::PilotOptimal { pilot_batches } => {
                let needed = pilot_batches.saturating_mul(target.batch_rays);
                if needed + target.batch_rays > target.max_rays {
                    return Err(Error::InvalidParameter(format!(
                        "pilot_batches ({pilot_batches}) * batch_rays ({}) leaves no budget under max_rays ({})",
                        target.batch_rays, target.max_rays
                    )));
                }
                let mut pilot = PilotBeta::new(n_bins);
                for pb in 0..pilot_batches {
                    #[allow(clippy::cast_possible_truncation)]
                    let idx = pb as u64;
                    let src_seed = Rng::stream_seed(self.config.seed ^ PILOT_SEED_DOMAIN, idx);
                    let trace_seed = Rng::stream_seed(self.config.seed ^ PILOT_SEED_DOMAIN ^ TRACE_SEED_DOMAIN, idx);
                    let batch_rays = source.sample_batch_with_energy(target.batch_rays, src_seed, source.total_flux)?;
                    config.seed = trace_seed;
                    let res = Tracer::new(self.scene, &config)
                        .with_weight_window_opt(self.weight_window)
                        .trace_cv(&batch_rays, state)?;
                    accumulate_cv_results(self.scene, eyebox, &res, inv_batch, &mut f_buf, &mut g_buf)?;
                    pilot.push(&f_buf, &g_buf);
                }
                (pilot.finish(), needed)
            }
        };

        let effective_min_batches = match target.stop_metric {
            StopMetric::MapRms => target.min_batches,
            StopMetric::UniformityRelative(_) | StopMetric::UniformityAbsolute(_) => {
                target.min_batches.max(MIN_UNIFORMITY_BATCHES)
            }
        };
        let mut stats = CvStats::new(eyebox, control, beta, source.total_flux);
        let mut traced_rays = pilot_rays;
        let mut batches = 0_usize;
        let mut streak = 0_usize;

        let outcome = loop {
            if batches > 0
                && let Some(limit) = target.max_time
                && started.elapsed() >= limit
            {
                break TargetOutcome::TimeCap;
            }
            if target.batch_rays > target.max_rays - traced_rays {
                break TargetOutcome::RayCap;
            }
            #[allow(clippy::cast_possible_truncation)]
            let idx = batches as u64;
            let src_seed = Rng::stream_seed(self.config.seed, idx);
            let trace_seed = Rng::stream_seed(self.config.seed ^ TRACE_SEED_DOMAIN, idx);
            let batch_rays = source.sample_batch_with_energy(target.batch_rays, src_seed, source.total_flux)?;
            config.seed = trace_seed;
            let res = Tracer::new(self.scene, &config)
                .with_weight_window_opt(self.weight_window)
                .trace_cv(&batch_rays, state)?;
            accumulate_cv_results(self.scene, eyebox, &res, inv_batch, &mut f_buf, &mut g_buf)?;
            stats.push(&f_buf, &g_buf)?;
            batches += 1;
            traced_rays += target.batch_rays;

            let err_val = stats.stop_error(target.stop_metric);
            if check_stop(err_val, batches, effective_min_batches, target, &mut streak) {
                break TargetOutcome::Met;
            }
        };

        Ok(stats.finish(
            traced_rays,
            pilot_rays,
            batches,
            outcome,
            started.elapsed().as_secs_f64(),
        ))
    }

    /// Second-tier common-random-numbers (CRN) control-variate loop for pairs
    /// whose paths cannot be shared (for example a curved plate against its
    /// planar idealization).
    ///
    /// Both `self.scene` (target, scalar when `state` is `None` or polarized
    /// when `state` is `Some`) and `control_scene` (scalar) are traced on the
    /// **exact same** [`StochasticSource`] points and with the **exact same**
    /// per-ray roulette seeds. Returns the corrected map, K3 jackknife
    /// uniformity errors, per-cell Pearson correlation, and variance ratio
    /// against plain tracing at equal ray count.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `target`, `control`, or `coeff` is
    /// invalid, or `batch_rays` is not a power of two for Sobol;
    /// [`Error::ShapeMismatch`] if `eyebox`, `control_eyebox`, and `control`
    /// do not share the same bin grid; plus any tracing error.
    #[allow(clippy::too_many_arguments)]
    pub fn trace_to_target_sampled_crn(
        &self,
        source: &StochasticSource,
        eyebox: &Eyebox,
        target: &TargetError,
        control_scene: &Scene,
        control_eyebox: &Eyebox,
        control: &ControlMap,
        state: Option<&JonesVector>,
        coeff: CvCoefficient,
    ) -> Result<CvTrace> {
        self.refuse_gain()?;
        target.validate()?;
        control.validate_against(control_eyebox)?;
        check_single_slot(eyebox)?;
        if eyebox.bins_x != control_eyebox.bins_x || eyebox.bins_y != control_eyebox.bins_y {
            return Err(Error::ShapeMismatch(format!(
                "target eyebox ({}x{}) and control eyebox ({}x{}) must match",
                eyebox.bins_x, eyebox.bins_y, control_eyebox.bins_x, control_eyebox.bins_y
            )));
        }
        coeff.validate()?;
        if source.sequence == taffeta_core::sampling::Sequence::Sobol && !target.batch_rays.is_power_of_two() {
            return Err(Error::InvalidParameter(format!(
                "sampled Sobol CRN trace requires power-of-two batch_rays, got {} (use TargetError::sampled)",
                target.batch_rays
            )));
        }

        let started = Instant::now();
        let n_bins = eyebox.bins().len();
        let mut f_buf = vec![0.0_f64; n_bins];
        let mut g_buf = vec![0.0_f64; n_bins];
        let mut target_acc = if state.is_some() {
            eyebox.clone().with_stokes()
        } else {
            eyebox.clone()
        };
        let mut control_acc = control_eyebox.clone();
        #[allow(clippy::cast_precision_loss)]
        let inv_batch = 1.0 / target.batch_rays as f64;
        let mut target_cfg = self.config.clone();
        let mut control_cfg = self.config.clone();
        if self.config.eyebox.is_some() {
            control_cfg.eyebox = Some(control_eyebox.detector);
        }

        let trace_crn_batch = |src_seed: u64,
                               trace_seed: u64,
                               t_cfg: &mut TraceConfig,
                               c_cfg: &mut TraceConfig,
                               t_acc: &mut Eyebox,
                               c_acc: &mut Eyebox,
                               f_out: &mut [f64],
                               g_out: &mut [f64]|
         -> Result<()> {
            let batch_rays = source.sample_batch_with_energy(target.batch_rays, src_seed, source.total_flux)?;
            t_cfg.seed = trace_seed;
            c_cfg.seed = trace_seed;
            t_acc.clear();
            c_acc.clear();

            if let Some(st) = state {
                for res in Tracer::new(self.scene, t_cfg).trace_polarized(&batch_rays, st)? {
                    t_acc.accumulate(self.scene, &res.trace, 0, 0)?;
                }
                if let Some(stokes) = t_acc.stokes_bins() {
                    for (dst, s) in f_out.iter_mut().zip(stokes) {
                        *dst = s.s0 * inv_batch;
                    }
                }
            } else {
                for res in Tracer::new(self.scene, t_cfg).trace(&batch_rays)? {
                    t_acc.accumulate(self.scene, &res, 0, 0)?;
                }
                for (dst, &val) in f_out.iter_mut().zip(t_acc.bins()) {
                    *dst = val * inv_batch;
                }
            }

            for res in Tracer::new(control_scene, c_cfg).trace(&batch_rays)? {
                c_acc.accumulate(control_scene, &res, 0, 0)?;
            }
            for (dst, &val) in g_out.iter_mut().zip(c_acc.bins()) {
                *dst = val * inv_batch;
            }
            Ok(())
        };

        let (beta, pilot_rays) = match coeff {
            CvCoefficient::Unit => (vec![1.0_f64; n_bins], 0_usize),
            CvCoefficient::Fixed(b) => (vec![b; n_bins], 0_usize),
            CvCoefficient::PilotOptimal { pilot_batches } => {
                let needed = pilot_batches.saturating_mul(target.batch_rays);
                if needed + target.batch_rays > target.max_rays {
                    return Err(Error::InvalidParameter(format!(
                        "pilot_batches ({pilot_batches}) * batch_rays ({}) leaves no budget under max_rays ({})",
                        target.batch_rays, target.max_rays
                    )));
                }
                let mut pilot = PilotBeta::new(n_bins);
                for pb in 0..pilot_batches {
                    #[allow(clippy::cast_possible_truncation)]
                    let idx = pb as u64;
                    let src_seed = Rng::stream_seed(self.config.seed ^ PILOT_SEED_DOMAIN, idx);
                    let trace_seed = Rng::stream_seed(self.config.seed ^ PILOT_SEED_DOMAIN ^ TRACE_SEED_DOMAIN, idx);
                    trace_crn_batch(
                        src_seed,
                        trace_seed,
                        &mut target_cfg,
                        &mut control_cfg,
                        &mut target_acc,
                        &mut control_acc,
                        &mut f_buf,
                        &mut g_buf,
                    )?;
                    pilot.push(&f_buf, &g_buf);
                }
                (pilot.finish(), needed)
            }
        };

        let effective_min_batches = match target.stop_metric {
            StopMetric::MapRms => target.min_batches,
            StopMetric::UniformityRelative(_) | StopMetric::UniformityAbsolute(_) => {
                target.min_batches.max(MIN_UNIFORMITY_BATCHES)
            }
        };
        let mut stats = CvStats::new(eyebox, control, beta, source.total_flux);
        let mut traced_rays = pilot_rays;
        let mut batches = 0_usize;
        let mut streak = 0_usize;

        let outcome = loop {
            if batches > 0
                && let Some(limit) = target.max_time
                && started.elapsed() >= limit
            {
                break TargetOutcome::TimeCap;
            }
            if target.batch_rays > target.max_rays - traced_rays {
                break TargetOutcome::RayCap;
            }
            #[allow(clippy::cast_possible_truncation)]
            let idx = batches as u64;
            let src_seed = Rng::stream_seed(self.config.seed, idx);
            let trace_seed = Rng::stream_seed(self.config.seed ^ TRACE_SEED_DOMAIN, idx);
            trace_crn_batch(
                src_seed,
                trace_seed,
                &mut target_cfg,
                &mut control_cfg,
                &mut target_acc,
                &mut control_acc,
                &mut f_buf,
                &mut g_buf,
            )?;
            stats.push(&f_buf, &g_buf)?;
            batches += 1;
            traced_rays += target.batch_rays;

            let err_val = stats.stop_error(target.stop_metric);
            if check_stop(err_val, batches, effective_min_batches, target, &mut streak) {
                break TargetOutcome::Met;
            }
        };

        Ok(stats.finish(
            traced_rays,
            pilot_rays,
            batches,
            outcome,
            started.elapsed().as_secs_f64(),
        ))
    }
}
