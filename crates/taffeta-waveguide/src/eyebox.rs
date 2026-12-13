//! Eyebox maps: where the delivered light lands, and how even it is.
//!
//! An eye is a small aperture somewhere in front of the plate, and the two
//! numbers an AR waveguide is judged on are the fraction of the source flux
//! that reaches it (*efficiency*, `Φ_eye / Φ_in`) and how flat that flux is
//! across its area (*uniformity*, `min/max` and the nine-point ratio), per
//! field angle and per wavelength (MANIFEST §5.5). Neither collected source
//! has that: `nonseq/detector.rs` is a flat irradiance grid and Optiland's
//! detectors are sequential.
//!
//! [`Eyebox`] is the accumulator. It takes a detector surface of the
//! [`Scene`] — a plane in a [`Frame`](taffeta_core::Frame), whose local (x, y)
//! *is* the eyebox coordinate — and bins the delivered energy by field,
//! wavelength and (x, y) cell. The map is radiometric because the source
//! weights are ([`SourceGrid`]), and the metrics are ratios of those weights,
//! so the answer does not depend on the flux scale.
//!
//! By default a hit lands in the one cell that contains it. At low ray counts
//! that under-samples the map — a cell either holds a whole ray or nothing —
//! so [`SubBin::CloudInCell`] can spread each hit over the up-to-four cells
//! whose corners surround it, with bilinear weights by its position in its
//! cell. The total weight is unchanged either way; only its distribution is
//! smoother.
//!
//! The algorithm follows the beam-tracing model of
//! *Optimizing the uniformity and efficiency of AR waveguide displays with an
//! open-source beam tracing method*, Opt. Express, doi 10.1364/OE.570463
//! (cited, no code taken), which optimises exactly these two quantities over
//! an eyebox sweep.
//!
//! Cloud-in-cell deposition is the standard particle-mesh assignment of the
//! same name (Birdsall & Fuss, *Plasma Physics via Computer Simulation*,
//! §8-3): linear weight to the nearest two cells per axis, which conserves the
//! deposited quantity exactly and damps the grid noise of a sparse set of
//! hits.

use taffeta_core::Vec3;
use taffeta_core::polarization::Stokes;

use crate::error::{Error, Result, positive};
use crate::scene::Scene;
use crate::source::SourceGrid;
use crate::trace::TraceResult;

/// The fractional positions of the nine points of the ISO/ANSI uniformity
/// ratio, i.e. 10 %, 50 % and 90 % of each axis.
const NINE_POINT: [f64; 3] = [0.1, 0.5, 0.9];

/// The share of a map a bin must carry to be reported by [`MapError`] and
/// [`MapSpread`]: 1 %.
///
/// A bin holding a part in 10^4 of the map is a handful of rare deposits, and an
/// error measured on it measures the handful rather than the map. The threshold
/// is the one the report's §17 tables use, and it is applied to the *reference*
/// of an error and to the *mean* of a spread.
pub const REPORT_THRESHOLD: f64 = 0.01;

/// The error of one eyebox map against another.
///
/// The error of a bin is relative to the reference's own energy, and the rows
/// are reduced over the bins holding at least [`REPORT_THRESHOLD`] of the
/// reference, so a dark corner neither hides nor manufactures an error.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct MapError {
    /// Energy-weighted RMS relative error over the reported bins.
    pub rms: f64,
    /// Worst relative error over the same bins.
    pub worst: f64,
    /// Bins the two were taken over.
    pub bins: usize,
}

impl MapError {
    /// The error of `map` against `reference`, over the bins holding at least
    /// [`REPORT_THRESHOLD`] of the reference's energy.
    ///
    /// The RMS weights each bin's squared relative error by the reference's
    /// energy in it and divides by the reference's total, so it is the
    /// fractional error of the whole map that the reported bins account for.
    #[must_use]
    pub fn of(map: &[f64], reference: &[f64]) -> Self {
        let total: f64 = reference.iter().sum();
        let threshold = REPORT_THRESHOLD * total;
        let mut worst: f64 = 0.0;
        let mut weighted = 0.0;
        let mut bins = 0;
        for (&value, &exact) in map.iter().zip(reference) {
            if total <= 0.0 || exact <= 0.0 || exact < threshold {
                continue;
            }
            let relative = (value - exact).abs() / exact;
            worst = worst.max(relative);
            weighted += exact * relative * relative;
            bins += 1;
        }
        Self {
            rms: if total > 0.0 { (weighted / total).sqrt() } else { 0.0 },
            worst,
            bins,
        }
    }
}

/// The spread of a set of eyebox maps, accumulated batch by batch: their mean,
/// and the estimated standard error of that mean.
///
/// This is what makes an error *knowable*: a roulette map carries no exact
/// answer to compare itself with, so the only honest statement about its error
/// is the one the batches make between themselves. The mean of `B` independent
/// batches has a variance `s²/B` per bin, with `s²` the sample variance over the
/// batches, and the RMS of the per-bin relative errors is the number
/// [`TargetError`](crate::trace::TargetError) can be held to.
///
/// The estimator is Welford's, so a long loop neither stores its batches nor
/// loses precision to a sum of squares.
///
/// Nothing here is a statement about the *bias* of a draw: a spread of zero
/// means every batch agreed, not that they are right. The bias is a property of
/// the sampler, and `tests/facet_array.rs` measures it against a converged
/// deterministic map.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MapSpread {
    /// Batches accumulated.
    batches: usize,
    /// Their mean, bin by bin.
    mean: Vec<f64>,
    /// Their summed squared deviations from the mean, bin by bin.
    m2: Vec<f64>,
}

impl MapSpread {
    /// An accumulator for maps of `bins` bins.
    #[must_use]
    pub fn new(bins: usize) -> Self {
        Self {
            batches: 0,
            mean: vec![0.0; bins],
            m2: vec![0.0; bins],
        }
    }

    /// Folds one more batch in.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if `map` is not as long as the accumulator.
    pub fn push(&mut self, map: &[f64]) -> Result<()> {
        if map.len() != self.mean.len() {
            return Err(Error::ShapeMismatch(format!(
                "a map of {} bins against an accumulator of {}",
                map.len(),
                self.mean.len()
            )));
        }
        self.batches += 1;
        #[allow(clippy::cast_precision_loss)]
        let count = self.batches as f64;
        for (index, slot) in self.mean.iter_mut().enumerate() {
            let delta = map[index] - *slot;
            *slot += delta / count;
            self.m2[index] += delta * (map[index] - *slot);
        }
        Ok(())
    }

    /// Batches folded in.
    #[must_use]
    pub fn batches(&self) -> usize {
        self.batches
    }

    /// The mean map.
    #[must_use]
    pub fn mean(&self) -> &[f64] {
        &self.mean
    }

    /// The estimated standard error of the mean, per bin.
    ///
    /// Zero for every bin until two batches have been folded in: one batch has
    /// no spread to estimate, which is why
    /// [`TargetError::min_batches`](crate::trace::TargetError::min_batches) has a
    /// floor.
    #[must_use]
    pub fn standard_error(&self) -> Vec<f64> {
        (0..self.mean.len()).map(|index| self.error_at(index)).collect()
    }

    /// The estimated standard error of the mean relative to the bin's own mean,
    /// per bin; zero where the bin's mean is not positive.
    #[must_use]
    pub fn relative(&self) -> Vec<f64> {
        self.mean
            .iter()
            .enumerate()
            .map(
                |(index, mean)| {
                    if *mean > 0.0 { self.error_at(index) / mean } else { 0.0 }
                },
            )
            .collect()
    }

    /// Bins holding at least [`REPORT_THRESHOLD`] of the mean map, i.e. the ones
    /// [`MapSpread::rms`] is taken over.
    #[must_use]
    pub fn reported_bins(&self) -> usize {
        let total: f64 = self.mean.iter().sum();
        if total <= 0.0 {
            return 0;
        }
        let threshold = REPORT_THRESHOLD * total;
        self.mean
            .iter()
            .filter(|mean| **mean > 0.0 && **mean >= threshold)
            .count()
    }

    /// The estimated relative RMS error of the mean map, over the bins holding
    /// at least [`REPORT_THRESHOLD`] of it.
    ///
    /// [`f64::INFINITY`] when the estimate cannot be made — fewer than two
    /// batches, an empty map, or a map so flat that no bin holds 1 % of it
    /// (more than a hundred bins is enough) — so a caller comparing it with a
    /// target never reads "no information" as "met".
    #[must_use]
    pub fn rms(&self) -> f64 {
        if self.batches < 2 {
            return f64::INFINITY;
        }
        let total: f64 = self.mean.iter().sum();
        if total <= 0.0 {
            return f64::INFINITY;
        }
        let threshold = REPORT_THRESHOLD * total;
        let mut weighted = 0.0;
        let mut bins = 0;
        for (index, mean) in self.mean.iter().enumerate() {
            if *mean <= 0.0 || *mean < threshold {
                continue;
            }
            let relative = self.error_at(index) / mean;
            weighted += mean * relative * relative;
            bins += 1;
        }
        if bins == 0 {
            f64::INFINITY
        } else {
            (weighted / total).sqrt()
        }
    }

    /// The standard error of one bin, `sqrt(m2 / (B (B − 1)))`.
    fn error_at(&self, index: usize) -> f64 {
        if self.batches < 2 {
            return 0.0;
        }
        #[allow(clippy::cast_precision_loss)]
        let count = self.batches as f64;
        (self.m2.get(index).copied().unwrap_or(0.0) / (count * (count - 1.0))).sqrt()
    }
}

/// How a detector hit is deposited into the eyebox map.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SubBin {
    /// The hit lands in the one cell that contains it. Exact for a dense map,
    /// and the default, so existing maps do not move.
    #[default]
    Nearest,
    /// The hit is spread over the cells whose corners surround it, with
    /// bilinear weights by its position within its cell (cloud-in-cell). A hit
    /// at a cell centre lands in one cell; a hit on a cell corner splits four
    /// ways. The total weight is conserved, and a sparse uniform source comes
    /// out flatter.
    CloudInCell,
}

/// A flatness figure of merit over an eyebox map.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Uniformity {
    /// Smallest occupied bin.
    pub min: f64,
    /// Largest bin.
    pub max: f64,
    /// `min / max`, i.e. 1.0 for a perfectly flat map; 0 when empty.
    pub min_over_max: f64,
    /// `min / max` over the nine points at 10 %, 50 % and 90 % of each axis.
    pub nine_point: f64,
    /// Coefficient of variation (`std / mean`) over the occupied bins; 0 when
    /// empty or perfectly flat.
    pub cv: f64,
    /// Bins holding any energy.
    pub occupied: usize,
    /// Total bins in the map.
    pub bins: usize,
}

impl Uniformity {
    /// Computes the metrics of one map, laid out row-major with `bins_y` rows.
    ///
    /// `min` and `max` are taken over the *occupied* bins — a completely dark
    /// corner is not a brightness variation but a different failure, and
    /// [`Uniformity::occupied`] against [`Uniformity::bins`] reports it. The
    /// nine-point ratio does count a dark sample as zero, so a comb of lit
    /// teeth among dark gaps fails it.
    #[must_use]
    pub fn of(map: &[f64], bins_x: usize, bins_y: usize) -> Self {
        let occupied = map.iter().filter(|v| **v > 0.0).count();
        let max = map.iter().copied().fold(0.0_f64, f64::max);
        let min = map.iter().filter(|v| **v > 0.0).fold(f64::INFINITY, |a, b| a.min(*b));
        let min = if occupied == 0 { 0.0 } else { min };
        let min_over_max = if max > 0.0 { min / max } else { 0.0 };
        let mut nine = Vec::with_capacity(9);
        for fy in NINE_POINT {
            for fx in NINE_POINT {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let ix = ((fx * (bins_x.saturating_sub(1)) as f64).round() as usize).min(bins_x.saturating_sub(1));
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let iy = ((fy * (bins_y.saturating_sub(1)) as f64).round() as usize).min(bins_y.saturating_sub(1));
                nine.push(map.get(iy * bins_x + ix).copied().unwrap_or(0.0));
            }
        }
        let nine_max = nine.iter().copied().fold(0.0_f64, f64::max);
        let nine_min = nine.iter().copied().fold(f64::INFINITY, f64::min);
        let nine_point = if nine_max > 0.0 { nine_min / nine_max } else { 0.0 };
        let cv = if occupied > 0 {
            #[allow(clippy::cast_precision_loss)]
            let n = occupied as f64;
            let mean = map.iter().filter(|v| **v > 0.0).sum::<f64>() / n;
            if mean > 0.0 {
                let var = map
                    .iter()
                    .filter(|v| **v > 0.0)
                    .map(|v| (v - mean).powi(2))
                    .sum::<f64>()
                    / n;
                var.sqrt() / mean
            } else {
                0.0
            }
        } else {
            0.0
        };
        Self {
            min,
            max,
            min_over_max,
            nine_point,
            cv,
            occupied,
            bins: map.len(),
        }
    }
}

/// Which uniformity metric a stopping rule or error-bar query selects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UniformityMetric {
    /// `min / max` over occupied bins.
    MinOverMax,
    /// `min / max` over the nine ISO/ANSI sample points.
    NinePoint,
    /// Coefficient of variation (`std / mean`) over occupied bins.
    Cv,
}

/// Minimum number of independent batches recommended for jackknife uniformity
/// error bars and enforced by [`crate::Tracer::trace_to_target_sampled`] when
/// stopping on a [`UniformityMetric`].
pub const MIN_UNIFORMITY_BATCHES: usize = 8;

/// Pooled-map [`Uniformity`] together with leave-one-batch-out jackknife
/// standard errors over independent batches.
///
/// The figures in [`Self::value`] are computed on the **pooled (mean) map**
/// rather than averaged across noisy per-batch uniformity values, avoiding the
/// finite-sample Jensen bias of `min / max` and `std / mean`. Standard errors
/// come from the leave-one-batch-out jackknife ([`UniformitySpread`]): unlike
/// the delta method, the jackknife handles arbitrary bin-to-bin correlations
/// without requiring a full bin covariance matrix, and avoids the negative
/// per-batch bias of `min / max`.
///
/// # Method limits for `min / max` and `nine_point`
///
/// `min / max` and `nine_point` are extreme (order-statistic) functionals. The
/// delete-one jackknife is asymptotically exact for smooth statistics like `cv`
/// and remains well-calibrated for `min / max` when the minimum and maximum
/// bins are separated from their neighbours, but can lose accuracy or become
/// noisy when very few batches are used (`B < 8`) or when two bins are nearly
/// tied at the extreme so the argmin/argmax switches across leave-one-out
/// subsamples. Use at least [`MIN_UNIFORMITY_BATCHES`] (`8`) independent
/// batches before relying on uniformity error bars or stopping on a uniformity
/// target.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UniformityEstimate {
    /// Uniformity computed on the pooled mean map across all batches.
    pub value: Uniformity,
    /// Jackknife standard error of `value.min_over_max` (`0.0` until 2 batches).
    pub min_over_max_se: f64,
    /// Jackknife standard error of `value.nine_point` (`0.0` until 2 batches).
    pub nine_point_se: f64,
    /// Jackknife standard error of `value.cv` (`0.0` until 2 batches).
    pub cv_se: f64,
    /// Number of independent batches folded into this estimate.
    pub batches: usize,
}

impl UniformityEstimate {
    /// Pooled-map value of `metric`.
    #[must_use]
    pub fn metric_value(&self, metric: UniformityMetric) -> f64 {
        match metric {
            UniformityMetric::MinOverMax => self.value.min_over_max,
            UniformityMetric::NinePoint => self.value.nine_point,
            UniformityMetric::Cv => self.value.cv,
        }
    }

    /// Jackknife absolute standard error of `metric`, or [`f64::INFINITY`]
    /// when fewer than two batches have been folded in.
    #[must_use]
    pub fn absolute_se(&self, metric: UniformityMetric) -> f64 {
        if self.batches < 2 {
            return f64::INFINITY;
        }
        match metric {
            UniformityMetric::MinOverMax => self.min_over_max_se,
            UniformityMetric::NinePoint => self.nine_point_se,
            UniformityMetric::Cv => self.cv_se,
        }
    }

    /// Jackknife relative standard error `SE(metric) / |metric|`, or
    /// [`f64::INFINITY`] when fewer than two batches are in or the pooled
    /// metric is not positive.
    #[must_use]
    pub fn relative_se(&self, metric: UniformityMetric) -> f64 {
        let se = self.absolute_se(metric);
        let val = self.metric_value(metric).abs();
        if !se.is_finite() || val <= 0.0 {
            f64::INFINITY
        } else {
            se / val
        }
    }
}

/// Accumulator of independent eyebox batch maps producing pooled-map
/// [`UniformityEstimate`] with leave-one-batch-out jackknife standard errors
/// and per-batch [`Uniformity`] history.
///
/// For `B >= 2` independent batch maps `M_0, ..., M_{B-1}` with sum `S = Σ M_b`,
/// each leave-one-out mean map is `M̄_{(-b)} = (S - M_b) / (B - 1)`. Evaluating
/// `θ_{(-b)} = θ(M̄_{(-b)})` yields the jackknife standard error
///
/// ```text
/// SE_jack(θ) = sqrt(((B - 1) / B) * Σ_b (θ_{(-b)} - θ̄_J)^2).
/// ```
///
/// This directly estimates the standard error of the pooled-map estimator
/// `θ(M̄)` for nonlinear and non-smooth metrics (`min/max`, `nine_point`, `cv`).
#[derive(Debug, Clone, PartialEq)]
pub struct UniformitySpread {
    bins_x: usize,
    bins_y: usize,
    sum: Vec<f64>,
    batches: Vec<Vec<f64>>,
    per_batch: Vec<Uniformity>,
}

impl UniformitySpread {
    /// Creates an accumulator for `bins_x × bins_y` eyebox maps.
    #[must_use]
    pub fn new(bins_x: usize, bins_y: usize) -> Self {
        Self {
            bins_x,
            bins_y,
            sum: vec![0.0; bins_x * bins_y],
            batches: Vec::new(),
            per_batch: Vec::new(),
        }
    }

    /// Folds one independent batch map in and returns that batch's own
    /// [`Uniformity`].
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if `map.len() != bins_x * bins_y`.
    pub fn push(&mut self, map: &[f64]) -> Result<Uniformity> {
        if map.len() != self.sum.len() {
            return Err(Error::ShapeMismatch(format!(
                "uniformity batch map has {} bins, expected {}",
                map.len(),
                self.sum.len()
            )));
        }
        for (slot, &val) in self.sum.iter_mut().zip(map) {
            *slot += val;
        }
        let u = Uniformity::of(map, self.bins_x, self.bins_y);
        self.batches.push(map.to_vec());
        self.per_batch.push(u);
        Ok(u)
    }

    /// Number of batches folded in.
    #[must_use]
    pub fn batches(&self) -> usize {
        self.batches.len()
    }

    /// Per-batch uniformity figures in push order.
    #[must_use]
    pub fn per_batch(&self) -> &[Uniformity] {
        &self.per_batch
    }

    /// Computes the pooled-map [`Uniformity`] and its leave-one-batch-out
    /// jackknife standard errors.
    #[must_use]
    pub fn estimate(&self) -> UniformityEstimate {
        let b = self.batches.len();
        if b == 0 {
            return UniformityEstimate {
                value: Uniformity::of(&self.sum, self.bins_x, self.bins_y),
                min_over_max_se: 0.0,
                nine_point_se: 0.0,
                cv_se: 0.0,
                batches: 0,
            };
        }
        #[allow(clippy::cast_precision_loss)]
        let inv_b = 1.0 / b as f64;
        let pooled: Vec<f64> = self.sum.iter().map(|&s| s * inv_b).collect();
        let value = Uniformity::of(&pooled, self.bins_x, self.bins_y);
        if b < 2 {
            return UniformityEstimate {
                value,
                min_over_max_se: 0.0,
                nine_point_se: 0.0,
                cv_se: 0.0,
                batches: b,
            };
        }

        #[allow(clippy::cast_precision_loss)]
        let inv_bm1 = 1.0 / (b - 1) as f64;
        let mut loo_map = vec![0.0; self.sum.len()];
        let mut mm_loo = Vec::with_capacity(b);
        let mut np_loo = Vec::with_capacity(b);
        let mut cv_loo = Vec::with_capacity(b);

        for batch in &self.batches {
            for ((slot, &s), &v) in loo_map.iter_mut().zip(&self.sum).zip(batch) {
                *slot = (s - v) * inv_bm1;
            }
            let u = Uniformity::of(&loo_map, self.bins_x, self.bins_y);
            mm_loo.push(u.min_over_max);
            np_loo.push(u.nine_point);
            cv_loo.push(u.cv);
        }

        UniformityEstimate {
            value,
            min_over_max_se: jackknife_se(&mm_loo),
            nine_point_se: jackknife_se(&np_loo),
            cv_se: jackknife_se(&cv_loo),
            batches: b,
        }
    }
}

/// Leave-one-out jackknife standard error `sqrt(((B - 1) / B) * Σ (x_i - mean)^2)`.
fn jackknife_se(loo: &[f64]) -> f64 {
    let b = loo.len();
    if b < 2 {
        return 0.0;
    }
    #[allow(clippy::cast_precision_loss)]
    let bf = b as f64;
    let mean = loo.iter().sum::<f64>() / bf;
    let ss: f64 = loo.iter().map(|&x| (x - mean).powi(2)).sum();
    (((bf - 1.0) / bf) * ss).sqrt()
}

/// Delivered energy binned by field, wavelength and eyebox position.
#[derive(Debug, Clone)]
pub struct Eyebox {
    /// Surface id of the detector plane in the scene.
    pub detector: usize,
    /// Cells along the detector's local x.
    pub bins_x: usize,
    /// Cells along the detector's local y.
    pub bins_y: usize,
    /// Eyebox extent along local x, mm.
    pub extent_x_mm: (f64, f64),
    /// Eyebox extent along local y, mm.
    pub extent_y_mm: (f64, f64),
    /// Field samples.
    pub n_fields: usize,
    /// Wavelength samples.
    pub n_wavelengths: usize,
    /// How a hit is deposited into a map.
    pub sub_bin: SubBin,
    /// Whether the accumulator carries Stokes parameters; see
    /// [`Eyebox::with_stokes`].
    pub polarized: bool,
    /// `[field][λ][iy·bins_x + ix]` energies.
    bins: Vec<f64>,
    /// `[field][λ]` energy delivered to the detector, inside the extent or not.
    delivered: Vec<f64>,
    /// `[field][λ]` energy launched.
    launched: Vec<f64>,
    /// `[field][λ][iy·bins_x + ix]` Stokes vectors, when [`Eyebox::polarized`].
    stokes: Option<Vec<Stokes>>,
    /// Energy delivered outside the extent.
    outside: f64,
}

impl Eyebox {
    /// An accumulator for a detector surface and a rectangular eyebox.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a bin count is zero or an extent is
    /// empty or not finite.
    pub fn new(
        detector: usize,
        bins_x: usize,
        bins_y: usize,
        extent_x_mm: (f64, f64),
        extent_y_mm: (f64, f64),
        n_fields: usize,
        n_wavelengths: usize,
    ) -> Result<Self> {
        if bins_x == 0 || bins_y == 0 {
            return Err(Error::InvalidParameter("eyebox needs at least one bin per axis".into()));
        }
        if n_fields == 0 || n_wavelengths == 0 {
            return Err(Error::InvalidParameter(
                "eyebox needs at least one field and wavelength".into(),
            ));
        }
        positive(extent_x_mm.1 - extent_x_mm.0, "eyebox x extent")?;
        positive(extent_y_mm.1 - extent_y_mm.0, "eyebox y extent")?;
        if !(extent_x_mm.0.is_finite()
            && extent_y_mm.0.is_finite()
            && extent_x_mm.1.is_finite()
            && extent_y_mm.1.is_finite())
        {
            return Err(Error::InvalidParameter("eyebox extent must be finite".into()));
        }
        let cells = n_fields * n_wavelengths;
        Ok(Self {
            detector,
            bins_x,
            bins_y,
            extent_x_mm,
            extent_y_mm,
            n_fields,
            n_wavelengths,
            sub_bin: SubBin::default(),
            polarized: false,
            bins: vec![0.0; cells * bins_x * bins_y],
            delivered: vec![0.0; cells],
            launched: vec![0.0; cells],
            stokes: None,
            outside: 0.0,
        })
    }

    /// Chooses how a hit is deposited into a map; [`SubBin::Nearest`] is the
    /// default.
    #[must_use]
    pub fn with_sub_bin(mut self, sub_bin: SubBin) -> Self {
        self.sub_bin = sub_bin;
        self
    }

    /// Spreads each hit over the neighbouring cells by its position within its
    /// cell; the short form of [`Eyebox::with_sub_bin`] with
    /// [`SubBin::CloudInCell`].
    #[must_use]
    pub fn with_sub_bin_spreading(self) -> Self {
        self.with_sub_bin(SubBin::CloudInCell)
    }

    /// Also accumulates the **Stokes parameters** of the delivered light, cell by
    /// cell.
    ///
    /// A hit is deposited into the Stokes map with exactly the weight the energy
    /// gets — the same one cell, or the same four bilinear weights — so `S₀` of
    /// the sum is the energy map and `S₁, S₂, S₃` say *how* the light that
    /// arrived is polarized, in the `(ŝ, p̂)` pair of the detector hit. A
    /// polarized trace fills [`DetectorHit::stokes`](crate::trace::DetectorHit::stokes);
    /// a scalar one leaves it
    /// `None`, and then nothing is added and the map stays zero.
    #[must_use]
    pub fn with_stokes(mut self) -> Self {
        let cells = self.n_fields * self.n_wavelengths * self.bins_x * self.bins_y;
        self.stokes = Some(vec![Stokes::default(); cells]);
        self.polarized = true;
        self
    }

    /// Clears the accumulated samples while keeping the map definition.
    pub(crate) fn clear(&mut self) {
        self.bins.fill(0.0);
        self.delivered.fill(0.0);
        self.launched.fill(0.0);
        if let Some(stokes) = &mut self.stokes {
            stokes.fill(Stokes::default());
        }
        self.outside = 0.0;
    }

    /// Builds one [`Eyebox`] per eye-pupil position `(cx_mm, cy_mm)` on the
    /// same `detector` surface, each spanning
    /// `[cx - half_width_mm, cx + half_width_mm] × [cy - half_height_mm, cy + half_height_mm]`
    /// with `bins_x × bins_y` cells (for one field and one wavelength slot).
    ///
    /// Intended for use with [`crate::Tracer::trace_sampled_positions`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `positions_mm` is empty, any position is
    /// non-finite, or any extent/bin count is invalid.
    pub fn at_positions(
        detector: usize,
        positions_mm: &[(f64, f64)],
        half_width_mm: f64,
        half_height_mm: f64,
        bins_x: usize,
        bins_y: usize,
    ) -> Result<Vec<Self>> {
        if positions_mm.is_empty() {
            return Err(Error::InvalidParameter(
                "at least one eye-pupil position is required".into(),
            ));
        }
        positive(half_width_mm, "eye-pupil half-width")?;
        positive(half_height_mm, "eye-pupil half-height")?;
        let mut out = Vec::with_capacity(positions_mm.len());
        for &(cx, cy) in positions_mm {
            if !(cx.is_finite() && cy.is_finite()) {
                return Err(Error::InvalidParameter("eye-pupil position must be finite".into()));
            }
            out.push(Self::new(
                detector,
                bins_x,
                bins_y,
                (cx - half_width_mm, cx + half_width_mm),
                (cy - half_height_mm, cy + half_height_mm),
                1,
                1,
            )?);
        }
        Ok(out)
    }

    /// An accumulator for a detector and a source grid, taking the bin counts
    /// and the eye relief from the arguments.
    ///
    /// # Errors
    /// See [`Eyebox::new`].
    pub fn from_source(
        detector: usize,
        grid: &SourceGrid,
        bins_x: usize,
        bins_y: usize,
        half_width_mm: f64,
        half_height_mm: f64,
    ) -> Result<Self> {
        let half_width_mm = positive(half_width_mm, "eyebox half-width")?;
        let half_height_mm = positive(half_height_mm, "eyebox half-height")?;
        Self::new(
            detector,
            bins_x,
            bins_y,
            (-half_width_mm, half_width_mm),
            (-half_height_mm, half_height_mm),
            grid.n_fields(),
            grid.n_wavelengths(),
        )
    }

    /// Index of the flat `[field][λ]` vector.
    fn slot(&self, field: usize, wavelength: usize) -> Option<usize> {
        if field >= self.n_fields || wavelength >= self.n_wavelengths {
            return None;
        }
        Some(field * self.n_wavelengths + wavelength)
    }

    /// The offset of one (field, λ) map in [`Eyebox::bins`].
    fn offset(&self, slot: usize) -> usize {
        slot * self.bins_x * self.bins_y
    }

    /// Bins one trace's delivered energy, using the scene to localise the
    /// detector hits.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector id is not in the scene.
    pub fn accumulate(&mut self, scene: &Scene, result: &TraceResult, field: usize, wavelength: usize) -> Result<()> {
        let Some(slot) = self.slot(field, wavelength) else {
            return Err(Error::InvalidParameter(format!(
                "field {field} or wavelength {wavelength} is outside the eyebox grid"
            )));
        };
        if scene.surface(self.detector).is_none() {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        }
        self.launched[slot] += result.input;
        for hit in &result.detector_hits {
            if hit.surface != self.detector {
                continue;
            }
            self.delivered[slot] += hit.energy;
            let local = scene
                .surface(self.detector)
                .map(|s| s.surface.frame.to_local_point(hit.point));
            let Some(local) = local else {
                self.outside += hit.energy;
                continue;
            };
            match self.sub_bin {
                SubBin::Nearest => match self.bin(&local) {
                    Some((ix, iy)) => {
                        let offset = self.offset(slot);
                        let index = offset + iy * self.bins_x + ix;
                        self.bins[index] += hit.energy;
                        if let (Some(map), Some(stokes)) = (self.stokes.as_mut(), hit.stokes)
                            && let Some(cell) = map.get_mut(index)
                        {
                            cell.add(&stokes);
                        }
                    }
                    None => self.outside += hit.energy,
                },
                SubBin::CloudInCell => self.deposit(slot, &local, hit.energy, hit.stokes),
            }
        }
        Ok(())
    }

    /// Deposits `energy` — and the Stokes vector that came with it — at `local`
    /// cloud-in-cell style, or books it outside when the point is off the eyebox.
    ///
    /// A neighbour that falls off the grid is folded back onto the edge cell it
    /// fell off, so a hit anywhere inside the extent deposits exactly `energy`
    /// (and exactly `stokes`): the assignment conserves weight, it only smooths
    /// it.
    fn deposit(&mut self, slot: usize, local: &Vec3, energy: f64, stokes: Option<Stokes>) {
        let (Some(ux), Some(uy)) = (
            self.fraction_along(local.x, self.extent_x_mm),
            self.fraction_along(local.y, self.extent_y_mm),
        ) else {
            self.outside += energy;
            return;
        };
        let x = axis_weights(ux, self.bins_x);
        let y = axis_weights(uy, self.bins_y);
        let offset = self.offset(slot);
        for (ix, wx) in x {
            for (iy, wy) in y {
                let index = offset + iy * self.bins_x + ix;
                let weight = wx * wy;
                self.bins[index] += energy * weight;
                if let (Some(map), Some(stokes)) = (self.stokes.as_mut(), stokes)
                    && let Some(cell) = map.get_mut(index)
                {
                    let mut part = stokes;
                    part.s0 *= weight;
                    part.s1 *= weight;
                    part.s2 *= weight;
                    part.s3 *= weight;
                    cell.add(&part);
                }
            }
        }
    }

    /// Where a coordinate sits across its extent, `0.0` at the low edge and
    /// `1.0` at the high one, or `None` outside.
    fn fraction_along(&self, value: f64, (low, high): (f64, f64)) -> Option<f64> {
        if value < low || value > high {
            return None;
        }
        Some((value - low) / (high - low))
    }

    /// Bins a whole batch of traces against a source's rays.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if the batch and the ray list differ in
    /// length; see [`Eyebox::accumulate`].
    pub fn accumulate_batch(
        &mut self,
        scene: &Scene,
        rays: &[crate::source::SourceRay],
        results: &[TraceResult],
    ) -> Result<()> {
        if rays.len() != results.len() {
            return Err(Error::ShapeMismatch(format!(
                "{} source rays against {} results",
                rays.len(),
                results.len()
            )));
        }
        for (source_ray, result) in rays.iter().zip(results) {
            self.accumulate(scene, result, source_ray.field, source_ray.wavelength)?;
        }
        Ok(())
    }

    /// Whether a local detector hit can contribute energy to this map.
    pub(crate) fn contains(&self, local: &Vec3) -> bool {
        let (x0, x1) = self.extent_x_mm;
        let (y0, y1) = self.extent_y_mm;
        (x0..=x1).contains(&local.x) && (y0..=y1).contains(&local.y)
    }

    /// The (ix, iy) cell of a point in the detector's local frame, or `None`
    /// outside the extent.
    fn bin(&self, local: &Vec3) -> Option<(usize, usize)> {
        let (x0, x1) = self.extent_x_mm;
        let (y0, y1) = self.extent_y_mm;
        if !self.contains(local) {
            return None;
        }
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let ix = (((local.x - x0) / (x1 - x0) * self.bins_x as f64) as usize).min(self.bins_x - 1);
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let iy = (((local.y - y0) / (y1 - y0) * self.bins_y as f64) as usize).min(self.bins_y - 1);
        Some((ix, iy))
    }

    /// The map of one field and wavelength, row-major with [`Eyebox::bins_y`]
    /// rows.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn map(&self, field: usize, wavelength: usize) -> Result<&[f64]> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("map index outside the eyebox grid".into()))?;
        let offset = self.offset(slot);
        let len = self.bins_x * self.bins_y;
        self.bins
            .get(offset..offset + len)
            .ok_or_else(|| Error::InvalidParameter("map slice outside the accumulator".into()))
    }

    /// Every bin of the accumulator, laid out `[slot][iy * bins_x + ix]` with
    /// `slot = field * n_wavelengths + wavelength`.
    ///
    /// The one-map accessors ([`Eyebox::map`], [`Eyebox::stokes_map`]) are what a
    /// study reads; this is what a cross-map estimator
    /// ([`MapSpread`], [`MapError`]) folds over.
    #[must_use]
    pub fn bins(&self) -> &[f64] {
        &self.bins
    }

    /// Every Stokes bin of the accumulator, laid out like [`Eyebox::bins`], or
    /// `None` when it was built without [`Eyebox::with_stokes`].
    #[must_use]
    pub fn stokes_bins(&self) -> Option<&[Stokes]> {
        self.stokes.as_deref()
    }

    /// Total energy delivered to the detector for one field and wavelength,
    /// including hits outside the eyebox extent.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn delivered(&self, field: usize, wavelength: usize) -> Result<f64> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("delivered index outside the eyebox grid".into()))?;
        Ok(self.delivered[slot])
    }

    /// Energy launched for one field and wavelength.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn launched(&self, field: usize, wavelength: usize) -> Result<f64> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("launched index outside the eyebox grid".into()))?;
        Ok(self.launched[slot])
    }

    /// Energy delivered outside the eyebox extent, over the whole run.
    #[must_use]
    pub fn outside(&self) -> f64 {
        self.outside
    }

    /// The Stokes map of one field and wavelength, row-major like
    /// [`Eyebox::map`], or `None` when the accumulator was built without
    /// [`Eyebox::with_stokes`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn stokes_map(&self, field: usize, wavelength: usize) -> Result<Option<&[Stokes]>> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("stokes index outside the eyebox grid".into()))?;
        let Some(map) = self.stokes.as_ref() else {
            return Ok(None);
        };
        let offset = self.offset(slot);
        let len = self.bins_x * self.bins_y;
        match map.get(offset..offset + len) {
            Some(slice) => Ok(Some(slice)),
            None => Err(Error::InvalidParameter("stokes slice outside the accumulator".into())),
        }
    }

    /// The Stokes vector of everything delivered to the eyebox for one field and
    /// wavelength, summed over its cells; `S₀` is the energy in the extent.
    ///
    /// # Errors
    /// See [`Eyebox::stokes_map`].
    pub fn stokes_total(&self, field: usize, wavelength: usize) -> Result<Option<Stokes>> {
        let Some(map) = self.stokes_map(field, wavelength)? else {
            return Ok(None);
        };
        let mut total = Stokes::default();
        for cell in map {
            total.add(cell);
        }
        Ok(Some(total))
    }

    /// The degree of polarization of everything delivered for one field and
    /// wavelength, in `[0, 1]`; `None` when the accumulator has no Stokes map or
    /// delivered nothing.
    ///
    /// # Errors
    /// See [`Eyebox::stokes_map`].
    pub fn polarization_degree(&self, field: usize, wavelength: usize) -> Result<Option<f64>> {
        let Some(total) = self.stokes_total(field, wavelength)? else {
            return Ok(None);
        };
        if total.s0 <= f64::MIN_POSITIVE {
            return Ok(None);
        }
        Ok(Some(total.degree_of_polarization()))
    }

    /// `Φ_eye / Φ_in` for one field and wavelength.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn efficiency(&self, field: usize, wavelength: usize) -> Result<f64> {
        let delivered = self.delivered(field, wavelength)?;
        let launched = self.launched(field, wavelength)?;
        Ok(if launched > 0.0 { delivered / launched } else { 0.0 })
    }

    /// `Φ_eye / Φ_in` over the whole run.
    #[must_use]
    pub fn efficiency_all(&self) -> f64 {
        let delivered: f64 = self.delivered.iter().sum();
        let launched: f64 = self.launched.iter().sum();
        if launched > 0.0 { delivered / launched } else { 0.0 }
    }

    /// Uniformity of one field and wavelength.
    ///
    /// # Errors
    /// See [`Eyebox::map`].
    pub fn uniformity(&self, field: usize, wavelength: usize) -> Result<Uniformity> {
        Ok(Uniformity::of(self.map(field, wavelength)?, self.bins_x, self.bins_y))
    }

    /// Uniformity across `λ` of one field: the min/max of the per-wavelength
    /// efficiencies, which is the colour-uniformity figure a waveguide is
    /// judged on.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the field is outside the grid.
    pub fn wavelength_uniformity(&self, field: usize) -> Result<Uniformity> {
        let mut values = Vec::with_capacity(self.n_wavelengths);
        for wavelength in 0..self.n_wavelengths {
            values.push(self.efficiency(field, wavelength)?);
        }
        let max = values.iter().copied().fold(0.0_f64, f64::max);
        let min = values.iter().copied().fold(f64::INFINITY, f64::min);
        Ok(Uniformity {
            min,
            max,
            min_over_max: if max > 0.0 { min / max } else { 0.0 },
            nine_point: if max > 0.0 { min / max } else { 0.0 },
            cv: {
                let occ = values.iter().filter(|v| **v > 0.0).count();
                if occ > 0 {
                    #[allow(clippy::cast_precision_loss)]
                    let n = occ as f64;
                    let mean = values.iter().filter(|v| **v > 0.0).sum::<f64>() / n;
                    if mean > 0.0 {
                        let var = values
                            .iter()
                            .filter(|v| **v > 0.0)
                            .map(|v| (v - mean).powi(2))
                            .sum::<f64>()
                            / n;
                        var.sqrt() / mean
                    } else {
                        0.0
                    }
                } else {
                    0.0
                }
            },
            occupied: values.iter().filter(|v| **v > 0.0).count(),
            bins: values.len(),
        })
    }

    /// Whether the delivered energy of every field and wavelength plus what
    /// landed outside the extent equals what the traces reported delivered.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn closes(&self, tolerance: f64, reference: f64) -> bool {
        (self.delivered.iter().sum::<f64>() + self.outside - reference).abs() <= tolerance
    }
}

/// The two cells one axis coordinate touches, and their weights.
///
/// `u` is the position across the extent on `[0, 1]` and the bins are
/// cell-centred, so `u = 0.5 / bins` is the centre of cell 0 and `u = 0` is its
/// low corner. The pair sums to exactly one weight; a cell index that falls off
/// the grid — which happens only in the half-cell border where a corner lies
/// inside the first or last cell — is folded back onto the edge cell, so the
/// hit's weight is never lost.
fn axis_weights(u: f64, bins: usize) -> [(usize, f64); 2] {
    let last = bins.saturating_sub(1);
    #[allow(clippy::cast_precision_loss)]
    let continuous = u * bins as f64 - 0.5;
    let base = continuous.floor();
    let fraction = continuous - base;
    #[allow(clippy::cast_possible_truncation)]
    let low = base as i64;
    // The indices are only ever `-1 ..= bins`, so clamping is the whole fold.
    #[allow(clippy::cast_sign_loss)]
    let fold = |index: i64| -> usize { index.clamp(0, last as i64) as usize };
    [(fold(low), 1.0 - fraction), (fold(low + 1), fraction)]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::Absorbing;
    use taffeta_core::material::Constant;
    use taffeta_core::{Aperture, Frame, Material, Ray, Surface};

    use crate::scene::SceneSurface;
    use crate::source::{FieldGrid, PupilGrid};
    use crate::trace::{TraceConfig, Tracer};

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn scene_with_detector() -> Result<(Scene, usize)> {
        let mut scene = Scene::new();
        let detector = scene.push(
            SceneSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                    .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0))?)
                    .with_aperture(Aperture::rectangular(50.0, 50.0)),
                air(),
                air(),
            )
            .detector(),
        );
        Ok((scene, detector))
    }

    /// The trace of one ray launched at a detector point.
    fn land_on(scene: &Scene, x: f64, y: f64) -> Result<TraceResult> {
        let ray = Ray::new(Vec3::new(x, y, 0.0), Vec3::z(), 532.0, 1.0)?;
        Tracer::new(scene, &TraceConfig::deterministic()).trace_one(&ray, 1)
    }

    /// A 4 × 4 eyebox over ±5 mm, i.e. 2.5 mm cells with centres at ±1.25 and
    /// ±3.75 and corners on the multiples of 2.5.
    fn four_by_four(detector: usize, mode: SubBin) -> Result<Eyebox> {
        Ok(Eyebox::new(detector, 4, 4, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?.with_sub_bin(mode))
    }

    #[test]
    fn a_flat_map_has_unit_uniformity() -> Result<()> {
        let uniformity = Uniformity::of(&[1.0; 16], 4, 4);
        assert!((uniformity.min_over_max - 1.0).abs() < 1e-15);
        assert!((uniformity.nine_point - 1.0).abs() < 1e-15);
        assert_eq!(uniformity.occupied, 16);
        assert_eq!(uniformity.bins, 16);
        Ok(())
    }

    #[test]
    fn a_comb_map_is_caught_by_the_nine_point_ratio() {
        let mut map = vec![0.0; 16];
        map[5] = 1.0;
        let uniformity = Uniformity::of(&map, 4, 4);
        // One lit bin of sixteen: brightness over the lit bins is flat, but
        // every nine-point sample is dark.
        assert!((uniformity.min_over_max - 1.0).abs() < 1e-15);
        assert_eq!(uniformity.occupied, 1);
        assert_eq!(uniformity.bins, 16);
        assert!((uniformity.nine_point).abs() < 1e-15);
    }

    #[test]
    fn delivered_energy_lands_in_the_right_cell() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let grid = SourceGrid::new(Vec3::new(3.0, -2.0, 0.0), Vec3::z(), vec![532.0])?
            .with_fields(FieldGrid::axial())?
            .with_pupil(PupilGrid::point())?;
        let rays = grid.rays()?;
        let results = Tracer::new(&scene, &TraceConfig::deterministic())
            .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
        let mut eyebox = Eyebox::new(detector, 5, 5, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        eyebox.accumulate_batch(&scene, &rays, &results)?;
        assert!((eyebox.efficiency(0, 0)? - 1.0).abs() < 1e-12);
        let map = eyebox.map(0, 0)?;
        assert_eq!(map.iter().filter(|v| **v > 0.0).count(), 1);
        // x = 3 mm of a [-5, 5] extent over 5 bins: bin 4; y = -2 mm: bin 1.
        assert!((map[9] - 1.0).abs() < 1e-12);
        assert!((eyebox.outside()).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn hits_outside_the_extent_are_counted_separately() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let grid = SourceGrid::new(Vec3::new(30.0, 0.0, 0.0), Vec3::z(), vec![532.0])?;
        let rays = grid.rays()?;
        let results = Tracer::new(&scene, &TraceConfig::deterministic())
            .trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
        let mut eyebox = Eyebox::new(detector, 4, 4, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        eyebox.accumulate_batch(&scene, &rays, &results)?;
        assert!((eyebox.outside() - 1.0).abs() < 1e-12);
        assert!((eyebox.efficiency(0, 0)? - 1.0).abs() < 1e-12);
        assert!(eyebox.map(0, 0)?.iter().all(|v| *v == 0.0));
        Ok(())
    }

    #[test]
    fn a_spread_of_two_maps_has_the_sample_variance_in_closed_form() -> Result<()> {
        // For two batches the sample variance is (a − b)²/2, so the standard
        // error of their mean is |a − b|/2 — no statistics library needed to know
        // the right answer.
        let mut spread = MapSpread::new(2);
        spread.push(&[1.0, 2.0])?;
        spread.push(&[3.0, 2.0])?;
        let error = spread.standard_error();
        assert!((error[0] - 1.0).abs() < 1e-15, "{error:?}");
        assert!(error[1].abs() < 1e-15, "{error:?}");
        assert!((spread.mean()[0] - 2.0).abs() < 1e-15);
        assert_eq!(spread.batches(), 2);
        // Both bins hold half of the mean map, so both are reported: bin 0 is out
        // by half its own value and bin 1 is exact.
        assert_eq!(spread.reported_bins(), 2);
        let expected = (0.5 * 0.25_f64).sqrt();
        assert!((spread.rms() - expected).abs() < 1e-15, "{}", spread.rms());
        // One batch has no spread, and says so rather than reporting zero error.
        let mut single = MapSpread::new(1);
        single.push(&[1.0])?;
        assert!(single.rms().is_infinite());
        assert_eq!(single.standard_error(), vec![0.0]);
        assert!(single.push(&[1.0, 2.0]).is_err(), "the width is not negotiable");
        Ok(())
    }

    #[test]
    fn a_map_error_is_relative_to_the_reference_and_reported_where_the_light_is() {
        // Bin 0 is out by 10 %, bin 1 exactly; both hold light, so the RMS weights
        // the first by its own energy.
        let error = MapError::of(&[1.1, 2.0], &[1.0, 2.0]);
        assert_eq!(error.bins, 2);
        assert!((error.worst - 0.1).abs() < 1e-15);
        assert!((error.rms - (0.01 / 3.0_f64).sqrt()).abs() < 1e-15, "{}", error.rms);
        // A bin holding a part in 10^4 of the map is not reported at all, however
        // wrong it is.
        let dark = MapError::of(&[1.0, 5.0], &[1.0, 1e-4]);
        assert_eq!(dark.bins, 1);
        assert!(dark.worst.abs() < 1e-15);
    }

    #[test]
    fn spreading_is_off_unless_asked_for() -> Result<()> {
        let (_, detector) = scene_with_detector()?;
        let eyebox = Eyebox::new(detector, 4, 4, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        assert_eq!(eyebox.sub_bin, SubBin::Nearest);
        assert_eq!(eyebox.with_sub_bin_spreading().sub_bin, SubBin::CloudInCell);
        Ok(())
    }

    #[test]
    fn a_hit_at_a_bin_centre_stays_in_one_bin() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        // Cell (2, 1) of 2.5 mm cells over ±5 mm has its centre at
        // (1.25, −1.25).
        let traced = land_on(&scene, 1.25, -1.25)?;
        let mut eyebox = four_by_four(detector, SubBin::CloudInCell)?;
        eyebox.accumulate(&scene, &traced, 0, 0)?;
        let map = eyebox.map(0, 0)?;
        assert_eq!(map.iter().filter(|v| **v > 0.0).count(), 1, "{map:?}");
        assert!((map[4 + 2] - 1.0).abs() < 1e-15, "{map:?}");
        Ok(())
    }

    #[test]
    fn a_hit_on_a_bin_corner_splits_four_ways() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        // The origin is the corner of the four central cells.
        let traced = land_on(&scene, 0.0, 0.0)?;
        let mut eyebox = four_by_four(detector, SubBin::CloudInCell)?;
        eyebox.accumulate(&scene, &traced, 0, 0)?;
        let map = eyebox.map(0, 0)?;
        for (ix, iy) in [(1, 1), (2, 1), (1, 2), (2, 2)] {
            assert!((map[iy * 4 + ix] - 0.25).abs() < 1e-15, "cell ({ix}, {iy}): {map:?}");
        }
        assert_eq!(map.iter().filter(|v| **v > 0.0).count(), 4, "{map:?}");
        Ok(())
    }

    #[test]
    fn spreading_conserves_the_weight_and_touches_more_cells() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let traced = land_on(&scene, 0.6, 0.3)?;
        let mut nearest = four_by_four(detector, SubBin::Nearest)?;
        let mut spread = four_by_four(detector, SubBin::CloudInCell)?;
        nearest.accumulate(&scene, &traced, 0, 0)?;
        spread.accumulate(&scene, &traced, 0, 0)?;

        let total = |eyebox: &Eyebox| -> f64 { eyebox.map(0, 0).map(|m| m.iter().sum()).unwrap_or(f64::NAN) };
        assert!((total(&nearest) - 1.0).abs() < 1e-15, "nearest {}", total(&nearest));
        assert!((total(&spread) - 1.0).abs() < 1e-15, "spread {}", total(&spread));
        // The same energy, deposited over four cells instead of one.
        assert_eq!(nearest.map(0, 0)?.iter().filter(|v| **v > 0.0).count(), 1);
        assert_eq!(spread.map(0, 0)?.iter().filter(|v| **v > 0.0).count(), 4);
        assert!((spread.delivered(0, 0)? - 1.0).abs() < 1e-15);
        assert!(spread.outside().abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_hit_in_the_border_half_cell_keeps_all_its_weight() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        // The low corner of the eyebox: the outer cell's neighbour is off the
        // grid, so that share has to be folded back rather than dropped.
        let traced = land_on(&scene, -5.0, -5.0)?;
        let mut eyebox = four_by_four(detector, SubBin::CloudInCell)?;
        eyebox.accumulate(&scene, &traced, 0, 0)?;
        let map = eyebox.map(0, 0)?;
        let total: f64 = map.iter().sum();
        assert!((total - 1.0).abs() < 1e-15, "{map:?}");
        assert!(eyebox.outside().abs() < 1e-15, "inside the extent is not outside");
        Ok(())
    }
}
