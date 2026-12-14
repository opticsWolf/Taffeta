//! Adaptive Gaussian kernel density estimation (KDE) and progressive radius
//! shrink for scattered point-cloud irradiance reconstruction.
//!
//! Designed for traced hit lists that carry neither source-plane topology
//! ([`TubeMesh`]) nor per-ray differentials ([`super::DifferentialHit`]): scattered
//! point clouds, imported hit lists, or any [`Estimator`] input.
//!
//! # Adaptive bandwidth rules
//!
//! A single global Silverman bandwidth over-smooths sharp peaks (for a 2-D
//! Gaussian beam, Opossum's fixed Silverman bandwidth sits 33 / 17 / 7 % low at
//! $10^2 / 10^3 / 10^4$ hits). [`AdaptiveKde`] supports three bandwidth rules:
//!
//! - [`BandwidthRule::Knn`] (default): builds a 2-D k-d tree
//!   (`kiddo::ImmutableKdTree<f64, u32, 2, 32>`) over the in-grid hits,
//!   computes each hit's RMS distance `d_rms(x_i)` over its `k` nearest
//!   neighbours, and modulates the 2-D Silverman base scale `h_0` by the
//!   damped local factor `(d_rms(x_i) / d_geom)^0.5` (clamped to `[0.25, 4.0]`).
//!   Using the RMS over all `k` neighbours lowers variance at zero extra tree
//!   cost, and the square-root damping suppresses the positive-feedback
//!   micro-clustering amplification of raw `d_k` while preserving local peak
//!   adaptivity and the MISE-optimal `N^(-1/6)` rate.
//! - [`BandwidthRule::Abramson`]: two-stage Silverman–Abramson adaptive KDE
//!   (Abramson 1982; Silverman 1986 §5.3.1). Deposits hits onto a pilot grid,
//!   convolves with a separable global-bandwidth Gaussian pilot `h_0`, computes
//!   the energy-weighted geometric mean `g`, and sets
//!   `h_i = h_0 * (g / f_pilot(x_i))^sensitivity` (default `sensitivity = 0.5`).
//!   Runs in `O(N + G)` time and adapts to **energy density** even when hits
//!   carry unequal weights.
//! - [`BandwidthRule::FixedSilverman`]: non-adaptive global Silverman baseline
//!   for direct comparison.
//!
//! # Progressive radius shrink
//!
//! [`ProgressiveKde`] implements the probabilistic progressive photon-mapping
//! formulation of Knaus & Zwicker (2011, *Progressive Photon Mapping: A
//! Probabilistic Approach*, ACM TOG 30(3)), building on the radius-shrink
//! schedule of Hachisuka et al. (2008, ACM TOG 27(5)): each independent pass
//! $p \ge 1$ evaluates a fresh adaptive KDE with bandwidths scaled by $s_p$,
//! where $s_1 = 1$ and $s_{p+1}^2 = s_p^2 (p + \alpha) / (p + 1)$ (default
//! $\alpha = 0.7$), and averages the per-pass maps. After $P$ passes, the peak
//! bias decays as $\text{bias}_1 \cdot \frac{1}{P}\sum_{p=1}^P s_p^2 = O(P^{\alpha - 1})$
//! and variance decays as $O(P^{-\alpha})$, using $O(G)$ memory.
//!
//! # Boundary handling and energy conservation
//!
//! Hits outside the detector [`MapGrid`] are booked directly into
//! [`EnergyReport::outside_energy`]. For hits inside the grid, the separable
//! 1-D Gaussian kernels are handled at the four grid boundaries by either:
//!
//! - [`BoundaryHandling::Reflect`] (default): mirror-reflects off-grid kernel
//!   indices across the detector edges (`-1 -> 0`, `-2 -> 1`, `n -> n-1`).
//!   Eliminates boundary dimming *and* boundary brightening on uniform beams
//!   while keeping every in-grid hit's energy strictly inside the grid.
//! - [`BoundaryHandling::Renormalize`]: truncates the kernel at the detector
//!   edges and renormalizes the in-grid discrete weights to `1.0`.
//!
//! In both modes, `map.energy() + map.energy_report.outside_energy ==
//! map.energy_report.hit_energy` holds to `< 1e-12` relative.
//!
//! # Peak lower bound
//!
//! Every map produced by [`AdaptiveKde`] or [`ProgressiveKde`] sets
//! [`IrradianceMap::peak_is_lower_bound`] to `true` and records a diagnostic
//! warning in [`IrradianceMap::warnings`] noting that finite-bandwidth kernel
//! smoothing reports the peak as a lower bound.

use std::num::NonZero;

use kiddo::SquaredEuclidean;
use kiddo::immutable::float::kdtree::ImmutableKdTree;
use rayon::prelude::*;

use crate::error::{Error, Result};
use crate::types::Vec2;

use super::binning::{SubBin, axis_weights, deposit_energy, fraction_along};
use super::{EnergyReport, Estimator, FoldReport, IrradianceMap, MapGrid, RaySample, SheetReport, TubeMesh};

/// Default neighbour count `k` for [`BandwidthRule::Knn`].
pub const DEFAULT_KNN_K: usize = 16;

/// Default bandwidth scale multiplier for [`BandwidthRule::Knn`].
pub const DEFAULT_KNN_SCALE: f64 = 1.40;

/// Default global pilot scale multiplier for [`BandwidthRule::Abramson`].
pub const DEFAULT_ABRAMSON_PILOT_SCALE: f64 = 1.40;

/// Default sensitivity exponent `α` for [`BandwidthRule::Abramson`] (0.5 is
/// Abramson's square-root law).
pub const DEFAULT_ABRAMSON_SENSITIVITY: f64 = 0.5;

/// Default progressive radius-shrink exponent `α` (Hachisuka et al. 2008;
/// Knaus & Zwicker 2011).
pub const DEFAULT_PROGRESSIVE_ALPHA: f64 = 0.7;

/// Default Gaussian truncation radius in standard deviations.
pub const DEFAULT_CUTOFF_SIGMA: f64 = 3.5;

/// Default minimum kernel bandwidth floor in grid-cell units.
pub const DEFAULT_MIN_SIGMA_CELLS: f64 = 0.5;

/// Hit count threshold above which k-NN queries and splatting run in parallel.
const PARALLEL_THRESHOLD: usize = 1024;

/// Fixed chunk size for deterministic parallel splat reduction.
const SPLAT_CHUNK_SIZE: usize = 512;

/// Minimum and maximum local bandwidth factor `λ_i` in Abramson's rule,
/// preventing singular spikes or huge tail kernels.
const ABRAMSON_LAMBDA_MIN: f64 = 0.25;
const ABRAMSON_LAMBDA_MAX: f64 = 4.0;

/// Maximum pilot grid dimension per axis for [`BandwidthRule::Abramson`].
const MAX_PILOT_GRID_DIM: usize = 128;

/// Adaptive bandwidth selection rule for [`AdaptiveKde`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BandwidthRule {
    /// k-nearest-neighbour adaptive bandwidth via a 2-D `kiddo` k-d tree:
    /// `h_i = h_0(scale) * (d_rms(x_i) / d_geom)^0.5`.
    Knn {
        /// Number of nearest neighbours `k >= 1` (default [`DEFAULT_KNN_K`]).
        k: usize,
        /// Dimensionless bandwidth scale multiplier `> 0` (default
        /// [`DEFAULT_KNN_SCALE`]).
        scale: f64,
    },
    /// Two-stage Silverman–Abramson pilot-density adaptive bandwidth:
    /// `h_i = h_0 * (g / f_pilot(x_i))^sensitivity`.
    Abramson {
        /// Multiplier on the 2-D Silverman pilot bandwidth `h_0` (default
        /// [`DEFAULT_ABRAMSON_PILOT_SCALE`]).
        pilot_scale: f64,
        /// Adaptivity exponent in `[0, 1]` (default
        /// [`DEFAULT_ABRAMSON_SENSITIVITY`] = `0.5`, Abramson's square-root
        /// law).
        sensitivity: f64,
    },
    /// Non-adaptive global Silverman bandwidth `h = scale * σ_eff * N^(-1/6)`,
    /// provided as a baseline for comparison.
    FixedSilverman {
        /// Multiplier on the 2-D Silverman rule-of-thumb bandwidth (e.g. `1.0`).
        scale: f64,
    },
}

impl Default for BandwidthRule {
    fn default() -> Self {
        Self::Knn {
            k: DEFAULT_KNN_K,
            scale: DEFAULT_KNN_SCALE,
        }
    }
}

/// How [`AdaptiveKde`] handles Gaussian kernels near the four edges of the
/// detector [`MapGrid`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BoundaryHandling {
    /// Mirror-reflects off-grid kernel indices across the four detector edges.
    /// Eliminates both energy leakage and edge dimming/brightening on uniform
    /// beams, while conserving energy to floating-point rounding.
    #[default]
    Reflect,
    /// Truncates each hit's kernel at the four detector edges and renormalizes
    /// the in-grid discrete weights to sum to `1.0`. Eliminates energy leakage
    /// and edge dimming while conserving energy to floating-point rounding.
    Renormalize,
}

/// Multi-channel per-cell totals reconstructed by [`AdaptiveKde::estimate_channels`]
/// using one shared adaptive bandwidth set across all `C` channels.
#[derive(Debug, Clone, PartialEq)]
pub struct ChannelKdeMap<const C: usize> {
    /// Detector grid definition.
    pub grid: MapGrid,
    /// Row-major (`iy * nx + ix`) per-cell integrated totals for each channel.
    pub cell_totals: Vec<[f64; C]>,
    /// Total channel sums over all supplied hits (inside + outside grid).
    pub hit_totals: [f64; C],
    /// Total channel sums deposited inside `grid`.
    pub in_grid_totals: [f64; C],
    /// Total channel sums that fell outside `grid`.
    pub outside_totals: [f64; C],
    /// Always `true` for finite-bandwidth KDE smoothing.
    pub peak_is_lower_bound: bool,
    /// Diagnostic warnings.
    pub warnings: Vec<String>,
}

/// Adaptive Gaussian kernel density estimator for scattered point clouds.
///
/// Implements [`Estimator`] (ignoring any [`TubeMesh`]), and can also be called
/// directly on `(position, energy)` slices via [`Self::estimate_points`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AdaptiveKde {
    /// Adaptive bandwidth rule (default [`BandwidthRule::Knn`]).
    pub rule: BandwidthRule,
    /// Boundary treatment at the four detector edges (default
    /// [`BoundaryHandling::Reflect`]).
    pub boundary: BoundaryHandling,
    /// Gaussian truncation radius in standard deviations (default `3.5`).
    pub cutoff_sigma: f64,
    /// Minimum per-hit bandwidth in grid-cell units (default `0.5`).
    pub min_sigma_cells: f64,
    /// Global multiplier applied to every per-hit bandwidth (default `1.0`).
    /// Used by [`ProgressiveKde`] to shrink the kernel radius across passes.
    pub bandwidth_scale: f64,
}

impl Default for AdaptiveKde {
    fn default() -> Self {
        Self::new()
    }
}

impl AdaptiveKde {
    /// Creates an adaptive KDE estimator with the default k-NN bandwidth rule
    /// (`k = 16`, `scale = 1.40`) and reflected boundaries.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            rule: BandwidthRule::Knn {
                k: DEFAULT_KNN_K,
                scale: DEFAULT_KNN_SCALE,
            },
            boundary: BoundaryHandling::Reflect,
            cutoff_sigma: DEFAULT_CUTOFF_SIGMA,
            min_sigma_cells: DEFAULT_MIN_SIGMA_CELLS,
            bandwidth_scale: 1.0,
        }
    }

    /// Creates an adaptive KDE estimator using k-nearest-neighbour bandwidths.
    #[must_use]
    pub const fn knn(k: usize, scale: f64) -> Self {
        Self {
            rule: BandwidthRule::Knn { k, scale },
            ..Self::new()
        }
    }

    /// Creates an adaptive KDE estimator using the Abramson pilot-density
    /// square-root rule (`sensitivity = 0.5` by default).
    #[must_use]
    pub const fn abramson(pilot_scale: f64, sensitivity: f64) -> Self {
        Self {
            rule: BandwidthRule::Abramson {
                pilot_scale,
                sensitivity,
            },
            ..Self::new()
        }
    }

    /// Creates a fixed global Silverman KDE estimator (for baseline comparisons).
    #[must_use]
    pub const fn fixed_silverman(scale: f64) -> Self {
        Self {
            rule: BandwidthRule::FixedSilverman { scale },
            ..Self::new()
        }
    }

    /// Sets the bandwidth rule.
    #[must_use]
    pub const fn with_rule(mut self, rule: BandwidthRule) -> Self {
        self.rule = rule;
        self
    }

    /// Sets the detector boundary handling mode.
    #[must_use]
    pub const fn with_boundary(mut self, boundary: BoundaryHandling) -> Self {
        self.boundary = boundary;
        self
    }

    /// Sets the Gaussian truncation radius in standard deviations (default `3.5`).
    #[must_use]
    pub const fn with_cutoff_sigma(mut self, cutoff_sigma: f64) -> Self {
        self.cutoff_sigma = cutoff_sigma;
        self
    }

    /// Sets the minimum bandwidth floor in grid-cell units (default `0.5`).
    #[must_use]
    pub const fn with_min_sigma_cells(mut self, min_sigma_cells: f64) -> Self {
        self.min_sigma_cells = min_sigma_cells;
        self
    }

    /// Sets an overall multiplier applied to every hit's bandwidth (default `1.0`).
    #[must_use]
    pub const fn with_bandwidth_scale(mut self, bandwidth_scale: f64) -> Self {
        self.bandwidth_scale = bandwidth_scale;
        self
    }

    /// Validates estimator parameters.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any parameter is non-finite or out of range.
    pub fn validate(&self) -> Result<()> {
        match self.rule {
            BandwidthRule::Knn { k, scale } => {
                if k == 0 {
                    return Err(Error::InvalidParameter("KDE k-NN requires k >= 1".into()));
                }
                if !(scale.is_finite() && scale > 0.0) {
                    return Err(Error::InvalidParameter(format!(
                        "KDE k-NN scale must be finite and positive, got {scale}"
                    )));
                }
            }
            BandwidthRule::Abramson {
                pilot_scale,
                sensitivity,
            } => {
                if !(pilot_scale.is_finite() && pilot_scale > 0.0) {
                    return Err(Error::InvalidParameter(format!(
                        "KDE Abramson pilot_scale must be finite and positive, got {pilot_scale}"
                    )));
                }
                if !(sensitivity.is_finite() && (0.0..=1.0).contains(&sensitivity)) {
                    return Err(Error::InvalidParameter(format!(
                        "KDE Abramson sensitivity must be in [0, 1], got {sensitivity}"
                    )));
                }
            }
            BandwidthRule::FixedSilverman { scale } => {
                if !(scale.is_finite() && scale > 0.0) {
                    return Err(Error::InvalidParameter(format!(
                        "KDE Silverman scale must be finite and positive, got {scale}"
                    )));
                }
            }
        }
        if !(self.cutoff_sigma.is_finite() && self.cutoff_sigma > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "KDE cutoff_sigma must be finite and positive, got {}",
                self.cutoff_sigma
            )));
        }
        if !(self.min_sigma_cells.is_finite() && self.min_sigma_cells > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "KDE min_sigma_cells must be finite and positive, got {}",
                self.min_sigma_cells
            )));
        }
        if !(self.bandwidth_scale.is_finite() && self.bandwidth_scale > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "KDE bandwidth_scale must be finite and positive, got {}",
                self.bandwidth_scale
            )));
        }
        Ok(())
    }

    /// Reconstructs an [`IrradianceMap`] on `grid` from scattered `(position, energy)`
    /// hits.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `grid` or the KDE parameters are invalid.
    pub fn estimate_points(&self, grid: &MapGrid, points: &[(Vec2, f64)]) -> Result<IrradianceMap> {
        grid.validate()?;
        self.validate()?;

        let mut hit_sum = NeumaierSum::default();
        let mut outside_sum = NeumaierSum::default();
        let mut in_grid: Vec<(Vec2, f64)> = Vec::with_capacity(points.len());

        for &(pos, energy) in points {
            hit_sum.add(energy);
            if !(pos.x.is_finite() && pos.y.is_finite()) || !grid.contains(pos) {
                outside_sum.add(energy);
            } else if energy != 0.0 {
                in_grid.push((pos, energy));
            }
        }
        let hit_energy = hit_sum.total();
        let outside_energy = outside_sum.total();

        if in_grid.is_empty() {
            return Ok(build_kde_map(
                *grid,
                vec![0.0_f64; grid.len()],
                hit_energy,
                0.0,
                outside_energy,
            ));
        }

        let bandwidths = self.compute_bandwidths(grid, &in_grid);
        let (values_energy, in_grid_energy) = self.splat_all(grid, &in_grid, &bandwidths);

        let inv_area = 1.0 / grid.cell_area();
        let mut values = values_energy;
        for v in &mut values {
            *v *= inv_area;
        }

        Ok(build_kde_map(*grid, values, hit_energy, in_grid_energy, outside_energy))
    }

    /// Reconstructs `C` co-registered per-cell total channels (such as CIE
    /// `[X, Y, Z]`) on `grid` from scattered `(position, weights)` hits using
    /// **one shared adaptive bandwidth set**.
    ///
    /// The shared per-hit bandwidths are computed from the scalar sum of
    /// positive channel weights (`X + Y + Z` for tristimulus values), and every
    /// channel is splatted with the exact same separable 1-D Gaussian kernels.
    /// Because all channels receive identical spatial smoothing, a pure
    /// luminance edge (an achromatic source across a hard aperture) introduces
    /// zero false chroma.
    ///
    /// Unlike [`Self::estimate_points`], [`ChannelKdeMap::cell_totals`] stores
    /// **per-cell integrated totals** (not divided by cell area), so the sum
    /// across grid cells equals [`ChannelKdeMap::in_grid_totals`] and
    /// `in_grid_totals[c] + outside_totals[c] == hit_totals[c]` to floating-point
    /// rounding.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `grid` or the KDE parameters are invalid.
    pub fn estimate_channels<const C: usize>(
        &self,
        grid: &MapGrid,
        points: &[(Vec2, [f64; C])],
    ) -> Result<ChannelKdeMap<C>> {
        grid.validate()?;
        self.validate()?;

        let mut hit_sums = [NeumaierSum::default(); C];
        let mut outside_sums = [NeumaierSum::default(); C];
        let mut in_grid: Vec<(Vec2, [f64; C])> = Vec::with_capacity(points.len());
        let mut pilot: Vec<(Vec2, f64)> = Vec::with_capacity(points.len());

        for &(pos, weights) in points {
            let mut any_nonzero = false;
            let mut pilot_w = 0.0_f64;
            for c in 0..C {
                hit_sums[c].add(weights[c]);
                if weights[c] != 0.0 {
                    any_nonzero = true;
                }
                pilot_w += weights[c].max(0.0);
            }
            if !(pos.x.is_finite() && pos.y.is_finite()) || !grid.contains(pos) {
                for c in 0..C {
                    outside_sums[c].add(weights[c]);
                }
            } else if any_nonzero {
                in_grid.push((pos, weights));
                pilot.push((pos, pilot_w));
            }
        }

        let mut hit_totals = [0.0_f64; C];
        let mut outside_totals = [0.0_f64; C];
        for c in 0..C {
            hit_totals[c] = hit_sums[c].total();
            outside_totals[c] = outside_sums[c].total();
        }

        let warnings = vec![
            "adaptive KDE uses finite-bandwidth kernel smoothing; cell peaks are lower bounds and sharp edges are blurred"
                .to_string(),
        ];

        if in_grid.is_empty() {
            return Ok(ChannelKdeMap {
                grid: *grid,
                cell_totals: vec![[0.0_f64; C]; grid.len()],
                hit_totals,
                in_grid_totals: [0.0_f64; C],
                outside_totals,
                peak_is_lower_bound: true,
                warnings,
            });
        }

        let bandwidths = self.compute_bandwidths(grid, &pilot);
        let (cell_totals, in_grid_totals) = self.splat_all_channels(grid, &in_grid, &bandwidths);

        Ok(ChannelKdeMap {
            grid: *grid,
            cell_totals,
            hit_totals,
            in_grid_totals,
            outside_totals,
            peak_is_lower_bound: true,
            warnings,
        })
    }

    fn splat_all_channels<const C: usize>(
        &self,
        grid: &MapGrid,
        hits: &[(Vec2, [f64; C])],
        bandwidths: &[f64],
    ) -> (Vec<[f64; C]>, [f64; C]) {
        if hits.len() >= PARALLEL_THRESHOLD {
            let n_chunks = hits.len().div_ceil(SPLAT_CHUNK_SIZE);
            let chunks: Vec<(Vec<[f64; C]>, [f64; C])> = (0..n_chunks)
                .into_par_iter()
                .map(|chunk_idx| {
                    let start = chunk_idx * SPLAT_CHUNK_SIZE;
                    let end = (start + SPLAT_CHUNK_SIZE).min(hits.len());
                    let mut local_bins = vec![[0.0_f64; C]; grid.len()];
                    let mut local_sums = [NeumaierSum::default(); C];
                    let mut scratch = SplatScratch::new(grid.nx, grid.ny);
                    for i in start..end {
                        let (pos, weights) = hits[i];
                        splat_hit_channels(
                            grid,
                            pos,
                            weights,
                            bandwidths[i],
                            self.cutoff_sigma,
                            self.boundary,
                            &mut local_bins,
                            &mut scratch,
                        );
                        for c in 0..C {
                            local_sums[c].add(weights[c]);
                        }
                    }
                    let mut local_totals = [0.0_f64; C];
                    for c in 0..C {
                        local_totals[c] = local_sums[c].total();
                    }
                    (local_bins, local_totals)
                })
                .collect();

            let mut bins = vec![[0.0_f64; C]; grid.len()];
            let mut totals = [NeumaierSum::default(); C];
            for (local_bins, local_totals) in chunks {
                for (dst, src) in bins.iter_mut().zip(local_bins) {
                    for c in 0..C {
                        dst[c] += src[c];
                    }
                }
                for c in 0..C {
                    totals[c].add(local_totals[c]);
                }
            }
            let mut out_totals = [0.0_f64; C];
            for c in 0..C {
                out_totals[c] = totals[c].total();
            }
            (bins, out_totals)
        } else {
            let mut bins = vec![[0.0_f64; C]; grid.len()];
            let mut totals = [NeumaierSum::default(); C];
            let mut scratch = SplatScratch::new(grid.nx, grid.ny);
            for (&(pos, weights), &h) in hits.iter().zip(bandwidths) {
                splat_hit_channels(
                    grid,
                    pos,
                    weights,
                    h,
                    self.cutoff_sigma,
                    self.boundary,
                    &mut bins,
                    &mut scratch,
                );
                for c in 0..C {
                    totals[c].add(weights[c]);
                }
            }
            let mut out_totals = [0.0_f64; C];
            for c in 0..C {
                out_totals[c] = totals[c].total();
            }
            (bins, out_totals)
        }
    }

    fn compute_bandwidths(&self, grid: &MapGrid, hits: &[(Vec2, f64)]) -> Vec<f64> {
        let min_h = self.min_sigma_cells * grid.dx().min(grid.dy());
        let max_h = 0.5 * (grid.x_mm.1 - grid.x_mm.0).max(grid.y_mm.1 - grid.y_mm.0);
        let clamp_h = |h: f64| -> f64 {
            let scaled = h * self.bandwidth_scale;
            if scaled.is_finite() {
                scaled.clamp(min_h, max_h.max(min_h))
            } else {
                min_h
            }
        };

        let n = hits.len();
        if n <= 1 {
            return vec![min_h; n];
        }

        match self.rule {
            BandwidthRule::Knn { k, scale } => {
                let k_eff = k.min(n - 1).max(1);
                let k_query = k_eff + 1;
                let coords: Vec<[f64; 2]> = hits.iter().map(|&(p, _)| [p.x, p.y]).collect();
                let tree: ImmutableKdTree<f64, u32, 2, 32> = ImmutableKdTree::new_from_slice(&coords);

                let nz_k = NonZero::<usize>::new(k_query).unwrap_or(NonZero::<usize>::MIN);

                #[allow(clippy::cast_precision_loss)]
                let inv_k = 2.0 / k_eff as f64;
                let query_d = |pt: &[f64; 2]| -> f64 {
                    let nbrs = tree.nearest_n::<SquaredEuclidean>(pt, nz_k);
                    // RMS of all k neighbour distances (excludes self at d=0,
                    // which contributes 0 to the sum): lower variance than the
                    // single k-th order statistic at zero extra tree cost.
                    let sum_d2: f64 = nbrs.iter().map(|nn| nn.distance).sum();
                    (sum_d2 * inv_k).sqrt()
                };

                let dists: Vec<f64> = if n >= PARALLEL_THRESHOLD {
                    coords.par_iter().map(query_d).collect()
                } else {
                    coords.iter().map(query_d).collect()
                };

                // Geometric mean of positive k-NN distances. Because
                // f_k(x_i) ∝ k / (π N d_k(x_i)^2), the ratio d_k(x_i) / d_geom
                // equals (g_k / f_k(x_i))^(1/2) — the Abramson square-root
                // local adaptivity factor estimated directly from the k-d tree.
                let mut sum_log = 0.0_f64;
                let mut cnt = 0_usize;
                for &d in &dists {
                    if d > 0.0 {
                        sum_log += d.ln();
                        cnt += 1;
                    }
                }
                let d_geom = if cnt > 0 {
                    #[allow(clippy::cast_precision_loss)]
                    (sum_log / cnt as f64).exp()
                } else {
                    0.0
                };

                let h0 = silverman_bandwidth(hits, scale).max(min_h);
                if d_geom > 0.0 {
                    dists
                        .into_iter()
                        .map(|d| {
                            // Damped k-NN factor (d / d_geom)^0.5 suppresses
                            // the positive-feedback clustering amplification of
                            // raw d_k while preserving local peak adaptivity.
                            let lambda = if d > 0.0 {
                                (d / d_geom).sqrt().clamp(ABRAMSON_LAMBDA_MIN, ABRAMSON_LAMBDA_MAX)
                            } else {
                                ABRAMSON_LAMBDA_MIN
                            };
                            clamp_h(h0 * lambda)
                        })
                        .collect()
                } else {
                    vec![min_h; n]
                }
            }
            BandwidthRule::Abramson {
                pilot_scale,
                sensitivity,
            } => {
                let h0 = silverman_bandwidth(hits, pilot_scale).max(min_h);
                let pilot_vals = evaluate_pilot_density(grid, hits, h0, self.boundary);
                // Energy-weighted geometric mean of pilot density.
                let mut sum_w = 0.0_f64;
                let mut sum_w_log = 0.0_f64;
                let max_pilot = pilot_vals.iter().copied().fold(0.0_f64, f64::max);
                let floor_pilot = (max_pilot * 1e-12).max(1e-300);
                for (&(_, e), &f_hat) in hits.iter().zip(&pilot_vals) {
                    let w = e.abs();
                    if w > 0.0 {
                        sum_w += w;
                        sum_w_log += w * f_hat.max(floor_pilot).ln();
                    }
                }
                let g = if sum_w > 0.0 {
                    (sum_w_log / sum_w).exp()
                } else {
                    floor_pilot
                };

                pilot_vals
                    .into_iter()
                    .map(|f_hat| {
                        let ratio = g / f_hat.max(floor_pilot);
                        let lambda = ratio.powf(sensitivity).clamp(ABRAMSON_LAMBDA_MIN, ABRAMSON_LAMBDA_MAX);
                        clamp_h(h0 * lambda)
                    })
                    .collect()
            }
            BandwidthRule::FixedSilverman { scale } => {
                let h = clamp_h(silverman_bandwidth(hits, scale));
                vec![h; n]
            }
        }
    }

    fn splat_all(&self, grid: &MapGrid, hits: &[(Vec2, f64)], bandwidths: &[f64]) -> (Vec<f64>, f64) {
        if hits.len() >= PARALLEL_THRESHOLD {
            let n_chunks = hits.len().div_ceil(SPLAT_CHUNK_SIZE);
            let chunks: Vec<(Vec<f64>, f64)> = (0..n_chunks)
                .into_par_iter()
                .map(|chunk_idx| {
                    let start = chunk_idx * SPLAT_CHUNK_SIZE;
                    let end = (start + SPLAT_CHUNK_SIZE).min(hits.len());
                    let mut local_bins = vec![0.0_f64; grid.len()];
                    let mut local_energy = 0.0_f64;
                    let mut scratch = SplatScratch::new(grid.nx, grid.ny);
                    for i in start..end {
                        let (pos, energy) = hits[i];
                        splat_hit(
                            grid,
                            pos,
                            energy,
                            bandwidths[i],
                            self.cutoff_sigma,
                            self.boundary,
                            &mut local_bins,
                            &mut scratch,
                        );
                        local_energy += energy;
                    }
                    (local_bins, local_energy)
                })
                .collect();

            let mut bins = vec![0.0_f64; grid.len()];
            let mut total_energy = NeumaierSum::default();
            for (local_bins, local_energy) in chunks {
                for (dst, src) in bins.iter_mut().zip(local_bins) {
                    *dst += src;
                }
                total_energy.add(local_energy);
            }
            (bins, total_energy.total())
        } else {
            let mut bins = vec![0.0_f64; grid.len()];
            let mut total_energy = NeumaierSum::default();
            let mut scratch = SplatScratch::new(grid.nx, grid.ny);
            for (&(pos, energy), &h) in hits.iter().zip(bandwidths) {
                splat_hit(
                    grid,
                    pos,
                    energy,
                    h,
                    self.cutoff_sigma,
                    self.boundary,
                    &mut bins,
                    &mut scratch,
                );
                total_energy.add(energy);
            }
            (bins, total_energy.total())
        }
    }
}

impl Estimator for AdaptiveKde {
    fn estimate(&self, grid: &MapGrid, samples: &[RaySample], _mesh: Option<&TubeMesh>) -> Result<IrradianceMap> {
        let mut points = Vec::with_capacity(samples.len());
        for s in samples {
            if let Some(hit) = s.hit {
                points.push((hit, s.energy));
            }
        }
        self.estimate_points(grid, &points)
    }
}

/// Probabilistic progressive-radius-shrink KDE accumulator (Knaus & Zwicker
/// 2011; Hachisuka et al. 2008).
///
/// Averages independent per-pass maps on a fixed [`MapGrid`]. On pass `p >= 1`,
/// the underlying [`AdaptiveKde`]'s per-hit bandwidths are multiplied by `s_p`,
/// where `s_1 = 1` and `s_{p+1}² = s_p² * (p + α) / (p + 1)` (default
/// `α = 0.7`). After `P` passes, peak bias decays as `bias_1 * mean(s_p²) =
/// O(P^(α - 1))` and variance decays as `O(P^(-α))` in `O(grid.len())` memory.
#[derive(Debug, Clone)]
pub struct ProgressiveKde {
    grid: MapGrid,
    base: AdaptiveKde,
    alpha: f64,
    passes: usize,
    radius_scale_sq: f64,
    sum_values: Vec<f64>,
    sum_in_grid_energy: f64,
    sum_outside_energy: f64,
    sum_hit_energy: f64,
}

impl ProgressiveKde {
    /// Creates a progressive KDE accumulator on `grid` with the given base
    /// [`AdaptiveKde`] and shrink exponent `alpha` in `(0, 1)` (default
    /// [`DEFAULT_PROGRESSIVE_ALPHA`] = `0.7`).
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `grid`, `base`, or `alpha` is invalid.
    pub fn new(grid: MapGrid, base: AdaptiveKde, alpha: f64) -> Result<Self> {
        grid.validate()?;
        base.validate()?;
        if !(alpha.is_finite() && alpha > 0.0 && alpha < 1.0) {
            return Err(Error::InvalidParameter(format!(
                "ProgressiveKde alpha must be in (0, 1), got {alpha}"
            )));
        }
        Ok(Self {
            grid,
            base,
            alpha,
            passes: 0,
            radius_scale_sq: 1.0,
            sum_values: vec![0.0_f64; grid.len()],
            sum_in_grid_energy: 0.0,
            sum_outside_energy: 0.0,
            sum_hit_energy: 0.0,
        })
    }

    /// Creates a progressive KDE accumulator with default `alpha = 0.7`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `grid` or `base` is invalid.
    pub fn with_default_alpha(grid: MapGrid, base: AdaptiveKde) -> Result<Self> {
        Self::new(grid, base, DEFAULT_PROGRESSIVE_ALPHA)
    }

    /// Number of passes accumulated so far.
    #[must_use]
    pub const fn passes(&self) -> usize {
        self.passes
    }

    /// Shrink exponent `α`.
    #[must_use]
    pub const fn alpha(&self) -> f64 {
        self.alpha
    }

    /// Bandwidth scale multiplier `s_p` that will be used on the next pass.
    #[must_use]
    pub fn next_bandwidth_scale(&self) -> f64 {
        self.radius_scale_sq.sqrt()
    }

    /// Accumulates one pass of [`RaySample`]s and shrinks the radius for the
    /// next pass.
    ///
    /// # Errors
    /// Propagates any estimation error from [`AdaptiveKde::estimate`].
    pub fn push(&mut self, samples: &[RaySample]) -> Result<()> {
        let mut points = Vec::with_capacity(samples.len());
        for s in samples {
            if let Some(hit) = s.hit {
                points.push((hit, s.energy));
            }
        }
        self.push_points(&points)
    }

    /// Accumulates one pass of scattered `(position, energy)` hits and shrinks
    /// the radius for the next pass.
    ///
    /// # Errors
    /// Propagates any estimation error from [`AdaptiveKde::estimate_points`].
    pub fn push_points(&mut self, points: &[(Vec2, f64)]) -> Result<()> {
        let scale = self.radius_scale_sq.sqrt();
        let pass_est = self.base.with_bandwidth_scale(self.base.bandwidth_scale * scale);
        let map = pass_est.estimate_points(&self.grid, points)?;

        for (dst, &src) in self.sum_values.iter_mut().zip(&map.values) {
            *dst += src;
        }
        self.sum_in_grid_energy += map.energy();
        self.sum_outside_energy += map.energy_report.outside_energy;
        self.sum_hit_energy += map.energy_report.hit_energy;

        self.passes += 1;
        #[allow(clippy::cast_precision_loss)]
        let p = self.passes as f64;
        self.radius_scale_sq *= (p + self.alpha) / (p + 1.0);
        Ok(())
    }

    /// Returns the current progressive average [`IrradianceMap`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if no passes have been pushed yet.
    pub fn current_map(&self) -> Result<IrradianceMap> {
        if self.passes == 0 {
            return Err(Error::InvalidParameter(
                "ProgressiveKde has no accumulated passes yet".into(),
            ));
        }
        #[allow(clippy::cast_precision_loss)]
        let inv_p = 1.0 / self.passes as f64;
        let values: Vec<f64> = self.sum_values.iter().map(|&v| v * inv_p).collect();
        Ok(build_kde_map(
            self.grid,
            values,
            self.sum_hit_energy * inv_p,
            self.sum_in_grid_energy * inv_p,
            self.sum_outside_energy * inv_p,
        ))
    }
}

/// Neumaier compensated floating-point accumulator so energy closure holds to
/// `< 1e-14` even across 10⁶+ hits.
#[derive(Debug, Default, Clone, Copy)]
struct NeumaierSum {
    sum: f64,
    comp: f64,
}

impl NeumaierSum {
    #[inline]
    fn add(&mut self, value: f64) {
        let t = self.sum + value;
        if self.sum.abs() >= value.abs() {
            self.comp += (self.sum - t) + value;
        } else {
            self.comp += (value - t) + self.sum;
        }
        self.sum = t;
    }

    #[inline]
    fn total(self) -> f64 {
        self.sum + self.comp
    }
}

/// Reusable per-thread scratch buffers for separable 1-D Gaussian splatting.
struct SplatScratch {
    x_accum: Vec<f64>,
    y_accum: Vec<f64>,
    x_touched: Vec<usize>,
    y_touched: Vec<usize>,
}

impl SplatScratch {
    fn new(nx: usize, ny: usize) -> Self {
        Self {
            x_accum: vec![0.0_f64; nx],
            y_accum: vec![0.0_f64; ny],
            x_touched: Vec::with_capacity(nx.min(64)),
            y_touched: Vec::with_capacity(ny.min(64)),
        }
    }
}

/// Mirror-reflects an arbitrary signed cell index into `0..n` across the
/// boundaries `-0.5` and `n - 0.5`.
#[inline]
fn reflect_index(i: i64, n: usize) -> usize {
    if n <= 1 {
        return 0;
    }
    #[allow(clippy::cast_possible_wrap)]
    let n_i = n as i64;
    let period = 2 * n_i;
    let m = i.rem_euclid(period);
    #[allow(clippy::cast_sign_loss)]
    if m < n_i { m as usize } else { (period - 1 - m) as usize }
}

/// Fills 1-D normalized Gaussian weights into `accum` and records the unique
/// touched indices in `touched`. Returns the sum of weights before
/// normalization (guaranteed `> 0.0`).
#[allow(clippy::too_many_arguments)]
fn build_axis_kernel(
    coord: f64,
    x0: f64,
    dx: f64,
    n: usize,
    h: f64,
    cutoff_sigma: f64,
    boundary: BoundaryHandling,
    accum: &mut [f64],
    touched: &mut Vec<usize>,
) {
    touched.clear();
    let inv_dx = 1.0 / dx;
    let inv_two_h2 = 0.5 / (h * h);
    let c_cont = (coord - x0) * inv_dx - 0.5;
    let r_cells = (cutoff_sigma * h * inv_dx).ceil();
    // Cap radius to 2*n so a huge bandwidth never loops excessively.
    #[allow(clippy::cast_precision_loss)]
    let max_r = (2 * n) as f64;
    #[allow(clippy::cast_possible_truncation)]
    let r = r_cells.min(max_r) as i64;
    #[allow(clippy::cast_possible_truncation)]
    let c_floor = c_cont.floor() as i64;
    #[allow(clippy::cast_possible_wrap)]
    let n_i = n as i64;

    let (i_lo, i_hi) = match boundary {
        BoundaryHandling::Reflect => (c_floor - r, c_floor + r + 1),
        BoundaryHandling::Renormalize => ((c_floor - r).max(0), (c_floor + r + 1).min(n_i - 1)),
    };

    let mut w_sum = 0.0_f64;
    for i in i_lo..=i_hi {
        #[allow(clippy::cast_precision_loss)]
        let cell_pos = x0 + (i as f64 + 0.5) * dx;
        let d = cell_pos - coord;
        let w = (-d * d * inv_two_h2).exp();
        if w <= 0.0 {
            continue;
        }
        #[allow(clippy::cast_sign_loss)]
        let dst = match boundary {
            BoundaryHandling::Reflect => reflect_index(i, n),
            BoundaryHandling::Renormalize => i as usize,
        };
        if accum[dst] == 0.0 {
            touched.push(dst);
        }
        accum[dst] += w;
        w_sum += w;
    }

    if w_sum > 0.0 {
        let inv = 1.0 / w_sum;
        for &idx in touched.iter() {
            accum[idx] *= inv;
        }
    } else {
        // Fallback: deposit into the nearest cell.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let nearest = ((coord - x0) * inv_dx).floor().clamp(0.0, (n - 1) as f64) as usize;
        accum[nearest] = 1.0;
        touched.push(nearest);
    }
}

/// Splats a single in-grid hit onto `bins` using separable 1-D Gaussian
/// kernels.
#[allow(clippy::too_many_arguments)]
fn splat_hit(
    grid: &MapGrid,
    pos: Vec2,
    energy: f64,
    h: f64,
    cutoff_sigma: f64,
    boundary: BoundaryHandling,
    bins: &mut [f64],
    scratch: &mut SplatScratch,
) {
    let dx = grid.dx();
    let dy = grid.dy();
    build_axis_kernel(
        pos.x,
        grid.x_mm.0,
        dx,
        grid.nx,
        h,
        cutoff_sigma,
        boundary,
        &mut scratch.x_accum,
        &mut scratch.x_touched,
    );
    build_axis_kernel(
        pos.y,
        grid.y_mm.0,
        dy,
        grid.ny,
        h,
        cutoff_sigma,
        boundary,
        &mut scratch.y_accum,
        &mut scratch.y_touched,
    );

    let nx = grid.nx;
    for &iy in &scratch.y_touched {
        let ey = energy * scratch.y_accum[iy];
        let row_offset = iy * nx;
        for &ix in &scratch.x_touched {
            bins[row_offset + ix] += ey * scratch.x_accum[ix];
        }
    }

    for &ix in &scratch.x_touched {
        scratch.x_accum[ix] = 0.0;
    }
    for &iy in &scratch.y_touched {
        scratch.y_accum[iy] = 0.0;
    }
}

/// Splats a single multi-channel in-grid hit onto `bins` using one shared
/// separable 1-D Gaussian kernel across all `C` channels.
#[allow(clippy::too_many_arguments)]
fn splat_hit_channels<const C: usize>(
    grid: &MapGrid,
    pos: Vec2,
    weights: [f64; C],
    h: f64,
    cutoff_sigma: f64,
    boundary: BoundaryHandling,
    bins: &mut [[f64; C]],
    scratch: &mut SplatScratch,
) {
    let dx = grid.dx();
    let dy = grid.dy();
    build_axis_kernel(
        pos.x,
        grid.x_mm.0,
        dx,
        grid.nx,
        h,
        cutoff_sigma,
        boundary,
        &mut scratch.x_accum,
        &mut scratch.x_touched,
    );
    build_axis_kernel(
        pos.y,
        grid.y_mm.0,
        dy,
        grid.ny,
        h,
        cutoff_sigma,
        boundary,
        &mut scratch.y_accum,
        &mut scratch.y_touched,
    );

    let nx = grid.nx;
    for &iy in &scratch.y_touched {
        let wy = scratch.y_accum[iy];
        let row_offset = iy * nx;
        for &ix in &scratch.x_touched {
            let w = wy * scratch.x_accum[ix];
            let slot = &mut bins[row_offset + ix];
            for c in 0..C {
                slot[c] += weights[c] * w;
            }
        }
    }

    for &ix in &scratch.x_touched {
        scratch.x_accum[ix] = 0.0;
    }
    for &iy in &scratch.y_touched {
        scratch.y_accum[iy] = 0.0;
    }
}

/// Computes the 2-D Silverman rule-of-thumb bandwidth `scale * σ_eff * N^(-1/6)`
/// using energy-weighted standard deviations (clamped by robust IQR/1.349 when
/// positive).
fn silverman_bandwidth(hits: &[(Vec2, f64)], scale: f64) -> f64 {
    let n = hits.len();
    if n <= 1 {
        return 0.0;
    }
    let mut sum_w = 0.0_f64;
    let mut mx = 0.0_f64;
    let mut my = 0.0_f64;
    for &(p, e) in hits {
        let w = e.abs();
        sum_w += w;
        mx += w * p.x;
        my += w * p.y;
    }
    if sum_w <= 0.0 {
        return 0.0;
    }
    mx /= sum_w;
    my /= sum_w;

    let mut vx = 0.0_f64;
    let mut vy = 0.0_f64;
    for &(p, e) in hits {
        let w = e.abs();
        let dx = p.x - mx;
        let dy = p.y - my;
        vx += w * dx * dx;
        vy += w * dy * dy;
    }
    let sx = (vx / sum_w).sqrt();
    let sy = (vy / sum_w).sqrt();

    // Robust IQR estimate for unweighted spatial spread (Silverman 1986 §3.4.2).
    let iqr_scale = |mut vals: Vec<f64>| -> f64 {
        vals.sort_by(f64::total_cmp);
        let q1 = vals[vals.len() / 4];
        let q3 = vals[(3 * vals.len()) / 4];
        (q3 - q1) / 1.348_979_500_392_163_4
    };
    let rx = iqr_scale(hits.iter().map(|&(p, _)| p.x).collect());
    let ry = iqr_scale(hits.iter().map(|&(p, _)| p.y).collect());

    let eff_x = if rx > 0.0 { sx.min(rx) } else { sx };
    let eff_y = if ry > 0.0 { sy.min(ry) } else { sy };
    let sigma = (eff_x * eff_y).sqrt().max(eff_x.max(eff_y) * 1e-6);

    #[allow(clippy::cast_precision_loss)]
    let n_f = n as f64;
    scale * sigma * n_f.powf(-1.0 / 6.0)
}

/// Evaluates an `O(N + G)` separable-Gaussian pilot density at every hit
/// position for [`BandwidthRule::Abramson`].
fn evaluate_pilot_density(grid: &MapGrid, hits: &[(Vec2, f64)], h0: f64, boundary: BoundaryHandling) -> Vec<f64> {
    let pnx = grid.nx.clamp(16, MAX_PILOT_GRID_DIM);
    let pny = grid.ny.clamp(16, MAX_PILOT_GRID_DIM);
    let pilot_grid = MapGrid {
        x_mm: grid.x_mm,
        y_mm: grid.y_mm,
        nx: pnx,
        ny: pny,
    };

    // 1. Deposit hits onto pilot grid using CloudInCell.
    let mut pilot = vec![0.0_f64; pilot_grid.len()];
    for &(pos, energy) in hits {
        deposit_energy(&pilot_grid, SubBin::CloudInCell, pos, energy.abs(), &mut pilot);
    }

    // 2. Separable 1-D Gaussian blur along x, then along y.
    let blurred_x = convolve_1d_x(&pilot, pnx, pny, pilot_grid.dx(), h0, boundary);
    let blurred = convolve_1d_y(&blurred_x, pnx, pny, pilot_grid.dy(), h0, boundary);

    let inv_area = 1.0 / pilot_grid.cell_area();

    // 3. Bilinearly sample pilot density at each hit.
    hits.iter()
        .map(|&(pos, _)| {
            let ux = fraction_along(pos.x, pilot_grid.x_mm).unwrap_or(0.5);
            let uy = fraction_along(pos.y, pilot_grid.y_mm).unwrap_or(0.5);
            let wx = axis_weights(ux, pnx);
            let wy = axis_weights(uy, pny);
            let mut val = 0.0_f64;
            for (ix, ax) in wx {
                for (iy, ay) in wy {
                    val += ax * ay * blurred[iy * pnx + ix];
                }
            }
            val * inv_area
        })
        .collect()
}

fn convolve_1d_x(src: &[f64], nx: usize, ny: usize, dx: f64, h: f64, boundary: BoundaryHandling) -> Vec<f64> {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let r = ((3.5 * h / dx).ceil() as usize).min(nx);
    let inv_two_h2 = 0.5 / (h * h);
    let mut kernel = Vec::with_capacity(2 * r + 1);
    let mut k_sum = 0.0_f64;
    for k in 0..=(2 * r) {
        #[allow(clippy::cast_precision_loss)]
        let d = (k as f64 - r as f64) * dx;
        let w = (-d * d * inv_two_h2).exp();
        kernel.push(w);
        k_sum += w;
    }
    for w in &mut kernel {
        *w /= k_sum;
    }

    let mut dst = vec![0.0_f64; nx * ny];
    #[allow(clippy::cast_possible_wrap)]
    let nx_i = nx as i64;
    #[allow(clippy::cast_possible_wrap)]
    let r_i = r as i64;

    for iy in 0..ny {
        let row = iy * nx;
        for ix in 0..nx {
            let mut acc = 0.0_f64;
            let mut w_used = 0.0_f64;
            #[allow(clippy::cast_possible_wrap)]
            let ix_i = ix as i64;
            for (ki, &w) in kernel.iter().enumerate() {
                #[allow(clippy::cast_possible_wrap)]
                let j = ix_i + (ki as i64 - r_i);
                match boundary {
                    BoundaryHandling::Reflect => {
                        let jj = reflect_index(j, nx);
                        acc += w * src[row + jj];
                        w_used += w;
                    }
                    BoundaryHandling::Renormalize => {
                        if (0..nx_i).contains(&j) {
                            #[allow(clippy::cast_sign_loss)]
                            let jj = j as usize;
                            acc += w * src[row + jj];
                            w_used += w;
                        }
                    }
                }
            }
            dst[row + ix] = if w_used > 0.0 { acc / w_used } else { 0.0 };
        }
    }
    dst
}

fn convolve_1d_y(src: &[f64], nx: usize, ny: usize, dy: f64, h: f64, boundary: BoundaryHandling) -> Vec<f64> {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let r = ((3.5 * h / dy).ceil() as usize).min(ny);
    let inv_two_h2 = 0.5 / (h * h);
    let mut kernel = Vec::with_capacity(2 * r + 1);
    let mut k_sum = 0.0_f64;
    for k in 0..=(2 * r) {
        #[allow(clippy::cast_precision_loss)]
        let d = (k as f64 - r as f64) * dy;
        let w = (-d * d * inv_two_h2).exp();
        kernel.push(w);
        k_sum += w;
    }
    for w in &mut kernel {
        *w /= k_sum;
    }

    let mut dst = vec![0.0_f64; nx * ny];
    #[allow(clippy::cast_possible_wrap)]
    let ny_i = ny as i64;
    #[allow(clippy::cast_possible_wrap)]
    let r_i = r as i64;

    for iy in 0..ny {
        let dst_row = iy * nx;
        #[allow(clippy::cast_possible_wrap)]
        let iy_i = iy as i64;
        for ix in 0..nx {
            let mut acc = 0.0_f64;
            let mut w_used = 0.0_f64;
            for (ki, &w) in kernel.iter().enumerate() {
                #[allow(clippy::cast_possible_wrap)]
                let j = iy_i + (ki as i64 - r_i);
                match boundary {
                    BoundaryHandling::Reflect => {
                        let jj = reflect_index(j, ny);
                        acc += w * src[jj * nx + ix];
                        w_used += w;
                    }
                    BoundaryHandling::Renormalize => {
                        if (0..ny_i).contains(&j) {
                            #[allow(clippy::cast_sign_loss)]
                            let jj = j as usize;
                            acc += w * src[jj * nx + ix];
                            w_used += w;
                        }
                    }
                }
            }
            dst[dst_row + ix] = if w_used > 0.0 { acc / w_used } else { 0.0 };
        }
    }
    dst
}

fn build_kde_map(
    grid: MapGrid,
    values: Vec<f64>,
    hit_energy: f64,
    in_grid_energy: f64,
    outside_energy: f64,
) -> IrradianceMap {
    let peak = values.iter().copied().fold(0.0_f64, f64::max);
    let warnings = vec![format!(
        "KDE peak ({peak:.6} energy/mm²) is a lower bound: finite kernel bandwidth smooths sharp peaks"
    )];
    IrradianceMap {
        grid,
        values,
        uncertainty: None,
        peak_uncertainty: None,
        energy_report: EnergyReport {
            hit_energy,
            tube_energy: 0.0,
            margin_energy: 0.0,
            unmeshed_energy: 0.0,
            unmeshed_rays: 0,
            outside_energy,
            invalid_rays: 0,
            invalid_energy: 0.0,
        },
        folds: FoldReport::default(),
        sheets: SheetReport::default(),
        warnings,
        peak_is_lower_bound: true,
        integrated_energy: in_grid_energy,
    }
}
