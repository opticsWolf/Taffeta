//! Photon-differentials anisotropic footprint irradiance estimator
//! (Schjøth et al. 2007) and batch confidence-interval accumulator.
//!
//! Each traced hit carries its projected 2-D ray footprint [`Footprint2D`]
//! (`du`, `dv`, `folded`) and energy `E`. Its footprint covariance
//! `Σ = s² (du duᵀ + dv dvᵀ)` defines an anisotropic elliptical kernel
//! (Gaussian or Epanechnikov) that adapts automatically to beam stretching,
//! astigmatism, and caustics without a global bandwidth parameter.
//!
//! # Discrete energy conservation
//!
//! Each hit's discrete kernel weights are normalized over its support cells
//! (including off-grid support booked into [`EnergyReport::outside_energy`]),
//! and sub-cell or caustic footprints are smoothly regularized with a
//! cell-scale covariance floor. As a result, `map.energy() +
//! map.energy_report.outside_energy == map.energy_report.hit_energy` holds to
//! floating-point rounding even at foci, caustics, and grid boundaries.

use rayon::prelude::*;

use crate::differential::Footprint2D;
use crate::error::{Error, Result};
use crate::types::Vec2;

use super::binning::{SubBin, deposit_energy};
use super::{EnergyReport, Estimator, FoldReport, IrradianceMap, MapGrid, RaySample, SheetReport, TubeMesh};

/// Hit count threshold above which [`DifferentialEstimator::estimate_hits`]
/// splats chunks in parallel with rayon.
const PARALLEL_SPLAT_THRESHOLD: usize = 2048;

/// Chunk size for deterministic parallel reduction.
const SPLAT_CHUNK_SIZE: usize = 512;

/// Maximum cell-box area for explicit out-of-grid discrete weight summation.
/// Grazing footprints larger than this fall back to the continuous kernel
/// integral for their off-grid fraction so one grazing ray cannot stall the
/// splat loop.
const MAX_EXPLICIT_OUTSIDE_CELLS: i64 = 4096;

/// One detector hit with its projected ray differential footprint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DifferentialHit {
    /// Hit position on the detector plane, in detector-local mm.
    pub hit: Vec2,
    /// Power/energy carried by this hit at the detector.
    pub energy: f64,
    /// Projected 2-D footprint basis and caustic-fold flag.
    pub footprint: Footprint2D,
}

/// Anisotropic elliptical splat kernel in normalized footprint coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FootprintKernel {
    /// 2-D anisotropic Gaussian `exp(-½ q²)` with covariance
    /// `Σ = sigma_scale² (du duᵀ + dv dvᵀ)`, truncated at `cutoff_sigma`.
    ///
    /// Default: `sigma_scale = 0.7`, `cutoff_sigma = 3.5` (lattice ripple
    /// `< 0.015 %` by Poisson summation).
    Gaussian {
        /// Multiplier on the footprint basis vectors `(du, dv)`.
        sigma_scale: f64,
        /// Truncation radius in standard deviations.
        cutoff_sigma: f64,
    },
    /// Compactly supported 2-D anisotropic Epanechnikov kernel
    /// `max(0, 1 − q²)` with semi-axes scaled by `radius_scale`.
    ///
    /// Default: `radius_scale = 1.5`.
    Epanechnikov {
        /// Multiplier on the footprint basis vectors `(du, dv)`.
        radius_scale: f64,
    },
}

impl Default for FootprintKernel {
    fn default() -> Self {
        Self::Gaussian {
            sigma_scale: 0.7,
            cutoff_sigma: 3.5,
        }
    }
}

/// Photon-differentials irradiance estimator (Schjøth et al. 2007).
///
/// Implements [`Estimator`] via [`Estimator::estimate_differentials`] (and
/// optionally [`Estimator::estimate`] when per-sample footprints are attached
/// via [`Self::with_footprints`]).
#[derive(Debug, Clone, PartialEq)]
pub struct DifferentialEstimator {
    /// Anisotropic footprint kernel (Gaussian or Epanechnikov).
    pub kernel: FootprintKernel,
    /// Minimum principal-axis standard deviation in grid-cell units, preventing
    /// singular covariance inversion at foci and caustics. Defaults to `0.35`.
    pub min_sigma_cells: f64,
    /// Optional per-sample footprints attached for [`Estimator::estimate`].
    footprints: Option<Vec<Option<Footprint2D>>>,
}

impl Default for DifferentialEstimator {
    fn default() -> Self {
        Self::new()
    }
}

impl DifferentialEstimator {
    /// Creates a differential estimator with the default anisotropic Gaussian
    /// kernel (`sigma_scale = 0.7`, `cutoff_sigma = 3.5`).
    #[must_use]
    pub const fn new() -> Self {
        Self {
            kernel: FootprintKernel::Gaussian {
                sigma_scale: 0.7,
                cutoff_sigma: 3.5,
            },
            min_sigma_cells: 0.35,
            footprints: None,
        }
    }

    /// Creates a differential estimator with a custom Gaussian kernel.
    #[must_use]
    pub const fn gaussian(sigma_scale: f64, cutoff_sigma: f64) -> Self {
        Self {
            kernel: FootprintKernel::Gaussian {
                sigma_scale,
                cutoff_sigma,
            },
            min_sigma_cells: 0.35,
            footprints: None,
        }
    }

    /// Creates a differential estimator with an anisotropic Epanechnikov kernel.
    #[must_use]
    pub const fn epanechnikov(radius_scale: f64) -> Self {
        Self {
            kernel: FootprintKernel::Epanechnikov { radius_scale },
            min_sigma_cells: 0.35,
            footprints: None,
        }
    }

    /// Sets the anisotropic footprint kernel.
    #[must_use]
    pub const fn with_kernel(mut self, kernel: FootprintKernel) -> Self {
        self.kernel = kernel;
        self
    }

    /// Sets the minimum kernel floor in grid-cell units (default `0.35`).
    #[must_use]
    pub const fn with_min_sigma_cells(mut self, cells: f64) -> Self {
        self.min_sigma_cells = cells;
        self
    }

    /// Attaches per-sample footprints so this estimator can be passed as
    /// `&dyn Estimator` to [`Estimator::estimate`].
    #[must_use]
    pub fn with_footprints(mut self, footprints: Vec<Option<Footprint2D>>) -> Self {
        self.footprints = Some(footprints);
        self
    }

    /// Reconstructs an [`IrradianceMap`] on `grid` from differential hits.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `grid` or the kernel parameters are
    /// invalid.
    pub fn estimate_hits(&self, grid: &MapGrid, hits: &[DifferentialHit]) -> Result<IrradianceMap> {
        grid.validate()?;
        self.validate_kernel()?;

        let (values_energy, tally) = if hits.len() >= PARALLEL_SPLAT_THRESHOLD {
            let chunks: Vec<(Vec<f64>, SplatTally)> = hits
                .par_chunks(SPLAT_CHUNK_SIZE)
                .map(|chunk| {
                    let mut local_bins = vec![0.0_f64; grid.len()];
                    let mut local_tally = SplatTally::default();
                    for h in chunk {
                        splat_one(self, grid, h, &mut local_bins, &mut local_tally);
                    }
                    (local_bins, local_tally)
                })
                .collect();

            let mut bins = vec![0.0_f64; grid.len()];
            let mut total = SplatTally::default();
            for (local_bins, local_tally) in chunks {
                for (dst, src) in bins.iter_mut().zip(local_bins) {
                    *dst += src;
                }
                total.add(&local_tally);
            }
            (bins, total)
        } else {
            let mut bins = vec![0.0_f64; grid.len()];
            let mut total = SplatTally::default();
            for h in hits {
                splat_one(self, grid, h, &mut bins, &mut total);
            }
            (bins, total)
        };

        let inv_area = 1.0 / grid.cell_area();
        let mut values = values_energy;
        for v in &mut values {
            *v *= inv_area;
        }

        let fold_warn = tally.folded_hits > 0;
        let mut warnings = Vec::new();
        if fold_warn {
            warnings.push(format!(
                "light folds over itself (caustic): {} folded ray(s); irradiance near the fold is unreliable",
                tally.folded_hits
            ));
        }
        if tally.invalid_rays > 0 {
            warnings.push(format!(
                "{} ray(s) ({:.6} energy) had invalid differentials from an unsupported direction-changing interaction and were excluded",
                tally.invalid_rays, tally.invalid_energy
            ));
        }

        Ok(IrradianceMap {
            grid: *grid,
            values,
            uncertainty: None,
            peak_uncertainty: None,
            energy_report: EnergyReport {
                hit_energy: tally.hit_energy,
                tube_energy: 0.0,
                margin_energy: 0.0,
                unmeshed_energy: 0.0,
                unmeshed_rays: 0,
                outside_energy: tally.outside_energy,
                invalid_rays: tally.invalid_rays,
                invalid_energy: tally.invalid_energy,
            },
            folds: FoldReport {
                flipped_tubes: tally.folded_hits,
                flipped_energy: tally.folded_energy,
                warn: fold_warn,
            },
            sheets: SheetReport::default(),
            warnings,
            peak_is_lower_bound: false,
            integrated_energy: tally.in_grid_energy,
        })
    }

    fn validate_kernel(&self) -> Result<()> {
        match self.kernel {
            FootprintKernel::Gaussian {
                sigma_scale,
                cutoff_sigma,
            } => {
                if !sigma_scale.is_finite() || sigma_scale <= 0.0 {
                    return Err(Error::InvalidParameter(format!(
                        "Gaussian sigma_scale must be finite and positive, got {sigma_scale}"
                    )));
                }
                if !cutoff_sigma.is_finite() || cutoff_sigma <= 0.0 {
                    return Err(Error::InvalidParameter(format!(
                        "Gaussian cutoff_sigma must be finite and positive, got {cutoff_sigma}"
                    )));
                }
            }
            FootprintKernel::Epanechnikov { radius_scale } => {
                if !radius_scale.is_finite() || radius_scale <= 0.0 {
                    return Err(Error::InvalidParameter(format!(
                        "Epanechnikov radius_scale must be finite and positive, got {radius_scale}"
                    )));
                }
            }
        }
        if !self.min_sigma_cells.is_finite() || self.min_sigma_cells < 0.0 {
            return Err(Error::InvalidParameter(format!(
                "min_sigma_cells must be finite and non-negative, got {}",
                self.min_sigma_cells
            )));
        }
        Ok(())
    }
}

impl Estimator for DifferentialEstimator {
    fn estimate(&self, grid: &MapGrid, samples: &[RaySample], _mesh: Option<&TubeMesh>) -> Result<IrradianceMap> {
        let Some(footprints) = &self.footprints else {
            return Err(Error::InvalidParameter(
                "DifferentialEstimator::estimate requires attached footprints (use with_footprints or estimate_differentials)"
                    .into(),
            ));
        };
        if footprints.len() != samples.len() {
            return Err(Error::InvalidParameter(format!(
                "attached footprints length ({}) does not match samples length ({})",
                footprints.len(),
                samples.len()
            )));
        }
        let mut hits = Vec::with_capacity(samples.len());
        for (sample, fp) in samples.iter().zip(footprints) {
            if let (Some(hit), Some(footprint)) = (sample.hit, *fp) {
                hits.push(DifferentialHit {
                    hit,
                    energy: sample.energy,
                    footprint,
                });
            }
        }
        self.estimate_hits(grid, &hits)
    }

    fn prefers_differentials(&self) -> bool {
        true
    }

    fn estimate_differentials(&self, grid: &MapGrid, hits: &[DifferentialHit]) -> Result<IrradianceMap> {
        self.estimate_hits(grid, hits)
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct SplatTally {
    hit_energy: f64,
    in_grid_energy: f64,
    outside_energy: f64,
    folded_hits: usize,
    folded_energy: f64,
    invalid_rays: usize,
    invalid_energy: f64,
}

impl SplatTally {
    #[inline]
    fn add(&mut self, other: &Self) {
        self.hit_energy += other.hit_energy;
        self.in_grid_energy += other.in_grid_energy;
        self.outside_energy += other.outside_energy;
        self.folded_hits += other.folded_hits;
        self.folded_energy += other.folded_energy;
        self.invalid_rays += other.invalid_rays;
        self.invalid_energy += other.invalid_energy;
    }
}

/// Splats one [`DifferentialHit`] into cell-energy buffer `bins`.
#[inline]
fn splat_one(
    est: &DifferentialEstimator,
    grid: &MapGrid,
    hit: &DifferentialHit,
    bins: &mut [f64],
    tally: &mut SplatTally,
) {
    let energy = hit.energy;
    tally.hit_energy += energy;
    if !hit.footprint.valid {
        tally.invalid_rays += 1;
        tally.invalid_energy += energy;
        return;
    }
    if hit.footprint.folded {
        tally.folded_hits += 1;
        tally.folded_energy += energy;
    }
    if energy == 0.0 {
        return;
    }

    let dx = grid.dx();
    let dy = grid.dy();
    let cell_min = dx.min(dy);
    let du = hit.footprint.du;
    let dv = hit.footprint.dv;

    let (scale, r_cut, is_gaussian) = match est.kernel {
        FootprintKernel::Gaussian {
            sigma_scale,
            cutoff_sigma,
        } => (sigma_scale, cutoff_sigma, true),
        FootprintKernel::Epanechnikov { radius_scale } => (radius_scale, 1.0, false),
    };
    let s2 = scale * scale;
    let a = s2 * (du.x * du.x + dv.x * dv.x);
    let b = s2 * (du.x * du.y + dv.x * dv.y);
    let c = s2 * (du.y * du.y + dv.y * dv.y);

    // Floor variance in mm² so sub-cell and caustic footprints stay positive-definite.
    let floor_scale = if is_gaussian {
        est.min_sigma_cells
    } else {
        est.min_sigma_cells * 2.0
    };
    let floor_var = (floor_scale * cell_min).max(1e-12).powi(2);

    let (ma, mb, mc, det_m) = regularize_cov2(a, b, c, floor_var);
    if !(det_m > 0.0 && det_m.is_finite()) {
        // Fallback for non-finite footprint.
        if deposit_energy(grid, SubBin::CloudInCell, hit.hit, energy, bins) {
            tally.in_grid_energy += energy;
        } else {
            tally.outside_energy += energy;
        }
        return;
    }

    let inv_det = 1.0 / det_m;
    let inv_a = mc * inv_det;
    let inv_b = -mb * inv_det;
    let inv_c = ma * inv_det;

    let half_x = r_cut * ma.sqrt();
    let half_y = r_cut * mc.sqrt();
    let r_cut2 = r_cut * r_cut;

    let (x0, _) = grid.x_mm;
    let (y0, _) = grid.y_mm;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let nx_i = grid.nx as i64;
    let ny_i = grid.ny as i64;

    // Cell centre i is at x0 + (i + 0.5) * dx, so |x_i - hit.x| <= half_x
    // corresponds to i in [floor((hit.x - half_x - x0)/dx - 0.5) + 1, ...].
    #[allow(clippy::cast_possible_truncation)]
    let ix_lo = ((hit.hit.x - half_x - x0) * inv_dx - 0.5).ceil() as i64;
    #[allow(clippy::cast_possible_truncation)]
    let ix_hi = ((hit.hit.x + half_x - x0) * inv_dx - 0.5).floor() as i64;
    #[allow(clippy::cast_possible_truncation)]
    let iy_lo = ((hit.hit.y - half_y - y0) * inv_dy - 0.5).ceil() as i64;
    #[allow(clippy::cast_possible_truncation)]
    let iy_hi = ((hit.hit.y + half_y - y0) * inv_dy - 0.5).floor() as i64;

    // Entire support lies outside the grid.
    if ix_hi < 0 || ix_lo >= nx_i || iy_hi < 0 || iy_lo >= ny_i {
        tally.outside_energy += energy;
        return;
    }

    let gx_lo = ix_lo.max(0);
    let gx_hi = ix_hi.min(nx_i - 1);
    let gy_lo = iy_lo.max(0);
    let gy_hi = iy_hi.min(ny_i - 1);

    let fully_inside = ix_lo >= 0 && ix_hi < nx_i && iy_lo >= 0 && iy_hi < ny_i;

    // Pass 1: accumulate discrete weight inside the grid.
    let mut w_in = 0.0_f64;
    for iy in gy_lo..=gy_hi {
        #[allow(clippy::cast_precision_loss)]
        let ry = y0 + (iy as f64 + 0.5) * dy - hit.hit.y;
        let qy = inv_c * ry * ry;
        let two_b_ry = 2.0 * inv_b * ry;
        for ix in gx_lo..=gx_hi {
            #[allow(clippy::cast_precision_loss)]
            let rx = x0 + (ix as f64 + 0.5) * dx - hit.hit.x;
            let q2 = inv_a * rx * rx + two_b_ry * rx + qy;
            if q2 < r_cut2 {
                w_in += eval_kernel(q2, is_gaussian);
            }
        }
    }

    if w_in <= 0.0 {
        // Sub-cell support missed every cell centre: fall back to CloudInCell.
        if deposit_energy(grid, SubBin::CloudInCell, hit.hit, energy, bins) {
            tally.in_grid_energy += energy;
        } else {
            tally.outside_energy += energy;
        }
        return;
    }

    let w_total = if fully_inside {
        w_in
    } else {
        let box_cells = (ix_hi - ix_lo + 1).saturating_mul(iy_hi - iy_lo + 1);
        if box_cells <= MAX_EXPLICIT_OUTSIDE_CELLS {
            let mut w_out = 0.0_f64;
            for iy in iy_lo..=iy_hi {
                #[allow(clippy::cast_precision_loss)]
                let ry = y0 + (iy as f64 + 0.5) * dy - hit.hit.y;
                let qy = inv_c * ry * ry;
                let two_b_ry = 2.0 * inv_b * ry;
                let y_in = iy >= 0 && iy < ny_i;
                for ix in ix_lo..=ix_hi {
                    if y_in && ix >= 0 && ix < nx_i {
                        continue;
                    }
                    #[allow(clippy::cast_precision_loss)]
                    let rx = x0 + (ix as f64 + 0.5) * dx - hit.hit.x;
                    let q2 = inv_a * rx * rx + two_b_ry * rx + qy;
                    if q2 < r_cut2 {
                        w_out += eval_kernel(q2, is_gaussian);
                    }
                }
            }
            w_in + w_out
        } else {
            // Continuous integral fallback for huge grazing footprints.
            let cont_int = if is_gaussian {
                core::f64::consts::TAU * det_m.sqrt() * (1.0 - (-0.5 * r_cut2).exp())
            } else {
                core::f64::consts::FRAC_PI_2 * det_m.sqrt()
            };
            w_in.max(cont_int / grid.cell_area())
        }
    };

    // Pass 2: deposit normalized energy into in-grid cells.
    let scale_e = energy / w_total;
    for iy in gy_lo..=gy_hi {
        #[allow(clippy::cast_precision_loss)]
        let ry = y0 + (iy as f64 + 0.5) * dy - hit.hit.y;
        let qy = inv_c * ry * ry;
        let two_b_ry = 2.0 * inv_b * ry;
        #[allow(clippy::cast_sign_loss)]
        let row = (iy as usize) * grid.nx;
        for ix in gx_lo..=gx_hi {
            #[allow(clippy::cast_precision_loss)]
            let rx = x0 + (ix as f64 + 0.5) * dx - hit.hit.x;
            let q2 = inv_a * rx * rx + two_b_ry * rx + qy;
            if q2 < r_cut2 {
                let w = eval_kernel(q2, is_gaussian);
                #[allow(clippy::cast_sign_loss)]
                {
                    bins[row + ix as usize] += scale_e * w;
                }
            }
        }
    }

    let frac_in = w_in / w_total;
    tally.in_grid_energy += energy * frac_in;
    tally.outside_energy += energy * (1.0 - frac_in);
}

#[inline]
fn eval_kernel(q2: f64, is_gaussian: bool) -> f64 {
    if is_gaussian { (-0.5 * q2).exp() } else { 1.0 - q2 }
}

/// Ensures both eigenvalues of the symmetric 2×2 covariance `[[a, b], [b, c]]`
/// are at least `floor_var`. When already well above the floor, returns the
/// original matrix untouched.
#[inline]
fn regularize_cov2(a: f64, b: f64, c: f64, floor_var: f64) -> (f64, f64, f64, f64) {
    let tr = a + c;
    let diff = a - c;
    let disc = (diff * diff + 4.0 * b * b).sqrt();
    let lam1 = 0.5 * (tr + disc);
    let lam2 = 0.5 * (tr - disc);
    if lam2 >= floor_var {
        return (a, b, c, a * c - b * b);
    }
    let l1 = lam1.max(floor_var);
    let l2 = floor_var;
    if disc <= 1e-30 {
        return (l1, 0.0, l2, l1 * l2);
    }
    // Reconstruct from principal eigenvector (cos θ, sin θ) of lam1.
    let (vx, vy) = if a >= c {
        let x = 0.5 * (diff + disc);
        let len = (x * x + b * b).sqrt();
        if len > 0.0 { (x / len, b / len) } else { (1.0, 0.0) }
    } else {
        let y = 0.5 * (-diff + disc);
        let len = (b * b + y * y).sqrt();
        if len > 0.0 { (b / len, y / len) } else { (0.0, 1.0) }
    };
    let ma = l1 * vx * vx + l2 * vy * vy;
    let mb = (l1 - l2) * vx * vy;
    let mc = l1 * vy * vy + l2 * vx * vx;
    (ma, mb, mc, l1 * l2)
}

/// Two-sided 95 % Student-t critical value `t_{0.975, df}` for `df >= 1`.
///
/// Exact tabulated values for `df <= 30`, and the Cornish-Fisher asymptotic
/// expansion in `1/df` (accurate to `< 1e-4`) for `df > 30`, converging to
/// `z_{0.975} = 1.9599639845` as `df → ∞`.
#[must_use]
pub fn student_t_95(df: usize) -> f64 {
    const TABLE: [f64; 30] = [
        12.706204736, // df = 1
        4.302652730,  // df = 2
        3.182446305,  // df = 3
        2.776445105,  // df = 4
        2.570581836,  // df = 5
        2.446911851,  // df = 6
        2.364624252,  // df = 7
        2.306004135,  // df = 8
        2.262157163,  // df = 9
        2.228138852,  // df = 10
        2.200985160,  // df = 11
        2.178812830,  // df = 12
        2.160368656,  // df = 13
        2.144786688,  // df = 14
        2.131449546,  // df = 15
        2.119905299,  // df = 16
        2.109815578,  // df = 17
        2.100922040,  // df = 18
        2.093024054,  // df = 19
        2.085963447,  // df = 20
        2.079613845,  // df = 21
        2.073873068,  // df = 22
        2.068657610,  // df = 23
        2.063898562,  // df = 24
        2.059538553,  // df = 25
        2.055529439,  // df = 26
        2.051830516,  // df = 27
        2.048407142,  // df = 28
        2.045229642,  // df = 29
        2.042272456,  // df = 30
    ];
    if df == 0 {
        return f64::INFINITY;
    }
    if df <= TABLE.len() {
        return TABLE[df - 1];
    }
    #[allow(clippy::cast_precision_loss)]
    let v = df as f64;
    let z = 1.959_963_984_540_054_f64;
    let z2 = z * z;
    let g1 = (z * (z2 + 1.0)) / 4.0;
    let g2 = (z * (5.0 * z2 * z2 + 16.0 * z2 + 3.0)) / 96.0;
    let g3 = (z * (3.0 * z2.powi(3) + 19.0 * z2 * z2 + 17.0 * z2 - 15.0)) / 384.0;
    z + g1 / v + g2 / (v * v) + g3 / (v * v * v)
}

/// Stochastic irradiance map averaged across independent batches, with
/// per-cell Student-t 95 % confidence intervals.
#[derive(Debug, Clone, PartialEq)]
pub struct BatchIrradianceEstimate {
    /// Mean irradiance map across all batches.
    pub mean: IrradianceMap,
    /// Per-cell standard error of the mean, in energy per mm².
    pub se: Vec<f64>,
    /// Per-cell 95 % confidence interval half-width (`t_critical * se`), in
    /// energy per mm².
    pub ci_half_width: Vec<f64>,
    /// Number of independent batches averaged.
    pub batches: usize,
    /// Two-sided 95 % Student-t critical value `t_{0.975, batches - 1}`.
    pub t_critical: f64,
    /// Standard error of the integrated in-grid energy across batches.
    pub energy_se: f64,
    /// 95 % CI half-width of the integrated in-grid energy across batches.
    pub energy_ci_half_width: f64,
}

/// Welford online accumulator over independent batch [`IrradianceMap`]s.
#[derive(Debug, Clone)]
pub struct BatchIrradianceAccumulator {
    grid: MapGrid,
    batches: usize,
    mean: Vec<f64>,
    m2: Vec<f64>,
    energy_mean: f64,
    energy_m2: f64,
    hit_energy_sum: f64,
    outside_energy_sum: f64,
    folded_hits: usize,
    folded_energy_sum: f64,
    invalid_rays: usize,
    invalid_energy_sum: f64,
}

impl BatchIrradianceAccumulator {
    /// Creates an empty accumulator for maps on `grid`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `grid` is invalid.
    pub fn new(grid: MapGrid) -> Result<Self> {
        grid.validate()?;
        let n = grid.len();
        Ok(Self {
            grid,
            batches: 0,
            mean: vec![0.0; n],
            m2: vec![0.0; n],
            energy_mean: 0.0,
            energy_m2: 0.0,
            hit_energy_sum: 0.0,
            outside_energy_sum: 0.0,
            folded_hits: 0,
            folded_energy_sum: 0.0,
            invalid_rays: 0,
            invalid_energy_sum: 0.0,
        })
    }

    /// Pushes one independent batch map into the accumulator.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `map.grid` does not match the accumulator's grid.
    pub fn push(&mut self, map: &IrradianceMap) -> Result<()> {
        if map.grid != self.grid || map.values.len() != self.mean.len() {
            return Err(Error::InvalidParameter(
                "batch irradiance map grid does not match accumulator grid".into(),
            ));
        }
        self.batches += 1;
        #[allow(clippy::cast_precision_loss)]
        let inv_b = 1.0 / self.batches as f64;
        for ((m, s2), &x) in self.mean.iter_mut().zip(&mut self.m2).zip(&map.values) {
            let delta = x - *m;
            *m += delta * inv_b;
            let delta2 = x - *m;
            *s2 += delta * delta2;
        }
        let e = map.energy();
        let de = e - self.energy_mean;
        self.energy_mean += de * inv_b;
        self.energy_m2 += de * (e - self.energy_mean);

        self.hit_energy_sum += map.energy_report.hit_energy;
        self.outside_energy_sum += map.energy_report.outside_energy;
        self.folded_hits += map.folds.flipped_tubes;
        self.folded_energy_sum += map.folds.flipped_energy;
        self.invalid_rays += map.energy_report.invalid_rays;
        self.invalid_energy_sum += map.energy_report.invalid_energy;
        Ok(())
    }

    /// Number of batches pushed so far.
    #[must_use]
    pub const fn batches(&self) -> usize {
        self.batches
    }

    /// Finalizes the mean map and Student-t 95 % confidence intervals.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if fewer than 2 batches were pushed.
    pub fn finish(self) -> Result<BatchIrradianceEstimate> {
        if self.batches < 2 {
            return Err(Error::InvalidParameter(format!(
                "batch CI requires at least 2 batches, got {}",
                self.batches
            )));
        }
        #[allow(clippy::cast_precision_loss)]
        let b_f = self.batches as f64;
        let denom = b_f * (b_f - 1.0);
        let t_crit = student_t_95(self.batches - 1);
        let se: Vec<f64> = self.m2.iter().map(|&s2| (s2 / denom).max(0.0).sqrt()).collect();
        let ci_half_width: Vec<f64> = se.iter().map(|&s| t_crit * s).collect();
        let energy_se = (self.energy_m2 / denom).max(0.0).sqrt();
        let energy_ci_half_width = t_crit * energy_se;

        let fold_warn = self.folded_hits > 0;
        let mut warnings = Vec::new();
        if fold_warn {
            warnings.push(format!(
                "light folds over itself (caustic): {} folded ray(s) across {} batches",
                self.folded_hits, self.batches
            ));
        }

        if self.invalid_rays > 0 {
            warnings.push(format!(
                "{} invalid differential ray(s) across {} batches were excluded",
                self.invalid_rays, self.batches
            ));
        }

        let mean = IrradianceMap {
            grid: self.grid,
            values: self.mean,
            uncertainty: None,
            peak_uncertainty: None,
            energy_report: EnergyReport {
                hit_energy: self.hit_energy_sum / b_f,
                tube_energy: 0.0,
                margin_energy: 0.0,
                unmeshed_energy: 0.0,
                unmeshed_rays: 0,
                outside_energy: self.outside_energy_sum / b_f,
                invalid_rays: self.invalid_rays,
                invalid_energy: self.invalid_energy_sum / b_f,
            },
            folds: FoldReport {
                flipped_tubes: self.folded_hits,
                flipped_energy: self.folded_energy_sum / b_f,
                warn: fold_warn,
            },
            sheets: SheetReport::default(),
            warnings,
            peak_is_lower_bound: false,
            integrated_energy: self.energy_mean,
        };

        Ok(BatchIrradianceEstimate {
            mean,
            se,
            ci_half_width,
            batches: self.batches,
            t_critical: t_crit,
            energy_se,
            energy_ci_half_width,
        })
    }
}
