//! Detector irradiance (light-level) maps and estimators.
//!
//! A geometric ray carries energy (power) but no area, so an irradiance map
//! (energy per mm²) on a detector plane must be reconstructed from the traced
//! bundle. This module provides the geometry-only [`Estimator`] interface and
//! two estimators:
//!
//! - [`Binning`]: histogram or cloud-in-cell deposition into grid cells,
//!   divided by cell area. Shared with `taffeta-waveguide`'s eyebox
//!   accumulator.
//! - [`RayTubes`]: piecewise-linear reconstruction over triangles spanned by
//!   neighbouring rays **on the source plane** ([`TubeMesh`]), with mitred
//!   half-tube boundary margins, fold/caustic detection, sheet grouping, and
//!   exact energy accounting.
//! - [`DifferentialEstimator`]: anisotropic footprint splatting from per-ray
//!   differentials (Schjøth et al. 2007).
//! - [`AdaptiveKde`] and [`ProgressiveKde`]: variable-bandwidth Gaussian kernel
//!   density estimation for scattered point clouds with no source topology or
//!   ray differentials (k-NN via `kiddo`, Abramson pilot-density, and
//!   Hachisuka et al. 2008 progressive radius shrink).
//!
//! # Cell-centre convention
//!
//! Each entry `values[iy * nx + ix]` of [`IrradianceMap`] is the estimated
//! irradiance **at the cell centre** `grid.cell_center(ix, iy)`, not a cell
//! average. For [`RayTubes`], [`IrradianceMap::energy`] therefore returns the
//! exact analytic integral of all linear tubes and margin strips inside the
//! grid rather than the raster sum `Σ values * cell_area`.

pub mod binning;
pub mod differentials;
pub mod grid;
pub mod kde;
pub mod mesh;
pub mod tubes;

pub use binning::{Binning, SubBin, axis_weights, cell_of, deposit_energy, deposit_with, fraction_along};
pub use differentials::{
    BatchIrradianceAccumulator, BatchIrradianceEstimate, DifferentialEstimator, DifferentialHit, FootprintKernel,
    student_t_95,
};
pub use grid::MapGrid;
pub use kde::{AdaptiveKde, BandwidthRule, BoundaryHandling, ChannelKdeMap, ProgressiveKde};
pub use mesh::TubeMesh;
pub use tubes::{MARGIN_WARNING_THRESHOLD, RayTubes};

use crate::error::Result;
use crate::types::Vec2;

/// One ray sample supplied to an [`Estimator`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RaySample {
    /// Position of the ray on the source plane, in mm.
    pub source: Vec2,
    /// Position of the ray on the detector plane in detector-local mm, or
    /// `None` if the ray was blocked, vignetted, or missed.
    pub hit: Option<Vec2>,
    /// Power/energy carried by the ray at the detector, with path throughput
    /// already applied.
    pub energy: f64,
    /// Path-signature sheet key. Rays only share a tube when they belong to
    /// the same sheet. For a single-path sequential trace every ray uses the
    /// same key (for example `0`).
    pub sheet: u64,
}

/// One detector hit on a single path-signature sheet, referencing a vertex in
/// the source [`TubeMesh`].
///
/// Used by [`Estimator::estimate_sheets`] when a branching tracer (such as
/// `taffeta-waveguide`) produces multiple detector hits per source ray across
/// different optical paths.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SheetHit {
    /// Index of the source ray in the [`TubeMesh`] (`0..mesh.n_vertices()`).
    pub vertex: u32,
    /// Hit position on the detector plane in detector-local mm.
    pub hit: Vec2,
    /// Power/energy carried by this hit at the detector.
    pub energy: f64,
}

/// Summary of ray-tube sheet and tearing statistics.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SheetReport {
    /// Number of distinct path-signature sheets that had at least one detector
    /// hit.
    pub sheet_count: usize,
    /// Total number of non-degenerate live ray tubes drawn across all sheets.
    pub live_tubes: usize,
    /// Total number of source tubes that tore across all sheets (triangles
    /// where 1 or 2 corners hit a sheet, or where all 3 hit but collapsed to
    /// degenerate detector area).
    pub torn_tubes: usize,
}

/// Energy accounting for an [`IrradianceMap`].
///
/// The buckets are disjoint so no energy is double-counted:
/// - For [`RayTubes`]: `tube_energy` and `margin_energy` are the exact
///   integrals of live tubes and margin strips **inside** the grid;
///   `outside_energy` is the exact integral of live tubes and margin strips
///   that fall **outside** the grid; `unmeshed_energy` is the energy of hit
///   rays that belong to no non-degenerate live tube.
/// - For [`Binning`]: `tube_energy = 0`, `margin_energy = 0`,
///   `unmeshed_energy = 0`, and `outside_energy` is the energy of hits that
///   landed outside the grid extent.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct EnergyReport {
    /// Sum of [`RaySample::energy`] over all samples with `hit.is_some()`.
    pub hit_energy: f64,
    /// Exact integrated energy of live ray tubes inside the grid.
    pub tube_energy: f64,
    /// Exact integrated energy of boundary margin strips inside the grid.
    pub margin_energy: f64,
    /// Sum of [`RaySample::energy`] over hit rays that have no non-degenerate
    /// live tube.
    pub unmeshed_energy: f64,
    /// Number of hit rays that have no non-degenerate live tube.
    pub unmeshed_rays: usize,
    /// Energy of tubes, margins, or binned hits that fell outside the grid
    /// extent.
    pub outside_energy: f64,
    /// Number of hit rays whose ray differential was invalidated by an
    /// unsupported direction-changing interaction (refused rather than splatted).
    pub invalid_rays: usize,
    /// Sum of hit energy over invalidated rays (not splatted onto the map).
    pub invalid_energy: f64,
}

/// Summary of folded (caustic) ray tubes on the detector.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct FoldReport {
    /// Number of live tubes whose detector orientation opposed their sheet's
    /// majority orientation.
    pub flipped_tubes: usize,
    /// Total exact energy (inside + outside the grid) carried by flipped tubes.
    pub flipped_energy: f64,
    /// `true` when at least one fold tube was detected (a caustic). A sheet
    /// that flips as a whole (behind a mirror or a clean focus) does not set
    /// this flag.
    pub warn: bool,
}

/// Estimated irradiance map on a [`MapGrid`].
#[derive(Debug, Clone, PartialEq)]
pub struct IrradianceMap {
    /// Detector grid definition.
    pub grid: MapGrid,
    /// Irradiance in energy per mm², row-major (`iy * nx + ix`), evaluated at
    /// each cell centre.
    pub values: Vec<f64>,
    /// Optional per-cell signed linear-interpolation error estimate at the
    /// same cell centres as [`Self::values`], in energy per mm².
    ///
    /// Populated when [`RayTubes::with_uncertainty`] is enabled; `None`
    /// otherwise. Within each non-fold live ray tube whose three corners admit
    /// a well-conditioned quadratic fit, each cell stores the signed curvature
    /// error estimate
    /// `e(x) ≈ L(x) − f(x) = +½ Σ_{i<j} λᵢ λⱼ eᵢⱼᵀ H(λ) eᵢⱼ`,
    /// where `eᵢⱼ` are the tube's detector edge vectors and `H(λ)` is the
    /// barycentric blend of the three corner Hessians. At a concave-down peak
    /// (`H ≺ 0`), `e(x) ≤ 0` because linear interpolation underestimates the
    /// true peak. Cells covered only by boundary margin strips, fold tubes, or
    /// tubes with an unfit corner receive `0.0`.
    ///
    /// This is a curvature-based **estimate**, not a guaranteed bound.
    pub uncertainty: Option<Vec<f64>>,
    /// Signed curvature error estimate at the peak cell of [`Self::values`],
    /// in energy per mm², or `None` when uncertainty estimation is disabled.
    ///
    /// Follows the same sign convention as [`Self::uncertainty`]: subtracting
    /// `peak_uncertainty` from [`Self::peak`] yields the curvature-corrected
    /// irradiance at the peak cell. This is an estimate, not a bound.
    pub peak_uncertainty: Option<f64>,
    /// Energy breakdown (hits, tubes, margins, unmeshed rays, off-grid).
    pub energy_report: EnergyReport,
    /// Caustic/fold detection summary.
    pub folds: FoldReport,
    /// Sheet and torn-tube bookkeeping summary.
    pub sheets: SheetReport,
    /// Diagnostic warnings (e.g. caustic fold, large boundary margin share, or
    /// KDE peak lower-bound notice).
    pub warnings: Vec<String>,
    /// `true` when [`Self::peak`] is a lower bound on the true peak irradiance
    /// (always `true` for [`AdaptiveKde`] and [`ProgressiveKde`], where finite
    /// kernel smoothing attenuates sharp peaks).
    pub peak_is_lower_bound: bool,
    /// Exact integrated map energy inside the grid.
    pub(crate) integrated_energy: f64,
}

impl IrradianceMap {
    /// Integrated energy on the map (inside the grid).
    ///
    /// For [`RayTubes`], this is the exact analytic integral of all linear
    /// tubes plus boundary margin strips clipped to the grid
    /// (`energy_report.tube_energy + energy_report.margin_energy`), **not**
    /// the raster sum over cell centres. For [`Binning`], this is the sum of
    /// cell energies deposited inside the grid.
    #[must_use]
    #[inline]
    pub fn energy(&self) -> f64 {
        self.integrated_energy
    }

    /// Irradiance at cell `(ix, iy)` in energy per mm², or `None` if out of
    /// bounds.
    #[must_use]
    #[inline]
    pub fn get(&self, ix: usize, iy: usize) -> Option<f64> {
        self.grid.index(ix, iy).and_then(|idx| self.values.get(idx).copied())
    }

    /// Peak irradiance value across all grid cells, or `0.0` if empty.
    #[must_use]
    pub fn peak(&self) -> f64 {
        self.values.iter().copied().fold(0.0_f64, f64::max)
    }

    /// Curvature-corrected cell-centre irradiance values (`values − uncertainty`),
    /// or `None` when uncertainty estimation was not enabled.
    ///
    /// Exact for quadratic irradiance profiles (on non-fold tubes whose corners
    /// are well-conditioned). Because higher-order derivatives are neglected,
    /// this is a second-order **estimate**, not a guaranteed bound. Cells in
    /// boundary margins or fold tubes have zero uncertainty and are returned
    /// unchanged.
    #[must_use]
    pub fn corrected_values(&self) -> Option<Vec<f64>> {
        self.uncertainty
            .as_ref()
            .map(|u| self.values.iter().zip(u).map(|(&v, &e)| v - e).collect())
    }
}

/// Interface for reconstructing an [`IrradianceMap`] from traced ray samples.
///
/// Object-safe so callers can pass `&dyn Estimator`.
pub trait Estimator {
    /// Estimates the irradiance map on `grid` from `samples` and an optional
    /// source-plane [`TubeMesh`].
    ///
    /// - [`Binning`] ignores `mesh`.
    /// - [`RayTubes`] requires `mesh` to be `Some` and returns
    ///   [`crate::Error::InvalidParameter`] when `mesh` is `None`.
    ///
    /// # Errors
    /// [`crate::Error::InvalidParameter`] if the grid is invalid, a required
    /// mesh is missing, or the mesh vertex count does not match `samples.len()`.
    fn estimate(&self, grid: &MapGrid, samples: &[RaySample], mesh: Option<&TubeMesh>) -> Result<IrradianceMap>;

    /// Estimates an irradiance map when each source ray may contribute hits
    /// across multiple path-signature sheets (for example a branching
    /// waveguide).
    ///
    /// `sheets` is a slice of `(sheet_key, hits)` where each
    /// [`SheetHit::vertex`] indexes into `source_points` and `mesh`.
    ///
    /// The default implementation flattens every hit into [`RaySample`]s and
    /// calls [`Self::estimate`] (valid for hit-based estimators such as
    /// [`Binning`]; topology-based estimators such as [`RayTubes`] override
    /// this to share source-plane precomputation and rasterise sheets in
    /// parallel).
    ///
    /// # Errors
    /// [`crate::Error::InvalidParameter`] if the grid is invalid, a required
    /// mesh is missing, `source_points.len()` does not match
    /// `mesh.n_vertices()`, or any hit vertex is out of range.
    fn estimate_sheets(
        &self,
        grid: &MapGrid,
        source_points: &[Vec2],
        sheets: &[(u64, &[SheetHit])],
        mesh: Option<&TubeMesh>,
    ) -> Result<IrradianceMap> {
        let mut samples = Vec::new();
        for &(sheet_key, hits) in sheets {
            for h in hits {
                let &source = source_points.get(h.vertex as usize).ok_or_else(|| {
                    crate::error::Error::InvalidParameter(format!(
                        "sheet hit vertex {} out of range ({})",
                        h.vertex,
                        source_points.len()
                    ))
                })?;
                samples.push(RaySample {
                    source,
                    hit: Some(h.hit),
                    energy: h.energy,
                    sheet: sheet_key,
                });
            }
        }
        self.estimate(grid, &samples, mesh)
    }

    /// Returns `true` when this estimator consumes per-hit ray differentials
    /// ([`Self::estimate_differentials`]) rather than a source-plane
    /// [`TubeMesh`].
    fn prefers_differentials(&self) -> bool {
        false
    }

    /// Estimates an irradiance map from traced hits carrying ray-differential
    /// footprints ([`DifferentialHit`]).
    ///
    /// [`DifferentialEstimator`] overrides this with anisotropic footprint
    /// splatting. The default implementation converts each hit into a
    /// [`RaySample`] and delegates to [`Self::estimate`] (valid for
    /// [`Binning`]).
    ///
    /// # Errors
    /// [`crate::Error::InvalidParameter`] if the grid is invalid or the
    /// estimator requires a [`TubeMesh`].
    fn estimate_differentials(&self, grid: &MapGrid, hits: &[DifferentialHit]) -> Result<IrradianceMap> {
        let samples: Vec<RaySample> = hits
            .iter()
            .map(|h| RaySample {
                source: Vec2::zeros(),
                hit: Some(h.hit),
                energy: h.energy,
                sheet: 0,
            })
            .collect();
        self.estimate(grid, &samples, None)
    }
}
