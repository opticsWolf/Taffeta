//! Light-level (irradiance) maps and estimators: binning, ray tubes, ray
//! differentials, and adaptive / progressive KDE.
//!
//! Wraps [`taffeta::core::irradiance`] directly: every array crosses as a
//! NumPy `float64` array and every estimation releases the GIL.

use numpy::{PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use taffeta::core::Vec2;
use taffeta::core::irradiance::kde::{
    DEFAULT_ABRAMSON_PILOT_SCALE, DEFAULT_ABRAMSON_SENSITIVITY, DEFAULT_CUTOFF_SIGMA, DEFAULT_KNN_K, DEFAULT_KNN_SCALE,
    DEFAULT_MIN_SIGMA_CELLS, DEFAULT_PROGRESSIVE_ALPHA,
};
use taffeta::core::irradiance::{
    AdaptiveKde as CoreAdaptiveKde, BandwidthRule as CoreBandwidthRule,
    BatchIrradianceEstimate as CoreBatchIrradianceEstimate, Binning as CoreBinning,
    BoundaryHandling as CoreBoundaryHandling, DifferentialEstimator as CoreDifferentialEstimator,
    EnergyReport as CoreEnergyReport, Estimator, FoldReport as CoreFoldReport, FootprintKernel as CoreFootprintKernel,
    IrradianceMap as CoreIrradianceMap, MARGIN_WARNING_THRESHOLD, MapGrid as CoreMapGrid,
    ProgressiveKde as CoreProgressiveKde, RaySample, RayTubes as CoreRayTubes, SheetReport as CoreSheetReport,
    SubBin as CoreSubBin, TubeMesh,
};

use crate::convert::{array2_flat, borrowed_rows, rows1};
use crate::error;

/// A regular 2-D detector grid in detector-local millimetres.
#[pyclass(module = "taffeta", name = "MapGrid", frozen)]
#[derive(Clone, Copy)]
pub struct MapGrid {
    /// The engine's grid.
    pub(crate) inner: CoreMapGrid,
}

#[pymethods]
impl MapGrid {
    /// Creates and validates a detector grid over `x_mm` × `y_mm` with `nx × ny`
    /// cells.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] if either cell count is zero or
    /// either extent is non-positive or non-finite.
    #[new]
    fn new(x_mm: (f64, f64), y_mm: (f64, f64), nx: usize, ny: usize) -> PyResult<Self> {
        Ok(Self {
            inner: CoreMapGrid::new(x_mm, y_mm, nx, ny).map_err(error::core)?,
        })
    }

    /// Builds a square grid around an `(n, 2)` array of hit points in mm.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] if `points` is empty or any
    /// coordinate or parameter is invalid.
    #[staticmethod]
    #[pyo3(signature = (points, nx, ny, padding_fraction = 0.05, min_span_mm = 1.0))]
    fn around_points(
        points: PyReadonlyArray2<'_, f64>,
        nx: usize,
        ny: usize,
        padding_fraction: f64,
        min_span_mm: f64,
    ) -> PyResult<Self> {
        let flat = borrowed_rows(&points, 2, "points")?;
        let pts: Vec<Vec2> = flat.as_chunks::<2>().0.iter().map(|c| Vec2::new(c[0], c[1])).collect();
        Ok(Self {
            inner: CoreMapGrid::around_points(&pts, nx, ny, padding_fraction, min_span_mm).map_err(error::core)?,
        })
    }

    /// Extent along detector-local `x` in mm `(min_x, max_x)`.
    #[getter]
    fn x_mm(&self) -> (f64, f64) {
        self.inner.x_mm
    }

    /// Extent along detector-local `y` in mm `(min_y, max_y)`.
    #[getter]
    fn y_mm(&self) -> (f64, f64) {
        self.inner.y_mm
    }

    /// Number of cells along `x`.
    #[getter]
    fn nx(&self) -> usize {
        self.inner.nx
    }

    /// Number of cells along `y`.
    #[getter]
    fn ny(&self) -> usize {
        self.inner.ny
    }

    /// Cell width along `x`, in mm.
    #[getter]
    fn dx(&self) -> f64 {
        self.inner.dx()
    }

    /// Cell height along `y`, in mm.
    #[getter]
    fn dy(&self) -> f64 {
        self.inner.dy()
    }

    /// Area of one cell (`dx * dy`), in mm².
    #[getter]
    fn cell_area(&self) -> f64 {
        self.inner.cell_area()
    }

    /// Matplotlib-compatible `(x_min, x_max, y_min, y_max)` extent in mm.
    #[getter]
    fn extent(&self) -> (f64, f64, f64, f64) {
        (
            self.inner.x_mm.0,
            self.inner.x_mm.1,
            self.inner.y_mm.0,
            self.inner.y_mm.1,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "<MapGrid {}x{} x={:?} y={:?} mm>",
            self.inner.nx, self.inner.ny, self.inner.x_mm, self.inner.y_mm
        )
    }
}

/// Sub-bin deposition rule for [`Binning`].
#[pyclass(module = "taffeta", name = "SubBin", frozen)]
#[derive(Clone, Copy)]
pub struct SubBin {
    /// The engine's rule.
    pub(crate) inner: CoreSubBin,
}

#[pymethods]
impl SubBin {
    /// Deposits each hit into the single cell that contains it.
    #[staticmethod]
    fn nearest() -> Self {
        Self {
            inner: CoreSubBin::Nearest,
        }
    }

    /// Bilinear cloud-in-cell deposition across the four surrounding cell centres.
    #[staticmethod]
    fn cloud_in_cell() -> Self {
        Self {
            inner: CoreSubBin::CloudInCell,
        }
    }

    fn __repr__(&self) -> String {
        format!("<SubBin {:?}>", self.inner)
    }
}

/// Disjoint energy accounting buckets for an [`IrradianceMap`].
#[pyclass(module = "taffeta", name = "EnergyReport", frozen)]
#[derive(Clone, Copy)]
pub struct EnergyReport {
    /// The engine's report.
    pub(crate) inner: CoreEnergyReport,
}

#[pymethods]
impl EnergyReport {
    /// Total energy carried by all detector hits.
    #[getter]
    fn hit_energy(&self) -> f64 {
        self.inner.hit_energy
    }

    /// Exact integrated energy of live ray tubes inside the grid.
    #[getter]
    fn tube_energy(&self) -> f64 {
        self.inner.tube_energy
    }

    /// Exact integrated energy of boundary margin strips inside the grid.
    #[getter]
    fn margin_energy(&self) -> f64 {
        self.inner.margin_energy
    }

    /// Energy of hit rays that belonged to no non-degenerate live tube.
    #[getter]
    fn unmeshed_energy(&self) -> f64 {
        self.inner.unmeshed_energy
    }

    /// Number of hit rays that belonged to no non-degenerate live tube.
    #[getter]
    fn unmeshed_rays(&self) -> usize {
        self.inner.unmeshed_rays
    }

    /// Energy that landed outside the detector grid extent.
    #[getter]
    fn outside_energy(&self) -> f64 {
        self.inner.outside_energy
    }

    /// Number of hit rays refused because their ray differential was invalid.
    #[getter]
    fn invalid_rays(&self) -> usize {
        self.inner.invalid_rays
    }

    /// Sum of energy over invalidated differential rays (excluded from the map).
    #[getter]
    fn invalid_energy(&self) -> f64 {
        self.inner.invalid_energy
    }

    fn __repr__(&self) -> String {
        format!(
            "<EnergyReport hit={:.6} outside={:.6} invalid={}>",
            self.inner.hit_energy, self.inner.outside_energy, self.inner.invalid_rays
        )
    }
}

/// Caustic/fold detection summary for an [`IrradianceMap`].
#[pyclass(module = "taffeta", name = "FoldReport", frozen)]
#[derive(Clone, Copy)]
pub struct FoldReport {
    /// The engine's report.
    pub(crate) inner: CoreFoldReport,
}

#[pymethods]
impl FoldReport {
    /// Number of folded tubes or folded differential hits.
    #[getter]
    fn flipped_tubes(&self) -> usize {
        self.inner.flipped_tubes
    }

    /// Total energy carried by folded tubes or hits.
    #[getter]
    fn flipped_energy(&self) -> f64 {
        self.inner.flipped_energy
    }

    /// Whether a caustic fold warning was raised.
    #[getter]
    fn warn(&self) -> bool {
        self.inner.warn
    }

    fn __repr__(&self) -> String {
        format!(
            "<FoldReport flipped={} energy={:.6} warn={}>",
            self.inner.flipped_tubes, self.inner.flipped_energy, self.inner.warn
        )
    }
}

/// Ray-tube sheet and tearing statistics for an [`IrradianceMap`].
#[pyclass(module = "taffeta", name = "SheetReport", frozen)]
#[derive(Clone, Copy)]
pub struct SheetReport {
    /// The engine's report.
    pub(crate) inner: CoreSheetReport,
}

#[pymethods]
impl SheetReport {
    /// Number of distinct path-signature sheets that had at least one hit.
    #[getter]
    fn sheet_count(&self) -> usize {
        self.inner.sheet_count
    }

    /// Total number of non-degenerate live tubes drawn across all sheets.
    #[getter]
    fn live_tubes(&self) -> usize {
        self.inner.live_tubes
    }

    /// Total number of source tubes that tore across all sheets.
    #[getter]
    fn torn_tubes(&self) -> usize {
        self.inner.torn_tubes
    }

    fn __repr__(&self) -> String {
        format!(
            "<SheetReport sheets={} live={} torn={}>",
            self.inner.sheet_count, self.inner.live_tubes, self.inner.torn_tubes
        )
    }
}

/// Estimated 2-D irradiance map on a [`MapGrid`].
#[pyclass(module = "taffeta", name = "IrradianceMap", frozen)]
#[derive(Clone)]
pub struct IrradianceMap {
    /// The engine's map.
    pub(crate) inner: CoreIrradianceMap,
}

#[pymethods]
impl IrradianceMap {
    /// The detector grid definition.
    #[getter]
    fn grid(&self) -> MapGrid {
        MapGrid { inner: self.inner.grid }
    }

    /// Cell-centre irradiance values in energy/mm², shape `(ny, nx)`.
    #[getter]
    fn values(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.values.clone(),
            self.inner.grid.ny,
            self.inner.grid.nx,
            "irradiance map",
        )
    }

    /// Optional per-cell curvature uncertainty estimate in energy/mm², shape
    /// `(ny, nx)`, or `None` when uncertainty estimation was not enabled.
    #[getter]
    fn uncertainty(&self, py: Python<'_>) -> PyResult<Option<Py<PyArray2<f64>>>> {
        match &self.inner.uncertainty {
            Some(u) => Ok(Some(array2_flat(
                py,
                u.clone(),
                self.inner.grid.ny,
                self.inner.grid.nx,
                "irradiance uncertainty",
            )?)),
            None => Ok(None),
        }
    }

    /// Curvature-corrected cell-centre irradiance (`values - uncertainty`),
    /// shape `(ny, nx)`, or `None` when uncertainty estimation was disabled.
    #[getter]
    fn corrected_values(&self, py: Python<'_>) -> PyResult<Option<Py<PyArray2<f64>>>> {
        match self.inner.corrected_values() {
            Some(v) => Ok(Some(array2_flat(
                py,
                v,
                self.inner.grid.ny,
                self.inner.grid.nx,
                "corrected irradiance map",
            )?)),
            None => Ok(None),
        }
    }

    /// Matplotlib-compatible `(x_min, x_max, y_min, y_max)` extent in mm.
    #[getter]
    fn extent(&self) -> (f64, f64, f64, f64) {
        let g = &self.inner.grid;
        (g.x_mm.0, g.x_mm.1, g.y_mm.0, g.y_mm.1)
    }

    /// Integrated energy on the map (inside the grid).
    #[getter]
    fn energy(&self) -> f64 {
        self.inner.energy()
    }

    /// Peak irradiance value across all cells, in energy/mm².
    #[getter]
    fn peak(&self) -> f64 {
        self.inner.peak()
    }

    /// Signed curvature error estimate at the peak cell, or `None`.
    #[getter]
    fn peak_uncertainty(&self) -> Option<f64> {
        self.inner.peak_uncertainty
    }

    /// `True` when `peak` is reported as a lower bound (always `True` for KDE).
    #[getter]
    fn peak_is_lower_bound(&self) -> bool {
        self.inner.peak_is_lower_bound
    }

    /// Disjoint energy accounting breakdown.
    #[getter]
    fn energy_report(&self) -> EnergyReport {
        EnergyReport {
            inner: self.inner.energy_report,
        }
    }

    /// Caustic / fold detection summary.
    #[getter]
    fn folds(&self) -> FoldReport {
        FoldReport {
            inner: self.inner.folds,
        }
    }

    /// Ray-tube sheet and tearing summary.
    #[getter]
    fn sheets(&self) -> SheetReport {
        SheetReport {
            inner: self.inner.sheets,
        }
    }

    /// Diagnostic warnings emitted by the estimator.
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.inner.warnings.clone()
    }

    fn __repr__(&self) -> String {
        format!(
            "<IrradianceMap {}x{} peak={:.6} energy={:.6}>",
            self.inner.grid.nx,
            self.inner.grid.ny,
            self.inner.peak(),
            self.inner.energy()
        )
    }
}

/// Stochastic batch irradiance estimate with per-cell Student-t 95 % CI.
#[pyclass(module = "taffeta", name = "BatchIrradianceEstimate", frozen)]
pub struct BatchIrradianceEstimate {
    /// The engine's batch estimate.
    pub(crate) inner: CoreBatchIrradianceEstimate,
}

#[pymethods]
impl BatchIrradianceEstimate {
    /// Mean irradiance map across all batches.
    #[getter]
    fn mean(&self) -> IrradianceMap {
        IrradianceMap {
            inner: self.inner.mean.clone(),
        }
    }

    /// Per-cell standard error in energy/mm², shape `(ny, nx)`.
    #[getter]
    fn se(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.se.clone(),
            self.inner.mean.grid.ny,
            self.inner.mean.grid.nx,
            "batch irradiance SE",
        )
    }

    /// Per-cell 95 % Student-t CI half-width (`t_critical * se`), shape `(ny, nx)`.
    #[getter]
    fn ci_half_width(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.ci_half_width.clone(),
            self.inner.mean.grid.ny,
            self.inner.mean.grid.nx,
            "batch irradiance CI half-width",
        )
    }

    /// Number of independent batches accumulated.
    #[getter]
    fn batches(&self) -> usize {
        self.inner.batches
    }

    /// Two-sided 95 % Student-t critical value for `batches - 1` degrees of freedom.
    #[getter]
    fn t_critical(&self) -> f64 {
        self.inner.t_critical
    }

    /// Standard error of the total in-grid energy.
    #[getter]
    fn energy_se(&self) -> f64 {
        self.inner.energy_se
    }

    /// 95 % Student-t CI half-width of the total in-grid energy.
    #[getter]
    fn energy_ci_half_width(&self) -> f64 {
        self.inner.energy_ci_half_width
    }

    fn __repr__(&self) -> String {
        format!(
            "<BatchIrradianceEstimate batches={} energy={:.6}±{:.6}>",
            self.inner.batches,
            self.inner.mean.energy(),
            self.inner.energy_ci_half_width
        )
    }
}

/// Histogram / cloud-in-cell binning irradiance estimator.
#[pyclass(module = "taffeta", name = "Binning", frozen)]
#[derive(Clone, Copy)]
pub struct Binning {
    /// The engine's binning estimator.
    pub(crate) inner: CoreBinning,
}

#[pymethods]
impl Binning {
    /// Creates a binning estimator with the given [`SubBin`] mode (default `nearest`).
    #[new]
    #[pyo3(signature = (mode = None))]
    fn new(mode: Option<&SubBin>) -> Self {
        Self {
            inner: CoreBinning::new(mode.map_or(CoreSubBin::Nearest, |m| m.inner)),
        }
    }

    /// Nearest-cell binning estimator.
    #[staticmethod]
    fn nearest() -> Self {
        Self {
            inner: CoreBinning::nearest(),
        }
    }

    /// Cloud-in-cell (bilinear) binning estimator.
    #[staticmethod]
    fn cloud_in_cell() -> Self {
        Self {
            inner: CoreBinning::cloud_in_cell(),
        }
    }

    /// Estimates an irradiance map from `(n, 2)` hit coordinates and `(n,)` energies.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] or `ValueError` for invalid inputs.
    fn estimate_points(
        &self,
        py: Python<'_>,
        grid: &MapGrid,
        points: PyReadonlyArray2<'_, f64>,
        energies: PyReadonlyArray1<'_, f64>,
    ) -> PyResult<IrradianceMap> {
        let samples = points_to_samples(&points, &energies)?;
        let g = grid.inner;
        let est = self.inner;
        let map = py.detach(|| est.estimate(&g, &samples, None).map_err(error::core))?;
        Ok(IrradianceMap { inner: map })
    }

    fn __repr__(&self) -> String {
        format!("<Binning {:?}>", self.inner.mode)
    }
}

/// Piecewise-linear ray-tube irradiance estimator over source-plane triangles.
#[pyclass(module = "taffeta", name = "RayTubes", frozen)]
#[derive(Clone, Copy)]
pub struct RayTubes {
    /// The engine's ray-tube estimator.
    pub(crate) inner: CoreRayTubes,
}

#[pymethods]
impl RayTubes {
    /// Creates a ray-tube estimator.
    #[new]
    #[pyo3(signature = (compute_uncertainty = false, margin_warning_threshold = MARGIN_WARNING_THRESHOLD))]
    fn new(compute_uncertainty: bool, margin_warning_threshold: f64) -> Self {
        Self {
            inner: CoreRayTubes::new()
                .with_uncertainty(compute_uncertainty)
                .with_margin_warning_threshold(margin_warning_threshold),
        }
    }

    /// Returns a copy with curvature-based uncertainty estimation enabled or disabled.
    #[must_use]
    #[pyo3(signature = (enabled = true))]
    fn with_uncertainty(&self, enabled: bool) -> Self {
        Self {
            inner: self.inner.with_uncertainty(enabled),
        }
    }

    /// Estimates an irradiance map on `grid` from a rectangular `nx_src × ny_src`
    /// source grid (`(n, 2)` source points, `(n, 2)` hit points, `(n,)` energies).
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] or `ValueError` for invalid shapes.
    #[allow(clippy::too_many_arguments)]
    fn estimate_rectangular(
        &self,
        py: Python<'_>,
        grid: &MapGrid,
        source_points: PyReadonlyArray2<'_, f64>,
        hit_points: PyReadonlyArray2<'_, f64>,
        energies: PyReadonlyArray1<'_, f64>,
        nx_src: usize,
        ny_src: usize,
    ) -> PyResult<IrradianceMap> {
        let src = borrowed_rows(&source_points, 2, "source_points")?;
        let hit = borrowed_rows(&hit_points, 2, "hit_points")?;
        let e = rows1(&energies, "energies")?;
        let n = e.len();
        if src.len() != 2 * n || hit.len() != 2 * n {
            return Err(error::argument(format!(
                "source_points ({}), hit_points ({}), and energies ({n}) must have the same length",
                src.len() / 2,
                hit.len() / 2
            )));
        }
        let samples: Vec<RaySample> = src
            .as_chunks::<2>()
            .0
            .iter()
            .zip(hit.as_chunks::<2>().0.iter())
            .zip(&e)
            .map(|((s, h), &energy)| {
                let hit_opt = if h[0].is_finite() && h[1].is_finite() {
                    Some(Vec2::new(h[0], h[1]))
                } else {
                    None
                };
                RaySample {
                    source: Vec2::new(s[0], s[1]),
                    hit: hit_opt,
                    energy,
                    sheet: 0,
                }
            })
            .collect();
        let g = grid.inner;
        let est = self.inner;
        let map = py.detach(|| {
            let mesh = TubeMesh::rectangular(nx_src, ny_src);
            est.estimate(&g, &samples, Some(&mesh)).map_err(error::core)
        })?;
        Ok(IrradianceMap { inner: map })
    }

    fn __repr__(&self) -> String {
        format!("<RayTubes uncertainty={}>", self.inner.compute_uncertainty)
    }
}

/// Anisotropic elliptical footprint kernel for [`DifferentialEstimator`].
#[pyclass(module = "taffeta", name = "FootprintKernel", frozen)]
#[derive(Clone, Copy)]
pub struct FootprintKernel {
    /// The engine's kernel.
    pub(crate) inner: CoreFootprintKernel,
}

#[pymethods]
impl FootprintKernel {
    /// 2-D anisotropic Gaussian kernel (default `sigma_scale=0.7`, `cutoff_sigma=3.5`).
    #[staticmethod]
    #[pyo3(signature = (sigma_scale = 0.7, cutoff_sigma = 3.5))]
    fn gaussian(sigma_scale: f64, cutoff_sigma: f64) -> Self {
        Self {
            inner: CoreFootprintKernel::Gaussian {
                sigma_scale,
                cutoff_sigma,
            },
        }
    }

    /// Compactly supported 2-D anisotropic Epanechnikov kernel (default `radius_scale=1.5`).
    #[staticmethod]
    #[pyo3(signature = (radius_scale = 1.5))]
    fn epanechnikov(radius_scale: f64) -> Self {
        Self {
            inner: CoreFootprintKernel::Epanechnikov { radius_scale },
        }
    }

    fn __repr__(&self) -> String {
        format!("<FootprintKernel {:?}>", self.inner)
    }
}

/// Photon-differentials anisotropic footprint irradiance estimator (Schjøth et al. 2007).
#[pyclass(module = "taffeta", name = "DifferentialEstimator", frozen)]
#[derive(Clone)]
pub struct DifferentialEstimator {
    /// The engine's differential estimator.
    pub(crate) inner: CoreDifferentialEstimator,
}

#[pymethods]
impl DifferentialEstimator {
    /// Creates a differential estimator with the default anisotropic Gaussian kernel.
    #[new]
    #[pyo3(signature = (kernel = None, min_sigma_cells = 0.35))]
    fn new(kernel: Option<&FootprintKernel>, min_sigma_cells: f64) -> Self {
        let mut est = CoreDifferentialEstimator::new().with_min_sigma_cells(min_sigma_cells);
        if let Some(k) = kernel {
            est = est.with_kernel(k.inner);
        }
        Self { inner: est }
    }

    /// Creates a differential estimator with a custom Gaussian kernel.
    #[staticmethod]
    #[pyo3(signature = (sigma_scale = 0.7, cutoff_sigma = 3.5))]
    fn gaussian(sigma_scale: f64, cutoff_sigma: f64) -> Self {
        Self {
            inner: CoreDifferentialEstimator::gaussian(sigma_scale, cutoff_sigma),
        }
    }

    /// Creates a differential estimator with an Epanechnikov kernel.
    #[staticmethod]
    #[pyo3(signature = (radius_scale = 1.5))]
    fn epanechnikov(radius_scale: f64) -> Self {
        Self {
            inner: CoreDifferentialEstimator::epanechnikov(radius_scale),
        }
    }

    /// Returns a copy with the minimum principal-axis sigma floor in grid-cell units.
    #[must_use]
    fn with_min_sigma_cells(&self, cells: f64) -> Self {
        Self {
            inner: self.inner.clone().with_min_sigma_cells(cells),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "<DifferentialEstimator {:?} min_sigma_cells={}>",
            self.inner.kernel, self.inner.min_sigma_cells
        )
    }
}

/// Adaptive bandwidth selection rule for [`AdaptiveKde`].
#[pyclass(module = "taffeta", name = "BandwidthRule", frozen)]
#[derive(Clone, Copy)]
pub struct BandwidthRule {
    /// The engine's rule.
    pub(crate) inner: CoreBandwidthRule,
}

#[pymethods]
impl BandwidthRule {
    /// k-nearest-neighbour adaptive bandwidth via a 2-D `kiddo` k-d tree.
    #[staticmethod]
    #[pyo3(signature = (k = DEFAULT_KNN_K, scale = DEFAULT_KNN_SCALE))]
    fn knn(k: usize, scale: f64) -> Self {
        Self {
            inner: CoreBandwidthRule::Knn { k, scale },
        }
    }

    /// Two-stage Silverman–Abramson pilot-density square-root adaptive bandwidth.
    #[staticmethod]
    #[pyo3(signature = (pilot_scale = DEFAULT_ABRAMSON_PILOT_SCALE, sensitivity = DEFAULT_ABRAMSON_SENSITIVITY))]
    fn abramson(pilot_scale: f64, sensitivity: f64) -> Self {
        Self {
            inner: CoreBandwidthRule::Abramson {
                pilot_scale,
                sensitivity,
            },
        }
    }

    /// Non-adaptive global Silverman bandwidth baseline.
    #[staticmethod]
    #[pyo3(signature = (scale = 1.0))]
    fn fixed_silverman(scale: f64) -> Self {
        Self {
            inner: CoreBandwidthRule::FixedSilverman { scale },
        }
    }

    fn __repr__(&self) -> String {
        format!("<BandwidthRule {:?}>", self.inner)
    }
}

/// Boundary treatment at the four edges of the detector [`MapGrid`] for [`AdaptiveKde`].
#[pyclass(module = "taffeta", name = "BoundaryHandling", frozen)]
#[derive(Clone, Copy)]
pub struct BoundaryHandling {
    /// The engine's boundary mode.
    pub(crate) inner: CoreBoundaryHandling,
}

#[pymethods]
impl BoundaryHandling {
    /// Mirror-reflects off-grid kernel indices across the four detector edges.
    #[staticmethod]
    fn reflect() -> Self {
        Self {
            inner: CoreBoundaryHandling::Reflect,
        }
    }

    /// Truncates kernels at the detector edges and renormalizes in-grid weights.
    #[staticmethod]
    fn renormalize() -> Self {
        Self {
            inner: CoreBoundaryHandling::Renormalize,
        }
    }

    fn __repr__(&self) -> String {
        format!("<BoundaryHandling {:?}>", self.inner)
    }
}

/// Adaptive Gaussian KDE irradiance estimator for scattered point clouds.
#[pyclass(module = "taffeta", name = "AdaptiveKde", frozen)]
#[derive(Clone, Copy)]
pub struct AdaptiveKde {
    /// The engine's adaptive KDE estimator.
    pub(crate) inner: CoreAdaptiveKde,
}

#[pymethods]
impl AdaptiveKde {
    /// Creates an adaptive KDE estimator (defaults: k-NN `k=16, scale=1.40`,
    /// reflected boundaries, `cutoff_sigma=3.5`, `min_sigma_cells=0.5`).
    #[new]
    #[pyo3(signature = (rule = None, boundary = None, cutoff_sigma = DEFAULT_CUTOFF_SIGMA, min_sigma_cells = DEFAULT_MIN_SIGMA_CELLS, bandwidth_scale = 1.0))]
    fn new(
        rule: Option<&BandwidthRule>,
        boundary: Option<&BoundaryHandling>,
        cutoff_sigma: f64,
        min_sigma_cells: f64,
        bandwidth_scale: f64,
    ) -> Self {
        let mut est = CoreAdaptiveKde::new()
            .with_cutoff_sigma(cutoff_sigma)
            .with_min_sigma_cells(min_sigma_cells)
            .with_bandwidth_scale(bandwidth_scale);
        if let Some(r) = rule {
            est = est.with_rule(r.inner);
        }
        if let Some(b) = boundary {
            est = est.with_boundary(b.inner);
        }
        Self { inner: est }
    }

    /// Creates an adaptive KDE estimator using k-NN adaptive bandwidths.
    #[staticmethod]
    #[pyo3(signature = (k = DEFAULT_KNN_K, scale = DEFAULT_KNN_SCALE))]
    fn knn(k: usize, scale: f64) -> Self {
        Self {
            inner: CoreAdaptiveKde::knn(k, scale),
        }
    }

    /// Creates an adaptive KDE estimator using the Abramson pilot-density rule.
    #[staticmethod]
    #[pyo3(signature = (pilot_scale = DEFAULT_ABRAMSON_PILOT_SCALE, sensitivity = DEFAULT_ABRAMSON_SENSITIVITY))]
    fn abramson(pilot_scale: f64, sensitivity: f64) -> Self {
        Self {
            inner: CoreAdaptiveKde::abramson(pilot_scale, sensitivity),
        }
    }

    /// Creates a fixed global Silverman KDE estimator (baseline).
    #[staticmethod]
    #[pyo3(signature = (scale = 1.0))]
    fn fixed_silverman(scale: f64) -> Self {
        Self {
            inner: CoreAdaptiveKde::fixed_silverman(scale),
        }
    }

    /// Returns a copy with the given boundary handling mode.
    #[must_use]
    fn with_boundary(&self, boundary: &BoundaryHandling) -> Self {
        Self {
            inner: self.inner.with_boundary(boundary.inner),
        }
    }

    /// Returns a copy with the given Gaussian truncation radius in sigma.
    #[must_use]
    fn with_cutoff_sigma(&self, cutoff_sigma: f64) -> Self {
        Self {
            inner: self.inner.with_cutoff_sigma(cutoff_sigma),
        }
    }

    /// Returns a copy with the given minimum bandwidth floor in grid-cell units.
    #[must_use]
    fn with_min_sigma_cells(&self, min_sigma_cells: f64) -> Self {
        Self {
            inner: self.inner.with_min_sigma_cells(min_sigma_cells),
        }
    }

    /// Returns a copy with an overall bandwidth multiplier.
    #[must_use]
    fn with_bandwidth_scale(&self, bandwidth_scale: f64) -> Self {
        Self {
            inner: self.inner.with_bandwidth_scale(bandwidth_scale),
        }
    }

    /// Estimates an irradiance map from `(n, 2)` scattered hit positions in mm
    /// and `(n,)` hit energies. Releases the GIL during tree build and splatting.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] or `ValueError` for invalid inputs.
    fn estimate_points(
        &self,
        py: Python<'_>,
        grid: &MapGrid,
        points: PyReadonlyArray2<'_, f64>,
        energies: PyReadonlyArray1<'_, f64>,
    ) -> PyResult<IrradianceMap> {
        let pts = extract_points(&points, &energies)?;
        let g = grid.inner;
        let est = self.inner;
        let map = py.detach(|| est.estimate_points(&g, &pts).map_err(error::core))?;
        Ok(IrradianceMap { inner: map })
    }

    fn __repr__(&self) -> String {
        format!("<AdaptiveKde {:?} {:?}>", self.inner.rule, self.inner.boundary)
    }
}

/// Probabilistic progressive-radius-shrink KDE accumulator (Knaus & Zwicker
/// 2011; Hachisuka et al. 2008).
#[pyclass(module = "taffeta", name = "ProgressiveKde")]
pub struct ProgressiveKde {
    /// The engine's progressive accumulator.
    inner: CoreProgressiveKde,
}

#[pymethods]
impl ProgressiveKde {
    /// Creates a progressive KDE accumulator on `grid` with shrink exponent `alpha`
    /// in `(0, 1)` (default `0.7`).
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] if `grid`, `base`, or `alpha` is invalid.
    #[new]
    #[pyo3(signature = (grid, base = None, alpha = DEFAULT_PROGRESSIVE_ALPHA))]
    fn new(grid: &MapGrid, base: Option<&AdaptiveKde>, alpha: f64) -> PyResult<Self> {
        let base_est = base.map_or_else(CoreAdaptiveKde::new, |b| b.inner);
        Ok(Self {
            inner: CoreProgressiveKde::new(grid.inner, base_est, alpha).map_err(error::core)?,
        })
    }

    /// Accumulates one pass of `(n, 2)` hit positions and `(n,)` energies and
    /// shrinks the kernel radius for the next pass.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] or `ValueError` for invalid inputs.
    fn push_points(
        &mut self,
        py: Python<'_>,
        points: PyReadonlyArray2<'_, f64>,
        energies: PyReadonlyArray1<'_, f64>,
    ) -> PyResult<()> {
        let pts = extract_points(&points, &energies)?;
        py.detach(|| self.inner.push_points(&pts).map_err(error::core))
    }

    /// Number of passes accumulated so far.
    #[getter]
    fn passes(&self) -> usize {
        self.inner.passes()
    }

    /// Shrink exponent `α`.
    #[getter]
    fn alpha(&self) -> f64 {
        self.inner.alpha()
    }

    /// Bandwidth scale multiplier that will be used on the next pass.
    #[getter]
    fn next_bandwidth_scale(&self) -> f64 {
        self.inner.next_bandwidth_scale()
    }

    /// Returns the current progressive average [`IrradianceMap`].
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] if no passes have been pushed yet.
    fn current_map(&self) -> PyResult<IrradianceMap> {
        Ok(IrradianceMap {
            inner: self.inner.current_map().map_err(error::core)?,
        })
    }

    fn __repr__(&self) -> String {
        format!(
            "<ProgressiveKde passes={} alpha={} next_scale={:.4}>",
            self.inner.passes(),
            self.inner.alpha(),
            self.inner.next_bandwidth_scale()
        )
    }
}

/// Extracts any Python estimator object (`Binning`, `RayTubes`,
/// `DifferentialEstimator`, or `AdaptiveKde`) as a boxed trait object.
///
/// # Errors
/// [`PyTypeError`] if `obj` is not one of the four estimator classes.
pub(crate) fn extract_estimator(obj: &Bound<'_, PyAny>) -> PyResult<Box<dyn Estimator + Send + Sync>> {
    if let Ok(b) = obj.extract::<PyRef<'_, Binning>>() {
        return Ok(Box::new(b.inner));
    }
    if let Ok(t) = obj.extract::<PyRef<'_, RayTubes>>() {
        return Ok(Box::new(t.inner));
    }
    if let Ok(d) = obj.extract::<PyRef<'_, DifferentialEstimator>>() {
        return Ok(Box::new(d.inner.clone()));
    }
    if let Ok(k) = obj.extract::<PyRef<'_, AdaptiveKde>>() {
        return Ok(Box::new(k.inner));
    }
    Err(PyTypeError::new_err(
        "expected an Estimator: Binning, RayTubes, DifferentialEstimator, or AdaptiveKde",
    ))
}

fn extract_points(
    points: &PyReadonlyArray2<'_, f64>,
    energies: &PyReadonlyArray1<'_, f64>,
) -> PyResult<Vec<(Vec2, f64)>> {
    let flat = borrowed_rows(points, 2, "points")?;
    let e = rows1(energies, "energies")?;
    let n = flat.len() / 2;
    if e.len() != n {
        return Err(error::argument(format!(
            "points has {n} rows against {} energies",
            e.len()
        )));
    }
    Ok(flat
        .as_chunks::<2>()
        .0
        .iter()
        .zip(e)
        .map(|(c, energy)| (Vec2::new(c[0], c[1]), energy))
        .collect())
}

fn points_to_samples(
    points: &PyReadonlyArray2<'_, f64>,
    energies: &PyReadonlyArray1<'_, f64>,
) -> PyResult<Vec<RaySample>> {
    let pts = extract_points(points, energies)?;
    Ok(pts
        .into_iter()
        .map(|(hit, energy)| RaySample {
            source: hit,
            hit: Some(hit),
            energy,
            sheet: 0,
        })
        .collect())
}

/// Registers the irradiance classes on the compiled module.
///
/// # Errors
/// [`PyErr`] if PyO3 refuses to add a class.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<MapGrid>()?;
    m.add_class::<SubBin>()?;
    m.add_class::<EnergyReport>()?;
    m.add_class::<FoldReport>()?;
    m.add_class::<SheetReport>()?;
    m.add_class::<IrradianceMap>()?;
    m.add_class::<BatchIrradianceEstimate>()?;
    m.add_class::<Binning>()?;
    m.add_class::<RayTubes>()?;
    m.add_class::<FootprintKernel>()?;
    m.add_class::<DifferentialEstimator>()?;
    m.add_class::<BandwidthRule>()?;
    m.add_class::<BoundaryHandling>()?;
    m.add_class::<AdaptiveKde>()?;
    m.add_class::<ProgressiveKde>()?;
    Ok(())
}
