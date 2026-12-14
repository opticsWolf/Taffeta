//! Python bindings for per-cell eyebox colour metrics, photometric calibration,
//! uncertainty quantification, and smooth colour maps.

use numpy::{IntoPyArray, PyArray2, PyArray3};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use taffeta::color::Observer;
use taffeta::waveguide::{
    ColourEstimator as EngineColourEstimator, ColourMap as EngineColourMap,
    ColourReportConfig as EngineColourReportConfig, ColourSummary as EngineColourSummary,
    ColourSummaryUncertainty as EngineColourSummaryUncertainty, ColourWhite as EngineColourWhite,
    ConfidenceInterval as EngineConfidenceInterval, PhotometricCalibration as EnginePhotometricCalibration,
    PhotometricUnit as EnginePhotometricUnit,
};

use crate::error;
use crate::irradiance::{AdaptiveKde, SubBin};
use crate::waveguide::{LaunchWavelength, parse_observer};

/// Reference white specification for per-cell `Δu′v′` and `ΔE₀₀` maps.
#[pyclass(module = "taffeta", name = "ColourWhite", frozen)]
#[derive(Clone, Copy)]
pub struct ColourWhite {
    pub(crate) inner: EngineColourWhite,
}

#[pymethods]
impl ColourWhite {
    /// Mean XYZ of all included (non-dark) cells of the map.
    #[staticmethod]
    fn map_mean() -> Self {
        Self {
            inner: EngineColourWhite::MapMean,
        }
    }

    /// CIE standard illuminant D65 source white under `observer`.
    #[staticmethod]
    #[pyo3(signature = (observer="1931_2deg"))]
    fn d65(observer: &str) -> PyResult<Self> {
        let obs = parse_observer(observer)?;
        Ok(Self {
            inner: EngineColourWhite::d65(obs),
        })
    }

    /// Source white XYZ (rescaled to the map's mean included `Y` for `ΔE₀₀`).
    #[staticmethod]
    fn source_xyz(xyz: (f64, f64, f64)) -> Self {
        Self {
            inner: EngineColourWhite::SourceWhite([xyz.0, xyz.1, xyz.2]),
        }
    }

    /// Explicit CIE XYZ white point in the map's own units.
    #[staticmethod]
    fn explicit_xyz(xyz: (f64, f64, f64)) -> Self {
        Self {
            inner: EngineColourWhite::ExplicitXyz([xyz.0, xyz.1, xyz.2]),
        }
    }

    /// Explicit CIE 1976 `(u′, v′)` chromaticity coordinates.
    #[staticmethod]
    fn explicit_uv_prime(u_prime: f64, v_prime: f64) -> Self {
        Self {
            inner: EngineColourWhite::ExplicitUvPrime(u_prime, v_prime),
        }
    }

    /// Source white computed directly from a `WavelengthDomain`.
    #[staticmethod]
    #[pyo3(signature = (domain, observer="1931_2deg"))]
    fn from_wavelength_domain(domain: &LaunchWavelength, observer: &str) -> PyResult<Self> {
        let obs = parse_observer(observer)?;
        let inner = EngineColourWhite::from_wavelength_domain(&domain.inner, obs).map_err(error::waveguide)?;
        Ok(Self { inner })
    }

    fn __repr__(&self) -> String {
        format!("ColourWhite({:?})", self.inner)
    }
}

/// Photometric calibration converting traced flux into absolute `W · CMF` per
/// cell, illuminance (`lux`), and optionally virtual-image luminance (`cd/m²`).
#[pyclass(module = "taffeta", name = "PhotometricCalibration", frozen)]
#[derive(Clone, Copy)]
pub struct PhotometricCalibration {
    pub(crate) inner: EnginePhotometricCalibration,
}

#[pymethods]
impl PhotometricCalibration {
    #[new]
    #[pyo3(signature = (source_flux_w, cell_area_mm2=None, solid_angle_sr=None))]
    fn new(source_flux_w: f64, cell_area_mm2: Option<f64>, solid_angle_sr: Option<f64>) -> PyResult<Self> {
        let mut cal = EnginePhotometricCalibration::lux(source_flux_w).map_err(error::waveguide)?;
        if let Some(area) = cell_area_mm2 {
            cal = cal.with_cell_area_mm2(area).map_err(error::waveguide)?;
        }
        if let Some(omega) = solid_angle_sr {
            cal = cal.with_solid_angle_sr(omega).map_err(error::waveguide)?;
        }
        Ok(Self { inner: cal })
    }

    /// Source flux multiplier in watts per unit traced flux.
    #[getter]
    fn source_flux_w(&self) -> f64 {
        self.inner.source_flux_w
    }

    /// Explicit cell area in mm² (`None` uses the eyebox grid's cell area).
    #[getter]
    fn cell_area_mm2(&self) -> Option<f64> {
        self.inner.cell_area_mm2
    }

    /// Optional field solid angle at the eyebox in steradians.
    #[getter]
    fn solid_angle_sr(&self) -> Option<f64> {
        self.inner.solid_angle_sr
    }

    fn __repr__(&self) -> String {
        format!(
            "PhotometricCalibration(source_flux_w={}, cell_area_mm2={:?}, solid_angle_sr={:?})",
            self.inner.source_flux_w, self.inner.cell_area_mm2, self.inner.solid_angle_sr
        )
    }
}

/// Spatial estimator used to reconstruct per-cell CIE XYZ from hero hits.
#[pyclass(module = "taffeta", name = "ColourEstimator", frozen)]
#[derive(Clone, Copy)]
pub struct ColourEstimator {
    pub(crate) inner: EngineColourEstimator,
}

#[pymethods]
impl ColourEstimator {
    /// Histogram / cloud-in-cell binning (default `SubBin.nearest()`).
    #[staticmethod]
    #[pyo3(signature = (sub_bin=None))]
    fn binned(sub_bin: Option<&SubBin>) -> Self {
        let sb = sub_bin.map_or(taffeta::waveguide::SubBin::Nearest, |s| s.inner);
        Self {
            inner: EngineColourEstimator::Binned(sb),
        }
    }

    /// Shared-bandwidth L5 adaptive KDE across `[X, Y, Z]` (default Abramson).
    #[staticmethod]
    #[pyo3(signature = (kde=None))]
    fn adaptive_kde(kde: Option<&AdaptiveKde>) -> Self {
        let k = kde.map_or_else(
            || taffeta::core::irradiance::AdaptiveKde::abramson(1.40, 0.5),
            |a| a.inner,
        );
        Self {
            inner: EngineColourEstimator::AdaptiveKde(k),
        }
    }

    fn __repr__(&self) -> String {
        format!("ColourEstimator({:?})", self.inner)
    }
}

/// Configuration for building a [`ColourMap`] from hero or beam results.
#[pyclass(module = "taffeta", name = "ColourReportConfig", frozen)]
#[derive(Clone, Copy)]
pub struct ColourReportConfig {
    pub(crate) inner: EngineColourReportConfig,
}

#[pymethods]
impl ColourReportConfig {
    #[new]
    #[pyo3(signature = (
        observer="1931_2deg",
        white=None,
        relative_luminance_threshold=1e-6,
        jnd_delta_uv_prime=0.004,
        jnd_delta_e2000=1.0,
        calibration=None,
        estimator=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        observer: &str,
        white: Option<&ColourWhite>,
        relative_luminance_threshold: f64,
        jnd_delta_uv_prime: f64,
        jnd_delta_e2000: f64,
        calibration: Option<&PhotometricCalibration>,
        estimator: Option<&ColourEstimator>,
    ) -> PyResult<Self> {
        let obs = parse_observer(observer)?;
        let mut cfg = EngineColourReportConfig::default()
            .with_observer(obs)
            .with_relative_luminance_threshold(relative_luminance_threshold)
            .map_err(error::waveguide)?
            .with_jnd_delta_uv_prime(jnd_delta_uv_prime)
            .map_err(error::waveguide)?
            .with_jnd_delta_e2000(jnd_delta_e2000)
            .map_err(error::waveguide)?;
        if let Some(w) = white {
            cfg = cfg.with_white(w.inner);
        }
        if let Some(cal) = calibration {
            cfg = cfg.with_calibration(cal.inner);
        }
        if let Some(est) = estimator {
            cfg = cfg.with_estimator(est.inner);
        }
        cfg.validate().map_err(error::waveguide)?;
        Ok(Self { inner: cfg })
    }

    /// Return a copy with a different CIE observer.
    fn with_observer(&self, observer: &str) -> PyResult<Self> {
        let obs = parse_observer(observer)?;
        Ok(Self {
            inner: self.inner.with_observer(obs),
        })
    }

    /// Return a copy with a different reference white.
    fn with_white(&self, white: &ColourWhite) -> PyResult<Self> {
        let cfg = self.inner.with_white(white.inner);
        cfg.validate().map_err(error::waveguide)?;
        Ok(Self { inner: cfg })
    }

    /// Return a copy with a different photometric calibration.
    fn with_calibration(&self, calibration: &PhotometricCalibration) -> Self {
        Self {
            inner: self.inner.with_calibration(calibration.inner),
        }
    }

    /// Return a copy with a different spatial estimator.
    fn with_estimator(&self, estimator: &ColourEstimator) -> PyResult<Self> {
        let cfg = self.inner.with_estimator(estimator.inner);
        cfg.validate().map_err(error::waveguide)?;
        Ok(Self { inner: cfg })
    }

    fn __repr__(&self) -> String {
        format!("ColourReportConfig({:?})", self.inner)
    }
}

/// Point estimate with standard error and two-sided Student-t 95 % CI.
#[pyclass(module = "taffeta", name = "ConfidenceInterval", frozen)]
#[derive(Clone, Copy)]
pub struct ConfidenceInterval {
    pub(crate) inner: EngineConfidenceInterval,
}

#[pymethods]
impl ConfidenceInterval {
    /// Point estimate on the pooled mean map.
    #[getter]
    fn value(&self) -> f64 {
        self.inner.value
    }

    /// Estimated standard error.
    #[getter]
    fn se(&self) -> f64 {
        self.inner.se
    }

    /// Half-width `t_{0.975, df} * se` of the 95 % CI.
    #[getter]
    fn half_width_95(&self) -> f64 {
        self.inner.half_width_95
    }

    /// Lower 95 % bound (`value - half_width_95`).
    #[getter]
    fn lower_95(&self) -> f64 {
        self.inner.lower_95
    }

    /// Upper 95 % bound (`value + half_width_95`).
    #[getter]
    fn upper_95(&self) -> f64 {
        self.inner.upper_95
    }

    fn __repr__(&self) -> String {
        format!(
            "ConfidenceInterval(value={:.6}, se={:.3e}, ci95=[{:.6}, {:.6}])",
            self.inner.value, self.inner.se, self.inner.lower_95, self.inner.upper_95
        )
    }
}

/// Display-metrology colour-uniformity and luminance summary over included cells.
#[pyclass(module = "taffeta", name = "ColourSummary", frozen)]
#[derive(Clone, Copy)]
pub struct ColourSummary {
    pub(crate) inner: EngineColourSummary,
}

#[pymethods]
impl ColourSummary {
    /// Resolved reference white CIE XYZ.
    #[getter]
    fn reference_xyz(&self) -> (f64, f64, f64) {
        let w = self.inner.reference_xyz;
        (w[0], w[1], w[2])
    }

    /// Resolved reference white CIE 1931 `(x, y)`.
    #[getter]
    fn reference_xy(&self) -> (f64, f64) {
        (self.inner.reference_xy[0], self.inner.reference_xy[1])
    }

    /// Resolved reference white CIE 1976 `(u′, v′)`.
    #[getter]
    fn reference_uv_prime(&self) -> (f64, f64) {
        self.inner.reference_uv_prime
    }

    /// Maximum `Δu′v′` over included cells.
    #[getter]
    fn max_delta_uv_prime(&self) -> f64 {
        self.inner.max_delta_uv_prime
    }

    /// Mean `Δu′v′` over included cells.
    #[getter]
    fn mean_delta_uv_prime(&self) -> f64 {
        self.inner.mean_delta_uv_prime
    }

    /// 95th percentile of `Δu′v′` over included cells.
    #[getter]
    fn p95_delta_uv_prime(&self) -> f64 {
        self.inner.p95_delta_uv_prime
    }

    /// Fraction of included cells with `Δu′v′ <= jnd_delta_uv_prime`.
    #[getter]
    fn fraction_under_jnd_uv_prime(&self) -> f64 {
        self.inner.fraction_under_jnd_uv_prime
    }

    /// Maximum `ΔE₀₀` over included cells.
    #[getter]
    fn max_delta_e2000(&self) -> f64 {
        self.inner.max_delta_e2000
    }

    /// Mean `ΔE₀₀` over included cells.
    #[getter]
    fn mean_delta_e2000(&self) -> f64 {
        self.inner.mean_delta_e2000
    }

    /// 95th percentile of `ΔE₀₀` over included cells.
    #[getter]
    fn p95_delta_e2000(&self) -> f64 {
        self.inner.p95_delta_e2000
    }

    /// Fraction of included cells with `ΔE₀₀ <= jnd_delta_e2000`.
    #[getter]
    fn fraction_under_jnd_e2000(&self) -> f64 {
        self.inner.fraction_under_jnd_e2000
    }

    /// Minimum luminance/illuminance over included cells.
    #[getter]
    fn min_luminance(&self) -> f64 {
        self.inner.min_luminance
    }

    /// Maximum luminance/illuminance over included cells.
    #[getter]
    fn max_luminance(&self) -> f64 {
        self.inner.max_luminance
    }

    /// Mean luminance/illuminance over included cells.
    #[getter]
    fn mean_luminance(&self) -> f64 {
        self.inner.mean_luminance
    }

    /// Ratio `min_luminance / max_luminance` over included cells.
    #[getter]
    fn luminance_min_over_max(&self) -> f64 {
        self.inner.luminance_min_over_max
    }

    /// Physical unit of luminance values: `"relative_xyz_y"`, `"lux"`, or `"cd_m2"`.
    #[getter]
    fn luminance_unit(&self) -> &'static str {
        match self.inner.luminance_unit {
            EnginePhotometricUnit::RelativeXyzY => "relative_xyz_y",
            EnginePhotometricUnit::IlluminanceLux => "lux",
            EnginePhotometricUnit::LuminanceCdM2 => "cd_m2",
        }
    }

    /// Number of included (non-dark) cells.
    #[getter]
    fn included_cells(&self) -> usize {
        self.inner.included_cells
    }

    /// Number of dark cells excluded by the relative luminance threshold.
    #[getter]
    fn excluded_cells(&self) -> usize {
        self.inner.excluded_cells
    }

    /// Total cells in the eyebox grid (`nx * ny`).
    #[getter]
    fn total_cells(&self) -> usize {
        self.inner.total_cells
    }

    /// `Δu′v′` JND threshold used.
    #[getter]
    fn jnd_delta_uv_prime(&self) -> f64 {
        self.inner.jnd_delta_uv_prime
    }

    /// `ΔE₀₀` JND threshold used.
    #[getter]
    fn jnd_delta_e2000(&self) -> f64 {
        self.inner.jnd_delta_e2000
    }

    fn __repr__(&self) -> String {
        format!(
            "ColourSummary(max_duv={:.4}, mean_duv={:.4}, p95_duv={:.4}, under_jnd={:.1}%, max_dE00={:.2}, included={}/{})",
            self.inner.max_delta_uv_prime,
            self.inner.mean_delta_uv_prime,
            self.inner.p95_delta_uv_prime,
            100.0 * self.inner.fraction_under_jnd_uv_prime,
            self.inner.max_delta_e2000,
            self.inner.included_cells,
            self.inner.total_cells,
        )
    }
}

/// 95 % confidence intervals on every [`ColourSummary`] metric.
#[pyclass(module = "taffeta", name = "ColourSummaryUncertainty", frozen)]
#[derive(Clone, Copy)]
pub struct ColourSummaryUncertainty {
    pub(crate) inner: EngineColourSummaryUncertainty,
}

#[pymethods]
impl ColourSummaryUncertainty {
    /// Number of independent batches.
    #[getter]
    fn batches(&self) -> usize {
        self.inner.batches
    }

    /// Two-sided Student-t 95 % critical value (`df = batches - 1`).
    #[getter]
    fn t_critical_95(&self) -> f64 {
        self.inner.t_critical_95
    }

    /// 95 % CI on `max_delta_uv_prime`.
    #[getter]
    fn max_delta_uv_prime(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.max_delta_uv_prime,
        }
    }

    /// 95 % CI on `mean_delta_uv_prime`.
    #[getter]
    fn mean_delta_uv_prime(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.mean_delta_uv_prime,
        }
    }

    /// 95 % CI on `p95_delta_uv_prime`.
    #[getter]
    fn p95_delta_uv_prime(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.p95_delta_uv_prime,
        }
    }

    /// 95 % CI on `fraction_under_jnd_uv_prime`.
    #[getter]
    fn fraction_under_jnd_uv_prime(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.fraction_under_jnd_uv_prime,
        }
    }

    /// 95 % CI on `max_delta_e2000`.
    #[getter]
    fn max_delta_e2000(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.max_delta_e2000,
        }
    }

    /// 95 % CI on `mean_delta_e2000`.
    #[getter]
    fn mean_delta_e2000(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.mean_delta_e2000,
        }
    }

    /// 95 % CI on `p95_delta_e2000`.
    #[getter]
    fn p95_delta_e2000(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.p95_delta_e2000,
        }
    }

    /// 95 % CI on `fraction_under_jnd_e2000`.
    #[getter]
    fn fraction_under_jnd_e2000(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.fraction_under_jnd_e2000,
        }
    }

    /// 95 % CI on `min_luminance`.
    #[getter]
    fn min_luminance(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.min_luminance,
        }
    }

    /// 95 % CI on `max_luminance`.
    #[getter]
    fn max_luminance(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.max_luminance,
        }
    }

    /// 95 % CI on `mean_luminance`.
    #[getter]
    fn mean_luminance(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.mean_luminance,
        }
    }

    /// 95 % CI on `luminance_min_over_max`.
    #[getter]
    fn luminance_min_over_max(&self) -> ConfidenceInterval {
        ConfidenceInterval {
            inner: self.inner.luminance_min_over_max,
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "ColourSummaryUncertainty(batches={}, t_crit={:.3})",
            self.inner.batches, self.inner.t_critical_95
        )
    }
}

fn opt_f64_to_array2(py: Python<'_>, ny: usize, nx: usize, vals: &[Option<f64>]) -> PyResult<Py<PyArray2<f64>>> {
    let flat: Vec<f64> = vals.iter().map(|v| v.unwrap_or(f64::NAN)).collect();
    let arr =
        numpy::ndarray::Array2::from_shape_vec((ny, nx), flat).map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(arr.into_pyarray(py).unbind())
}

fn f64_to_array2(py: Python<'_>, ny: usize, nx: usize, vals: &[f64]) -> PyResult<Py<PyArray2<f64>>> {
    let arr = numpy::ndarray::Array2::from_shape_vec((ny, nx), vals.to_vec())
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(arr.into_pyarray(py).unbind())
}

fn vec3_to_array3(py: Python<'_>, ny: usize, nx: usize, vals: &[[f64; 3]]) -> PyResult<Py<PyArray3<f64>>> {
    let mut flat = Vec::with_capacity(ny * nx * 3);
    for c in vals {
        flat.extend_from_slice(c);
    }
    let arr =
        numpy::ndarray::Array3::from_shape_vec((ny, nx, 3), flat).map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(arr.into_pyarray(py).unbind())
}

/// Complete per-cell eyebox colour-uniformity and photometry report.
#[pyclass(module = "taffeta", name = "ColourMap", frozen)]
#[derive(Clone)]
pub struct ColourMap {
    pub(crate) inner: EngineColourMap,
}

#[pymethods]
impl ColourMap {
    /// Grid columns.
    #[getter]
    fn nx(&self) -> usize {
        self.inner.nx
    }

    /// Grid rows.
    #[getter]
    fn ny(&self) -> usize {
        self.inner.ny
    }

    /// Eyebox extent `(x_min, x_max, y_min, y_max)` in mm (matplotlib `imshow` order).
    #[getter]
    fn extent(&self) -> (f64, f64, f64, f64) {
        (
            self.inner.grid.x_mm.0,
            self.inner.grid.x_mm.1,
            self.inner.grid.y_mm.0,
            self.inner.grid.y_mm.1,
        )
    }

    /// CIE observer name.
    #[getter]
    fn observer(&self) -> &'static str {
        match self.inner.observer {
            Observer::Cie1931_2deg => "1931_2deg",
            Observer::Cie1964_10deg => "1964_10deg",
            Observer::Cie2006_2deg => "2006_2deg",
            Observer::Cie2006_10deg => "2006_10deg",
        }
    }

    /// Per-cell CIE XYZ array of shape `(ny, nx, 3)`.
    fn xyz(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        vec3_to_array3(py, self.inner.ny, self.inner.nx, &self.inner.xyz)
    }

    /// Per-cell CIE 1931 `(x, y)` array of shape `(ny, nx, 2)` (`nan` where excluded).
    fn xy(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        let mut flat = Vec::with_capacity(self.inner.ny * self.inner.nx * 2);
        for c in &self.inner.xy {
            match c {
                Some([x, y]) => {
                    flat.push(*x);
                    flat.push(*y);
                }
                None => {
                    flat.push(f64::NAN);
                    flat.push(f64::NAN);
                }
            }
        }
        let arr = numpy::ndarray::Array3::from_shape_vec((self.inner.ny, self.inner.nx, 2), flat)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Per-cell CIE 1976 `(u′, v′)` array of shape `(ny, nx, 2)` (`nan` where excluded).
    fn uv_prime(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        let mut flat = Vec::with_capacity(self.inner.ny * self.inner.nx * 2);
        for c in &self.inner.uv_prime {
            match c {
                Some((u, v)) => {
                    flat.push(*u);
                    flat.push(*v);
                }
                None => {
                    flat.push(f64::NAN);
                    flat.push(f64::NAN);
                }
            }
        }
        let arr = numpy::ndarray::Array3::from_shape_vec((self.inner.ny, self.inner.nx, 2), flat)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Per-cell McCamy CCT in Kelvin of shape `(ny, nx)` (`nan` where excluded).
    fn cct_k(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        opt_f64_to_array2(py, self.inner.ny, self.inner.nx, &self.inner.cct_k)
    }

    /// Per-cell McCamy CCT validity mask of shape `(ny, nx)` (`bool`).
    fn cct_valid(&self, py: Python<'_>) -> PyResult<Py<PyArray2<bool>>> {
        let arr = numpy::ndarray::Array2::from_shape_vec((self.inner.ny, self.inner.nx), self.inner.cct_valid.clone())
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Per-cell `Δu′v′` map of shape `(ny, nx)` (`nan` where excluded).
    fn delta_uv_prime(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        opt_f64_to_array2(py, self.inner.ny, self.inner.nx, &self.inner.delta_uv_prime)
    }

    /// Per-cell CIEDE2000 (`ΔE₀₀`) map of shape `(ny, nx)` (`nan` where excluded).
    fn delta_e2000(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        opt_f64_to_array2(py, self.inner.ny, self.inner.nx, &self.inner.delta_e2000)
    }

    /// Per-cell luminance / illuminance map of shape `(ny, nx)`.
    fn luminance(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        f64_to_array2(py, self.inner.ny, self.inner.nx, &self.inner.luminance)
    }

    /// Per-cell dark-cell exclusion mask of shape `(ny, nx)` (`True` = excluded).
    fn excluded(&self, py: Python<'_>) -> PyResult<Py<PyArray2<bool>>> {
        let arr = numpy::ndarray::Array2::from_shape_vec((self.inner.ny, self.inner.nx), self.inner.excluded.clone())
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Auto-exposed gamma-encoded sRGB `[0, 1]` image of shape `(ny, nx, 3)` for plotting.
    fn display_rgb(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        let rgb = self.inner.display_rgb_image();
        vec3_to_array3(py, self.inner.ny, self.inner.nx, &rgb)
    }

    /// Number of independent batches (`None` for single-batch or deterministic maps).
    #[getter]
    fn batches(&self) -> Option<usize> {
        self.inner.cell_uncertainty.as_ref().map(|u| u.batches)
    }

    /// Two-sided Student-t 95 % critical value (`None` for single-batch / deterministic).
    #[getter]
    fn t_critical_95(&self) -> Option<f64> {
        self.inner.cell_uncertainty.as_ref().map(|u| u.t_critical_95)
    }

    /// Per-cell XYZ standard error array of shape `(ny, nx, 3)`, or `None`.
    fn xyz_se(&self, py: Python<'_>) -> PyResult<Option<Py<PyArray3<f64>>>> {
        let Some(u) = &self.inner.cell_uncertainty else {
            return Ok(None);
        };
        Ok(Some(vec3_to_array3(py, self.inner.ny, self.inner.nx, &u.xyz_se)?))
    }

    /// Per-cell `u′` standard error array of shape `(ny, nx)` (`nan` where excluded), or `None`.
    fn u_prime_se(&self, py: Python<'_>) -> PyResult<Option<Py<PyArray2<f64>>>> {
        let Some(u) = &self.inner.cell_uncertainty else {
            return Ok(None);
        };
        Ok(Some(opt_f64_to_array2(
            py,
            self.inner.ny,
            self.inner.nx,
            &u.u_prime_se,
        )?))
    }

    /// Per-cell `v′` standard error array of shape `(ny, nx)` (`nan` where excluded), or `None`.
    fn v_prime_se(&self, py: Python<'_>) -> PyResult<Option<Py<PyArray2<f64>>>> {
        let Some(u) = &self.inner.cell_uncertainty else {
            return Ok(None);
        };
        Ok(Some(opt_f64_to_array2(
            py,
            self.inner.ny,
            self.inner.nx,
            &u.v_prime_se,
        )?))
    }

    /// Per-cell `ΔE₀₀` standard error array of shape `(ny, nx)` (`nan` where excluded), or `None`.
    fn delta_e2000_se(&self, py: Python<'_>) -> PyResult<Option<Py<PyArray2<f64>>>> {
        let Some(u) = &self.inner.cell_uncertainty else {
            return Ok(None);
        };
        Ok(Some(opt_f64_to_array2(
            py,
            self.inner.ny,
            self.inner.nx,
            &u.delta_e2000_se,
        )?))
    }

    /// Per-cell luminance / illuminance standard error array of shape `(ny, nx)`, or `None`.
    fn luminance_se(&self, py: Python<'_>) -> PyResult<Option<Py<PyArray2<f64>>>> {
        let Some(u) = &self.inner.cell_uncertainty else {
            return Ok(None);
        };
        Ok(Some(f64_to_array2(py, self.inner.ny, self.inner.nx, &u.luminance_se)?))
    }

    /// Display-metrology summary metrics.
    #[getter]
    fn summary(&self) -> ColourSummary {
        ColourSummary {
            inner: self.inner.summary,
        }
    }

    /// 95 % confidence intervals on every summary metric, or `None`.
    #[getter]
    fn summary_uncertainty(&self) -> Option<ColourSummaryUncertainty> {
        self.inner
            .summary_uncertainty
            .map(|inner| ColourSummaryUncertainty { inner })
    }

    /// Sum of CIE XYZ deposited inside the eyebox grid.
    #[getter]
    fn in_grid_xyz(&self) -> (f64, f64, f64) {
        let c = self.inner.in_grid_xyz;
        (c[0], c[1], c[2])
    }

    /// Sum of CIE XYZ delivered outside the eyebox extent.
    #[getter]
    fn outside_xyz(&self) -> (f64, f64, f64) {
        let c = self.inner.outside_xyz;
        (c[0], c[1], c[2])
    }

    /// Total CIE XYZ delivered to the detector (`in_grid_xyz + outside_xyz`).
    #[getter]
    fn delivered_xyz(&self) -> (f64, f64, f64) {
        let c = self.inner.delivered_xyz;
        (c[0], c[1], c[2])
    }

    /// Radiometric energy deposited inside the eyebox grid.
    #[getter]
    fn in_grid_energy(&self) -> f64 {
        self.inner.in_grid_energy
    }

    /// Radiometric energy delivered outside the eyebox extent.
    #[getter]
    fn outside_energy(&self) -> f64 {
        self.inner.outside_energy
    }

    /// Total radiometric energy delivered to the detector.
    #[getter]
    fn delivered_energy(&self) -> f64 {
        self.inner.delivered_energy
    }

    /// Diagnostic notices.
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.inner.warnings.clone()
    }

    /// Per-cell CIEDE2000 (`ΔE₀₀`) between `self` and `reference` of shape `(ny, nx)` (`nan` where excluded).
    fn delta_e2000_against(&self, py: Python<'_>, reference: &ColourMap) -> PyResult<Py<PyArray2<f64>>> {
        let dm = self
            .inner
            .delta_e2000_against(&reference.inner)
            .map_err(error::waveguide)?;
        opt_f64_to_array2(py, self.inner.ny, self.inner.nx, &dm.values)
    }

    fn __repr__(&self) -> String {
        format!(
            "ColourMap({}x{}, max_duv={:.4}, max_dE00={:.2}, batches={:?})",
            self.inner.nx,
            self.inner.ny,
            self.inner.summary.max_delta_uv_prime,
            self.inner.summary.max_delta_e2000,
            self.batches(),
        )
    }
}

/// Registers the colour-eyebox classes on the Python module.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<ColourWhite>()?;
    m.add_class::<PhotometricCalibration>()?;
    m.add_class::<ColourEstimator>()?;
    m.add_class::<ColourReportConfig>()?;
    m.add_class::<ConfidenceInterval>()?;
    m.add_class::<ColourSummary>()?;
    m.add_class::<ColourSummaryUncertainty>()?;
    m.add_class::<ColourMap>()?;
    Ok(())
}
