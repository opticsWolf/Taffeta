//! The point sequence and the tabulated spectrum, as Python types.
//!
//! Both are `taffeta_core::sampling`'s own: [`Sequence`] is the family a
//! stochastic source or a sampled analysis draws its points from, and
//! [`Spectrum`] is the piecewise-linear spectral density a source or a sampled
//! MTF can carry in place of a fixed wavelength or a uniform band. Nothing here
//! samples: the names choose, and the reads say what was chosen.
//!
//! ```python
//! source = taffeta.StochasticSource((0.0, 0.0, -5.0), (0.0, 0.0, 1.0), 532.0)
//! source = source.with_sequence(taffeta.Sequence.sobol())
//! ```
//!
//! The two sequence families are stateless and index-based, so a batch drawn
//! from either is bit-identical whatever the thread count: `Pseudo` is the
//! engine's own SplitMix64/xoshiro256** stream, `Sobol` is Owen-scrambled and
//! stratified over runs of `2^m` points starting at index zero.

use numpy::PyArray1;
use pyo3::prelude::*;
use taffeta::color::{illuminant_d65, xy as color_xy};
use taffeta::core::sampling::{
    DiscreteSpacing, LineShape, SampleAllocation, Sequence as SeqSequence, SpacingAxis,
    SpectralLine as SeqSpectralLine, SpectralSource as SeqSpectralSource, Spectrum as SeqSpectrum,
    sample_visible_wavelengths as core_sample_visible_wavelengths,
    visible_wavelengths_cdf as core_visible_wavelengths_cdf, visible_wavelengths_pdf as core_visible_wavelengths_pdf,
};

use crate::convert::array1;
use crate::error;

/// How a stochastic source or a sampled analysis draws its points.
#[pyclass(module = "taffeta", name = "Sequence", frozen)]
#[derive(Clone, Copy)]
pub struct Sequence {
    /// The engine's family.
    inner: SeqSequence,
}

#[pymethods]
impl Sequence {
    /// Pseudo-random points from the engine's own stream.
    #[staticmethod]
    fn pseudo() -> Self {
        Self {
            inner: SeqSequence::Pseudo,
        }
    }

    /// Owen-scrambled Sobol points, stratified over runs of `2^m` from index 0.
    ///
    /// It is the default of every sampled door here, and it is what makes a
    /// power-of-two batch worth asking for: `TargetError.sampled` defaults to
    /// 256 rays a batch for that reason.
    #[staticmethod]
    fn sobol() -> Self {
        Self {
            inner: SeqSequence::Sobol,
        }
    }

    /// `"pseudo"` or `"sobol"`.
    fn kind(&self) -> &'static str {
        self.label()
    }

    /// Whether two families are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<Sequence {}>", self.label())
    }
}

impl Sequence {
    /// `"pseudo"` or `"sobol"`, for a caller in another module.
    pub(crate) fn label(&self) -> &'static str {
        match self.inner {
            SeqSequence::Pseudo => "pseudo",
            SeqSequence::Sobol => "sobol",
        }
    }

    /// The engine's family.
    pub(crate) fn inner(&self) -> SeqSequence {
        self.inner
    }

    /// The wrapper around a family the engine handed back.
    pub(crate) fn from_engine(inner: SeqSequence) -> Self {
        Self { inner }
    }

    /// The engine's default family, `Sobol`, for a field left unset.
    pub(crate) fn default_engine() -> SeqSequence {
        SeqSequence::default()
    }
}

/// A tabulated optical spectrum: `(wavelength_nm, weight)` knots, sampled
/// through the exact piecewise-linear inverse CDF.
///
/// It stands in for a fixed wavelength or a uniform band wherever a source or a
/// sampled MTF takes a wavelength distribution, so a phosphor's spectrum or a
/// measured LED curve reaches the engine as the density it is.
#[pyclass(module = "taffeta", name = "Spectrum")]
#[derive(Clone)]
pub struct Spectrum {
    /// The engine's spectrum.
    inner: SeqSpectrum,
}

#[pymethods]
impl Spectrum {
    /// Builds a normalized spectrum from strictly increasing `(nm, weight)`
    /// knots, at least two of them.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for fewer than two samples, a
    /// non-finite knot, a weight below zero, wavelengths that do not strictly
    /// increase, or a total area of zero.
    #[new]
    fn new(samples: Vec<(f64, f64)>) -> PyResult<Self> {
        Ok(Self {
            inner: SeqSpectrum::new(&samples).map_err(error::core)?,
        })
    }

    /// The wavelength support `(min_nm, max_nm)`.
    fn bounds(&self) -> (f64, f64) {
        self.inner.bounds()
    }

    /// The knot wavelengths, in nm, strictly increasing.
    fn wavelengths(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.wavelengths().to_vec())
    }

    /// The knot weights, unnormalized, one per wavelength.
    fn weights(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.weights().to_vec())
    }

    /// The normalized density at `wavelength_nm`, in `nm⁻¹`; zero outside the
    /// support.
    fn pdf(&self, wavelength_nm: f64) -> f64 {
        self.inner.pdf(wavelength_nm)
    }

    /// The inverse CDF at `u` in `[0, 1]`: one wavelength in nm.
    fn sample(&self, u: f64) -> f64 {
        self.inner.sample(u)
    }

    fn __len__(&self) -> usize {
        self.inner.wavelengths().len()
    }

    fn __repr__(&self) -> String {
        let (low, high) = self.inner.bounds();
        format!(
            "<Spectrum {low} to {high} nm, {} knots>",
            self.inner.wavelengths().len()
        )
    }
}

impl Spectrum {
    /// The engine's spectrum.
    pub(crate) fn inner(&self) -> &SeqSpectrum {
        &self.inner
    }
}

/// One spectral line component of a :class:`SpectralSource`.
#[pyclass(module = "taffeta", name = "SpectralLine")]
#[derive(Clone)]
pub struct SpectralLine {
    inner: SeqSpectralLine,
}

#[pymethods]
impl SpectralLine {
    /// Symmetric Gaussian line with `fwhm_nm` and relative power `weight`.
    #[staticmethod]
    #[pyo3(signature = (centre_nm, fwhm_nm, weight=1.0, cutoff=3.0))]
    fn gaussian(centre_nm: f64, fwhm_nm: f64, weight: f64, cutoff: f64) -> PyResult<Self> {
        let inner = SeqSpectralLine::with_cutoff(centre_nm, weight, LineShape::Gaussian { fwhm_nm }, cutoff)
            .map_err(error::core)?;
        Ok(Self { inner })
    }

    /// Symmetric Lorentzian line with `fwhm_nm` and relative power `weight`.
    #[staticmethod]
    #[pyo3(signature = (centre_nm, fwhm_nm, weight=1.0, cutoff=3.0))]
    fn lorentzian(centre_nm: f64, fwhm_nm: f64, weight: f64, cutoff: f64) -> PyResult<Self> {
        let inner = SeqSpectralLine::with_cutoff(centre_nm, weight, LineShape::Lorentzian { fwhm_nm }, cutoff)
            .map_err(error::core)?;
        Ok(Self { inner })
    }

    /// Asymmetric split-Gaussian line keeping its peak at `centre_nm`.
    #[staticmethod]
    #[pyo3(signature = (centre_nm, fwhm_blue_nm, fwhm_red_nm, weight=1.0, cutoff=3.0))]
    fn split_gaussian(centre_nm: f64, fwhm_blue_nm: f64, fwhm_red_nm: f64, weight: f64, cutoff: f64) -> PyResult<Self> {
        let inner = SeqSpectralLine::with_cutoff(
            centre_nm,
            weight,
            LineShape::SplitGaussian {
                fwhm_blue_nm,
                fwhm_red_nm,
            },
            cutoff,
        )
        .map_err(error::core)?;
        Ok(Self { inner })
    }

    /// Azzalini skew-normal line with smooth asymmetric tail.
    #[staticmethod]
    #[pyo3(signature = (centre_nm, fwhm_nm, skew, weight=1.0, cutoff=3.0))]
    fn skew_normal(centre_nm: f64, fwhm_nm: f64, skew: f64, weight: f64, cutoff: f64) -> PyResult<Self> {
        let inner = SeqSpectralLine::with_cutoff(centre_nm, weight, LineShape::SkewNormal { fwhm_nm, skew }, cutoff)
            .map_err(error::core)?;
        Ok(Self { inner })
    }

    /// Tabulated spectrum component (for measured LEDs or CIE illuminants).
    #[staticmethod]
    #[pyo3(signature = (spectrum, weight=1.0))]
    fn tabulated(spectrum: &Spectrum, weight: f64) -> PyResult<Self> {
        let inner = SeqSpectralLine::tabulated(spectrum.inner().clone(), weight).map_err(error::core)?;
        Ok(Self { inner })
    }

    /// Nominal centre wavelength in nm.
    #[getter]
    fn centre_nm(&self) -> f64 {
        self.inner.centre_nm
    }

    /// Relative optical power weight.
    #[getter]
    fn weight(&self) -> f64 {
        self.inner.weight
    }

    /// Truncation half-width in FWHMs.
    #[getter]
    fn cutoff(&self) -> f64 {
        self.inner.cutoff
    }

    /// Truncated wavelength support `(min_nm, max_nm)`.
    fn support(&self) -> (f64, f64) {
        self.inner.support()
    }

    /// Shape family label: `"gaussian"`, `"lorentzian"`, `"split_gaussian"`,
    /// `"skew_normal"` or `"tabulated"`.
    fn shape_kind(&self) -> &'static str {
        match self.inner.shape {
            LineShape::Gaussian { .. } => "gaussian",
            LineShape::Lorentzian { .. } => "lorentzian",
            LineShape::SplitGaussian { .. } => "split_gaussian",
            LineShape::SkewNormal { .. } => "skew_normal",
            LineShape::Tabulated(_) => "tabulated",
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "<SpectralLine {} at {} nm, weight {}>",
            self.shape_kind(),
            self.inner.centre_nm,
            self.inner.weight
        )
    }
}

/// Multi-line spectral source representing one normalized density `S(λ)`.
#[pyclass(module = "taffeta", name = "SpectralSource")]
#[derive(Clone)]
pub struct SpectralSource {
    inner: SeqSpectralSource,
}

#[pymethods]
impl SpectralSource {
    /// Builds a multi-line spectral source from one or more :class:`SpectralLine`s.
    #[new]
    fn new(lines: Vec<PyRef<'_, SpectralLine>>) -> PyResult<Self> {
        let raw: Vec<SeqSpectralLine> = lines.iter().map(|l| l.inner.clone()).collect();
        Ok(Self {
            inner: SeqSpectralSource::new(raw).map_err(error::core)?,
        })
    }

    /// Builds a single-line spectral source.
    #[staticmethod]
    fn single(line: &SpectralLine) -> PyResult<Self> {
        Ok(Self {
            inner: SeqSpectralSource::single(line.inner.clone()).map_err(error::core)?,
        })
    }

    /// Builds a CIE standard illuminant D65 spectral source (300–830 nm).
    #[staticmethod]
    fn d65() -> PyResult<Self> {
        let (wl, spd) = illuminant_d65();
        let pairs: Vec<(f64, f64)> = wl.iter().copied().zip(spd.iter().copied()).collect();
        let spec = SeqSpectrum::new(&pairs).map_err(error::core)?;
        let line = SeqSpectralLine::tabulated(spec, 1.0).map_err(error::core)?;
        Ok(Self {
            inner: SeqSpectralSource::single(line).map_err(error::core)?,
        })
    }

    /// Combined wavelength support `(min_nm, max_nm)`.
    fn bounds(&self) -> (f64, f64) {
        self.inner.bounds()
    }

    /// Normalized probability density `S(λ)` in `nm⁻¹`.
    fn pdf(&self, wavelength_nm: f64) -> f64 {
        self.inner.pdf(wavelength_nm)
    }

    /// Inverse CDF at `u ∈ [0, 1)`, returning a wavelength in nm.
    fn sample(&self, u: f64) -> f64 {
        self.inner.sample(u)
    }

    /// Exact mean wavelength of the continuous density, in nm.
    fn mean_wavelength_nm(&self) -> f64 {
        self.inner.mean_wavelength_nm()
    }

    /// Exact variance of the continuous density, in `nm²`.
    fn variance_nm2(&self) -> f64 {
        self.inner.variance_nm2()
    }

    /// Normalized relative power weights of each line (summing to 1).
    fn normalized_weights(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.normalized_weights().to_vec())
    }

    /// Generates a discrete `(wavelengths_nm, weights)` pair whose weights sum
    /// to 1.
    ///
    /// `spacing` is `"equal_power"` (default), `"wavelength"`, or `"wavenumber"`.
    /// Pass either `total` (an int) or `per_line` (a list of ints).
    #[pyo3(signature = (spacing="equal_power", total=None, per_line=None))]
    #[allow(clippy::type_complexity)]
    fn discrete_samples(
        &self,
        py: Python<'_>,
        spacing: &str,
        total: Option<usize>,
        per_line: Option<Vec<usize>>,
    ) -> PyResult<(Py<PyArray1<f64>>, Py<PyArray1<f64>>)> {
        let rule = match spacing {
            "equal_power" => DiscreteSpacing::EqualPower,
            "wavelength" => DiscreteSpacing::EqualSpacing {
                axis: SpacingAxis::Wavelength,
            },
            "wavenumber" => DiscreteSpacing::EqualSpacing {
                axis: SpacingAxis::Wavenumber,
            },
            other => {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "unknown spacing '{other}': expected 'equal_power', 'wavelength', or 'wavenumber'"
                )));
            }
        };
        let alloc = match (total, per_line) {
            (Some(n), None) => SampleAllocation::Total(n),
            (None, Some(counts)) => SampleAllocation::PerLine(counts),
            (Some(_), Some(_)) => {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "pass either 'total' or 'per_line', not both",
                ));
            }
            (None, None) => {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "pass either 'total' or 'per_line'",
                ));
            }
        };
        let pairs = self.inner.discrete_samples(rule, alloc).map_err(error::core)?;
        let wls: Vec<f64> = pairs.iter().map(|&(wl, _)| wl).collect();
        let ws: Vec<f64> = pairs.iter().map(|&(_, w)| w).collect();
        Ok((array1(py, wls), array1(py, ws)))
    }

    fn __len__(&self) -> usize {
        self.inner.lines().len()
    }

    fn __repr__(&self) -> String {
        let (lo, hi) = self.inner.bounds();
        format!(
            "<SpectralSource {} lines, {lo:.1} to {hi:.1} nm>",
            self.inner.lines().len()
        )
    }
}

impl SpectralSource {
    /// The engine's spectral source.
    pub(crate) fn inner(&self) -> &SeqSpectralSource {
        &self.inner
    }
}

/// Closed-form visible-spectrum importance PDF (Radziszewski et al. 2009) on
/// 360–830 nm, in `nm⁻¹`.
#[pyfunction]
fn visible_wavelengths_pdf(lambda_nm: f64) -> f64 {
    core_visible_wavelengths_pdf(lambda_nm)
}

/// Exact CDF corresponding to :func:`visible_wavelengths_pdf`.
#[pyfunction]
fn visible_wavelengths_cdf(lambda_nm: f64) -> f64 {
    core_visible_wavelengths_cdf(lambda_nm)
}

/// Exact inverse CDF of :func:`visible_wavelengths_pdf`, returning
/// `(wavelength_nm, inv_pdf)`.
#[pyfunction]
fn sample_visible_wavelengths(u: f64) -> (f64, f64) {
    core_sample_visible_wavelengths(u)
}

/// CIE 1931 `(x, y)` chromaticity coordinates from an `(X, Y, Z)` triple.
#[pyfunction]
fn cie_xy(xyz: (f64, f64, f64)) -> (f64, f64) {
    let r = color_xy([xyz.0, xyz.1, xyz.2]);
    (r[0], r[1])
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class` or `add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Sequence>()?;
    m.add_class::<Spectrum>()?;
    m.add_class::<SpectralLine>()?;
    m.add_class::<SpectralSource>()?;
    m.add_function(wrap_pyfunction!(visible_wavelengths_pdf, m)?)?;
    m.add_function(wrap_pyfunction!(visible_wavelengths_cdf, m)?)?;
    m.add_function(wrap_pyfunction!(sample_visible_wavelengths, m)?)?;
    m.add_function(wrap_pyfunction!(cie_xy, m)?)?;
    Ok(())
}
