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
use taffeta::core::sampling::{Sequence as SeqSequence, Spectrum as SeqSpectrum};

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

/// Registers the module's classes.
///
/// # Errors
/// Propagates a failed `add_class`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Sequence>()?;
    m.add_class::<Spectrum>()?;
    Ok(())
}
