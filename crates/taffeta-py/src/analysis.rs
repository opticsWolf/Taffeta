//! Point spread functions and modulation transfer functions, as arrays.
//!
//! The two PSFs and the two MTFs are `taffeta-seq`'s own: a geometric PSF is a
//! binned [`SpotDiagram`](taffeta::seq::analysis::SpotDiagram), a diffraction PSF
//! is the transform of a [`PupilFunction`](taffeta::seq::analysis::PupilFunction),
//! and a curve is [`MtfCurve`](taffeta::seq::analysis::MtfCurve). Nothing here
//! grids, transforms or interpolates; the arrays cross as NumPy arrays, and the
//! GIL is released around every trace and every transform.
//!
//! ```python
//! pupil = taffeta.PupilFunction.compute(launcher, taffeta.Field.on_axis(), 64)
//! mtf = taffeta.Mtf.diffraction(pupil)
//! tangential, sagittal = mtf.tangential.values, mtf.sagittal.values
//! ```

use numpy::{PyArray1, PyArray2};
use pyo3::prelude::*;
use taffeta::core::nalgebra::Complex;
use taffeta::seq::analysis::{
    DiffractionPsf as SeqDiffractionPsf, GeometricPsf as SeqGeometricPsf, Mtf as SeqMtf,
    MtfCurve as SeqMtfCurve, MtfKind as SeqMtfKind, PupilFunction as SeqPupilFunction,
    diffraction_limited_mtf as seq_diffraction_limited_mtf,
};

use crate::convert::{array1, array2_flat, complex2};
use crate::error;
use crate::sequential::{Field, Launcher, Pattern, Spot};

/// The complex pupil function on a square grid over the normalized pupil.
#[pyclass(module = "taffeta", name = "PupilFunction")]
#[derive(Clone)]
pub struct Pupil {
    /// The engine's pupil.
    inner: SeqPupilFunction,
}

impl Pupil {
    /// The engine's pupil.
    pub fn inner(&self) -> &SeqPupilFunction {
        &self.inner
    }
}

#[pymethods]
impl Pupil {
    /// Traces the pupil of a launcher's system at a field, `size × size` rays.
    ///
    /// Each sample's amplitude is the vignetting mask and its phase is the traced
    /// OPD, so the array is the complex pupil a diffraction PSF transforms.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] from the aiming, the trace or the
    /// marginal-ray calibration, or when no sample reaches the image.
    #[staticmethod]
    fn compute(py: Python<'_>, launcher: &Launcher, field: &Field, size: usize) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let field = field.inner();
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqPupilFunction::compute(&engine, field, size).map_err(error::seq)
        });
        Ok(Self { inner: computed.map_err(error::seq)? })
    }

    /// The unaberrated reference pupil: unit amplitude on the disc, zero phase.
    #[staticmethod]
    fn ideal(size: usize) -> Self {
        Self { inner: SeqPupilFunction::ideal(size) }
    }

    /// Samples across the pupil diameter.
    #[getter]
    fn size(&self) -> usize {
        self.inner.size
    }

    /// Samples inside the pupil disc that transmit light.
    #[getter]
    fn transmitting(&self) -> usize {
        self.inner.transmitting
    }

    /// The image-space refractive index.
    #[getter]
    fn n_image(&self) -> f64 {
        self.inner.n_image
    }

    /// The vacuum wavelength in nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm
    }

    /// `(sagittal, tangential)` direction-cosine bandwidth of the image cone.
    #[getter]
    fn bandwidth(&self) -> (f64, f64) {
        (self.inner.bandwidth.x, self.inner.bandwidth.y)
    }

    /// `n/λ` in cycles per millimetre per unit direction cosine.
    #[getter]
    fn momentum_per_cosine(&self) -> f64 {
        self.inner.momentum_per_cosine()
    }

    /// The `size × size` complex amplitudes, row-major, the row along pupil `y`.
    #[getter]
    fn samples(&self, py: Python<'_>) -> PyResult<Py<PyArray2<Complex<f64>>>> {
        complex2(py, self.inner.samples.clone(), self.inner.size, "the pupil samples")
    }

    /// The `size × size` amplitudes `|P|`, row-major.
    #[getter]
    fn amplitude(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let values: Vec<f64> = self.inner.samples.iter().map(|z: &Complex<f64>| z.norm()).collect();
        array2_flat(py, values, self.inner.size, self.inner.size, "the pupil amplitudes")
    }

    /// The `size × size` phases, in radians, row-major.
    #[getter]
    fn phase(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let values: Vec<f64> = self.inner.samples.iter().map(|z: &Complex<f64>| z.arg()).collect();
        array2_flat(py, values, self.inner.size, self.inner.size, "the pupil phases")
    }

    /// The diffraction cutoff `n·bandwidth/λ`, `(sagittal, tangential)` cycles/mm.
    #[getter]
    fn cutoff_cpmm(&self) -> (f64, f64) {
        let cutoff = self.inner.cutoff_cpmm();
        (cutoff.x, cutoff.y)
    }

    /// The frequency step of one pupil lag, `(sagittal, tangential)` cycles/mm.
    #[getter]
    fn frequency_step_cpmm(&self) -> (f64, f64) {
        let step = self.inner.frequency_step_cpmm();
        (step.x, step.y)
    }

    fn __repr__(&self) -> String {
        format!(
            "<PupilFunction {}×{}, {} transmitting, {:.6} nm>",
            self.inner.size, self.inner.size, self.inner.transmitting, self.inner.wavelength_nm
        )
    }
}

/// The geometric (spot-density) point spread function.
#[pyclass(module = "taffeta", name = "GeometricPsf")]
#[derive(Clone)]
pub struct Geometric {
    /// The engine's grid.
    inner: SeqGeometricPsf,
}

#[pymethods]
impl Geometric {
    /// Traces a spot diagram at `field` and bins it into `cells × cells`.
    ///
    /// The grid is the square that holds every unblocked sample inside the pupil
    /// disc, centred on that bounding box, so `samples` sums to one.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] from the launch or the trace.
    #[staticmethod]
    fn compute(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        cells: usize,
        pattern: &Pattern,
    ) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, pattern) = (field.inner(), pattern.inner());
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqGeometricPsf::compute_with(&engine, field, cells, pattern)
                .map_err(error::seq)
        });
        Ok(Self { inner: computed.map_err(error::seq)? })
    }

    /// Bins an existing spot diagram, without tracing anything.
    #[staticmethod]
    fn from_spot(spot: &Spot, cells: usize) -> Self {
        Self { inner: SeqGeometricPsf::from_spot(spot.engine(), cells) }
    }

    /// Cells along each axis.
    #[getter]
    fn cells(&self) -> usize {
        self.inner.cells
    }

    /// Cell size in mm.
    #[getter]
    fn spacing_mm(&self) -> f64 {
        self.inner.spacing_mm
    }

    /// The grid's centre in image-local mm, `(x, y)`.
    #[getter]
    fn origin(&self) -> (f64, f64) {
        (self.inner.origin.x, self.inner.origin.y)
    }

    /// Rays binned.
    #[getter]
    fn rays(&self) -> usize {
        self.inner.rays
    }

    /// The vacuum wavelength in nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm
    }

    /// The `cells × cells` fraction of the rays per cell; they sum to one.
    #[getter]
    fn samples(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, self.inner.samples.clone(), self.inner.cells, self.inner.cells, "the PSF")
    }

    /// The same grid as a density in rays per mm².
    #[getter]
    fn density_per_mm2(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.density_per_mm2(),
            self.inner.cells,
            self.inner.cells,
            "the PSF density",
        )
    }

    /// The fraction of the rays in the fullest cell.
    fn peak(&self) -> f64 {
        self.inner.peak()
    }

    fn __repr__(&self) -> String {
        format!(
            "<GeometricPsf {}×{}, {} rays, {:.6} mm cells>",
            self.inner.cells, self.inner.cells, self.inner.rays, self.inner.spacing_mm
        )
    }
}

/// The diffraction point spread function: the transform of the complex pupil.
#[pyclass(module = "taffeta", name = "DiffractionPsf")]
#[derive(Clone)]
pub struct Diffraction {
    /// The engine's grid.
    inner: SeqDiffractionPsf,
}

#[pymethods]
impl Diffraction {
    /// Traces a `pupil_size × pupil_size` pupil and transforms it to `grid_size`.
    ///
    /// # Errors
    /// As [`PupilFunction.compute`], plus
    /// [`SeqError`][crate::error::SeqError] for a grid that is not a power of two
    /// or is smaller than the pupil.
    #[staticmethod]
    fn compute(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        pupil_size: usize,
        grid_size: usize,
    ) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let field = field.inner();
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqDiffractionPsf::compute(&engine, field, pupil_size, grid_size)
                .map_err(error::seq)
        });
        Ok(Self { inner: computed.map_err(error::seq)? })
    }

    /// Transforms an existing pupil function to a `grid_size × grid_size` grid.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for a grid that is not a power of two
    /// or is smaller than the pupil.
    #[staticmethod]
    fn from_pupil(py: Python<'_>, pupil: &Pupil, grid_size: usize) -> PyResult<Self> {
        let inner = pupil.inner().clone();
        let transformed = py.detach(move || -> PyResult<_> {
            SeqDiffractionPsf::from_pupil(&inner, grid_size).map_err(error::seq)
        });
        Ok(Self { inner: transformed.map_err(error::seq)? })
    }

    /// Strehl ratio: the peak intensity against the diffraction-limited peak of
    /// the same pupil mask.
    #[getter]
    fn strehl(&self) -> f64 {
        self.inner.strehl
    }

    /// Pupil samples across the diameter.
    #[getter]
    fn pupil_size(&self) -> usize {
        self.inner.pupil_size
    }

    /// The zero-padded FFT grid.
    #[getter]
    fn grid_size(&self) -> usize {
        self.inner.grid_size
    }

    /// The vacuum wavelength in nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm
    }

    /// `(x, y)` pixel spacing in mm.
    #[getter]
    fn spacing_mm(&self) -> (f64, f64) {
        (self.inner.spacing_mm.x, self.inner.spacing_mm.y)
    }

    /// The brightest pixel, `(column, row)`.
    #[getter]
    fn peak_index(&self) -> (usize, usize) {
        self.inner.peak_index()
    }

    /// The `grid_size × grid_size` intensities, the zero frequency at the centre.
    #[getter]
    fn samples(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.samples.clone(),
            self.inner.grid_size,
            self.inner.grid_size,
            "the PSF grid",
        )
    }

    /// The total intensity over the grid, `grid_size²/transmitting` by Parseval.
    fn total(&self) -> f64 {
        self.inner.total()
    }

    fn __repr__(&self) -> String {
        format!(
            "<DiffractionPsf {}² pupil on {}², Strehl {:.9}>",
            self.inner.pupil_size, self.inner.grid_size, self.inner.strehl
        )
    }
}

/// One MTF curve: its frequencies and its modulations.
#[pyclass(module = "taffeta", name = "MtfCurve")]
#[derive(Clone)]
pub struct Curve {
    /// The engine's curve.
    inner: SeqMtfCurve,
}

#[pymethods]
impl Curve {
    /// Spatial frequencies in cycles per millimetre.
    #[getter]
    fn frequencies_cpmm(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.frequencies_cpmm.clone())
    }

    /// Modulations at those frequencies, in `[0, 1]`.
    #[getter]
    fn values(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.values.clone())
    }

    /// The diffraction cutoff of this direction, in cycles/mm.
    #[getter]
    fn cutoff_cpmm(&self) -> f64 {
        self.inner.cutoff_cpmm
    }

    /// The modulation at a frequency, linearly interpolated and clamped.
    fn at(&self, frequency_cpmm: f64) -> f64 {
        self.inner.at(frequency_cpmm)
    }

    /// The frequency at which the curve first falls to `value`, or `None`.
    fn frequency_at(&self, value: f64) -> Option<f64> {
        self.inner.frequency_at(value)
    }

    /// The area under the curve, in cycles/mm.
    fn area(&self) -> f64 {
        self.inner.area()
    }

    fn __len__(&self) -> usize {
        self.inner.values.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<MtfCurve {} samples to {:.6} cycles/mm>",
            self.inner.values.len(),
            self.inner.cutoff_cpmm
        )
    }
}

/// A modulation transfer function at one field and wavelength.
#[pyclass(module = "taffeta", name = "Mtf")]
#[derive(Clone)]
pub struct Transfer {
    /// The engine's curves.
    inner: SeqMtf,
}

#[pymethods]
impl Transfer {
    /// The **geometric** MTF of `frequencies_cpmm`, from a traced spot diagram.
    ///
    /// `bins` is the number of cells the spot is histogrammed into along each
    /// axis, and the cutoff comes from the traced marginal rays.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] from the trace, the marginal-ray
    /// calibration, or when no sample reaches the image inside the pupil.
    #[staticmethod]
    fn geometric(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        frequencies_cpmm: Vec<f64>,
        bins: usize,
        pattern: &Pattern,
    ) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, pattern) = (field.inner(), pattern.inner());
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqMtf::geometric(&engine, field, &frequencies_cpmm, bins, pattern)
                .map_err(error::seq)
        });
        Ok(Self { inner: computed.map_err(error::seq)? })
    }

    /// The geometric MTF of an existing spot diagram, with the cutoff supplied.
    ///
    /// `cutoff_cpmm` is `(sagittal, tangential)` in cycles/mm.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] when no sample reaches the image
    /// inside the pupil.
    #[staticmethod]
    fn geometric_from_spot(
        py: Python<'_>,
        spot: &Spot,
        frequencies_cpmm: Vec<f64>,
        bins: usize,
        cutoff_cpmm: (f64, f64),
    ) -> PyResult<Self> {
        let diagram = spot.engine().clone();
        let cutoff = taffeta::core::types::Vec2::new(cutoff_cpmm.0, cutoff_cpmm.1);
        let computed = py.detach(move || -> PyResult<_> {
            SeqMtf::geometric_from_spot(&diagram, &frequencies_cpmm, bins, cutoff)
                .map_err(error::seq)
        });
        Ok(Self { inner: computed.map_err(error::seq)? })
    }

    /// The **diffraction** MTF of a pupil function: its normalized
    /// autocorrelation along both cuts.
    #[staticmethod]
    fn diffraction(py: Python<'_>, pupil: &Pupil) -> Self {
        let inner = pupil.inner().clone();
        Self { inner: py.detach(move || SeqMtf::diffraction(&inner)) }
    }

    /// Traces a `pupil_size × pupil_size` pupil and returns its diffraction MTF.
    ///
    /// # Errors
    /// As [`PupilFunction.compute`].
    #[staticmethod]
    fn diffraction_with(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        pupil_size: usize,
    ) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let field = field.inner();
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqMtf::diffraction_with(&engine, field, pupil_size).map_err(error::seq)
        });
        Ok(Self { inner: computed.map_err(error::seq)? })
    }

    /// A frequency grid from zero to `cutoff_cpmm` in `points` samples.
    #[staticmethod]
    fn frequency_grid(py: Python<'_>, cutoff_cpmm: f64, points: usize) -> Py<PyArray1<f64>> {
        array1(py, SeqMtf::frequency_grid(cutoff_cpmm, points))
    }

    /// `"geometric"` or `"diffraction"`.
    #[getter]
    fn kind(&self) -> &'static str {
        match self.inner.kind {
            SeqMtfKind::Geometric => "geometric",
            SeqMtfKind::Diffraction => "diffraction",
        }
    }

    /// The vacuum wavelength in nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm
    }

    /// The meridional curve, along the field's own plane.
    #[getter]
    fn tangential(&self) -> Curve {
        Curve { inner: self.inner.tangential.clone() }
    }

    /// The orthogonal curve.
    #[getter]
    fn sagittal(&self) -> Curve {
        Curve { inner: self.inner.sagittal.clone() }
    }

    /// Both curves at one frequency, `(tangential, sagittal)`.
    fn at(&self, frequency_cpmm: f64) -> (f64, f64) {
        self.inner.at(frequency_cpmm)
    }

    /// The diffraction-limited curve of this analysis' cutoff.
    fn diffraction_limit(&self) -> Curve {
        Curve { inner: self.inner.diffraction_limit() }
    }

    fn __repr__(&self) -> String {
        format!(
            "<Mtf {} to {:.6} cycles/mm, {} samples>",
            self.kind(),
            self.inner.tangential.cutoff_cpmm,
            self.inner.tangential.values.len()
        )
    }
}

/// The diffraction-limited MTF of a clear circular pupil at one frequency.
///
/// `2/π·(φ − cos φ·sin φ)` with `φ = arccos(f/f_c)`: one at zero frequency and
/// zero at the cutoff, clamped outside it.
#[pyfunction]
#[pyo3(name = "diffraction_limited_mtf")]
fn diffraction_limit(frequency_cpmm: f64, cutoff_cpmm: f64) -> f64 {
    seq_diffraction_limited_mtf(frequency_cpmm, cutoff_cpmm)
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Pupil>()?;
    m.add_class::<Geometric>()?;
    m.add_class::<Diffraction>()?;
    m.add_class::<Curve>()?;
    m.add_class::<Transfer>()?;
    m.add_function(wrap_pyfunction!(diffraction_limit, m)?)?;
    Ok(())
}
