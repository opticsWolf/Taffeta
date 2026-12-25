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
    DiffractionPsf as SeqDiffractionPsf, GeometricPsf as SeqGeometricPsf, Mtf as SeqMtf, MtfCurve as SeqMtfCurve,
    MtfErrorTarget as SeqMtfErrorTarget, MtfFieldPatch as SeqMtfFieldPatch, MtfKind as SeqMtfKind,
    MtfSampleDomain as SeqMtfSampleDomain, MtfWavelengths as SeqMtfWavelengths, PupilFunction as SeqPupilFunction,
    SampledMtf as SeqSampledMtf, SampledMtfResult as SeqSampledMtfResult,
    diffraction_limited_mtf as seq_diffraction_limited_mtf,
};

use crate::convert::{array1, array2_flat, complex2};
use crate::error;
use crate::prism_pupil::JonesPupil;
use crate::sampling::{Sequence, Spectrum};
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
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// `compute` with the bandwidth, and so every frequency and PSF pixel made
    /// from it, measured along a curved image: in the plane that touches it at the
    /// chief ray's hit instead of the plane of its vertex.
    ///
    /// # Errors
    /// As `compute`, and for an image without a normal everywhere.
    #[staticmethod]
    fn compute_on_surface(py: Python<'_>, launcher: &Launcher, field: &Field, size: usize) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let field = field.inner();
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqPupilFunction::compute_on_surface(&engine, field, size).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// The unaberrated reference pupil: unit amplitude on the disc, zero phase.
    #[staticmethod]
    fn ideal(size: usize) -> Self {
        Self {
            inner: SeqPupilFunction::ideal(size),
        }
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
    fn compute(py: Python<'_>, launcher: &Launcher, field: &Field, cells: usize, pattern: &Pattern) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, pattern) = (field.inner(), pattern.inner());
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqGeometricPsf::compute_with(&engine, field, cells, pattern).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// Bins an existing spot diagram, without tracing anything.
    #[staticmethod]
    fn from_spot(spot: &Spot, cells: usize) -> Self {
        Self {
            inner: SeqGeometricPsf::from_spot(spot.engine(), cells),
        }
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
        array2_flat(
            py,
            self.inner.samples.clone(),
            self.inner.cells,
            self.inner.cells,
            "the PSF",
        )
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
            SeqDiffractionPsf::compute(&engine, field, pupil_size, grid_size).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// Transforms an existing pupil function to a `grid_size × grid_size` grid.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for a grid that is not a power of two
    /// or is smaller than the pupil.
    #[staticmethod]
    fn from_pupil(py: Python<'_>, pupil: &Pupil, grid_size: usize) -> PyResult<Self> {
        let inner = pupil.inner().clone();
        let transformed =
            py.detach(move || -> PyResult<_> { SeqDiffractionPsf::from_pupil(&inner, grid_size).map_err(error::seq) });
        Ok(Self {
            inner: transformed.map_err(error::seq)?,
        })
    }

    /// Transforms a Jones pupil: the two field components' images added.
    ///
    /// `strehl` is then the peak against a pupil of the same open samples with
    /// unit amplitude, so a loss of power lowers it too.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for a grid that is not a power of two
    /// or is smaller than the pupil.
    #[staticmethod]
    fn from_jones_pupil(py: Python<'_>, pupil: &JonesPupil, grid_size: usize) -> PyResult<Self> {
        py.detach(|| SeqDiffractionPsf::from_jones_pupil(pupil.inner(), grid_size))
            .map(|inner| Self { inner })
            .map_err(error::seq)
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

/// Work per replicate for a sampled geometric MTF.
///
/// The estimator integrates the complex transfer function over the pupil
/// directly — `MTF(f) = |E[exp(i 2π f·x)]|` — instead of histogramming the spot
/// into a binned LSF, so its error bar comes from the spread over the replicates
/// rather than from a binning constant. `points` powers of two give Sobol its
/// dyadic stratification; `scrambles` is how many independent replications the
/// mean and its jackknife error are taken over, at least two.
#[pyclass(module = "taffeta", name = "SampledMtf")]
#[derive(Clone, Copy)]
pub struct Sampled {
    /// The engine's settings.
    inner: SeqSampledMtf,
}

#[pymethods]
impl Sampled {
    #[new]
    #[pyo3(signature = (points, scrambles = 8, sequence = None))]
    fn new(points: usize, scrambles: usize, sequence: Option<&Sequence>) -> Self {
        let sequence = sequence.map_or_else(Sequence::default_engine, Sequence::inner);
        Self {
            inner: SeqSampledMtf {
                points,
                scrambles,
                sequence,
            },
        }
    }

    /// Points per scramble: powers of two give the best Sobol stratification.
    #[getter]
    fn points(&self) -> usize {
        self.inner.points
    }

    /// Independent scrambles, at least two.
    #[getter]
    fn scrambles(&self) -> usize {
        self.inner.scrambles
    }

    /// The point-sequence family.
    #[getter]
    fn sequence(&self) -> Sequence {
        Sequence::from_engine(self.inner.sequence)
    }

    /// The rays one run draws: `points × scrambles`.
    #[getter]
    fn rays(&self) -> usize {
        self.inner.points * self.inner.scrambles
    }

    fn __repr__(&self) -> String {
        format!(
            "<SampledMtf {} points × {} scrambles, {} sequence>",
            self.inner.points,
            self.inner.scrambles,
            self.sequence().label()
        )
    }
}

impl Sampled {
    /// The engine's settings.
    pub(crate) fn inner(&self) -> SeqSampledMtf {
        self.inner
    }

    /// The wrapper around settings the engine handed back.
    pub(crate) fn wrap(inner: SeqSampledMtf) -> Self {
        Self { inner }
    }
}

/// An absolute standard-error target for both directions at every frequency.
///
/// In modulation units: `0.002` is "every value on the curve is right to plus or
/// minus two thousandths". The run starts at the settings' point count and doubles
/// up to `max_points` until every frequency is inside it, and returns the estimate
/// either way.
#[pyclass(module = "taffeta", name = "MtfErrorTarget", frozen)]
#[derive(Clone, Copy)]
pub struct ErrorTarget {
    /// The engine's target.
    inner: SeqMtfErrorTarget,
}

#[pymethods]
impl ErrorTarget {
    #[new]
    fn new(standard_error: f64, max_points: usize) -> Self {
        Self {
            inner: SeqMtfErrorTarget {
                standard_error,
                max_points,
            },
        }
    }

    /// The requested standard error, in modulation units.
    #[getter]
    fn standard_error(&self) -> f64 {
        self.inner.standard_error
    }

    /// The cap on points per scramble.
    #[getter]
    fn max_points(&self) -> usize {
        self.inner.max_points
    }

    fn __repr__(&self) -> String {
        format!(
            "<MtfErrorTarget ±{} up to {} points>",
            self.inner.standard_error, self.inner.max_points
        )
    }
}

/// The wavelength distribution of a sampled geometric MTF.
///
/// `mono` uses the launcher's own wavelength; `band` is uniform over an interval
/// and `spectrum` follows a tabulated density, which is what turns the analysis
/// into a polychromatic MTF.
#[pyclass(module = "taffeta", name = "MtfWavelengths", frozen)]
#[derive(Clone)]
pub struct Wavelengths {
    /// The engine's distribution, owned.
    inner: OwnedWavelengths,
}

/// [`SeqMtfWavelengths`] without its borrow, so a Python object can own one.
#[derive(Clone)]
enum OwnedWavelengths {
    /// The launcher's nominal wavelength.
    Mono,
    /// A uniform band.
    Band { min_nm: f64, max_nm: f64 },
    /// A tabulated density.
    Spectrum(Spectrum),
}

impl Wavelengths {
    /// The engine's distribution, borrowed from this object.
    fn engine(&self) -> SeqMtfWavelengths<'_> {
        match &self.inner {
            OwnedWavelengths::Mono => SeqMtfWavelengths::Mono,
            OwnedWavelengths::Band { min_nm, max_nm } => SeqMtfWavelengths::Band {
                min_nm: *min_nm,
                max_nm: *max_nm,
            },
            OwnedWavelengths::Spectrum(spectrum) => SeqMtfWavelengths::Spectrum(spectrum.inner()),
        }
    }
}

#[pymethods]
impl Wavelengths {
    /// The launcher's nominal wavelength.
    #[staticmethod]
    fn mono() -> Self {
        Self {
            inner: OwnedWavelengths::Mono,
        }
    }

    /// A uniform band `[min_nm, max_nm)`.
    #[staticmethod]
    fn band(min_nm: f64, max_nm: f64) -> Self {
        Self {
            inner: OwnedWavelengths::Band { min_nm, max_nm },
        }
    }

    /// A tabulated :class:`Spectrum`.
    #[staticmethod]
    fn spectrum(spectrum: &Spectrum) -> Self {
        Self {
            inner: OwnedWavelengths::Spectrum(spectrum.clone()),
        }
    }

    /// `"mono"`, `"band"` or `"spectrum"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            OwnedWavelengths::Mono => "mono",
            OwnedWavelengths::Band { .. } => "band",
            OwnedWavelengths::Spectrum(_) => "spectrum",
        }
    }

    fn __repr__(&self) -> String {
        match &self.inner {
            OwnedWavelengths::Mono => "<MtfWavelengths mono>".to_string(),
            OwnedWavelengths::Band { min_nm, max_nm } => {
                format!("<MtfWavelengths band {min_nm} to {max_nm} nm>")
            }
            OwnedWavelengths::Spectrum(spectrum) => {
                let (low, high) = spectrum.inner().bounds();
                format!("<MtfWavelengths spectrum {low} to {high} nm>")
            }
        }
    }
}

/// A uniform rectangular field patch centred on the requested field.
///
/// The MTF is then averaged over that area, and each sampled field's spots are
/// registered to the nominal-wavelength chief ray there, so a patch measures the
/// average transfer over a small image region rather than a single point of it.
/// The half-widths are degrees for an angular field and mm for a height.
#[pyclass(module = "taffeta", name = "MtfFieldPatch", frozen)]
#[derive(Clone, Copy)]
pub struct Patch {
    /// The engine's patch.
    inner: SeqMtfFieldPatch,
}

#[pymethods]
impl Patch {
    #[new]
    fn new(half_x: f64, half_y: f64) -> Self {
        Self {
            inner: SeqMtfFieldPatch { half_x, half_y },
        }
    }

    /// The half-width along `x`, in degrees or mm as the field is.
    #[getter]
    fn half_x(&self) -> f64 {
        self.inner.half_x
    }

    /// The half-width along `y`, in degrees or mm as the field is.
    #[getter]
    fn half_y(&self) -> f64 {
        self.inner.half_y
    }

    fn __repr__(&self) -> String {
        format!("<MtfFieldPatch ±{} × ±{}>", self.inner.half_x, self.inner.half_y)
    }
}

/// The optional sampling dimensions of a sampled MTF, and the seed its scrambles
/// start from.
///
/// Everything here is optional: the default is the launcher's wavelength, no
/// field patch, and seed zero, which is one monochromatic MTF at one field. A
/// fixed seed reproduces the same samples, which is what makes two runs
/// comparable at all.
#[pyclass(module = "taffeta", name = "MtfSampleDomain")]
#[derive(Clone)]
pub struct Domain {
    /// The wavelength distribution.
    wavelengths: Wavelengths,
    /// The field patch, if any.
    field_patch: Option<Patch>,
    /// The base seed.
    seed: u64,
}

impl Domain {
    /// The engine's domain, borrowed from this object.
    fn engine(&self) -> SeqMtfSampleDomain<'_> {
        SeqMtfSampleDomain {
            wavelengths: self.wavelengths.engine(),
            field_patch: self.field_patch.map(|patch| patch.inner),
            seed: self.seed,
        }
    }
}

#[pymethods]
impl Domain {
    #[new]
    #[pyo3(signature = (wavelengths = None, field_patch = None, seed = 0))]
    fn new(wavelengths: Option<&Wavelengths>, field_patch: Option<&Patch>, seed: u64) -> Self {
        Self {
            wavelengths: wavelengths.cloned().unwrap_or_else(Wavelengths::mono),
            field_patch: field_patch.copied(),
            seed,
        }
    }

    /// The wavelength distribution.
    #[getter]
    fn wavelengths(&self) -> Wavelengths {
        self.wavelengths.clone()
    }

    /// The field patch, or `None`.
    #[getter]
    fn field_patch(&self) -> Option<Patch> {
        self.field_patch
    }

    /// The base seed of the scrambles.
    #[getter]
    fn seed(&self) -> u64 {
        self.seed
    }

    fn __repr__(&self) -> String {
        let patch = match self.field_patch {
            Some(patch) => format!("±{}×±{}", patch.inner.half_x, patch.inner.half_y),
            None => "point field".to_string(),
        };
        format!(
            "<MtfSampleDomain {} wavelengths, {patch}, seed {}>",
            self.wavelengths.kind(),
            self.seed
        )
    }
}

/// The sampled curves, and one standard error per value.
///
/// `tangential` and `sagittal` are the curve values at `frequencies_cpmm`, and
/// `tangential_standard_error` and `sagittal_standard_error` are their jackknife
/// standard errors in modulation units. `target_met` says whether a requested
/// target was reached, or is `None` when the count was fixed instead.
#[pyclass(module = "taffeta", name = "SampledMtfResult")]
pub struct SampledResult {
    /// The engine's answer.
    inner: SeqSampledMtfResult,
}

#[pymethods]
impl SampledResult {
    /// The curves, as an :class:`Mtf` of kind `"geometric"`.
    #[getter]
    fn mtf(&self) -> Transfer {
        Transfer {
            inner: self.inner.mtf.clone(),
        }
    }

    /// The frequencies the curves were sampled at, in cycles/mm.
    #[getter]
    fn frequencies_cpmm(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.mtf.tangential.frequencies_cpmm.clone())
    }

    /// The meridional MTF values, at `frequencies_cpmm`.
    #[getter]
    fn tangential(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.mtf.tangential.values.clone())
    }

    /// The orthogonal MTF values, at `frequencies_cpmm`.
    #[getter]
    fn sagittal(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.mtf.sagittal.values.clone())
    }

    /// One standard error per tangential value, in modulation units.
    #[getter]
    fn tangential_standard_error(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.tangential_standard_error.clone())
    }

    /// One standard error per sagittal value, in modulation units.
    #[getter]
    fn sagittal_standard_error(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.sagittal_standard_error.clone())
    }

    /// Points drawn per scramble, including any that were vignetted.
    #[getter]
    fn points(&self) -> usize {
        self.inner.points
    }

    /// Independent scrambles.
    #[getter]
    fn scrambles(&self) -> usize {
        self.inner.scrambles
    }

    /// Sampled pupil rays that reached the image, across every scramble.
    #[getter]
    fn image_hits(&self) -> usize {
        self.inner.image_hits
    }

    /// Whether a requested target was met, or `None` for a fixed ray count.
    #[getter]
    fn target_met(&self) -> Option<bool> {
        self.inner.target_met
    }

    fn __repr__(&self) -> String {
        let worst = self
            .inner
            .tangential_standard_error
            .iter()
            .chain(&self.inner.sagittal_standard_error)
            .fold(0.0_f64, |worst, se| worst.max(*se));
        format!(
            "<SampledMtfResult {} frequencies, {} points × {} scrambles, worst ±{:.4}>",
            self.inner.mtf.tangential.values.len(),
            self.inner.points,
            self.inner.scrambles,
            worst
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
            SeqMtf::geometric(&engine, field, &frequencies_cpmm, bins, pattern).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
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
            SeqMtf::geometric_from_spot(&diagram, &frequencies_cpmm, bins, cutoff).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// The **sampled** geometric MTF of `frequencies_cpmm`: the complex
    /// transfer function integrated directly over the pupil, with an error bar at
    /// every frequency.
    ///
    /// `MTF(f) = |E[exp(i 2π f·x)]|` over the pupil, estimated from `sampling`'s
    /// scrambled points and replicas. It is not the binned LSF that
    /// [`Mtf.geometric`] computes: there is no bin to trade resolution for noise
    /// against, and the standard error comes from the spread over the scrambles
    /// rather than from a curve's smoothness.
    ///
    /// The pupil bundle goes through the packet kernel, so the trace is the same
    /// one a spot diagram makes, four lanes at a time, and it falls back to the
    /// scalar path for a system the packet refuses.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] from the launch or the trace, for
    /// fewer than two scrambles, or when no ray reaches the image.
    #[staticmethod]
    #[pyo3(signature = (launcher, field, frequencies_cpmm, sampling))]
    fn geometric_sampled(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        frequencies_cpmm: Vec<f64>,
        sampling: &Sampled,
    ) -> PyResult<SampledResult> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, sampling) = (field.inner(), sampling.inner);
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqMtf::geometric_sampled(&engine, field, &frequencies_cpmm, &sampling).map_err(error::seq)
        });
        Ok(SampledResult {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// [`Mtf.geometric_sampled`] over a wavelength distribution and a field patch.
    ///
    /// With `MtfWavelengths.band` or `.spectrum` this is the polychromatic MTF, and
    /// with a `MtfFieldPatch` it is the average over a small image area. The
    /// default `domain` is monochromatic at the launcher's wavelength and a point
    /// field, so it differs from [`Mtf.geometric_sampled`] only in having a seed.
    ///
    /// # Errors
    /// As [`Mtf.geometric_sampled`], plus a wavelength interval or a patch the
    /// analysis refuses.
    #[staticmethod]
    #[pyo3(signature = (launcher, field, frequencies_cpmm, sampling, domain))]
    fn geometric_sampled_with(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        frequencies_cpmm: Vec<f64>,
        sampling: &Sampled,
        domain: &Domain,
    ) -> PyResult<SampledResult> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, sampling, domain) = (field.inner(), sampling.inner, domain.clone());
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqMtf::geometric_sampled_with(&engine, field, &frequencies_cpmm, &sampling, &domain.engine())
                .map_err(error::seq)
        });
        Ok(SampledResult {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// [`Mtf.geometric_sampled_with`], doubling the points until every standard
    /// error is inside `target` or its cap is reached.
    ///
    /// The estimate is returned in either case, so `target_met` says which
    /// happened: a run that hits the cap is still an answer, just a less certain
    /// one.
    ///
    /// # Errors
    /// As [`Mtf.geometric_sampled_with`], or if the target or its cap is invalid.
    #[staticmethod]
    #[pyo3(signature = (launcher, field, frequencies_cpmm, sampling, domain, target))]
    fn geometric_sampled_to_error(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        frequencies_cpmm: Vec<f64>,
        sampling: &Sampled,
        domain: &Domain,
        target: &ErrorTarget,
    ) -> PyResult<SampledResult> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, sampling, domain) = (field.inner(), sampling.inner, domain.clone());
        let target = target.inner;
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqMtf::geometric_sampled_to_error(&engine, field, &frequencies_cpmm, &sampling, &domain.engine(), target)
                .map_err(error::seq)
        });
        Ok(SampledResult {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// The **diffraction** MTF of a pupil function: its normalized
    /// autocorrelation along both cuts.
    #[staticmethod]
    fn diffraction(py: Python<'_>, pupil: &Pupil) -> Self {
        let inner = pupil.inner().clone();
        Self {
            inner: py.detach(move || SeqMtf::diffraction(&inner)),
        }
    }

    /// The diffraction MTF of a Jones pupil. The autocorrelations of the two
    /// field components are added before the modulus is taken.
    #[staticmethod]
    fn diffraction_jones(py: Python<'_>, pupil: &JonesPupil) -> Self {
        Self {
            inner: py.detach(|| SeqMtf::diffraction_jones(pupil.inner())),
        }
    }

    /// Traces a `pupil_size × pupil_size` pupil and returns its diffraction MTF.
    ///
    /// # Errors
    /// As [`PupilFunction.compute`].
    #[staticmethod]
    fn diffraction_with(py: Python<'_>, launcher: &Launcher, field: &Field, pupil_size: usize) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let field = field.inner();
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqMtf::diffraction_with(&engine, field, pupil_size).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// [`Mtf.diffraction_with`] with the frequencies and the cutoff along a curved
    /// image, in the plane that touches it at the chief ray's hit.
    ///
    /// # Errors
    /// As [`PupilFunction.compute_on_surface`].
    #[staticmethod]
    fn diffraction_on_surface(py: Python<'_>, launcher: &Launcher, field: &Field, pupil_size: usize) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let field = field.inner();
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            SeqMtf::diffraction_on_surface(&engine, field, pupil_size).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// [`Mtf.geometric`] with the frequencies and the cutoff along a curved image,
    /// in the plane that touches it at the chief ray's hit.
    ///
    /// # Errors
    /// As [`Mtf.geometric`], and for an image without a normal everywhere.
    #[staticmethod]
    fn geometric_on_surface(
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
            SeqMtf::geometric_on_surface(&engine, field, &frequencies_cpmm, bins, pattern).map_err(error::seq)
        });
        Ok(Self {
            inner: computed.map_err(error::seq)?,
        })
    }

    /// The sampled geometric MTF with the frequencies along a curved image, in the
    /// plane that touches it at the chief ray's hit of `field`.
    ///
    /// Without `domain` it is [`Mtf.geometric_sampled`], with it
    /// [`Mtf.geometric_sampled_with`], and with `target`
    /// [`Mtf.geometric_sampled_to_error`].
    ///
    /// # Errors
    /// As those, and for an image without a normal everywhere.
    #[staticmethod]
    #[pyo3(signature = (launcher, field, frequencies_cpmm, sampling, domain = None, target = None))]
    fn geometric_sampled_on_surface(
        py: Python<'_>,
        launcher: &Launcher,
        field: &Field,
        frequencies_cpmm: Vec<f64>,
        sampling: &Sampled,
        domain: Option<&Domain>,
        target: Option<&ErrorTarget>,
    ) -> PyResult<SampledResult> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, sampling, domain) = (field.inner(), sampling.inner, domain.cloned());
        let target = target.map(|t| t.inner);
        let computed = py.detach(move || -> PyResult<_> {
            let engine = crate::sequential::engine_of(&system, wavelength_nm, mode, radius)?;
            let domain = domain.as_ref().map_or_else(SeqMtfSampleDomain::default, Domain::engine);
            SeqMtf::geometric_sampled_on_surface(&engine, field, &frequencies_cpmm, &sampling, &domain, target)
                .map_err(error::seq)
        });
        Ok(SampledResult {
            inner: computed.map_err(error::seq)?,
        })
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
        Curve {
            inner: self.inner.tangential.clone(),
        }
    }

    /// The orthogonal curve.
    #[getter]
    fn sagittal(&self) -> Curve {
        Curve {
            inner: self.inner.sagittal.clone(),
        }
    }

    /// Both curves at one frequency, `(tangential, sagittal)`.
    fn at(&self, frequency_cpmm: f64) -> (f64, f64) {
        self.inner.at(frequency_cpmm)
    }

    /// The diffraction-limited curve of this analysis' cutoff.
    fn diffraction_limit(&self) -> Curve {
        Curve {
            inner: self.inner.diffraction_limit(),
        }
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
    m.add_class::<Sampled>()?;
    m.add_class::<ErrorTarget>()?;
    m.add_class::<Wavelengths>()?;
    m.add_class::<Patch>()?;
    m.add_class::<Domain>()?;
    m.add_class::<SampledResult>()?;
    m.add_function(wrap_pyfunction!(diffraction_limit, m)?)?;
    Ok(())
}
