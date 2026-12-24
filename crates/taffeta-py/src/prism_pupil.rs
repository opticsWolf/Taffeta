//! The polarized pupil a prism makes, and its diffraction image.
//!
//! `trace_prism_pupil` samples a collimated beam through a prism on a square
//! grid. `PrismPupil.for_polarization` turns the samples into a `JonesPupil`,
//! which `DiffractionPsf.from_jones_pupil` and `Mtf.diffraction_jones` read. All
//! of it is `taffeta::prism_pupil`'s and `taffeta::seq::analysis`'s.
//!
//! Every grid has the axes `(row, column)`, with the column along the launch
//! plane's local x and the row along its local y.

use numpy::ndarray::{Array2, Array4};
use numpy::{AllowTypeChange, IntoPyArray, PyArray2, PyArray4, PyArrayLike3, PyUntypedArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use taffeta::core::nalgebra::Complex;
use taffeta::core::polarization::JonesVector;
use taffeta::core::{Aperture, Frame, Vec2, Vec3};
use taffeta::prism_pupil::{
    PrismPupil as SeqPrismPupil, PrismPupilSample, PrismPupilSpec as SeqPrismPupilSpec, RidgeMask as SeqRidgeMask,
    trace_prism_pupil as seq_trace_prism_pupil,
};
use taffeta::seq::analysis::JonesPupil as SeqJonesPupil;
use taffeta::seq::field::Field as SeqField;

use crate::convert::array2_flat;
use crate::error;
use crate::sequential::Field;
use crate::waveguide::{Shaped, with_scene};

/// A point or a direction in mm or as a unit vector.
type Triple = (f64, f64, f64);

/// The engine's vector.
fn vector((x, y, z): Triple) -> Vec3 {
    Vec3::new(x, y, z)
}

/// An invalid argument is a `ValueError`, and an engine's error is its own class.
fn pupil_error(error: taffeta::Error) -> PyErr {
    match error {
        taffeta::Error::InvalidParameter(message) => PyValueError::new_err(message),
        taffeta::Error::Seq(error) => error::seq(error),
        taffeta::Error::Waveguide(error) => error::waveguide(error),
        taffeta::Error::Core(error) => error::core(error),
        other => error::taffeta(other),
    }
}

/// The strip of the pupil that a roof's ridge blocks.
#[pyclass(module = "taffeta", name = "RidgeMask", frozen)]
#[derive(Clone, Copy)]
pub struct RidgeMask {
    /// The engine's mask.
    inner: SeqRidgeMask,
}

#[pymethods]
impl RidgeMask {
    /// A strip along `ridge`, two points in mm as `RoofPrism.ridge` gives them.
    ///
    /// `width_mm` is the full blocked width in the launch plane. Zero blocks
    /// nothing. `trace_prism_pupil` checks both values.
    #[new]
    fn new(ridge: (Triple, Triple), width_mm: f64) -> Self {
        Self {
            inner: SeqRidgeMask {
                ridge: [vector(ridge.0), vector(ridge.1)],
                width_mm,
            },
        }
    }

    /// The two points on the ridge, mm.
    #[getter]
    fn ridge(&self) -> (Triple, Triple) {
        let [a, b] = self.inner.ridge;
        ((a.x, a.y, a.z), (b.x, b.y, b.z))
    }

    /// The full blocked width, mm.
    #[getter]
    fn width_mm(&self) -> f64 {
        self.inner.width_mm
    }

    fn __repr__(&self) -> String {
        format!("<RidgeMask {} mm wide>", self.inner.width_mm)
    }
}

/// How to sample a collimated pupil through a prism.
#[pyclass(module = "taffeta", name = "PrismPupilSpec", frozen)]
#[derive(Clone)]
pub struct PrismPupilSpec {
    /// The launch plane.
    launch_frame: Frame,
    /// Samples on each side of the grid.
    size: usize,
    /// First to last sample centre, mm.
    diameter_mm: f64,
    /// The aperture in the launch plane.
    aperture: Aperture,
    /// The vacuum wavelength, nm.
    wavelength_nm: f64,
    /// The exit detector's surface id.
    detector: usize,
    /// The allowed primary routes.
    routes: Vec<Vec<usize>>,
    /// The Jones axes on the exit side.
    output_axes: [Vec3; 2],
    /// The ridge strip.
    ridge: Option<SeqRidgeMask>,
    /// The field label of the results.
    field: SeqField,
    /// The exit medium's index.
    n_image: f64,
    /// The direction-cosine bandwidth along the grid's x and y.
    bandwidth: Vec2,
}

#[pymethods]
impl PrismPupilSpec {
    /// The launch plane has its origin at `launch_origin_mm` and is turned by
    /// `launch_tilts_deg` about the global x, y and z, as `Detector` is. The rays
    /// run along its local `+z`.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for a launch plane that is not
    /// finite. `trace_prism_pupil` checks the rest.
    #[new]
    #[pyo3(signature = (
        *,
        launch_origin_mm,
        launch_tilts_deg,
        size,
        diameter_mm,
        aperture,
        wavelength_nm,
        detector,
        routes,
        output_axes,
        bandwidth,
        ridge = None,
        field = None,
        n_image = 1.0
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        launch_origin_mm: Triple,
        launch_tilts_deg: Triple,
        size: usize,
        diameter_mm: f64,
        aperture: &Shaped,
        wavelength_nm: f64,
        detector: usize,
        routes: Vec<Vec<usize>>,
        output_axes: (Triple, Triple),
        bandwidth: (f64, f64),
        ridge: Option<&RidgeMask>,
        field: Option<&Field>,
        n_image: f64,
    ) -> PyResult<Self> {
        let (tilt_x, tilt_y, tilt_z) = launch_tilts_deg;
        Ok(Self {
            launch_frame: Frame::from_tilts_deg(vector(launch_origin_mm), tilt_x, tilt_y, tilt_z)
                .map_err(error::core)?,
            size,
            diameter_mm,
            aperture: aperture.engine(),
            wavelength_nm,
            detector,
            routes,
            output_axes: [vector(output_axes.0), vector(output_axes.1)],
            ridge: ridge.map(|mask| mask.inner),
            field: field.map_or_else(SeqField::on_axis, Field::inner),
            n_image,
            bandwidth: Vec2::new(bandwidth.0, bandwidth.1),
        })
    }

    /// The same sampling at another wavelength, nm.
    fn with_wavelength_nm(&self, wavelength_nm: f64) -> Self {
        Self {
            wavelength_nm,
            ..self.clone()
        }
    }

    /// The same sampling with another ridge strip, or with none.
    #[pyo3(signature = (ridge))]
    fn with_ridge(&self, ridge: Option<&RidgeMask>) -> Self {
        Self {
            ridge: ridge.map(|mask| mask.inner),
            ..self.clone()
        }
    }

    /// Samples on each side of the grid.
    #[getter]
    fn size(&self) -> usize {
        self.size
    }

    /// The vacuum wavelength, nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// The ridge strip, if there is one.
    #[getter]
    fn ridge(&self) -> Option<RidgeMask> {
        self.ridge.map(|inner| RidgeMask { inner })
    }

    fn __repr__(&self) -> String {
        format!(
            "<PrismPupilSpec {0}x{0} samples over {1} mm at {2} nm, {3} routes>",
            self.size,
            self.diameter_mm,
            self.wavelength_nm,
            self.routes.len()
        )
    }
}

/// What a prism does to each sample of a collimated pupil.
#[pyclass(module = "taffeta", name = "PrismPupil", frozen)]
pub struct PrismPupil {
    /// The engine's pupil.
    inner: SeqPrismPupil,
    /// Samples on each side of the grid.
    size: usize,
    /// The vacuum wavelength, nm.
    wavelength_nm: f64,
}

impl PrismPupil {
    /// One number per sample, and `blocked` where no light arrives.
    fn grid(
        &self,
        py: Python<'_>,
        blocked: f64,
        value: impl Fn(&PrismPupilSample) -> f64,
    ) -> PyResult<Py<PyArray2<f64>>> {
        let values = self
            .inner
            .samples()
            .iter()
            .map(|sample| sample.as_ref().map_or(blocked, &value))
            .collect();
        array2_flat(py, values, self.size, self.size, "the prism pupil")
    }
}

#[pymethods]
impl PrismPupil {
    /// Samples on each side of the grid.
    #[getter]
    fn size(&self) -> usize {
        self.size
    }

    /// The vacuum wavelength, nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// Where light arrives, as booleans, shape `(size, size)`.
    fn transmits(&self, py: Python<'_>) -> PyResult<Py<PyArray2<bool>>> {
        let flat = self.inner.samples().iter().map(Option::is_some).collect();
        let array = Array2::from_shape_vec((self.size, self.size), flat)
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(array.into_pyarray(py).unbind())
    }

    /// The Jones matrix of each sample, shape `(size, size, 2, 2)`.
    ///
    /// It takes the launch plane's `(E_x, E_y)` to the components along the two
    /// output axes. The path phase and the ridge are not in it. It is zero where
    /// no light arrives.
    fn jones(&self, py: Python<'_>) -> PyResult<Py<PyArray4<Complex<f64>>>> {
        let flat = self
            .inner
            .samples()
            .iter()
            .flat_map(|sample| {
                sample.map_or([Complex::default(); 4], |sample| {
                    let matrix = sample.jones;
                    [matrix.a, matrix.b, matrix.c, matrix.d]
                })
            })
            .collect();
        let array = Array4::from_shape_vec((self.size, self.size, 2, 2), flat)
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(array.into_pyarray(py).unbind())
    }

    /// The optical path less that of the first transmitted sample, mm, shape
    /// `(size, size)`. It is NaN where no light arrives.
    fn opd_mm(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        self.grid(py, f64::NAN, |sample| sample.opd_mm)
    }

    /// The part of each cell the ridge leaves open, used as an amplitude, shape
    /// `(size, size)`. It is zero where no light arrives.
    fn ridge_amplitude(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        self.grid(py, 0.0, |sample| sample.ridge_amplitude)
    }

    /// The pupil field for a launch polarization `(E_x, E_y)` in the launch
    /// plane's own axes, with the path phase and the ridge.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] if no light is left.
    fn for_polarization(&self, jones: (Complex<f64>, Complex<f64>)) -> PyResult<JonesPupil> {
        let inner = self
            .inner
            .for_polarization(JonesVector::new(jones.0, jones.1))
            .map_err(pupil_error)?;
        Ok(JonesPupil {
            inner,
            size: self.size,
            wavelength_nm: self.wavelength_nm,
        })
    }

    fn __repr__(&self) -> String {
        let open = self.inner.samples().iter().flatten().count();
        format!(
            "<PrismPupil {0}x{0} at {1} nm, {open} samples transmit>",
            self.size, self.wavelength_nm
        )
    }
}

/// Traces a collimated pupil through a prism, with both input polarizations.
///
/// `scene` is a prism with an absorbing detector normal to the exit beam. The GIL
/// is released during the trace.
///
/// # Errors
/// `ValueError` for a bad grid, detector, route, ridge or output axis, for an
/// ambiguous path, and when nothing arrives.
/// [`CoreError`][crate::error::CoreError] or
/// [`WaveguideError`][crate::error::WaveguideError] when a ray cannot be traced.
#[pyfunction]
fn trace_prism_pupil(py: Python<'_>, scene: &Bound<'_, PyAny>, spec: &PrismPupilSpec) -> PyResult<PrismPupil> {
    let spec = spec.clone();
    let (size, wavelength_nm) = (spec.size, spec.wavelength_nm);
    let inner = with_scene(scene, |scene| {
        py.detach(|| {
            let routes: Vec<&[usize]> = spec.routes.iter().map(Vec::as_slice).collect();
            seq_trace_prism_pupil(
                scene,
                &SeqPrismPupilSpec {
                    launch_frame: spec.launch_frame,
                    size: spec.size,
                    diameter_mm: spec.diameter_mm,
                    aperture: spec.aperture,
                    wavelength_nm: spec.wavelength_nm,
                    detector: spec.detector,
                    routes: &routes,
                    output_axes: spec.output_axes,
                    ridge: spec.ridge,
                    field: spec.field,
                    n_image: spec.n_image,
                    bandwidth: spec.bandwidth,
                },
            )
        })
    })?
    .map_err(pupil_error)?;
    Ok(PrismPupil {
        inner,
        size,
        wavelength_nm,
    })
}

/// A pupil whose two field components interfere each with itself.
///
/// `DiffractionPsf.from_jones_pupil` and `Mtf.diffraction_jones` read it.
#[pyclass(module = "taffeta", name = "JonesPupil", frozen)]
#[derive(Clone)]
pub struct JonesPupil {
    /// The engine's pupil.
    inner: SeqJonesPupil,
    /// Samples on each side of the grid.
    size: usize,
    /// The vacuum wavelength, nm.
    wavelength_nm: f64,
}

impl JonesPupil {
    /// The engine's pupil.
    pub(crate) fn inner(&self) -> &SeqJonesPupil {
        &self.inner
    }
}

#[pymethods]
impl JonesPupil {
    /// `fields` has shape `(size, size, 2)`: rows along pupil y, columns along
    /// pupil x, then the two components in one basis for all samples.
    ///
    /// `bandwidth` is the span of direction cosines on the image side, along x and
    /// along y.
    ///
    /// # Errors
    /// `ValueError` for another shape, and [`SeqError`][crate::error::SeqError]
    /// for a grid below 2×2, a dark pupil, or a value that is not usable.
    #[new]
    #[pyo3(signature = (fields, wavelength_nm, bandwidth, *, field = None, n_image = 1.0))]
    #[allow(clippy::needless_pass_by_value)] // PyO3 hands the array over by value
    fn new(
        fields: PyArrayLike3<'_, Complex<f64>, AllowTypeChange>,
        wavelength_nm: f64,
        bandwidth: (f64, f64),
        field: Option<&Field>,
        n_image: f64,
    ) -> PyResult<Self> {
        let shape = fields.shape();
        let size = shape[0];
        if shape[1] != size || shape[2] != 2 {
            return Err(PyValueError::new_err(format!(
                "the pupil fields must have shape (size, size, 2), found {shape:?}"
            )));
        }
        let samples: Vec<JonesVector> = fields
            .as_array()
            .rows()
            .into_iter()
            .map(|pair| JonesVector::new(pair[0], pair[1]))
            .collect();
        let inner = SeqJonesPupil::new(
            size,
            &samples,
            field.map_or_else(SeqField::on_axis, Field::inner),
            wavelength_nm,
            n_image,
            Vec2::new(bandwidth.0, bandwidth.1),
        )
        .map_err(error::seq)?;
        Ok(Self {
            inner,
            size,
            wavelength_nm,
        })
    }

    /// Samples on each side of the grid.
    #[getter]
    fn size(&self) -> usize {
        self.size
    }

    /// The vacuum wavelength, nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    fn __repr__(&self) -> String {
        format!("<JonesPupil {0}x{0} at {1} nm>", self.size, self.wavelength_nm)
    }
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class` or `add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<RidgeMask>()?;
    m.add_class::<PrismPupilSpec>()?;
    m.add_class::<PrismPupil>()?;
    m.add_function(wrap_pyfunction!(trace_prism_pupil, m)?)?;
    m.add_class::<JonesPupil>()?;
    Ok(())
}
