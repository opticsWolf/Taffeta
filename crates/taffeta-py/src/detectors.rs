//! What a detector reads: interference of polygon beams, and a flat or curved
//! sensor that sees only the field in its own plane.
//!
//! Every number comes from `taffeta::waveguide`: `CoherenceDetector` sums the
//! fields of the beams that `BeamTracer.trace_field_with_phase` delivers, and
//! `SensorMap` bins the ray hits of a polarized trace. The binding converts the
//! arguments and copies the maps out.
//!
//! Every map has the axes of the other cell maps of this package:
//! `(bins_y, bins_x)`, with a last axis of four for Stokes parameters.

use std::sync::Arc;

use numpy::ndarray::{Array2, ArrayD, IxDyn};
use numpy::{
    AllowTypeChange, IntoPyArray, PyArray1, PyArray2, PyArray3, PyArrayDyn, PyArrayLikeDyn, PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyIndexError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyIterator;
use taffeta::coatings::EntranceLut;
use taffeta::core::coating::FresnelCoating;
use taffeta::core::nalgebra::Complex;
use taffeta::core::polarization::{JonesMatrix, Stokes};
use taffeta::waveguide as engine;

use crate::coatings::{Registry, Stack};
use crate::convert::{array1, array1_i64, array2, array2_flat, complex2};
use crate::error;
use crate::irradiance::{MapGrid, SubBin};
use crate::materials::Material;
use crate::reweight::{BeamResult, any_coating, stokes_to_array3};
use crate::waveguide::{Polarized, with_scene};

/// A cell map as a `(rows, columns)` array.
fn cells(py: Python<'_>, values: Vec<f64>, rows: usize, columns: usize) -> PyResult<Py<PyArray2<f64>>> {
    array2_flat(py, values, rows, columns, "a cell map")
}

/// The four Stokes parameters as a tuple.
fn stokes_tuple(stokes: &Stokes) -> (f64, f64, f64, f64) {
    (stokes.s0, stokes.s1, stokes.s2, stokes.s3)
}

// ------------------------------------------------------------ the phase trace

/// A beam trace that also keeps the optical path of each detector footprint.
#[pyclass(module = "taffeta", name = "PhasedBeamResult", frozen)]
pub struct PhasedBeamResult {
    /// The engine's result, shared with a deposit that runs without the GIL.
    inner: Arc<engine::PhasedBeamResult>,
}

impl PhasedBeamResult {
    /// The wrapper around a finished trace.
    pub(crate) fn wrap(inner: engine::PhasedBeamResult) -> Self {
        Self { inner: Arc::new(inner) }
    }

    /// One footprint and its phase.
    fn footprint(&self, index: usize) -> PyResult<(&engine::DetectorBeam, &engine::DetectorBeamPhase)> {
        self.inner.detector_beams().nth(index).ok_or_else(|| {
            PyIndexError::new_err(format!(
                "footprint {index} does not exist, the trace has {}",
                self.inner.detector_beams().len()
            ))
        })
    }
}

#[pymethods]
impl PhasedBeamResult {
    /// The ordinary beam result, with its energy ledger. It is a copy.
    #[getter]
    fn result(&self) -> BeamResult {
        BeamResult::wrap(self.inner.result().clone())
    }

    /// The vacuum wavelength of the launch, nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm()
    }

    /// The detector surface each footprint lies on, shape `(n,)`.
    fn surfaces(&self, py: Python<'_>) -> Py<PyArray1<i64>> {
        #[allow(clippy::cast_possible_wrap)]
        let ids = self
            .inner
            .detector_beams()
            .map(|(beam, _)| beam.surface as i64)
            .collect();
        array1_i64(py, ids)
    }

    /// The power of each footprint, shape `(n,)`.
    fn powers(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.detector_beams().map(|(beam, _)| beam.power).collect())
    }

    /// The unit direction in which each footprint's light arrives, in world
    /// axes, shape `(n, 3)`.
    fn directions(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .detector_beams()
            .map(|(_, phase)| phase.incident_direction().iter().copied().collect())
            .collect();
        array2(py, &rows, 3)
    }

    /// The complex field of each footprint in world axes, shape `(n, 3)`.
    ///
    /// It carries the phases of the interfaces. The phase of the optical path is
    /// not in it, see `optical_paths_mm`.
    fn fields(&self, py: Python<'_>) -> PyResult<Py<PyArray2<Complex<f64>>>> {
        let count = self.inner.detector_beams().len();
        let mut flat = Vec::with_capacity(3 * count);
        for (beam, _) in self.inner.detector_beams() {
            match &beam.field {
                Some(field) => flat.extend(field.iter().copied()),
                None => flat.extend([Complex::new(f64::NAN, f64::NAN); 3]),
            }
        }
        let array =
            Array2::from_shape_vec((count, 3), flat).map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(array.into_pyarray(py).unbind())
    }

    /// The optical path of each footprint at one position of its detector, mm,
    /// shape `(n,)`.
    ///
    /// `position_mm` is in the detector's own `(x, y)`. The path counts from the
    /// wavefront through the first launch vertex.
    fn optical_paths_mm(&self, py: Python<'_>, position_mm: (f64, f64)) -> Py<PyArray1<f64>> {
        let position = [position_mm.0, position_mm.1];
        array1(
            py,
            self.inner
                .detector_beams()
                .map(|(_, phase)| phase.optical_path_mm(position))
                .collect(),
        )
    }

    /// The optical path of footprint `first` less that of `second` at one
    /// position, mm.
    ///
    /// The subtraction is compensated, so it is more exact than the difference
    /// of two values of `optical_paths_mm`. Both footprints must lie on the same
    /// detector.
    ///
    /// # Errors
    /// `IndexError` for a footprint that does not exist, and `ValueError` for
    /// footprints on different detectors.
    fn path_difference_mm(&self, first: usize, second: usize, position_mm: (f64, f64)) -> PyResult<f64> {
        let ((a, phase_a), (b, phase_b)) = (self.footprint(first)?, self.footprint(second)?);
        if a.surface != b.surface {
            return Err(PyValueError::new_err(format!(
                "footprints {first} and {second} lie on different detectors, {} and {}",
                a.surface, b.surface
            )));
        }
        Ok(phase_a.difference_mm(phase_b, [position_mm.0, position_mm.1]))
    }

    /// The outline of one footprint in the detector's `(x, y)`, mm, shape
    /// `(vertices, 2)`.
    ///
    /// # Errors
    /// `IndexError` for a footprint that does not exist.
    fn polygon(&self, py: Python<'_>, index: usize) -> PyResult<Py<PyArray2<f64>>> {
        ring(py, &self.footprint(index)?.0.polygon)
    }

    /// How fast the density of each footprint falls along the detector's x and
    /// y, per mm, shape `(n, 2)`.
    ///
    /// The density is proportional to `exp(−(sx·x + sy·y))`. It is uniform, and
    /// the row zero, unless light crossed absorbing media between tilted faces.
    fn slopes_per_mm(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .detector_beams()
            .map(|(beam, _)| beam.slope.to_vec())
            .collect();
        array2(py, &rows, 2)
    }

    /// The holes of one footprint, each as `polygon` gives the outline.
    ///
    /// # Errors
    /// `IndexError` for a footprint that does not exist.
    fn holes(&self, py: Python<'_>, index: usize) -> PyResult<Vec<Py<PyArray2<f64>>>> {
        let (beam, _) = self.footprint(index)?;
        beam.holes.iter().map(|hole| ring(py, hole)).collect()
    }

    fn __len__(&self) -> usize {
        self.inner.detector_beams().len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<PhasedBeamResult {} footprints at {} nm, {:.6} of {:.6} delivered>",
            self.__len__(),
            self.inner.wavelength_nm(),
            self.inner.result().delivered,
            self.inner.result().input
        )
    }
}

/// One contour as a `(vertices, 2)` array.
fn ring(py: Python<'_>, points: &[[f64; 2]]) -> PyResult<Py<PyArray2<f64>>> {
    array2_flat(py, points.as_flattened().to_vec(), points.len(), 2, "a contour")
}

// ----------------------------------------------------------- the sensor model

/// How much of the light a pixel accepts against the incidence angle.
///
/// The footprint of an oblique beam is larger already, so the maps carry the
/// geometric cosine without this. It is an extra acceptance.
#[pyclass(module = "taffeta", name = "Obliquity", frozen)]
#[derive(Clone, Copy)]
pub struct Obliquity {
    /// The engine's rule.
    inner: engine::Obliquity,
}

#[pymethods]
impl Obliquity {
    /// No angular weighting, the default.
    #[staticmethod]
    fn uniform() -> Self {
        Self {
            inner: engine::Obliquity::Uniform,
        }
    }

    /// The cosine of the incidence angle.
    #[staticmethod]
    fn cosine() -> Self {
        Self {
            inner: engine::Obliquity::Cosine,
        }
    }

    /// The cosine to the power `exponent`.
    ///
    /// An exponent that is negative or not finite is refused by
    /// `ProjectingSensor.with_obliquity`.
    #[staticmethod]
    fn cosine_power(exponent: f64) -> Self {
        Self {
            inner: engine::Obliquity::CosinePower(exponent),
        }
    }

    /// `"uniform"`, `"cosine"` or `"cosine_power"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::Obliquity::Uniform => "uniform",
            engine::Obliquity::Cosine => "cosine",
            engine::Obliquity::CosinePower(_) => "cosine_power",
        }
    }

    /// The exponent of a cosine power.
    #[getter]
    fn exponent(&self) -> Option<f64> {
        match self.inner {
            engine::Obliquity::CosinePower(exponent) => Some(exponent),
            _ => None,
        }
    }

    /// The accepted share of the power at an incidence cosine.
    fn factor(&self, cos_incidence: f64) -> f64 {
        self.inner.factor(cos_incidence)
    }

    /// Whether two rules are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match self.exponent() {
            Some(exponent) => format!("<Obliquity cosine_power {exponent}>"),
            None => format!("<Obliquity {}>", self.kind()),
        }
    }
}

/// The sensor's own interface: a coating on the medium the light is detected in.
#[pyclass(module = "taffeta", name = "SensorResponse", frozen)]
#[derive(Clone)]
pub struct SensorResponse {
    /// The engine's response.
    inner: engine::SensorResponse,
}

#[pymethods]
impl SensorResponse {
    /// `coating`, a `Coating`, a `CoatingLut` or a `MetalMirror`, on `medium`.
    ///
    /// The stack is listed from the detector's local `-z` side.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for anything else as the coating.
    #[new]
    fn new(coating: &Bound<'_, PyAny>, medium: &Material) -> PyResult<Self> {
        Ok(Self {
            inner: engine::SensorResponse::new(any_coating(coating)?, medium.handle()),
        })
    }

    /// The bare surface of `medium`, by the Fresnel equations.
    #[staticmethod]
    fn uncoated(medium: &Material) -> Self {
        Self {
            inner: engine::SensorResponse::new(Arc::new(FresnelCoating), medium.handle()),
        }
    }

    /// The film `stack` on `medium`, tabulated once instead of solved for every
    /// new angle.
    ///
    /// `outside` is the scene's medium in front of the detector. Light may arrive
    /// from either side, and `medium` may absorb. A hit outside the wavelength
    /// range is an error.
    ///
    /// # Errors
    /// [`CoatingError`][crate::error::CoatingError] if the grid is unusable or the
    /// film cannot be solved.
    #[staticmethod]
    #[pyo3(signature = (stack, registry, outside, medium, wavelength_range_nm, angle_intervals = 128))]
    fn tabulated(
        py: Python<'_>,
        stack: &Stack,
        registry: &Registry,
        outside: &Material,
        medium: &Material,
        wavelength_range_nm: (f64, f64, f64),
        angle_intervals: usize,
    ) -> PyResult<Self> {
        let (stack, registry) = (stack.inner().clone(), registry.inner().clone());
        let (outside, medium) = (outside.handle(), medium.handle());
        let (first, last, step) = wavelength_range_nm;
        let table = py
            .detach(|| {
                EntranceLut::build(stack, registry, &*outside, &*medium, |grid| {
                    grid.wavelength_range_nm(first, last, step)
                        .angle_intervals(angle_intervals)
                })
            })
            .map_err(error::coating)?;
        Ok(Self {
            inner: engine::SensorResponse::new(Arc::new(table), medium),
        })
    }

    fn __repr__(&self) -> String {
        format!("<SensorResponse into {:?}>", self.inner.medium.name())
    }
}

/// A passive polarization filter fixed in the detector's own `(x, y)`.
#[pyclass(module = "taffeta", name = "Analyzer", frozen)]
#[derive(Clone, Copy)]
pub struct Analyzer {
    /// The engine's analyzer.
    inner: engine::Analyzer,
}

#[pymethods]
impl Analyzer {
    /// An ideal linear polarizer passing the axis at `angle_rad` from detector x
    /// towards detector y.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] if the angle is not
    /// finite.
    #[staticmethod]
    fn linear(angle_rad: f64) -> PyResult<Self> {
        Ok(Self {
            inner: engine::Analyzer::linear(angle_rad).map_err(error::waveguide)?,
        })
    }

    /// An ideal analyzer passing right circular light, `S₃ < 0`.
    #[staticmethod]
    fn circular_right() -> Self {
        Self {
            inner: engine::Analyzer::circular_right(),
        }
    }

    /// An ideal analyzer passing left circular light, `S₃ > 0`.
    #[staticmethod]
    fn circular_left() -> Self {
        Self {
            inner: engine::Analyzer::circular_left(),
        }
    }

    /// Any passive operator on `(E_x, E_y)`, as a 2×2 matrix of numbers.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] if an entry is not finite
    /// or the operator amplifies some state.
    #[staticmethod]
    fn from_jones(matrix: [[Complex<f64>; 2]; 2]) -> PyResult<Self> {
        let [[a, b], [c, d]] = matrix;
        Ok(Self {
            inner: engine::Analyzer::from_jones(JonesMatrix::new(a, b, c, d)).map_err(error::waveguide)?,
        })
    }

    /// The linear analyzers at 0°, 45°, 90° and 135°, the order
    /// `recover_linear_stokes` reads.
    #[staticmethod]
    fn linear_set() -> Vec<Self> {
        engine::Analyzer::linear_set().map(|inner| Self { inner }).into()
    }

    /// `linear_set`, then right and left circular, the order `recover_stokes`
    /// reads.
    #[staticmethod]
    fn full_set() -> Vec<Self> {
        engine::Analyzer::full_set().map(|inner| Self { inner }).into()
    }

    /// The operator on `(E_x, E_y)`, shape `(2, 2)`.
    fn jones(&self, py: Python<'_>) -> PyResult<Py<PyArray2<Complex<f64>>>> {
        let matrix = self.inner.jones();
        complex2(py, vec![matrix.a, matrix.b, matrix.c, matrix.d], 2, "a Jones matrix")
    }

    /// The power this analyzer passes from light with the Stokes parameters
    /// `(s0, s1, s2, s3)` in the detector plane.
    fn power(&self, stokes: (f64, f64, f64, f64)) -> f64 {
        let (s0, s1, s2, s3) = stokes;
        self.inner.power(&Stokes { s0, s1, s2, s3 })
    }

    /// Whether two analyzers have the same operator.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        let matrix = self.inner.jones();
        format!(
            "<Analyzer [[{:.3}, {:.3}], [{:.3}, {:.3}]]>",
            matrix.a, matrix.b, matrix.c, matrix.d
        )
    }
}

/// A flat sensor that reads only the field lying in its own plane.
///
/// A new one is the bare projection. Each `with_…` method returns a changed
/// copy.
#[pyclass(module = "taffeta", name = "ProjectingSensor", frozen)]
#[derive(Clone, Default)]
pub struct ProjectingSensor {
    /// The engine's sensor.
    inner: engine::ProjectingSensor,
}

#[pymethods]
impl ProjectingSensor {
    #[new]
    fn new() -> Self {
        Self::default()
    }

    /// Sets the angular acceptance.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an exponent that is
    /// negative or not finite.
    fn with_obliquity(&self, obliquity: &Obliquity) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_obliquity(obliquity.inner)
                .map_err(error::waveguide)?,
        })
    }

    /// Sets the sensor's interface.
    fn with_response(&self, response: &SensorResponse) -> Self {
        Self {
            inner: self.inner.clone().with_response(response.inner.clone()),
        }
    }

    /// Puts one analyzer in front of every cell.
    fn with_analyzer(&self, analyzer: &Analyzer) -> Self {
        Self {
            inner: self.inner.clone().with_analyzer(analyzer.inner),
        }
    }

    /// Repeats a tile of analyzers over the cells, as a polarimetric camera does.
    ///
    /// The tile is listed row by row, `columns` to a row, and starts at cell
    /// `(0, 0)`.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] if the tile is empty or
    /// its last row is not full.
    fn with_analyzer_mosaic(&self, columns: usize, analyzers: Vec<PyRef<'_, Analyzer>>) -> PyResult<Self> {
        let tile = analyzers.iter().map(|analyzer| analyzer.inner).collect();
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_analyzer_mosaic(columns, tile)
                .map_err(error::waveguide)?,
        })
    }

    /// The analyzer in front of cell `(ix, iy)`, if there is one.
    fn analyzer_at(&self, ix: usize, iy: usize) -> Option<Analyzer> {
        self.inner.analyzer_at(ix, iy).map(|&inner| Analyzer { inner })
    }

    fn __repr__(&self) -> String {
        let analyzers = if self.inner.analyzer_at(0, 0).is_some() {
            "with analyzers"
        } else {
            "without analyzers"
        };
        format!("<ProjectingSensor {analyzers}>")
    }
}

/// Where the power sent to a sensor went.
#[pyclass(module = "taffeta", name = "SensorLedger", frozen)]
#[derive(Clone, Copy)]
pub struct SensorLedger {
    /// The engine's ledger.
    inner: engine::SensorLedger,
}

#[pymethods]
impl SensorLedger {
    /// Power of the fields that arrived.
    #[getter]
    fn incident(&self) -> f64 {
        self.inner.incident
    }

    /// Reflected or absorbed by the sensor's interface.
    #[getter]
    fn response_loss(&self) -> f64 {
        self.inner.response_loss
    }

    /// Power of the axial field, which a flat sensor does not read.
    #[getter]
    fn projected_away(&self) -> f64 {
        self.inner.projected_away
    }

    /// Refused by the obliquity factor.
    #[getter]
    fn obliquity_loss(&self) -> f64 {
        self.inner.obliquity_loss
    }

    /// Blocked by the analyzers.
    #[getter]
    fn analyzer_loss(&self) -> f64 {
        self.inner.analyzer_loss
    }

    /// Fell outside the map.
    #[getter]
    fn outside(&self) -> f64 {
        self.inner.outside
    }

    /// Read out by the cells.
    #[getter]
    fn recorded(&self) -> f64 {
        self.inner.recorded
    }

    /// The sum of every destination. It equals `incident` to round-off in a
    /// `SensorMap`.
    #[getter]
    fn accounted(&self) -> f64 {
        self.inner.accounted()
    }

    fn __repr__(&self) -> String {
        format!(
            "<SensorLedger incident {:.6}, recorded {:.6}, outside {:.6}>",
            self.inner.incident, self.inner.recorded, self.inner.outside
        )
    }
}

/// What the two axes of a sensor's cell grid measure.
///
/// The arc length and the field angle need a surface of revolution. They draw a
/// point at its azimuth around the detector's axis, at a radius that depends on
/// the mapping.
#[pyclass(module = "taffeta", name = "SensorCoordinates", frozen)]
#[derive(Clone, Copy)]
pub struct SensorCoordinates {
    /// The engine's coordinates.
    inner: engine::SensorCoordinates,
}

#[pymethods]
impl SensorCoordinates {
    /// The detector's own `(x, y)` in mm, seen along its axis; the default.
    #[staticmethod]
    fn projected() -> Self {
        Self {
            inner: engine::SensorCoordinates::Projected,
        }
    }

    /// The radius is the arc length in mm from the vertex along the surface.
    #[staticmethod]
    fn arc_length() -> Self {
        Self {
            inner: engine::SensorCoordinates::ArcLength,
        }
    }

    /// The radius is the angle in degrees between the vertex and the hit, seen
    /// from the point `(0, 0, from_z_mm)` of the detector's frame.
    ///
    /// The nodal point of an eye gives the visual angle. For light along the
    /// detector's `+z` a point in front of the detector is negative. The value is
    /// checked when a map uses it.
    #[staticmethod]
    fn field_angle(from_z_mm: f64) -> Self {
        Self {
            inner: engine::SensorCoordinates::FieldAngle { from_z_mm },
        }
    }

    /// `"projected"`, `"arc_length"` or `"field_angle"`.
    #[getter]
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::SensorCoordinates::Projected => "projected",
            engine::SensorCoordinates::ArcLength => "arc_length",
            engine::SensorCoordinates::FieldAngle { .. } => "field_angle",
        }
    }

    /// The place a field angle is seen from, or `None`.
    #[getter]
    #[allow(clippy::wrong_self_convention)]
    fn from_z_mm(&self) -> Option<f64> {
        match self.inner {
            engine::SensorCoordinates::FieldAngle { from_z_mm } => Some(from_z_mm),
            _ => None,
        }
    }

    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match self.from_z_mm() {
            Some(z) => format!("<SensorCoordinates field_angle from z={z} mm>"),
            None => format!("<SensorCoordinates {}>", self.kind()),
        }
    }
}

/// The true area of every cell of `grid` on the surface `detector`, in mm²,
/// shape `(ny, nx)`.
///
/// On a curved detector a cell covers more surface than its size in the
/// detector's `(x, y)`. Dividing a power map by these areas gives the irradiance
/// of the surface. A cell past the edge of the surface counts only the part on
/// it, and is zero outside. The clear window of the detector is not considered.
///
/// # Errors
/// [`WaveguideError`][crate::error::WaveguideError] for a surface without a
/// normal everywhere, or coordinates that do not fit it.
#[pyfunction]
#[pyo3(signature = (plate, detector, grid, coordinates = None))]
fn sensor_cell_areas_mm2(
    py: Python<'_>,
    plate: &Bound<'_, PyAny>,
    detector: usize,
    grid: &MapGrid,
    coordinates: Option<&SensorCoordinates>,
) -> PyResult<Py<PyArray2<f64>>> {
    let coordinates = coordinates.map_or_else(Default::default, |c| c.inner);
    let areas = with_scene(plate, |scene| {
        engine::sensor_cell_areas_mm2(scene, detector, &grid.inner, coordinates)
    })?
    .map_err(error::waveguide)?;
    cells(py, areas, grid.inner.ny, grid.inner.nx)
}

/// A grid of sensor cells that adds up the ray hits of polarized traces.
///
/// Every hit adds its power, so no two hits interfere. The detector may be curved
/// (`Detector.with_curvature`): each hit is then read in the tangent plane there.
#[pyclass(module = "taffeta", name = "SensorMap")]
pub struct SensorMap {
    /// The engine's map.
    inner: engine::SensorMap,
}

#[pymethods]
impl SensorMap {
    /// An empty map over `grid` on the scene surface `detector`.
    ///
    /// Without a `sensor` it is the bare projection. `sub_bin` says how a hit is
    /// spread over the cells; the default is the nearest one. `coordinates` says
    /// what the axes of the grid measure; the default is the detector's `(x, y)`.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a grid with too many
    /// cells, or a field angle seen from no usable place.
    #[new]
    #[pyo3(signature = (detector, grid, sensor = None, sub_bin = None, coordinates = None))]
    fn new(
        detector: usize,
        grid: &MapGrid,
        sensor: Option<&ProjectingSensor>,
        sub_bin: Option<&SubBin>,
        coordinates: Option<&SensorCoordinates>,
    ) -> PyResult<Self> {
        let sensor = sensor.map_or_else(Default::default, |sensor| sensor.inner.clone());
        let map = engine::SensorMap::new(detector, grid.inner, sensor)
            .and_then(|map| map.with_coordinates(coordinates.map_or_else(Default::default, |c| c.inner)))
            .map_err(error::waveguide)?;
        Ok(Self {
            inner: match sub_bin {
                Some(rule) => map.with_sub_bin(rule.inner),
                None => map,
            },
        })
    }

    /// Adds every hit of a polarized batch on the detector. The GIL is released.
    ///
    /// A batch from a source grid knows the wavelength of each ray. For a batch
    /// traced from arrays, `wavelength_nm` has to be given. The map is unchanged
    /// on an error.
    ///
    /// # Errors
    /// `ValueError` if the wavelength is missing, or given for a batch that has
    /// its own. [`WaveguideError`][crate::error::WaveguideError] if the surface is
    /// not a plain smooth detector, its shape does not fit the coordinates, or the
    /// sensor refuses a field.
    #[pyo3(signature = (plate, batch, wavelength_nm = None))]
    fn accumulate(
        &mut self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        batch: &Polarized,
        wavelength_nm: Option<f64>,
    ) -> PyResult<()> {
        let traces = batch.traces();
        let wavelengths = match (batch.wavelengths_nm(), wavelength_nm) {
            (Some(own), None) => own,
            (None, Some(given)) => vec![given; traces.len()],
            (Some(_), Some(_)) => {
                return Err(PyValueError::new_err(
                    "a batch from a source grid has the wavelength of every ray; leave out wavelength_nm",
                ));
            }
            (None, None) => {
                return Err(PyValueError::new_err(
                    "a batch traced from arrays does not carry its wavelength; give wavelength_nm",
                ));
            }
        };
        let map = &self.inner;
        let filled = with_scene(plate, |scene| {
            py.detach(|| {
                // The engine keeps the map unchanged for one failed trace. The
                // copy does the same for the batch.
                let mut filled = map.clone();
                for (trace, &wavelength_nm) in traces.iter().zip(&wavelengths) {
                    filled.accumulate(scene, trace, wavelength_nm)?;
                }
                Ok(filled)
            })
        })?;
        self.inner = filled.map_err(|error: engine::Error| error::waveguide(error))?;
        Ok(())
    }

    /// The cell grid.
    #[getter]
    fn grid(&self) -> MapGrid {
        MapGrid {
            inner: *self.inner.grid(),
        }
    }

    /// The sensor model.
    #[getter]
    fn sensor(&self) -> ProjectingSensor {
        ProjectingSensor {
            inner: self.inner.sensor().clone(),
        }
    }

    /// What the axes of the grid measure.
    #[getter]
    fn coordinates(&self) -> SensorCoordinates {
        SensorCoordinates {
            inner: self.inner.coordinates(),
        }
    }

    /// The true area of every cell on the detector in mm², shape `(ny, nx)`; see
    /// `sensor_cell_areas_mm2`.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] as `accumulate`.
    fn cell_areas_mm2(&self, py: Python<'_>, plate: &Bound<'_, PyAny>) -> PyResult<Py<PyArray2<f64>>> {
        let grid = self.inner.grid();
        let areas = with_scene(plate, |scene| self.inner.cell_areas_mm2(scene))?.map_err(error::waveguide)?;
        cells(py, areas, grid.ny, grid.nx)
    }

    /// `signal_map` per true area of the surface, in power per mm², shape
    /// `(ny, nx)`. A cell off the surface is zero.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] as `accumulate`.
    fn irradiance_map(&self, py: Python<'_>, plate: &Bound<'_, PyAny>) -> PyResult<Py<PyArray2<f64>>> {
        let grid = self.inner.grid();
        let values = with_scene(plate, |scene| self.inner.irradiance_map(scene))?.map_err(error::waveguide)?;
        cells(py, values, grid.ny, grid.nx)
    }

    /// What each cell reads behind its analyzer, shape `(ny, nx)`.
    fn signal_map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let grid = self.inner.grid();
        cells(py, self.inner.signal_map().to_vec(), grid.ny, grid.nx)
    }

    /// The Stokes parameters in front of the analyzers, shape `(ny, nx, 4)`.
    ///
    /// The last axis is `S₀, S₁, S₂, S₃` in the detector's own `(x, y)`. Only the
    /// field in the plane is in it, so at oblique incidence it is not the Stokes
    /// vector of the arriving wave.
    fn stokes_map(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        let grid = self.inner.grid();
        stokes_to_array3(py, grid.ny, grid.nx, self.inner.stokes_map())
    }

    /// What every cell would read behind `analyzer` instead of its own, shape
    /// `(ny, nx)`.
    fn channel(&self, py: Python<'_>, analyzer: &Analyzer) -> PyResult<Py<PyArray2<f64>>> {
        let grid = self.inner.grid();
        cells(py, self.inner.channel(&analyzer.inner), grid.ny, grid.nx)
    }

    /// Where the power went.
    #[getter]
    fn ledger(&self) -> SensorLedger {
        SensorLedger {
            inner: *self.inner.ledger(),
        }
    }

    fn __repr__(&self) -> String {
        let grid = self.inner.grid();
        format!(
            "<SensorMap {}x{} cells, {:.6} of {:.6} recorded>",
            grid.nx,
            grid.ny,
            self.inner.ledger().recorded,
            self.inner.ledger().incident
        )
    }
}

/// Applies `recover` to every group of `N` readings along the last axis.
fn recover<'py, const N: usize, const M: usize>(
    py: Python<'py>,
    readings: &PyArrayLikeDyn<'py, f64, AllowTypeChange>,
    recover: impl Fn([f64; N]) -> [f64; M],
) -> PyResult<Py<PyArrayDyn<f64>>> {
    let shape = readings.shape();
    let Some((_, outer)) = shape.split_last().filter(|(last, _)| **last == N) else {
        return Err(PyValueError::new_err(format!(
            "readings must have a last axis of {N} analyzers, found shape {shape:?}"
        )));
    };
    let view = readings.as_array();
    let mut values = Vec::with_capacity(view.len() / N * M);
    for row in view.rows() {
        values.extend(recover(std::array::from_fn(|index| row[index])));
    }
    let mut shape = outer.to_vec();
    shape.push(M);
    let array =
        ArrayD::from_shape_vec(IxDyn(&shape), values).map_err(|error| PyValueError::new_err(error.to_string()))?;
    Ok(array.into_pyarray(py).unbind())
}

/// `S₀, S₁, S₂` from the four readings behind `Analyzer.linear_set()`.
///
/// `readings` has shape `(..., 4)` and the result `(..., 3)`.
#[pyfunction]
fn recover_linear_stokes<'py>(
    py: Python<'py>,
    readings: PyArrayLikeDyn<'py, f64, AllowTypeChange>,
) -> PyResult<Py<PyArrayDyn<f64>>> {
    recover::<4, 3>(py, &readings, engine::recover_linear_stokes)
}

/// `S₀, S₁, S₂, S₃` from the six readings behind `Analyzer.full_set()`.
///
/// `readings` has shape `(..., 6)` and the result `(..., 4)`.
#[pyfunction]
fn recover_stokes<'py>(
    py: Python<'py>,
    readings: PyArrayLikeDyn<'py, f64, AllowTypeChange>,
) -> PyResult<Py<PyArrayDyn<f64>>> {
    recover::<6, 4>(py, &readings, |six| {
        let (s0, s1, s2, s3) = stokes_tuple(&engine::recover_stokes(six));
        [s0, s1, s2, s3]
    })
}

// ------------------------------------------------------- the coherent detector

/// How a `CoherenceDetector` sums the beams that reach one cell.
#[pyclass(module = "taffeta", name = "CoherenceMode", frozen)]
#[derive(Clone, Copy)]
pub struct CoherenceMode {
    /// The engine's mode.
    inner: engine::CoherenceMode,
}

#[pymethods]
impl CoherenceMode {
    /// Powers add, the default.
    #[staticmethod]
    fn incoherent() -> Self {
        Self {
            inner: engine::CoherenceMode::Incoherent,
        }
    }

    /// Fields with the same key add, with the phase of their optical paths.
    #[staticmethod]
    fn coherent() -> Self {
        Self {
            inner: engine::CoherenceMode::Coherent,
        }
    }

    /// As `coherent`, with the contrast of a Gaussian line of this full width at
    /// half maximum.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] if the width is not
    /// positive and finite.
    #[staticmethod]
    fn partially_coherent(spectral_width_nm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: engine::CoherenceMode::partially_coherent(spectral_width_nm).map_err(error::waveguide)?,
        })
    }

    /// `"incoherent"`, `"coherent"` or `"partially_coherent"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::CoherenceMode::Incoherent => "incoherent",
            engine::CoherenceMode::Coherent => "coherent",
            engine::CoherenceMode::PartiallyCoherent { .. } => "partially_coherent",
        }
    }

    /// The full width at half maximum of the line, nm, for a partially coherent
    /// mode.
    #[getter]
    fn spectral_width_nm(&self) -> Option<f64> {
        match self.inner {
            engine::CoherenceMode::PartiallyCoherent { spectral_width_nm } => Some(spectral_width_nm),
            _ => None,
        }
    }

    /// Whether two modes are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match self.spectral_width_nm() {
            Some(width) => format!("<CoherenceMode partially_coherent, {width} nm>"),
            None => format!("<CoherenceMode {}>", self.kind()),
        }
    }
}

/// Where the power sent to a `CoherenceDetector` with a sensor went.
#[pyclass(module = "taffeta", name = "CoherenceLedger", frozen)]
#[derive(Clone, Copy)]
pub struct CoherenceLedger {
    /// The engine's ledger.
    inner: engine::CoherenceLedger,
}

#[pymethods]
impl CoherenceLedger {
    /// The same destinations as in a `SensorMap`. Here their sum equals the
    /// incident power plus `interference`.
    #[getter]
    fn power(&self) -> SensorLedger {
        SensorLedger {
            inner: self.inner.power,
        }
    }

    /// Energy that interference added to all cells together. It is negative where
    /// interference is mostly destructive.
    #[getter]
    fn interference(&self) -> f64 {
        self.inner.interference
    }

    /// The sum of every destination less `interference`. It equals
    /// `power.incident` to round-off.
    #[getter]
    fn accounted(&self) -> f64 {
        self.inner.accounted()
    }

    fn __repr__(&self) -> String {
        format!(
            "<CoherenceLedger incident {:.6}, recorded {:.6}, interference {:.6}>",
            self.inner.power.incident, self.inner.power.recorded, self.inner.interference
        )
    }
}

/// Detector cells that add up phase-resolved beams, with interference.
#[pyclass(module = "taffeta", name = "CoherenceDetector")]
pub struct CoherenceDetector {
    /// The engine's detector.
    inner: engine::CoherenceDetector,
}

#[pymethods]
impl CoherenceDetector {
    /// An empty detector on the scene surface `detector`. The default mode is
    /// incoherent.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a zero bin count or an
    /// empty extent.
    #[new]
    #[pyo3(signature = (detector, bins_x, bins_y, extent_x_mm, extent_y_mm, mode = None))]
    fn new(
        detector: usize,
        bins_x: usize,
        bins_y: usize,
        extent_x_mm: (f64, f64),
        extent_y_mm: (f64, f64),
        mode: Option<&CoherenceMode>,
    ) -> PyResult<Self> {
        let mode = mode.map_or_else(Default::default, |mode| mode.inner);
        Ok(Self {
            inner: engine::CoherenceDetector::new(detector, bins_x, bins_y, extent_x_mm, extent_y_mm, mode)
                .map_err(error::waveguide)?,
        })
    }

    /// The same detector, read as a flat `ProjectingSensor`.
    ///
    /// Each beam's field passes the sensor before the fields are summed. A new
    /// detector is returned.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] after the first deposit.
    fn with_sensor(&self, sensor: &ProjectingSensor) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_sensor(sensor.inner.clone())
                .map_err(error::waveguide)?,
        })
    }

    /// Adds one phase-resolved trace. The GIL is released.
    ///
    /// The key of a trace is its wavelength, `source_point` and
    /// `polarization_state`. Beams interfere only if their keys are equal; other
    /// beams add their powers. Keys may be used in any order. The coherent modes
    /// keep the beams for later calls with the same key.
    ///
    /// The detector is unchanged on an error.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] if the key belongs to a
    /// completed group, or the scene has no such detector.
    fn accumulate(
        &mut self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        trace: &PhasedBeamResult,
        source_point: usize,
        polarization_state: usize,
    ) -> PyResult<()> {
        let (detector, trace) = (&mut self.inner, &trace.inner);
        with_scene(plate, |scene| {
            py.detach(|| detector.accumulate(scene, trace, source_point, polarization_state))
        })?
        .map_err(error::waveguide)
    }

    /// Adds everything that belongs to one source point and one polarization
    /// state, and keeps none of its beams. The GIL is released for the deposit.
    ///
    /// `traces` is any iterable, a generator included. It is consumed completely
    /// **before** the deposit starts, so all traces of the group are in memory at
    /// once. If it raises, the detector is unchanged.
    ///
    /// The map gains what one `accumulate` call per trace would add. Wavelengths
    /// may be mixed. Each key is closed afterwards: using it again is an error,
    /// because the interference with the dropped beams would be missing. An empty
    /// group does nothing.
    ///
    /// The detector is unchanged on an error.
    ///
    /// # Errors
    /// `TypeError` if an item is not a `PhasedBeamResult`.
    /// [`WaveguideError`][crate::error::WaveguideError] if a key was used before,
    /// by either method, and for the reasons `accumulate` gives.
    fn accumulate_complete_group(
        slf: &Bound<'_, Self>,
        plate: &Bound<'_, PyAny>,
        traces: &Bound<'_, PyAny>,
        source_point: usize,
        polarization_state: usize,
    ) -> PyResult<()> {
        // The iterable runs Python code, which may read this detector. So the
        // detector is borrowed only afterwards.
        let mut group = Vec::new();
        for (index, item) in PyIterator::from_object(traces)?.enumerate() {
            let item = item?;
            let trace = item.extract::<PyRef<'_, PhasedBeamResult>>().map_err(|_| {
                PyTypeError::new_err(format!(
                    "item {index} of the group is not a PhasedBeamResult; use BeamTracer.trace_field_with_phase"
                ))
            })?;
            group.push(Arc::clone(&trace.inner));
        }
        let mut detector = slf.try_borrow_mut()?;
        let detector = &mut detector.inner;
        with_scene(plate, |scene| {
            slf.py()
                .detach(|| detector.accumulate_complete_group(scene, group, source_point, polarization_state))
        })?
        .map_err(error::waveguide)
    }

    /// The summation mode.
    #[getter]
    fn mode(&self) -> CoherenceMode {
        CoherenceMode {
            inner: self.inner.mode(),
        }
    }

    /// The sensor model, if one was set.
    #[getter]
    fn sensor(&self) -> Option<ProjectingSensor> {
        self.inner
            .sensor()
            .map(|sensor| ProjectingSensor { inner: sensor.clone() })
    }

    /// The scene surface of the detector.
    #[getter]
    fn detector(&self) -> usize {
        self.inner.detector()
    }

    /// The number of cells along x and y.
    #[getter]
    fn bins(&self) -> (usize, usize) {
        (self.inner.bins_x(), self.inner.bins_y())
    }

    /// The extent along the detector's x, mm.
    #[getter]
    fn extent_x_mm(&self) -> (f64, f64) {
        self.inner.extent_x_mm()
    }

    /// The extent along the detector's y, mm.
    #[getter]
    fn extent_y_mm(&self) -> (f64, f64) {
        self.inner.extent_y_mm()
    }

    /// The number of beams kept for later calls with their keys.
    #[getter]
    fn kept_beams(&self) -> usize {
        self.inner.kept_beams()
    }

    /// The bytes held by the kept beams, their polygons included.
    #[getter]
    fn kept_bytes(&self) -> usize {
        self.inner.kept_bytes()
    }

    /// The energy in each cell, shape `(bins_y, bins_x)`.
    ///
    /// With a sensor it is the exposure in front of the analyzers.
    fn energy_map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        cells(
            py,
            self.inner.energy_map().to_vec(),
            self.inner.bins_y(),
            self.inner.bins_x(),
        )
    }

    /// The Stokes parameters of each cell, shape `(bins_y, bins_x, 4)`.
    ///
    /// The last axis is `S₀, S₁, S₂, S₃`. With a sensor they are in front of the
    /// analyzers, in the detector's own `(x, y)`.
    fn stokes_map(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        stokes_to_array3(py, self.inner.bins_y(), self.inner.bins_x(), self.inner.stokes_map())
    }

    /// What each cell reads behind its own analyzer, shape `(bins_y, bins_x)`.
    ///
    /// Without a sensor or an analyzer it is `energy_map`.
    fn signal_map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        cells(py, self.inner.signal_map(), self.inner.bins_y(), self.inner.bins_x())
    }

    /// What every cell would read behind `analyzer` instead of its own, shape
    /// `(bins_y, bins_x)`.
    ///
    /// The analyzer is fixed in the axes of `stokes_map`.
    fn channel(&self, py: Python<'_>, analyzer: &Analyzer) -> PyResult<Py<PyArray2<f64>>> {
        cells(
            py,
            self.inner.channel(&analyzer.inner),
            self.inner.bins_y(),
            self.inner.bins_x(),
        )
    }

    /// The sum of `energy_map`.
    #[getter]
    fn total_energy(&self) -> f64 {
        self.inner.total_energy()
    }

    /// Where the power went, or `None` without a sensor.
    #[getter]
    fn ledger(&self) -> Option<CoherenceLedger> {
        self.inner.ledger().map(|inner| CoherenceLedger { inner })
    }

    fn __repr__(&self) -> String {
        format!(
            "<CoherenceDetector {}x{} cells, {}, {} kept beams>",
            self.inner.bins_x(),
            self.inner.bins_y(),
            self.mode().kind(),
            self.inner.kept_beams()
        )
    }
}

/// The coherence length of a Gaussian line, mm: the path difference at which the
/// fringe contrast has fallen to `exp(-1/2)`.
///
/// `spectral_width_nm` is the full width at half maximum. A zero width gives
/// infinity.
#[pyfunction]
fn gaussian_coherence_length_mm(wavelength_nm: f64, spectral_width_nm: f64) -> f64 {
    engine::gaussian_coherence_length_mm(wavelength_nm, spectral_width_nm)
}

/// The fringe contrast a Gaussian line leaves at a path difference, from 0 to 1.
#[pyfunction]
fn gaussian_coherence_weight(path_difference_mm: f64, wavelength_nm: f64, spectral_width_nm: f64) -> f64 {
    engine::gaussian_coherence_weight(path_difference_mm, wavelength_nm, spectral_width_nm)
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PhasedBeamResult>()?;
    m.add_class::<Obliquity>()?;
    m.add_class::<SensorResponse>()?;
    m.add_class::<Analyzer>()?;
    m.add_class::<ProjectingSensor>()?;
    m.add_class::<SensorLedger>()?;
    m.add_class::<SensorCoordinates>()?;
    m.add_class::<SensorMap>()?;
    m.add_class::<CoherenceMode>()?;
    m.add_class::<CoherenceLedger>()?;
    m.add_class::<CoherenceDetector>()?;
    m.add_function(wrap_pyfunction!(sensor_cell_areas_mm2, m)?)?;
    m.add_function(wrap_pyfunction!(recover_linear_stokes, m)?)?;
    m.add_function(wrap_pyfunction!(recover_stokes, m)?)?;
    m.add_function(wrap_pyfunction!(gaussian_coherence_length_mm, m)?)?;
    m.add_function(wrap_pyfunction!(gaussian_coherence_weight, m)?)?;
    Ok(())
}
