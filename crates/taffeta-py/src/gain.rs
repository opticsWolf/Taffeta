//! Laser gain: pumped media, operating points, and traces and pulses through them.
//!
//! An operating point is a `dict` from the name of an element to its
//! [`GainMedium`]. A second `dict` says where the elements are, so one place
//! serves every operating point: [`SystemGain`] for a sequential system and
//! [`SceneGain`] for a `Tracer`.

use std::collections::BTreeMap;
use std::sync::Arc;

use numpy::{IntoPyArray, PyArray1, PyArray2, PyArray3, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3};
use pyo3::exceptions::{PyKeyError, PyValueError};
use pyo3::prelude::*;
use taffeta::core::fresnel::Index;
use taffeta::core::irradiance::TubeMesh;
use taffeta::core::polarization::JonesVector;
use taffeta::core::{Frame, Vec3};
use taffeta::gain as engine;
use taffeta::seq;
use taffeta::waveguide;

use crate::convert::{array1, array2_flat, borrowed_rows, rays, rows1, vec3};
use crate::error;
use crate::format1::{Assembly, AssemblyBuild};
use crate::sequential::{Batch, Resolved};
use crate::waveguide::with_scene;

type Triple = (f64, f64, f64);

fn frame(origin_mm: Triple, tilt_deg: Triple) -> PyResult<Frame> {
    Frame::from_tilts_deg(vec3(origin_mm), tilt_deg.0, tilt_deg.1, tilt_deg.2).map_err(error::core)
}

fn cell_counts(values: (usize, usize, usize)) -> [usize; 3] {
    [values.0, values.1, values.2]
}

/// A grid's values as an array indexed `[x, y, z]`.
fn grid_array(py: Python<'_>, grid: &engine::VoxelGrid) -> PyResult<Py<PyArray3<f64>>> {
    let [nx, ny, nz] = grid.counts();
    let array = numpy::ndarray::Array3::from_shape_vec((nz, ny, nx), grid.values().to_vec())
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let array = array.permuted_axes([2, 1, 0]).as_standard_layout().to_owned();
    Ok(array.into_pyarray(py).unbind())
}

/// The relative strength of the pump in an element.
#[pyclass(module = "taffeta", name = "Pump", frozen)]
#[derive(Clone)]
pub struct Pump {
    inner: engine::Pump,
}

#[pymethods]
impl Pump {
    /// The same everywhere.
    #[staticmethod]
    fn flat() -> Self {
        Self {
            inner: engine::Pump::flat(),
        }
    }

    /// One inside a circle, zero outside.
    #[staticmethod]
    #[pyo3(signature = (radius_mm, centre_mm = (0.0, 0.0)))]
    fn top_hat(radius_mm: f64, centre_mm: (f64, f64)) -> PyResult<Self> {
        let across = engine::Across::TopHat {
            radius_mm,
            centre_mm: centre_mm.into(),
        };
        let inner = engine::Pump::shape(across, engine::Along::Flat).map_err(error::gain)?;
        Ok(Self { inner })
    }

    /// `exp(-(r/radius)^order)`; order 2 is a Gaussian.
    #[staticmethod]
    #[pyo3(signature = (radius_mm, order = 2.0, centre_mm = (0.0, 0.0)))]
    fn super_gaussian(radius_mm: f64, order: f64, centre_mm: (f64, f64)) -> PyResult<Self> {
        let across = engine::Across::SuperGaussian {
            radius_mm,
            order,
            centre_mm: centre_mm.into(),
        };
        let inner = engine::Pump::shape(across, engine::Along::Flat).map_err(error::gain)?;
        Ok(Self { inner })
    }

    /// Values on a grid, indexed `[x, y, z]`: constant in a cell, zero outside.
    #[staticmethod]
    fn grid(corner_mm: Triple, cell_mm: Triple, values: PyReadonlyArray3<'_, f64>) -> PyResult<Self> {
        let view = values.as_array();
        let (nx, ny, nz) = view.dim();
        let flat = view.permuted_axes([2, 1, 0]).iter().copied().collect();
        let grid = engine::VoxelGrid::new(vec3(corner_mm), vec3(cell_mm), [nx, ny, nz], flat).map_err(error::gain)?;
        Ok(Self {
            inner: engine::Pump::Grid(grid),
        })
    }

    /// The same shape with pump light that is absorbed on its way.
    #[pyo3(signature = (per_mm, direction = (0.0, 0.0, 1.0), entrance_mm = (0.0, 0.0, 0.0)))]
    fn absorbed(&self, per_mm: f64, direction: Triple, entrance_mm: Triple) -> PyResult<Self> {
        let engine::Pump::Shape { across, .. } = &self.inner else {
            return Err(PyValueError::new_err("a grid holds the absorption in its values"));
        };
        let along = engine::Along::BeerLambert {
            absorption_per_mm: per_mm,
            direction: vec3(direction),
            entrance_mm: vec3(entrance_mm),
        };
        let inner = engine::Pump::shape(*across, along).map_err(error::gain)?;
        Ok(Self { inner })
    }

    /// The strength at a point of the element's frame.
    fn at(&self, point_mm: Triple) -> f64 {
        self.inner.at(&vec3(point_mm))
    }
}

/// Emission and absorption cross sections on a list of wavelengths.
#[pyclass(module = "taffeta", name = "CrossSections", frozen)]
#[derive(Clone)]
pub struct CrossSections {
    inner: Arc<engine::CrossSections>,
}

#[pymethods]
impl CrossSections {
    /// Both columns in cm², or one of them and `mccumber`, a triple of the zero
    /// line in nm, the ratio of the partition functions and the temperature in K.
    #[new]
    #[pyo3(signature = (wavelengths_nm, emission_cm2 = None, absorption_cm2 = None, mccumber = None))]
    #[allow(clippy::needless_pass_by_value)]
    fn new(
        wavelengths_nm: Vec<f64>,
        emission_cm2: Option<Vec<f64>>,
        absorption_cm2: Option<Vec<f64>>,
        mccumber: Option<Triple>,
    ) -> PyResult<Self> {
        let mm2 = |column: Vec<f64>| -> Vec<f64> { column.into_iter().map(|v| v * 100.0).collect() };
        let relation = mccumber
            .map(|(line, ratio, kelvin)| engine::McCumber::new(line, ratio, kelvin))
            .transpose()
            .map_err(error::gain)?;
        let inner = match (emission_cm2, absorption_cm2, relation) {
            (Some(e), Some(a), None) => engine::CrossSections::from_cm2(wavelengths_nm, &e, &a),
            (Some(e), None, Some(m)) => engine::CrossSections::from_emission(wavelengths_nm, mm2(e), &m),
            (None, Some(a), Some(m)) => engine::CrossSections::from_absorption(wavelengths_nm, mm2(a), &m),
            _ => {
                return Err(PyValueError::new_err(
                    "give both cross sections, or one of them and mccumber",
                ));
            }
        };
        Ok(Self {
            inner: Arc::new(inner.map_err(error::gain)?),
        })
    }

    /// The first and the last wavelength, nm.
    #[getter]
    fn range_nm(&self) -> (f64, f64) {
        self.inner.range_nm()
    }

    /// Emission and absorption at a wavelength, cm².
    fn at(&self, wavelength_nm: f64) -> PyResult<(f64, f64)> {
        let sigma = self.inner.at(wavelength_nm).map_err(error::gain)?;
        Ok((sigma.emission_mm2 / 100.0, sigma.absorption_mm2 / 100.0))
    }
}

/// The gain of a pumped medium.
#[pyclass(module = "taffeta", name = "GainMedium", frozen)]
#[derive(Clone)]
pub struct GainMedium {
    inner: engine::GainMedium,
}

#[pymethods]
impl GainMedium {
    /// The same factor for every pass, whatever its length.
    #[staticmethod]
    fn per_pass(factor: f64) -> PyResult<Self> {
        let inner = engine::GainMedium::per_pass(factor).map_err(error::gain)?;
        Ok(Self { inner })
    }

    /// A gain coefficient per mm where the pump is one.
    #[staticmethod]
    #[pyo3(signature = (peak_per_mm, pump = None))]
    fn small_signal(peak_per_mm: f64, pump: Option<&Pump>) -> PyResult<Self> {
        let pump = pump.map_or_else(engine::Pump::flat, |p| p.inner.clone());
        let inner = engine::GainMedium::small_signal(peak_per_mm, pump).map_err(error::gain)?;
        Ok(Self { inner })
    }

    /// Gain from cross sections and the ions per mm³ in the two levels where the
    /// pump is one.
    #[staticmethod]
    #[pyo3(signature = (cross_sections, upper_per_mm3, lower_per_mm3, pump = None))]
    fn spectral(
        cross_sections: &CrossSections,
        upper_per_mm3: f64,
        lower_per_mm3: f64,
        pump: Option<&Pump>,
    ) -> PyResult<Self> {
        let pump = pump.map_or_else(engine::Pump::flat, |p| p.inner.clone());
        let table = Arc::clone(&cross_sections.inner);
        let inner = engine::GainMedium::spectral(table, upper_per_mm3, lower_per_mm3, pump).map_err(error::gain)?;
        Ok(Self { inner })
    }

    /// The same medium with a stated absorption of its host. Without it the
    /// material's own extinction coefficient counts.
    fn with_host_loss(&self, per_mm: f64) -> PyResult<Self> {
        let medium = self.inner.clone().with_host_loss(engine::HostLoss::PerMm(per_mm));
        Ok(Self {
            inner: medium.map_err(error::gain)?,
        })
    }

    /// The same medium, used up by strong light. The box of cells holds its store.
    #[pyo3(signature = (corner_mm, cell_mm, counts, fluence_j_per_mm2 = None))]
    fn with_saturation(
        &self,
        corner_mm: Triple,
        cell_mm: Triple,
        counts: (usize, usize, usize),
        fluence_j_per_mm2: Option<f64>,
    ) -> PyResult<Self> {
        let medium = self.inner.clone().with_saturation(engine::Saturation {
            fluence_j_per_mm2,
            corner_mm: vec3(corner_mm),
            cell_mm: vec3(cell_mm),
            counts: cell_counts(counts),
        });
        Ok(Self {
            inner: medium.map_err(error::gain)?,
        })
    }

    /// Whether strong light uses up the gain.
    #[getter]
    fn saturates(&self) -> bool {
        self.inner.saturation().is_some()
    }

    /// Energy behind over energy in front for the straight pass between two
    /// points of the element, in a host of extinction coefficient `k`.
    #[pyo3(signature = (start_mm, end_mm, wavelength_nm, k = 0.0))]
    fn pass_factor(&self, start_mm: Triple, end_mm: Triple, wavelength_nm: f64, k: f64) -> PyResult<f64> {
        let pass = self.inner.pass(&vec3(start_mm), &vec3(end_mm), wavelength_nm, k);
        Ok(pass.map_err(error::gain)?.factor())
    }
}

type Media<'py> = BTreeMap<String, PyRef<'py, GainMedium>>;

fn scenario(media: &Media<'_>) -> engine::Scenario {
    let mut scenario = engine::Scenario::new();
    for (name, medium) in media {
        scenario.insert(name, medium.inner.clone());
    }
    scenario
}

/// The operating points an assembly document states, by name.
#[pyfunction]
fn assembly_scenarios(document: &Assembly) -> PyResult<BTreeMap<String, BTreeMap<String, GainMedium>>> {
    let all = taffeta::scenario::scenarios(&document.inner).map_err(error::taffeta)?;
    Ok(all
        .iter()
        .map(|(name, scenario)| {
            let media = scenario.iter().map(|(element, medium)| {
                let inner = medium.as_ref().clone();
                (element.to_owned(), GainMedium { inner })
            });
            (name.to_owned(), media.collect())
        })
        .collect())
}

/// The pumped gaps of a resolved system at one operating point.
#[pyclass(module = "taffeta", name = "SystemGain", frozen)]
pub struct SystemGain {
    inner: seq::SystemGain,
}

impl SystemGain {
    /// The engine's gain, for the ghost analyses.
    pub(crate) fn engine(&self) -> &seq::SystemGain {
        &self.inner
    }
}

#[pymethods]
impl SystemGain {
    /// `media` is the operating point. `gaps` lists, for every element, the gaps
    /// it fills, each named by the surface in front of it.
    #[new]
    #[allow(clippy::needless_pass_by_value)]
    fn new(system: &Resolved, media: Media<'_>, gaps: BTreeMap<String, Vec<usize>>) -> PyResult<Self> {
        let mut bodies = BTreeMap::new();
        for (name, gaps) in &gaps {
            let body = seq::GapBody::at_entrance(system.engine(), gaps).map_err(error::seq)?;
            bodies.insert(name.clone(), body);
        }
        let inner = seq::SystemGain::from_scenario(system.engine(), &scenario(&media), &bodies).map_err(error::seq)?;
        Ok(Self { inner })
    }

    /// One operating point of an assembly document, in the system built from it.
    #[staticmethod]
    fn from_assembly(document: &Assembly, build: &AssemblyBuild, system: &Resolved, scenario: &str) -> PyResult<Self> {
        let inner = taffeta::scenario::assembly_gain(&document.inner, build.engine(), system.engine(), scenario);
        Ok(Self {
            inner: inner.map_err(error::taffeta)?,
        })
    }

    /// The pumped elements, by name.
    #[getter]
    fn elements(&self) -> Vec<String> {
        self.inner.elements().iter().map(|e| e.name.clone()).collect()
    }
}

/// What a batch of rays became in a system with pumped gaps.
#[pyclass(module = "taffeta", name = "GainBatch", frozen)]
pub struct GainBatch {
    trace: Py<Batch>,
    energy: Vec<f64>,
    gained: Vec<f64>,
    absorbed: Vec<f64>,
    factor: Vec<f64>,
}

#[pymethods]
impl GainBatch {
    /// The trace. Its throughput includes the gain.
    #[getter]
    fn trace(&self, py: Python<'_>) -> Py<Batch> {
        self.trace.clone_ref(py)
    }

    /// Energy of each ray behind the last surface it reached.
    #[getter]
    fn energy(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.energy.clone())
    }

    /// Energy each ray took from the pumped elements.
    #[getter]
    fn gained(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.gained.clone())
    }

    /// Energy the hosts of the pumped elements took from each ray.
    #[getter]
    fn absorbed(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.absorbed.clone())
    }

    /// Product of the factors of all passes of each ray.
    #[getter]
    fn factor(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.factor.clone())
    }

    fn __len__(&self) -> usize {
        self.energy.len()
    }
}

fn state_of(jones: (f64, f64)) -> JonesVector {
    JonesVector::from_sp(Index::new(jones.0, 0.0), Index::new(jones.1, 0.0))
}

/// Traces a batch of rays through a system with pumped gaps.
///
/// With `jones`, the incident `(s, p)` field amplitude, the rays are traced
/// polarized. A unit state then stands for the energy one.
#[pyfunction]
#[pyo3(signature = (system, gain, origins, directions, wavelength_nm, energy = 1.0, jones = None))]
#[allow(clippy::too_many_arguments)]
fn trace_with_gain(
    py: Python<'_>,
    system: &Resolved,
    gain: &SystemGain,
    origins: PyReadonlyArray2<'_, f64>,
    directions: PyReadonlyArray2<'_, f64>,
    wavelength_nm: f64,
    energy: f64,
    jones: Option<(f64, f64)>,
) -> PyResult<GainBatch> {
    let rays = rays(
        borrowed_rows(&origins, 3, "origins")?,
        borrowed_rows(&directions, 3, "directions")?,
        wavelength_nm,
        energy,
    )?;
    let (resolved, gain) = (system.engine(), &gain.inner);
    let state = jones.map(state_of);
    let traced = py.detach(|| {
        rays.iter()
            .map(|ray| {
                let Some(state) = &state else {
                    return seq::trace_with_gain(resolved, ray, gain).map(|t| (t.factor(), t));
                };
                let t = seq::trace_polarized_with_gain(resolved, ray, state, gain)?;
                let mut trace = t.trace.trace.clone();
                // Powers of the field are for a ray of energy one.
                trace.exit.energy = t.trace.power() * ray.energy;
                Ok((
                    t.factor(),
                    seq::GainTrace {
                        trace,
                        gained: t.gained * ray.energy,
                        absorbed: t.absorbed * ray.energy,
                        passes: t.passes,
                    },
                ))
            })
            .collect::<seq::Result<Vec<_>>>()
    });
    let traced = traced.map_err(error::seq)?;
    let column = |of: fn(&seq::GainTrace) -> f64| traced.iter().map(|(_, t)| of(t)).collect::<Vec<f64>>();
    let (energy, gained, absorbed) = (
        column(|t| t.trace.exit.energy),
        column(|t| t.gained),
        column(|t| t.absorbed),
    );
    let factor = traced.iter().map(|(factor, _)| *factor).collect();
    let batch = Batch::new(resolved, traced.into_iter().map(|(_, t)| t.trace).collect());
    Ok(GainBatch {
        trace: Py::new(py, batch)?,
        energy,
        gained,
        absorbed,
        factor,
    })
}

/// A pulse as a bundle of rays with energies on the triangles between them.
#[pyclass(module = "taffeta", name = "Pulse", frozen)]
#[derive(Clone)]
pub struct Pulse {
    inner: seq::Pulse,
}

#[pymethods]
impl Pulse {
    /// `fluence_j_per_mm2` holds one value per ray, across the light. Give either
    /// `grid = (nx, ny)` for rays in rows of `nx`, or the `triangles` themselves.
    #[new]
    #[pyo3(signature = (origins, directions, wavelength_nm, fluence_j_per_mm2, grid = None, triangles = None))]
    fn new(
        origins: PyReadonlyArray2<'_, f64>,
        directions: PyReadonlyArray2<'_, f64>,
        wavelength_nm: f64,
        fluence_j_per_mm2: PyReadonlyArray1<'_, f64>,
        grid: Option<(usize, usize)>,
        triangles: Option<Vec<[u32; 3]>>,
    ) -> PyResult<Self> {
        let rays = rays(
            borrowed_rows(&origins, 3, "origins")?,
            borrowed_rows(&directions, 3, "directions")?,
            wavelength_nm,
            1.0,
        )?;
        let mesh = match (grid, triangles) {
            (Some((nx, ny)), None) => TubeMesh::rectangular(nx, ny),
            (None, Some(triangles)) => TubeMesh::from_triangles(rays.len(), triangles).map_err(error::core)?,
            _ => return Err(PyValueError::new_err("give either grid or triangles")),
        };
        let fluence = rows1(&fluence_j_per_mm2, "fluence_j_per_mm2")?;
        let inner = seq::Pulse::sampled(rays, &mesh, &fluence).map_err(error::seq)?;
        Ok(Self { inner })
    }

    /// The same shape scaled to a total energy in J.
    fn with_energy(&self, joules: f64) -> PyResult<Self> {
        let inner = self.inner.clone().with_energy(joules).map_err(error::seq)?;
        Ok(Self { inner })
    }

    /// The same light in one state of polarization, as `(s, p)` amplitudes at the
    /// first surface.
    fn with_jones(&self, jones: (f64, f64)) -> Self {
        Self {
            inner: self.inner.clone().with_state(state_of(jones)),
        }
    }

    /// The same pulse cut into slices of time, the leading one first.
    #[allow(clippy::needless_pass_by_value)]
    fn in_time(&self, shares: Vec<f64>) -> PyResult<Self> {
        let inner = self.inner.clone().in_time(&shares).map_err(error::seq)?;
        Ok(Self { inner })
    }

    /// Total energy, J.
    #[getter]
    fn energy(&self) -> f64 {
        self.inner.energy()
    }

    /// The triangles, `(m, 3)` indices of rays.
    #[getter]
    fn triangles(&self, py: Python<'_>) -> PyResult<Py<PyArray2<i64>>> {
        let flat: Vec<i64> = self.inner.triangles().iter().flatten().map(|&v| v as i64).collect();
        let array = numpy::ndarray::Array2::from_shape_vec((flat.len() / 3, 3), flat)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(array.into_pyarray(py).unbind())
    }
}

/// What is left in the pumped elements of a system. Pulses change it.
#[pyclass(module = "taffeta", name = "GainStore")]
pub struct GainStore {
    names: Vec<String>,
    stores: Vec<engine::Amplifier>,
}

impl GainStore {
    fn of(&self, element: &str) -> PyResult<&engine::Amplifier> {
        self.names
            .iter()
            .position(|name| name == element)
            .and_then(|index| self.stores.get(index))
            .ok_or_else(|| PyKeyError::new_err(element.to_owned()))
    }
}

#[pymethods]
impl GainStore {
    /// The freshly pumped elements of `gain`, all of which have to saturate.
    #[new]
    fn new(py: Python<'_>, system: &Resolved, gain: &SystemGain, wavelength_nm: f64) -> PyResult<Self> {
        let stores = py.detach(|| seq::pumped_stores(system.engine(), &gain.inner, wavelength_nm));
        Ok(Self {
            names: gain.elements(),
            stores: stores.map_err(error::seq)?,
        })
    }

    /// A copy that later pulses do not change.
    fn copy(&self) -> Self {
        Self {
            names: self.names.clone(),
            stores: self.stores.clone(),
        }
    }

    /// Extractable energy of an element, J.
    fn energy(&self, element: &str) -> PyResult<f64> {
        Ok(self.of(element)?.stored_energy())
    }

    /// Extractable energy per cell of an element, J/mm³, indexed `[x, y, z]`.
    fn density(&self, py: Python<'_>, element: &str) -> PyResult<Py<PyArray3<f64>>> {
        grid_array(py, self.of(element)?.stored())
    }

    /// Saturation fluence of an element, J/mm².
    fn saturation_fluence(&self, element: &str) -> PyResult<f64> {
        Ok(self.of(element)?.saturation_fluence())
    }
}

/// One crossing of a pumped element by a whole pulse. Energies in J.
#[pyclass(module = "taffeta", name = "AmplifiedPass", frozen)]
#[derive(Clone)]
pub struct AmplifiedPass {
    inner: seq::AmplifiedPass,
    element: String,
}

#[pymethods]
impl AmplifiedPass {
    /// The surface the crossing started from.
    #[getter]
    fn gap(&self) -> usize {
        self.inner.gap
    }

    /// Name of the element.
    #[getter]
    fn element(&self) -> String {
        self.element.clone()
    }

    /// Energy entering the medium.
    #[getter]
    fn input(&self) -> f64 {
        self.inner.total().input
    }

    /// Energy leaving it.
    #[getter]
    fn output(&self) -> f64 {
        self.inner.total().output
    }

    /// Energy taken from the store.
    #[getter]
    fn extracted(&self) -> f64 {
        self.inner.total().extracted
    }

    /// Energy the host absorbed.
    #[getter]
    fn absorbed(&self) -> f64 {
        self.inner.total().absorbed
    }

    /// One row per slice of time: input, output, extracted, absorbed, and the
    /// highest fluence in a cell in J/mm².
    #[getter]
    fn slices(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows = &self.inner.slices;
        let flat = rows
            .iter()
            .flat_map(|r| [r.input, r.output, r.extracted, r.absorbed, r.peak_fluence])
            .collect();
        array2_flat(py, flat, rows.len(), 5, "slices")
    }
}

/// What came out of [`amplify`]. Energies in J.
#[pyclass(module = "taffeta", name = "AmplifiedPulse", frozen)]
pub struct AmplifiedPulse {
    inner: seq::AmplifiedPulse,
    names: Vec<String>,
}

impl AmplifiedPulse {
    fn vectors(&self, py: Python<'_>, of: fn(&taffeta::core::Ray) -> Vec3) -> PyResult<Py<PyArray2<f64>>> {
        let flat: Vec<f64> = self
            .inner
            .rays
            .iter()
            .flat_map(|ray| ray.as_ref().map_or([f64::NAN; 3], |ray| of(ray).into()))
            .collect();
        array2_flat(py, flat, self.inner.rays.len(), 3, "rays")
    }
}

#[pymethods]
impl AmplifiedPulse {
    /// The crossings in the order of time.
    #[getter]
    fn passes(&self) -> Vec<AmplifiedPass> {
        self.inner
            .passes
            .iter()
            .map(|pass| AmplifiedPass {
                inner: pass.clone(),
                element: self.names[pass.element].clone(),
            })
            .collect()
    }

    /// Energy that went in.
    #[getter]
    fn input(&self) -> f64 {
        self.inner.input
    }

    /// Energy that came out.
    #[getter]
    fn output(&self) -> f64 {
        self.inner.output
    }

    /// Energy taken from the pumped elements.
    #[getter]
    fn extracted(&self) -> f64 {
        self.inner.extracted
    }

    /// Energy the hosts of the pumped elements absorbed.
    #[getter]
    fn absorbed(&self) -> f64 {
        self.inner.absorbed
    }

    /// Energy that left the path at surfaces.
    #[getter]
    fn surfaces(&self) -> f64 {
        self.inner.surfaces
    }

    /// Energy of triangles that were stopped because a corner ray was.
    #[getter]
    fn clipped(&self) -> f64 {
        self.inner.clipped
    }

    /// Energy per triangle behind the last surface, one row per slice of time.
    #[getter]
    fn energies(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows = self.inner.slices.len();
        let columns = self.inner.slices.first().map_or(0, Vec::len);
        array2_flat(py, self.inner.slices.concat(), rows, columns, "energies")
    }

    /// Where the corner rays left the last surface, `(n, 3)`; `NaN` if stopped.
    #[getter]
    fn origins(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        self.vectors(py, |ray| ray.origin)
    }

    /// The directions of the corner rays, `(n, 3)`; `NaN` if stopped.
    #[getter]
    fn directions(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        self.vectors(py, |ray| ray.direction)
    }

    /// Energy of the corner rays: a third of every triangle around each.
    #[getter]
    fn ray_energy(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(
            py,
            self.inner
                .rays
                .iter()
                .map(|ray| ray.as_ref().map_or(0.0, |ray| ray.energy))
                .collect(),
        )
    }
}

/// Sends a pulse through a system whose pumped elements saturate, and leaves
/// `store` as the pulse leaves it.
#[pyfunction]
fn amplify(
    py: Python<'_>,
    system: &Resolved,
    pulse: &Pulse,
    gain: &SystemGain,
    store: &mut GainStore,
) -> PyResult<AmplifiedPulse> {
    let names = gain.elements();
    if names != store.names {
        return Err(PyValueError::new_err("the store belongs to another gain"));
    }
    let stores = &mut store.stores;
    let inner = py.detach(|| seq::amplify(system.engine(), &pulse.inner, &gain.inner, stores));
    Ok(AmplifiedPulse {
        inner: inner.map_err(error::seq)?,
        names,
    })
}

/// Where a pumped element is in a scene.
#[pyclass(module = "taffeta", name = "GainBody", frozen)]
#[derive(Clone)]
pub struct GainBody {
    inner: waveguide::GainBody,
}

#[pymethods]
impl GainBody {
    /// `sides` lists every side of a surface that looks into the element, as
    /// `(surface id, "front" | "back")`: front is the side of the local -z.
    #[new]
    #[pyo3(signature = (sides, origin_mm = (0.0, 0.0, 0.0), tilt_deg = (0.0, 0.0, 0.0)))]
    #[allow(clippy::needless_pass_by_value)]
    fn new(sides: Vec<(usize, String)>, origin_mm: Triple, tilt_deg: Triple) -> PyResult<Self> {
        let sides = sides
            .iter()
            .map(|(surface, side)| match side.as_str() {
                "front" => Ok((*surface, waveguide::Side::Front)),
                "back" => Ok((*surface, waveguide::Side::Back)),
                other => Err(PyValueError::new_err(format!(
                    "a side is \"front\" or \"back\", not {other:?}"
                ))),
            })
            .collect::<PyResult<_>>()?;
        Ok(Self {
            inner: waveguide::GainBody {
                frame: frame(origin_mm, tilt_deg)?,
                sides,
            },
        })
    }

    /// The element whose material has this name.
    #[staticmethod]
    #[pyo3(signature = (plate, material, origin_mm = (0.0, 0.0, 0.0), tilt_deg = (0.0, 0.0, 0.0)))]
    fn of_material(plate: &Bound<'_, PyAny>, material: &str, origin_mm: Triple, tilt_deg: Triple) -> PyResult<Self> {
        let frame = frame(origin_mm, tilt_deg)?;
        let inner = with_scene(plate, |scene| waveguide::GainBody::of_material(scene, material, frame))?;
        Ok(Self {
            inner: inner.map_err(error::waveguide)?,
        })
    }

    /// The sides that look into the element.
    #[getter]
    fn sides(&self) -> Vec<(usize, &'static str)> {
        self.inner
            .sides
            .iter()
            .map(|&(surface, side)| {
                let side = match side {
                    waveguide::Side::Front => "front",
                    waveguide::Side::Back => "back",
                };
                (surface, side)
            })
            .collect()
    }
}

/// The pumped elements of a scene at one operating point, for
/// `Tracer.with_gain`.
#[pyclass(module = "taffeta", name = "SceneGain", frozen)]
#[derive(Clone)]
pub struct SceneGain {
    inner: waveguide::SceneGain,
}

impl SceneGain {
    /// The engine's gain, for the tracer.
    pub(crate) fn engine(&self) -> &waveguide::SceneGain {
        &self.inner
    }
}

#[pymethods]
impl SceneGain {
    /// `media` is the operating point and `bodies` says where the elements are.
    #[new]
    #[allow(clippy::needless_pass_by_value)]
    fn new(
        plate: &Bound<'_, PyAny>,
        media: Media<'_>,
        bodies: BTreeMap<String, PyRef<'_, GainBody>>,
    ) -> PyResult<Self> {
        let bodies = bodies
            .iter()
            .map(|(name, body)| (name.clone(), body.inner.clone()))
            .collect();
        let scenario = scenario(&media);
        let inner = with_scene(plate, |scene| {
            waveguide::SceneGain::from_scenario(scene, &scenario, &bodies)
        })?;
        Ok(Self {
            inner: inner.map_err(error::waveguide)?,
        })
    }

    /// The same gain with the energy cutoff lowered by a factor, for weak light
    /// that still has gain ahead of it.
    fn with_cutoff_headroom(&self, factor: f64) -> PyResult<Self> {
        let inner = self.inner.clone().with_cutoff_headroom(factor);
        Ok(Self {
            inner: inner.map_err(error::waveguide)?,
        })
    }
}

/// Adds this module's classes and functions.
///
/// # Errors
/// From PyO3 when a class cannot be registered.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Pump>()?;
    m.add_class::<CrossSections>()?;
    m.add_class::<GainMedium>()?;
    m.add_class::<SystemGain>()?;
    m.add_class::<GainBatch>()?;
    m.add_class::<Pulse>()?;
    m.add_class::<GainStore>()?;
    m.add_class::<AmplifiedPass>()?;
    m.add_class::<AmplifiedPulse>()?;
    m.add_class::<GainBody>()?;
    m.add_class::<SceneGain>()?;
    m.add_function(wrap_pyfunction!(assembly_scenarios, m)?)?;
    m.add_function(wrap_pyfunction!(trace_with_gain, m)?)?;
    m.add_function(wrap_pyfunction!(amplify, m)?)?;
    Ok(())
}
