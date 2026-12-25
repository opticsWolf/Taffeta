//! Python bindings for M1c: trace once, re-weight without retracing — scalar
//! monomials and polarized prefix-tree Jones/Stokes products.

use std::sync::Arc;

use numpy::ndarray::{Array2, Array3};
use numpy::{IntoPyArray, PyArray2, PyArray3};
use pyo3::prelude::*;
use taffeta::core::Vec3;
use taffeta::core::coating::IdealCoating;
use taffeta::core::fresnel::Index;
use taffeta::core::interaction::BranchKind;
use taffeta::core::nalgebra::Complex;
use taffeta::core::polarization::{ComplexField, JonesVector, Stokes};
use taffeta::core::snell::Side;
use taffeta::waveguide::beam::eyebox as beam_eyebox;
use taffeta::waveguide::{
    BeamConfig as SeqBeamConfig, BeamLaunch as SeqBeamLaunch, BeamResult as SeqBeamResult, BeamTracer as SeqBeamTracer,
    CoatingDesign as SeqCoatingDesign, ColourReportConfig as SeqColourReportConfig, MergePolicy,
    PolarizedReweightResult as SeqPolarizedReweightResult, PolarizedReweightTable as SeqPolarizedReweightTable,
    ScalarDesign as SeqScalarDesign, ScalarReweightResult as SeqScalarReweightResult,
    ScalarReweightTable as SeqScalarReweightTable, SourcePolarization as SeqSourcePolarization,
    SpectralPolarizedReweightTable as SeqSpectralPolarizedReweightTable,
    SpectralReweightResult as SeqSpectralReweightResult,
};

use crate::coatings::{Coat, Lut};
use crate::colour::ColourReportConfig;
use crate::detectors::PhasedBeamResult;
use crate::error;
use crate::phase_coatings::MetalMirror;
use crate::waveguide::{parse_observer, with_scene};

fn parse_merge_policy(name: &str) -> PyResult<MergePolicy> {
    match name {
        "none" => Ok(MergePolicy::None),
        "signature" => Ok(MergePolicy::Signature),
        "geometry" => Ok(MergePolicy::Geometry),
        "auto_geometry" => Ok(MergePolicy::auto_geometry()),
        "auto_signature" => Ok(MergePolicy::auto_signature()),
        _ => Err(error::argument(format!(
            "unknown merge policy '{name}'; expected 'none', 'signature', 'geometry', 'auto_geometry', or 'auto_signature'"
        ))),
    }
}

fn parse_branch_kind(name: &str, order: Option<i32>, side: Option<&str>) -> PyResult<BranchKind> {
    match name {
        "refracted" => Ok(BranchKind::Refracted),
        "reflected" => Ok(BranchKind::Reflected),
        "tir" | "total_internal_reflection" => Ok(BranchKind::TotalInternalReflection),
        "transmitted" => Ok(BranchKind::Transmitted),
        "diffracted" => {
            let ord = order.ok_or_else(|| error::argument("diffracted branch requires 'order'"))?;
            let s = match side.unwrap_or("transmit") {
                "reflect" => Side::Reflect,
                "transmit" => Side::Transmit,
                other => {
                    return Err(error::argument(format!(
                        "unknown diffraction side '{other}'; expected 'reflect' or 'transmit'"
                    )));
                }
            };
            Ok(BranchKind::Diffracted { order: ord, side: s })
        }
        _ => Err(error::argument(format!(
            "unknown branch kind '{name}'; expected 'refracted', 'reflected', 'tir', 'transmitted', or 'diffracted'"
        ))),
    }
}

fn vec_f64_to_array2(py: Python<'_>, ny: usize, nx: usize, vals: &[f64]) -> PyResult<Py<PyArray2<f64>>> {
    let arr = Array2::from_shape_vec((ny, nx), vals.to_vec())
        .map_err(|e| error::argument(format!("array shape error: {e}")))?;
    Ok(arr.into_pyarray(py).unbind())
}

pub(crate) fn stokes_to_array3(py: Python<'_>, ny: usize, nx: usize, vals: &[Stokes]) -> PyResult<Py<PyArray3<f64>>> {
    let mut flat = Vec::with_capacity(vals.len() * 4);
    for s in vals {
        flat.push(s.s0);
        flat.push(s.s1);
        flat.push(s.s2);
        flat.push(s.s3);
    }
    let arr =
        Array3::from_shape_vec((ny, nx, 4), flat).map_err(|e| error::argument(format!("array shape error: {e}")))?;
    Ok(arr.into_pyarray(py).unbind())
}

fn vec3_to_array3(py: Python<'_>, ny: usize, nx: usize, vals: &[[f64; 3]]) -> PyResult<Py<PyArray3<f64>>> {
    let mut flat = Vec::with_capacity(vals.len() * 3);
    for v in vals {
        flat.extend_from_slice(v);
    }
    let arr =
        Array3::from_shape_vec((ny, nx, 3), flat).map_err(|e| error::argument(format!("array shape error: {e}")))?;
    Ok(arr.into_pyarray(py).unbind())
}

fn opt_f64_to_array2(py: Python<'_>, ny: usize, nx: usize, vals: &[Option<f64>]) -> PyResult<Py<PyArray2<f64>>> {
    let flat: Vec<f64> = vals.iter().map(|v| v.unwrap_or(f64::NAN)).collect();
    vec_f64_to_array2(py, ny, nx, &flat)
}

/// Configuration for [`BeamTracer`].
#[pyclass(module = "taffeta", name = "BeamConfig")]
#[derive(Clone)]
pub struct BeamConfig {
    inner: SeqBeamConfig,
}

#[pymethods]
impl BeamConfig {
    /// Creates a beam-tracer configuration.
    #[new]
    #[pyo3(signature = (
        energy_cutoff=1e-12,
        max_depth=64,
        max_interactions=1_000_000,
        eyebox=None,
        merge="auto_geometry",
        polarized=false,
        use_slab_fast_path=true,
        bulk_absorption=false,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        energy_cutoff: f64,
        max_depth: u32,
        max_interactions: usize,
        eyebox: Option<usize>,
        merge: &str,
        polarized: bool,
        use_slab_fast_path: bool,
        bulk_absorption: bool,
    ) -> PyResult<Self> {
        let policy = parse_merge_policy(merge)?;
        let mut cfg = SeqBeamConfig::default()
            .with_energy_cutoff(energy_cutoff)
            .with_max_depth(max_depth)
            .with_max_interactions(max_interactions)
            .with_merge(policy)
            .with_polarized(polarized)
            .with_slab_fast_path(use_slab_fast_path);
        if let Some(id) = eyebox {
            cfg = cfg.with_eyebox(id);
        }
        if bulk_absorption {
            cfg = cfg.with_bulk_absorption();
        }
        Ok(Self { inner: cfg })
    }

    #[getter]
    fn energy_cutoff(&self) -> f64 {
        self.inner.energy_cutoff
    }

    #[getter]
    fn max_depth(&self) -> u32 {
        self.inner.max_depth
    }

    #[getter]
    fn polarized(&self) -> bool {
        self.inner.polarized
    }

    /// Whether the media absorb along the path.
    #[getter]
    fn bulk_absorption(&self) -> bool {
        self.inner.bulk_absorption
    }
}

/// Plane-wave launch polygon for [`BeamTracer`].
#[pyclass(module = "taffeta", name = "BeamLaunch")]
#[derive(Clone)]
pub struct BeamLaunch {
    inner: SeqBeamLaunch,
}

#[pymethods]
impl BeamLaunch {
    /// Constructs a plane-wave launch from 3-D polygon vertices (world mm),
    /// propagation direction, vacuum wavelength (nm), and optical power.
    #[new]
    #[pyo3(signature = (polygon, direction, wavelength_nm, power=1.0))]
    fn new(
        polygon: Vec<(f64, f64, f64)>,
        direction: (f64, f64, f64),
        wavelength_nm: f64,
        power: f64,
    ) -> PyResult<Self> {
        let verts: Vec<Vec3> = polygon.into_iter().map(|(x, y, z)| Vec3::new(x, y, z)).collect();
        let dir = Vec3::new(direction.0, direction.1, direction.2);
        let inner = SeqBeamLaunch::new(verts, dir, wavelength_nm, power).map_err(error::waveguide)?;
        Ok(Self { inner })
    }

    /// Returns a copy with a launch Jones vector `(ex_re + i*ex_im, ey_re + i*ey_im)`
    /// resolved in the first hit surface's `(ŝ, p̂_in)` basis.
    #[pyo3(signature = (ex_re, ex_im, ey_re, ey_im))]
    fn with_jones(&self, ex_re: f64, ex_im: f64, ey_re: f64, ey_im: f64) -> Self {
        let jv = JonesVector::from_sp(Index::new(ex_re, ex_im), Index::new(ey_re, ey_im));
        Self {
            inner: self.inner.clone().with_jones(jv),
        }
    }

    /// Returns a copy with a launch field `(E_x, E_y, E_z)` in world axes.
    ///
    /// The power becomes the squared length of the field. Unlike `with_jones`
    /// this needs no knowledge of the first surface, so it is the way to give
    /// several launches a known relative phase.
    fn with_field(&self, field: (Complex<f64>, Complex<f64>, Complex<f64>)) -> Self {
        Self {
            inner: self
                .inner
                .clone()
                .with_field(ComplexField::new(field.0, field.1, field.2)),
        }
    }
}

/// Result of a full M1 polygon beam trace (`BeamTracer.trace_field`).
#[pyclass(module = "taffeta", name = "BeamResult")]
pub struct BeamResult {
    inner: SeqBeamResult,
}

impl BeamResult {
    /// The wrapper around an engine result.
    pub(crate) fn wrap(inner: SeqBeamResult) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl BeamResult {
    #[getter]
    fn input(&self) -> f64 {
        self.inner.input
    }

    #[getter]
    fn delivered(&self) -> f64 {
        self.inner.delivered
    }

    #[getter]
    fn absorbed(&self) -> f64 {
        self.inner.absorbed
    }

    #[getter]
    fn edge(&self) -> f64 {
        self.inner.edge
    }

    #[getter]
    fn cutoff(&self) -> f64 {
        self.inner.cutoff
    }

    #[getter]
    fn escaped(&self) -> f64 {
        self.inner.escaped
    }

    /// Exact binned eyebox power map as a `(ny, nx)` NumPy array.
    fn cell_map(
        &self,
        py: Python<'_>,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> PyResult<Py<PyArray2<f64>>> {
        let map = beam_eyebox::cell_map(&self.inner.detector_beams, extent_x, extent_y, nx, ny);
        vec_f64_to_array2(py, ny, nx, &map)
    }

    /// Exact binned per-cell Stokes map as a `(ny, nx, 4)` NumPy array.
    fn stokes_cell_map(
        &self,
        py: Python<'_>,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> PyResult<Py<PyArray3<f64>>> {
        let mut out = vec![Stokes::default(); nx * ny];
        for b in &self.inner.detector_beams {
            let Some(st) = b.stokes else {
                continue;
            };
            if b.power <= 0.0 {
                continue;
            }
            let mut unit = b.clone();
            unit.power = 1.0;
            let fracs = beam_eyebox::cell_map(std::slice::from_ref(&unit), extent_x, extent_y, nx, ny);
            for (acc, &f) in out.iter_mut().zip(&fracs) {
                if f > 0.0 {
                    acc.s0 += st.s0 * f;
                    acc.s1 += st.s1 * f;
                    acc.s2 += st.s2 * f;
                    acc.s3 += st.s3 * f;
                }
            }
        }
        stokes_to_array3(py, ny, nx, &out)
    }
}

/// The engine's coating behind a `Coating`, a `CoatingLut` or a `MetalMirror`.
///
/// # Errors
/// [`CoreError`][crate::error::CoreError] for any other object.
pub(crate) fn any_coating(coating: &Bound<'_, PyAny>) -> PyResult<Arc<dyn taffeta::core::Coating>> {
    if let Ok(c) = coating.extract::<PyRef<'_, Coat>>() {
        Ok(c.engine())
    } else if let Ok(lut) = coating.extract::<PyRef<'_, Lut>>() {
        Ok(lut.engine())
    } else if let Ok(metal) = coating.extract::<PyRef<'_, MetalMirror>>() {
        Ok(Arc::new(metal.inner()))
    } else {
        Err(error::argument("expected a Coating, a CoatingLut or a MetalMirror"))
    }
}

/// Scalar design-variable assignment mapping `(surface, region, branch_kind)`
/// to scalar branch efficiencies.
#[pyclass(module = "taffeta", name = "ScalarDesign")]
#[derive(Clone, Default)]
pub struct ScalarDesign {
    inner: SeqScalarDesign,
}

#[pymethods]
impl ScalarDesign {
    /// Creates an empty scalar design.
    #[new]
    fn new() -> Self {
        Self {
            inner: SeqScalarDesign::new(),
        }
    }

    /// Sets an absolute branch weight for every angle and side of
    /// `(surface, kind, region)`.
    #[pyo3(signature = (surface, kind, weight, region=None, order=None, side=None))]
    fn set(
        &mut self,
        surface: usize,
        kind: &str,
        weight: f64,
        region: Option<usize>,
        order: Option<i32>,
        side: Option<&str>,
    ) -> PyResult<()> {
        let bk = parse_branch_kind(kind, order, side)?;
        self.inner.set(surface, region, bk, weight);
        Ok(())
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// Per-region coating design assigning a `Coating` or `CoatingLut` (or ideal
/// splitter) to selected `(surface, region)` entries.
#[pyclass(module = "taffeta", name = "CoatingDesign")]
#[derive(Clone, Default)]
pub struct CoatingDesign {
    inner: SeqCoatingDesign,
}

#[pymethods]
impl CoatingDesign {
    /// Creates an empty coating design.
    #[new]
    fn new() -> Self {
        Self {
            inner: SeqCoatingDesign::new(),
        }
    }

    /// Assigns a `Coating`, `CoatingLut` or `MetalMirror` to `(surface, region)`.
    #[pyo3(signature = (surface, coating, region=None))]
    fn set(&mut self, surface: usize, coating: &Bound<'_, PyAny>, region: Option<usize>) -> PyResult<()> {
        self.inner.set(surface, region, any_coating(coating)?);
        Ok(())
    }

    /// Assigns a polarization-independent ideal splitter `(reflectance, transmittance)`
    /// to `(surface, region)`.
    #[pyo3(signature = (surface, reflectance, transmittance=None, region=None))]
    fn set_ideal(
        &mut self,
        surface: usize,
        reflectance: f64,
        transmittance: Option<f64>,
        region: Option<usize>,
    ) -> PyResult<()> {
        let t = transmittance.unwrap_or(1.0 - reflectance);
        let c: Arc<dyn taffeta::core::Coating> = Arc::new(IdealCoating {
            reflectance,
            transmittance: t,
        });
        self.inner.set(surface, region, c);
        Ok(())
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// Source polarization state for polarized re-weighting.
#[pyclass(module = "taffeta", name = "SourcePolarization", frozen)]
#[derive(Clone, Copy)]
pub struct SourcePolarization {
    inner: SeqSourcePolarization,
}

#[pymethods]
impl SourcePolarization {
    /// Unit linear s-polarization.
    #[staticmethod]
    fn linear_s() -> Self {
        Self {
            inner: SeqSourcePolarization::linear_s(),
        }
    }

    /// Unit linear p-polarization.
    #[staticmethod]
    fn linear_p() -> Self {
        Self {
            inner: SeqSourcePolarization::linear_p(),
        }
    }

    /// Unit linear +45° polarization.
    #[staticmethod]
    fn linear_45() -> Self {
        Self {
            inner: SeqSourcePolarization::linear_45(),
        }
    }

    /// Unit linear −45° (135°) polarization.
    #[staticmethod]
    fn linear_135() -> Self {
        Self {
            inner: SeqSourcePolarization::linear_135(),
        }
    }

    /// Unit right-handed circular polarization.
    #[staticmethod]
    fn circular_right() -> Self {
        Self {
            inner: SeqSourcePolarization::circular_right(),
        }
    }

    /// Unit left-handed circular polarization.
    #[staticmethod]
    fn circular_left() -> Self {
        Self {
            inner: SeqSourcePolarization::circular_left(),
        }
    }

    /// Unpolarized unit-power input.
    #[staticmethod]
    fn unpolarized() -> Self {
        Self {
            inner: SeqSourcePolarization::unpolarized(),
        }
    }

    /// Pure Jones input `(ex_re + i*ex_im, ey_re + i*ey_im)`.
    #[staticmethod]
    fn jones(ex_re: f64, ex_im: f64, ey_re: f64, ey_im: f64) -> Self {
        Self {
            inner: SeqSourcePolarization::Jones(JonesVector::from_sp(
                Index::new(ex_re, ex_im),
                Index::new(ey_re, ey_im),
            )),
        }
    }

    /// Arbitrary Stokes vector `(s0, s1, s2, s3)`.
    #[staticmethod]
    fn stokes(s0: f64, s1: f64, s2: f64, s3: f64) -> Self {
        Self {
            inner: SeqSourcePolarization::Stokes(Stokes { s0, s1, s2, s3 }),
        }
    }

    /// Partially polarized unit-power input with degree of polarization `dop ∈ [0, 1]`
    /// along the pure Jones state `(ex_re + i*ex_im, ey_re + i*ey_im)`.
    #[staticmethod]
    fn partially_polarized(dop: f64, ex_re: f64, ex_im: f64, ey_re: f64, ey_im: f64) -> PyResult<Self> {
        let jv = JonesVector::from_sp(Index::new(ex_re, ex_im), Index::new(ey_re, ey_im));
        let inner = SeqSourcePolarization::partially_polarized(dop, jv).map_err(error::waveguide)?;
        Ok(Self { inner })
    }
}

/// Result of evaluating a [`ScalarDesign`] on a [`ScalarReweightTable`].
#[pyclass(module = "taffeta", name = "ScalarReweightResult")]
pub struct ScalarReweightResult {
    inner: SeqScalarReweightResult,
}

#[pymethods]
impl ScalarReweightResult {
    /// Exact binned eyebox power map as a `(ny, nx)` NumPy array.
    #[getter]
    fn cell_map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        vec_f64_to_array2(py, self.inner.ny, self.inner.nx, &self.inner.cell_map)
    }

    #[getter]
    fn delivered(&self) -> f64 {
        self.inner.delivered
    }

    #[getter]
    fn efficiency(&self) -> f64 {
        self.inner.efficiency
    }

    #[getter]
    fn min_over_max(&self) -> f64 {
        self.inner.uniformity.min_over_max
    }

    #[getter]
    fn nine_point(&self) -> f64 {
        self.inner.uniformity.nine_point
    }

    #[getter]
    fn cv(&self) -> f64 {
        self.inner.uniformity.cv
    }

    #[getter]
    fn nx(&self) -> usize {
        self.inner.nx
    }

    #[getter]
    fn ny(&self) -> usize {
        self.inner.ny
    }
}

/// Trace-once merged monomial table for fast scalar re-weighting.
#[pyclass(module = "taffeta", name = "ScalarReweightTable")]
pub struct ScalarReweightTable {
    inner: SeqScalarReweightTable,
}

#[pymethods]
impl ScalarReweightTable {
    /// Evaluates `design` without retracing geometry (releases the GIL).
    fn evaluate(&self, py: Python<'_>, design: &ScalarDesign) -> PyResult<ScalarReweightResult> {
        let res = py
            .detach(|| self.inner.evaluate(&design.inner))
            .map_err(error::waveguide)?;
        Ok(ScalarReweightResult { inner: res })
    }

    #[getter]
    fn raw_detector_beams(&self) -> usize {
        self.inner.stats().raw_detector_beams
    }

    #[getter]
    fn unique_monomials(&self) -> usize {
        self.inner.stats().unique_monomials
    }

    #[getter]
    fn unique_events(&self) -> usize {
        self.inner.stats().unique_events
    }

    #[getter]
    fn total_cell_entries(&self) -> usize {
        self.inner.stats().total_cell_entries
    }
}

/// Result of single-wavelength polarized re-weighting.
#[pyclass(module = "taffeta", name = "PolarizedReweightResult")]
pub struct PolarizedReweightResult {
    inner: SeqPolarizedReweightResult,
}

#[pymethods]
impl PolarizedReweightResult {
    /// Per-cell Stokes vectors as a `(ny, nx, 4)` NumPy array.
    #[getter]
    fn stokes_map(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        stokes_to_array3(py, self.inner.ny, self.inner.nx, &self.inner.stokes_map)
    }

    /// Per-cell power (`S0`) as a `(ny, nx)` NumPy array.
    #[getter]
    fn power_map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        vec_f64_to_array2(py, self.inner.ny, self.inner.nx, &self.inner.power_map)
    }

    /// Per-cell degree of polarization as a `(ny, nx)` NumPy array.
    #[getter]
    fn dop_map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        vec_f64_to_array2(py, self.inner.ny, self.inner.nx, &self.inner.dop_map)
    }

    #[getter]
    fn total_stokes(&self) -> (f64, f64, f64, f64) {
        let s = self.inner.total_stokes;
        (s.s0, s.s1, s.s2, s.s3)
    }

    #[getter]
    fn delivered(&self) -> f64 {
        self.inner.delivered
    }

    #[getter]
    fn efficiency(&self) -> f64 {
        self.inner.efficiency
    }

    #[getter]
    fn culled_power_bound(&self) -> f64 {
        self.inner.culled_power_bound
    }

    #[getter]
    fn min_over_max(&self) -> f64 {
        self.inner.uniformity.min_over_max
    }

    #[getter]
    fn nine_point(&self) -> f64 {
        self.inner.uniformity.nine_point
    }

    #[getter]
    fn cv(&self) -> f64 {
        self.inner.uniformity.cv
    }

    #[getter]
    fn nx(&self) -> usize {
        self.inner.nx
    }

    #[getter]
    fn ny(&self) -> usize {
        self.inner.ny
    }
}

/// Result of spectral polarized re-weighting across a discrete wavelength set.
#[pyclass(module = "taffeta", name = "SpectralReweightResult")]
pub struct SpectralReweightResult {
    inner: SeqSpectralReweightResult,
}

#[pymethods]
impl SpectralReweightResult {
    /// Per-cell CIE XYZ as a `(ny, nx, 3)` NumPy array.
    #[getter]
    fn xyz_map(&self, py: Python<'_>) -> PyResult<Py<PyArray3<f64>>> {
        vec3_to_array3(
            py,
            self.inner.xyz_map.ny,
            self.inner.xyz_map.nx,
            &self.inner.xyz_map.xyz,
        )
    }

    /// Per-cell wavelength-weighted radiant power as a `(ny, nx)` NumPy array.
    #[getter]
    fn power_map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        vec_f64_to_array2(py, self.inner.xyz_map.ny, self.inner.xyz_map.nx, &self.inner.power_map)
    }

    /// Per-cell chroma-only `ΔE₀₀` as a `(ny, nx)` NumPy array (`nan` on dark cells).
    #[getter]
    fn chroma_delta_e2000(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        opt_f64_to_array2(
            py,
            self.inner.xyz_map.ny,
            self.inner.xyz_map.nx,
            &self.inner.chroma_delta_e2000,
        )
    }

    #[getter]
    fn total_xyz(&self) -> (f64, f64, f64) {
        let t = self.inner.total_xyz;
        (t[0], t[1], t[2])
    }

    #[getter]
    fn delivered(&self) -> f64 {
        self.inner.delivered
    }

    #[getter]
    fn efficiency(&self) -> f64 {
        self.inner.efficiency
    }

    #[getter]
    fn culled_power_bound(&self) -> f64 {
        self.inner.culled_power_bound
    }

    #[getter]
    fn min_over_max(&self) -> f64 {
        self.inner.uniformity.min_over_max
    }

    #[getter]
    fn nine_point(&self) -> f64 {
        self.inner.uniformity.nine_point
    }

    #[getter]
    fn cv(&self) -> f64 {
        self.inner.uniformity.cv
    }

    #[getter]
    fn max_chroma_delta_e2000(&self) -> f64 {
        self.inner.max_chroma_delta_e2000
    }

    #[getter]
    fn mean_chroma_delta_e2000(&self) -> f64 {
        self.inner.mean_chroma_delta_e2000
    }

    #[getter]
    fn max_delta_uv_prime(&self) -> f64 {
        self.inner.max_delta_uv_prime
    }

    #[getter]
    fn mean_delta_uv_prime(&self) -> f64 {
        self.inner.mean_delta_uv_prime
    }

    #[getter]
    fn traced_per_wavelength(&self) -> bool {
        self.inner.traced_per_wavelength
    }
}

/// Trace-once polarized prefix-tree handle for fast exact Jones/Stokes
/// re-weighting.
#[pyclass(module = "taffeta", name = "PolarizedReweightTable")]
pub struct PolarizedReweightTable {
    inner: SeqPolarizedReweightTable,
}

#[pymethods]
impl PolarizedReweightTable {
    /// Evaluates `design` at a single wavelength without retracing geometry
    /// (releases the GIL).
    #[pyo3(signature = (design, source_polarization, wavelength_nm=None))]
    fn evaluate(
        &self,
        py: Python<'_>,
        design: &CoatingDesign,
        source_polarization: &SourcePolarization,
        wavelength_nm: Option<f64>,
    ) -> PyResult<PolarizedReweightResult> {
        let wl = wavelength_nm.unwrap_or_else(|| self.inner.base_wavelength_nm());
        let res = py
            .detach(|| self.inner.evaluate(&design.inner, source_polarization.inner, wl))
            .map_err(error::waveguide)?;
        Ok(PolarizedReweightResult { inner: res })
    }

    /// Evaluates `design` across a discrete `(wavelength_nm, weight)` list in
    /// parallel (releases the GIL; bit-identical across thread counts).
    #[pyo3(signature = (design, source_polarization, wavelengths, observer="1931_2deg", colour_config=None))]
    fn evaluate_spectral(
        &self,
        py: Python<'_>,
        design: &CoatingDesign,
        source_polarization: &SourcePolarization,
        wavelengths: Vec<(f64, f64)>,
        observer: &str,
        colour_config: Option<&ColourReportConfig>,
    ) -> PyResult<SpectralReweightResult> {
        let obs = parse_observer(observer)?;
        let ccfg = colour_config.map_or_else(SeqColourReportConfig::default, |c| c.inner);
        let res = py
            .detach(|| {
                self.inner
                    .evaluate_spectral(&design.inner, source_polarization.inner, &wavelengths, obs, &ccfg)
            })
            .map_err(error::waveguide)?;
        Ok(SpectralReweightResult { inner: res })
    }

    #[getter]
    fn raw_detector_beams(&self) -> usize {
        self.inner.stats().raw_detector_beams
    }

    #[getter]
    fn total_path_events(&self) -> usize {
        self.inner.stats().total_path_events
    }

    #[getter]
    fn tree_nodes(&self) -> usize {
        self.inner.stats().tree_nodes
    }

    #[getter]
    fn unique_leaves(&self) -> usize {
        self.inner.stats().unique_leaves
    }

    #[getter]
    fn cut_leaves(&self) -> usize {
        self.inner.stats().cut_leaves
    }

    #[getter]
    fn unique_queries(&self) -> usize {
        self.inner.stats().unique_queries
    }

    #[getter]
    fn is_dispersive(&self) -> bool {
        self.inner.is_dispersive()
    }

    #[getter]
    fn base_wavelength_nm(&self) -> f64 {
        self.inner.base_wavelength_nm()
    }
}

/// Spectral polarized re-weighting handle over a discrete `(wavelength_nm, weight)`
/// quadrature set (traces once if non-dispersive, or once per wavelength if
/// dispersive).
#[pyclass(module = "taffeta", name = "SpectralPolarizedReweightTable")]
pub struct SpectralPolarizedReweightTable {
    inner: SeqSpectralPolarizedReweightTable,
}

#[pymethods]
impl SpectralPolarizedReweightTable {
    /// Evaluates `design` across the stored wavelength set in parallel
    /// (releases the GIL; bit-identical across thread counts).
    #[pyo3(signature = (design, source_polarization, observer="1931_2deg", colour_config=None))]
    fn evaluate(
        &self,
        py: Python<'_>,
        design: &CoatingDesign,
        source_polarization: &SourcePolarization,
        observer: &str,
        colour_config: Option<&ColourReportConfig>,
    ) -> PyResult<SpectralReweightResult> {
        let obs = parse_observer(observer)?;
        let ccfg = colour_config.map_or_else(SeqColourReportConfig::default, |c| c.inner);
        let res = py
            .detach(|| {
                self.inner
                    .evaluate(&design.inner, source_polarization.inner, obs, &ccfg)
            })
            .map_err(error::waveguide)?;
        Ok(SpectralReweightResult { inner: res })
    }

    #[getter]
    fn traced_per_wavelength(&self) -> bool {
        self.inner.traced_per_wavelength()
    }
}

/// Exact polygon beam tracer and M1c trace-once builder.
#[pyclass(module = "taffeta", name = "BeamTracer")]
#[derive(Clone)]
pub struct BeamTracer {
    config: SeqBeamConfig,
}

#[pymethods]
impl BeamTracer {
    /// Creates a beam tracer with an optional [`BeamConfig`].
    #[new]
    #[pyo3(signature = (config=None))]
    fn new(config: Option<&BeamConfig>) -> Self {
        Self {
            config: config.map_or_else(SeqBeamConfig::default, |c| c.inner.clone()),
        }
    }

    /// Traces a single plane-wave `launch` through `scene` (releases the GIL).
    fn trace_field(&self, py: Python<'_>, scene: &Bound<'_, PyAny>, launch: &BeamLaunch) -> PyResult<BeamResult> {
        let cfg = self.config.clone();
        let l = launch.inner.clone();
        let res = with_scene(scene, |s| {
            py.detach(|| {
                let tracer = SeqBeamTracer::new(s, &cfg)?;
                tracer.trace_field(&l)
            })
        })?
        .map_err(error::waveguide)?;
        Ok(BeamResult { inner: res })
    }

    /// Traces a single polarized plane wave and keeps the optical path of each
    /// detector footprint, for a `CoherenceDetector` (releases the GIL).
    ///
    /// The tracer needs `BeamConfig(merge="none", polarized=True)`, and the launch
    /// a polarization. Paths count from the wavefront through the first launch
    /// vertex. Trace each source point, wavelength and independent polarization
    /// state on its own.
    fn trace_field_with_phase(
        &self,
        py: Python<'_>,
        scene: &Bound<'_, PyAny>,
        launch: &BeamLaunch,
    ) -> PyResult<PhasedBeamResult> {
        let cfg = self.config.clone();
        let l = launch.inner.clone();
        let res = with_scene(scene, |s| {
            py.detach(|| {
                let tracer = SeqBeamTracer::new(s, &cfg)?;
                tracer.trace_field_with_phase(&l)
            })
        })?
        .map_err(error::waveguide)?;
        Ok(PhasedBeamResult::wrap(res))
    }

    /// Traces `launch` once with signature preservation and builds a merged
    /// [`ScalarReweightTable`] over the eyebox grid (releases the GIL).
    #[allow(clippy::too_many_arguments)]
    fn trace_scalar_reweight(
        &self,
        py: Python<'_>,
        scene: &Bound<'_, PyAny>,
        launch: &BeamLaunch,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> PyResult<ScalarReweightTable> {
        let cfg = self.config.clone();
        let l = launch.inner.clone();
        let table = with_scene(scene, |s| {
            py.detach(|| {
                let tracer = SeqBeamTracer::new(s, &cfg)?;
                tracer.trace_scalar_reweight(&l, extent_x, extent_y, nx, ny)
            })
        })?
        .map_err(error::waveguide)?;
        Ok(ScalarReweightTable { inner: table })
    }

    /// Traces `launch` once and builds a prefix-deduplicated
    /// [`PolarizedReweightTable`] over the eyebox grid (releases the GIL).
    #[allow(clippy::too_many_arguments)]
    fn trace_polarized_reweight(
        &self,
        py: Python<'_>,
        scene: &Bound<'_, PyAny>,
        launch: &BeamLaunch,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> PyResult<PolarizedReweightTable> {
        let cfg = self.config.clone();
        let l = launch.inner.clone();
        let table = with_scene(scene, |s| {
            py.detach(|| {
                let tracer = SeqBeamTracer::new(s, &cfg)?;
                tracer.trace_polarized_reweight(&l, extent_x, extent_y, nx, ny)
            })
        })?
        .map_err(error::waveguide)?;
        Ok(PolarizedReweightTable { inner: table })
    }

    /// Traces `launch` for spectral polarized re-weighting across `wavelengths`
    /// (`(wavelength_nm, weight)` pairs), tracing geometry once if non-dispersive
    /// or once per wavelength if dispersive (releases the GIL).
    #[allow(clippy::too_many_arguments)]
    fn trace_polarized_reweight_spectral(
        &self,
        py: Python<'_>,
        scene: &Bound<'_, PyAny>,
        launch: &BeamLaunch,
        wavelengths: Vec<(f64, f64)>,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
    ) -> PyResult<SpectralPolarizedReweightTable> {
        let cfg = self.config.clone();
        let l = launch.inner.clone();
        let table = with_scene(scene, |s| {
            py.detach(|| {
                let tracer = SeqBeamTracer::new(s, &cfg)?;
                tracer.trace_polarized_reweight_spectral(&l, &wavelengths, extent_x, extent_y, nx, ny)
            })
        })?
        .map_err(error::waveguide)?;
        Ok(SpectralPolarizedReweightTable { inner: table })
    }
}

/// Registers the M1c re-weighting classes on the Python module.
///
/// # Errors
/// Propagates a failed `add_class`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<BeamConfig>()?;
    m.add_class::<BeamLaunch>()?;
    m.add_class::<BeamResult>()?;
    m.add_class::<BeamTracer>()?;
    m.add_class::<ScalarDesign>()?;
    m.add_class::<CoatingDesign>()?;
    m.add_class::<SourcePolarization>()?;
    m.add_class::<ScalarReweightResult>()?;
    m.add_class::<ScalarReweightTable>()?;
    m.add_class::<PolarizedReweightResult>()?;
    m.add_class::<PolarizedReweightTable>()?;
    m.add_class::<SpectralReweightResult>()?;
    m.add_class::<SpectralPolarizedReweightTable>()?;
    Ok(())
}
