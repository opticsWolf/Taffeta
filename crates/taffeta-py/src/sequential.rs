//! Sequential systems: rows, the builder, paraxial properties, traces and the
//! analyses the Rust tests pin.
//!
//! Every number these wrappers return is computed by `taffeta-seq`; the binding
//! only marshals. A `Spot`'s RMS radius is `SpotDiagram::rms_radius_mm`, a
//! `Wavefront`'s numbers come from `Wavefront`, and `trace` is
//! `taffeta::seq::trace::trace` per ray.

use std::sync::Arc;

use numpy::{PyArray2, PyReadonlyArray2};
use pyo3::prelude::*;
use taffeta::core::fresnel::Index;
use taffeta::seq::aiming::{AimingMode, Launcher as SeqLauncher};
use taffeta::seq::analysis::{
    IrradianceSurface, PupilPattern, SeidelSums as SeqSeidel, SpotDiagram as SeqSpot, SurfaceSpot as SeqSurfaceSpot,
    Wavefront as SeqWavefront, ZernikeFit as SeqZernike, ZernikeOrdering as SeqOrdering, surface_cell_areas_mm2,
};
use taffeta::seq::builder::{Grating, Row as SeqRow, SystemBuilder as SeqBuilder};
use taffeta::seq::paraxial::ParaxialSystem as SeqParaxial;
use taffeta::seq::{Field as SeqField, Pupil as SeqPupil, ResolvedSystem, SequentialSystem};

use crate::convert::{array1, array2_flat, borrowed_rows, vec3};
use crate::error;
use crate::irradiance::MapGrid;
use crate::materials::Library;

/// One row of a prescription: a surface of infinite extent in local (x, y),
/// placed on the axis after the previous row.
#[pyclass(module = "taffeta", name = "Row")]
#[derive(Clone)]
pub struct Row {
    /// The engine's row.
    inner: SeqRow,
}

/// A `Row` around the engine's own row.
fn row_from(inner: SeqRow) -> Row {
    Row { inner }
}

impl Row {
    /// Wraps a row another builder produced.
    pub fn wrap(inner: SeqRow) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl Row {
    /// A spherical (or conic, or plane) refracting row.
    ///
    /// `radius_mm` is the vertex radius of curvature: positive when the centre of
    /// curvature is on the image side, `0.0` for a plane.
    #[staticmethod]
    fn sphere(radius_mm: f64, thickness_mm: f64) -> Self {
        row_from(SeqRow::new(radius_mm, thickness_mm))
    }

    /// An even-asphere row whose coefficients are the r², r⁴, … terms.
    #[staticmethod]
    fn even_asphere(radius_mm: f64, thickness_mm: f64, coefficients: Vec<f64>) -> Self {
        row_from(SeqRow::new(radius_mm, thickness_mm).even_asphere(coefficients))
    }

    /// A reflecting row: the light returns into the medium it came from.
    #[staticmethod]
    fn mirror(radius_mm: f64, thickness_mm: f64) -> Self {
        row_from(SeqRow::new(radius_mm, thickness_mm).mirror())
    }

    /// A plane diffractive row with a period and the order the trace follows.
    #[staticmethod]
    fn grating(radius_mm: f64, thickness_mm: f64, period_mm: f64, order: i32) -> Self {
        row_from(SeqRow::new(radius_mm, thickness_mm).grating(Grating::new(period_mm, order)))
    }

    /// A reference row that carries no optical power, only a gap along the frame
    /// the break before it turned.
    #[staticmethod]
    fn dummy(thickness_mm: f64) -> Self {
        row_from(SeqRow::new(0.0, thickness_mm).dummy())
    }

    /// The medium after this row, by catalogue name.
    #[must_use]
    fn glass(&self, name: &str) -> Self {
        row_from(self.inner.clone().glass(name))
    }

    /// The medium after this row, as a wavelength-independent index.
    #[must_use]
    fn index(&self, index: f64) -> Self {
        row_from(self.inner.clone().index(index))
    }

    /// A fixed clear semi-diameter in mm.
    #[must_use]
    fn semi_diameter(&self, semi_diameter_mm: f64) -> Self {
        row_from(self.inner.clone().semi_diameter(semi_diameter_mm))
    }

    /// Makes this row the image surface, which may be curved.
    /// `System.with_image_plane` adds a flat one.
    #[must_use]
    fn image(&self) -> Self {
        row_from(self.inner.clone().image())
    }

    /// Marks the row for the clear-aperture solve.
    #[must_use]
    fn solve_semi_diameter(&self) -> Self {
        row_from(self.inner.clone().solve_semi_diameter())
    }

    /// The conic constant.
    #[must_use]
    fn conic(&self, conic_constant: f64) -> Self {
        row_from(self.inner.clone().conic(conic_constant))
    }

    /// The even-asphere coefficients, r² first.
    #[must_use]
    fn asphere(&self, coefficients: Vec<f64>) -> Self {
        row_from(self.inner.clone().even_asphere(coefficients))
    }

    /// A tilt of the row's frame, in degrees.
    #[must_use]
    fn tilt_deg(&self, x_deg: f64, y_deg: f64, z_deg: f64) -> Self {
        row_from(self.inner.clone().tilt_deg(vec3((x_deg, y_deg, z_deg))))
    }

    /// A decenter of the row's vertex, in mm.
    #[must_use]
    fn decenter_mm(&self, x_mm: f64, y_mm: f64, z_mm: f64) -> Self {
        row_from(self.inner.clone().decenter_mm(vec3((x_mm, y_mm, z_mm))))
    }

    /// The grating on a row that already has one, replaced.
    #[must_use]
    fn with_grating(&self, period_mm: f64, order: i32) -> Self {
        row_from(self.inner.clone().grating(Grating::new(period_mm, order)))
    }

    /// The vertex radius in mm.
    #[getter]
    fn radius_mm(&self) -> f64 {
        self.inner.radius_mm
    }

    /// The gap to the next row in mm.
    #[getter]
    fn thickness_mm(&self) -> f64 {
        self.inner.thickness_mm
    }

    fn __repr__(&self) -> String {
        format!(
            "<Row r={} t={}{}{}>",
            self.inner.radius_mm,
            self.inner.thickness_mm,
            if self.inner.mirror { " mirror" } else { "" },
            if self.inner.grating.is_some() { " grating" } else { "" }
        )
    }
}

/// Builds a [`System`] from rows.
#[pyclass(module = "taffeta", name = "SystemBuilder")]
#[derive(Clone, Default)]
pub struct Builder {
    /// The engine's builder.
    inner: SeqBuilder,
}

#[pymethods]
impl Builder {
    #[new]
    fn new() -> Self {
        Self {
            inner: SeqBuilder::new(),
        }
    }

    /// Appends a row.
    #[must_use]
    fn row(&self, row: &Row) -> Self {
        Self {
            inner: self.inner.clone().row(row.inner.clone()),
        }
    }

    /// The medium in front of the first surface, as an index.
    #[must_use]
    fn with_object_index(&self, index: f64) -> Self {
        Self {
            inner: self.inner.clone().with_object_index(index),
        }
    }

    /// The index of the aperture stop among the rows.
    #[must_use]
    fn with_stop(&self, index: usize) -> Self {
        Self {
            inner: self.inner.clone().with_stop(index),
        }
    }

    /// Resolves the rows against a catalogue.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for a glass the catalogue lacks, a
    /// row the model cannot place, or an empty prescription.
    fn build(&self, catalogue: &Library) -> PyResult<System> {
        Ok(System {
            inner: self.inner.build(catalogue.inner()).map_err(error::seq)?,
        })
    }
}

/// A sequential prescription: surfaces in propagation order plus the object.
#[pyclass(module = "taffeta", name = "System")]
#[derive(Clone)]
pub struct System {
    /// The engine's system.
    inner: SequentialSystem,
}

impl System {
    /// The engine's system.
    pub fn inner(&self) -> &SequentialSystem {
        &self.inner
    }

    /// Wraps a system another builder produced.
    pub fn wrap(inner: SequentialSystem) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl System {
    /// The same system with a plane image surface added, at `distance_mm` after
    /// the last surface.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] when the distance is not usable.
    #[pyo3(signature = (distance_mm, semi_diameter_mm = None))]
    fn with_image_plane(&self, distance_mm: f64, semi_diameter_mm: Option<f64>) -> PyResult<Self> {
        let mut copy = self.inner.clone();
        copy = copy
            .with_image_plane(distance_mm, semi_diameter_mm)
            .map_err(error::seq)?;
        Ok(Self { inner: copy })
    }

    /// Marks every row's aperture for the footprint solve.
    fn with_solved_apertures(&self) -> Self {
        Self {
            inner: self.inner.clone().with_solved_apertures(),
        }
    }

    /// The same system with media that absorb along the path.
    ///
    /// Every trace and analysis of it then includes the loss inside the glass,
    /// from `Material.bulk_extinction`. Off by default.
    fn with_bulk_absorption(&self) -> Self {
        Self {
            inner: self.inner.clone().with_bulk_absorption(),
        }
    }

    /// Whether the media absorb along the path.
    #[getter]
    fn bulk_absorption(&self) -> bool {
        self.inner.bulk_absorption
    }

    /// The same system with every numeric clear aperture removed, so nothing
    /// vignettes. It is what a model with no declared semi-diameters amounts to
    /// (Optiland's, for one).
    fn without_clear_apertures(&self) -> Self {
        let mut copy = self.inner.clone();
        for surface in &mut copy.surfaces {
            surface.surface.aperture = None;
        }
        Self { inner: copy }
    }

    /// The absolute configuration: frames, indices and directions resolved.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for a prescription that cannot be
    /// placed or traced, naming the row.
    fn resolve(&self) -> PyResult<Resolved> {
        Ok(Resolved {
            inner: Arc::new(self.inner.resolve().map_err(error::seq)?),
        })
    }

    /// The same system with `index` as its aperture stop.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for an index outside the stack.
    fn with_stop(&self, index: usize) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().with_stop(index).map_err(error::seq)?,
        })
    }

    /// The clear semi-diameters in mm, `None` where a row has none.
    fn semi_diameters_mm(&self) -> Vec<Option<f64>> {
        self.inner.semi_diameters_mm()
    }

    /// The index of the aperture stop, if the system declares one.
    #[getter]
    fn stop_index(&self) -> Option<usize> {
        self.inner.stop_index()
    }

    /// The index of the image surface, if the system has one.
    #[getter]
    fn image_index(&self) -> Option<usize> {
        self.inner.image_index()
    }

    /// The number of surfaces, the image and any dummy included.
    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __repr__(&self) -> String {
        format!("<System {} surfaces>", self.inner.len())
    }
}

/// A resolved system: absolute frames, indices and directions.
#[pyclass(module = "taffeta", name = "ResolvedSystem")]
#[derive(Clone)]
pub struct Resolved {
    /// The engine's resolved system.
    inner: Arc<ResolvedSystem>,
}

impl Resolved {
    /// The engine's system, for the gain.
    pub(crate) fn engine(&self) -> &Arc<ResolvedSystem> {
        &self.inner
    }
}

#[pymethods]
impl Resolved {
    /// The first-order model at a vacuum wavelength in nm.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for an empty system or an undefined
    /// index.
    fn paraxial(&self, wavelength_nm: f64) -> PyResult<Paraxial> {
        Ok(Paraxial {
            inner: Arc::new(SeqParaxial::new(&self.inner, wavelength_nm).map_err(error::seq)?),
        })
    }

    /// A launcher at a vacuum wavelength in nm.
    #[must_use]
    fn launcher(&self, wavelength_nm: f64) -> Launcher {
        Launcher {
            system: Arc::clone(&self.inner),
            wavelength_nm,
            mode: AimingMode::Paraxial,
            pupil_radius_mm: None,
        }
    }

    /// The true area in mm² of a surface inside every cell of `grid`, as a
    /// `(ny, nx)` array. `surface` is an index; the default is the image.
    ///
    /// The grid is in the surface's own `(x, y)`, projected along its axis. On a
    /// curved surface a cell covers more than `grid.cell_area()`, so divide a power
    /// map by these areas to get the irradiance of the surface itself. A cell past
    /// the edge of the surface counts only the part on it.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for a system without that surface, or a
    /// surface without a normal everywhere.
    #[pyo3(signature = (grid, surface = None))]
    fn surface_cell_areas_mm2(
        &self,
        py: Python<'_>,
        grid: &MapGrid,
        surface: Option<usize>,
    ) -> PyResult<Py<PyArray2<f64>>> {
        let surface = surface.map_or(IrradianceSurface::Image, IrradianceSurface::Index);
        let areas = surface_cell_areas_mm2(&self.inner, surface, &grid.inner).map_err(error::seq)?;
        array2_flat(py, areas, grid.inner.ny, grid.inner.nx, "a cell map")
    }

    /// The number of surfaces.
    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __repr__(&self) -> String {
        format!("<ResolvedSystem {} surfaces>", self.inner.len())
    }
}

/// The first-order description of a system at one wavelength.
#[pyclass(module = "taffeta", name = "Paraxial")]
pub struct Paraxial {
    /// The engine's paraxial model.
    inner: Arc<SeqParaxial>,
}

#[pymethods]
impl Paraxial {
    /// The effective focal length in mm, or `None` for an afocal system.
    #[getter]
    fn efl_mm(&self) -> Option<f64> {
        self.inner.efl()
    }

    /// The back focal length in mm, from the last optical row's vertex.
    #[getter]
    fn bfl_mm(&self) -> Option<f64> {
        self.inner.bfl()
    }

    /// The paraxial f-number.
    #[getter]
    fn f_number(&self) -> Option<f64> {
        self.inner.properties().f_number
    }

    /// The working f-number.
    #[getter]
    fn working_f_number(&self) -> Option<f64> {
        self.inner.properties().working_f_number
    }

    /// The transverse magnification.
    #[getter]
    fn magnification(&self) -> Option<f64> {
        self.inner.properties().magnification
    }

    /// The entrance pupil's diameter in mm.
    #[getter]
    fn entrance_pupil_mm(&self) -> Option<f64> {
        self.inner.properties().entrance_pupil.map(|pupil| pupil.diameter_mm)
    }

    /// The entrance pupil's position in mm: positive toward the object.
    #[getter]
    fn entrance_pupil_position_mm(&self) -> Option<f64> {
        self.inner.properties().entrance_pupil.map(|pupil| pupil.position_mm)
    }

    /// The exit pupil's diameter in mm.
    #[getter]
    fn exit_pupil_mm(&self) -> Option<f64> {
        self.inner.properties().exit_pupil.map(|pupil| pupil.diameter_mm)
    }

    /// The exit pupil's position in mm: positive toward the image.
    #[getter]
    fn exit_pupil_position_mm(&self) -> Option<f64> {
        self.inner.properties().exit_pupil.map(|pupil| pupil.position_mm)
    }

    fn __repr__(&self) -> String {
        format!("<Paraxial efl={:?} mm bfl={:?} mm>", self.inner.efl(), self.inner.bfl())
    }
}

/// A field point: an angle in degrees or an object height in mm.
#[pyclass(module = "taffeta", name = "Field", frozen)]
#[derive(Clone)]
pub struct Field {
    /// The engine's field.
    inner: SeqField,
}

#[pymethods]
impl Field {
    /// The axial field.
    #[staticmethod]
    fn on_axis() -> Self {
        Self {
            inner: SeqField::on_axis(),
        }
    }

    /// A field at `x_deg` and `y_deg`.
    #[staticmethod]
    fn angle(x_deg: f64, y_deg: f64) -> Self {
        Self {
            inner: SeqField::angle(x_deg, y_deg),
        }
    }

    /// A field in the meridional plane at `y_deg`.
    #[staticmethod]
    fn angle_y(y_deg: f64) -> Self {
        Self {
            inner: SeqField::angle_y(y_deg),
        }
    }

    /// A field at an object height of `(x_mm, y_mm)`.
    #[staticmethod]
    fn height(x_mm: f64, y_mm: f64) -> Self {
        Self {
            inner: SeqField::height(x_mm, y_mm),
        }
    }

    fn __repr__(&self) -> String {
        format!("<Field {:?}>", self.inner)
    }
}

impl Field {
    /// The engine's field.
    pub fn inner(&self) -> SeqField {
        self.inner
    }
}

/// A pupil sampling pattern.
#[pyclass(module = "taffeta", name = "PupilPattern", frozen)]
#[derive(Clone)]
pub struct Pattern {
    /// The engine's pattern.
    inner: PupilPattern,
}

#[pymethods]
impl Pattern {
    /// `1 + 3·rings·(rings + 1)` points on concentric hexagons, the centre first.
    #[staticmethod]
    fn hexapolar(rings: usize) -> Self {
        Self {
            inner: PupilPattern::hexapolar(rings),
        }
    }

    /// A `nx × ny` rectangle in the unit pupil disc.
    #[staticmethod]
    fn rectangular(nx: usize, ny: usize) -> Self {
        Self {
            inner: PupilPattern::rectangular(nx, ny),
        }
    }

    /// `points` samples along both axes.
    #[staticmethod]
    fn cross(points: usize) -> Self {
        Self {
            inner: PupilPattern::cross(points),
        }
    }

    /// `points` Owen-scrambled Sobol samples uniformly over the pupil disc.
    ///
    /// It is the pattern a sampled analysis wants: the same generator the
    /// stochastic sources draw from, mapped through the concentric disc, so a
    /// power-of-two count covers the pupil evenly and `SampledMtf` and a spot
    /// diagram can share a draw. `seed` picks the scramble, and a fixed seed
    /// reproduces the samples exactly.
    #[staticmethod]
    fn sobol(points: usize, seed: u64) -> Self {
        Self {
            inner: PupilPattern::Sobol { points, seed },
        }
    }

    /// How many rays the pattern asks for.
    fn __len__(&self) -> usize {
        self.inner.count()
    }
}

impl Pattern {
    /// The engine's pattern.
    pub(crate) fn inner(&self) -> PupilPattern {
        self.inner
    }
}

/// The aiming mode a name stands for.
///
/// # Errors
/// [`CoreError`][crate::error::CoreError] for any other string.
pub(crate) fn aiming_mode(mode: &str) -> PyResult<AimingMode> {
    match mode {
        "paraxial" => Ok(AimingMode::Paraxial),
        "real" => Ok(AimingMode::RealIterative),
        other => Err(error::argument(format!(
            "aiming mode must be \"paraxial\" or \"real\", got {other:?}"
        ))),
    }
}

/// The name [`aiming_mode`] reads.
pub(crate) fn aiming_name(mode: AimingMode) -> &'static str {
    match mode {
        AimingMode::Paraxial => "paraxial",
        AimingMode::RealIterative => "real",
    }
}

/// A launcher: the pupil coordinate to ray mapping for one system and wavelength.
#[pyclass(module = "taffeta", name = "Launcher")]
#[derive(Clone)]
pub struct Launcher {
    /// The system to launch into.
    system: Arc<ResolvedSystem>,
    /// The vacuum wavelength in nm.
    wavelength_nm: f64,
    /// How a pupil coordinate becomes a ray.
    mode: AimingMode,
    /// The pupil radius the launch fills, overriding the stop's.
    pupil_radius_mm: Option<f64>,
}

impl Launcher {
    /// The engine's launcher, built on demand so nothing borrows out of a
    /// `pyclass`.
    fn engine(&self) -> PyResult<SeqLauncher<'_>> {
        engine_of(&self.system, self.wavelength_nm, self.mode, self.pupil_radius_mm)
    }

    /// The four things the engine's launcher is built from, owned.
    ///
    /// An analysis frees the GIL before it traces, so it cannot hold a borrow of
    /// a `pyclass`: it takes these instead and rebuilds the launcher inside the
    /// released region.
    pub(crate) fn parts(&self) -> (Arc<ResolvedSystem>, f64, AimingMode, Option<f64>) {
        (
            Arc::clone(&self.system),
            self.wavelength_nm,
            self.mode,
            self.pupil_radius_mm,
        )
    }
}

/// The engine's launcher for a resolved system and its aiming.
///
/// # Errors
/// [`SeqError`][crate::error::SeqError] when the system cannot launch at that
/// wavelength.
pub(crate) fn engine_of<'a>(
    system: &'a ResolvedSystem,
    wavelength_nm: f64,
    mode: AimingMode,
    pupil_radius_mm: Option<f64>,
) -> PyResult<SeqLauncher<'a>> {
    let mut launcher = SeqLauncher::new(system, wavelength_nm).map_err(error::seq)?;
    launcher = launcher.with_mode(mode);
    if let Some(radius) = pupil_radius_mm {
        launcher = launcher.with_pupil_radius(radius);
    }
    Ok(launcher)
}

#[pymethods]
impl Launcher {
    #[new]
    fn new(system: &Resolved, wavelength_nm: f64) -> Self {
        Self {
            system: Arc::clone(&system.inner),
            wavelength_nm,
            mode: AimingMode::Paraxial,
            pupil_radius_mm: None,
        }
    }

    /// The pupil radius the launch fills, in mm.
    #[must_use]
    fn with_pupil_radius(&self, radius_mm: f64) -> Self {
        Self {
            pupil_radius_mm: Some(radius_mm),
            ..self.clone()
        }
    }

    /// `"paraxial"` (aim at the paraxial entrance pupil) or `"real"` (solve for
    /// the real stop).
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for any other string.
    fn with_mode(&self, mode: &str) -> PyResult<Self> {
        Ok(Self {
            mode: aiming_mode(mode)?,
            ..self.clone()
        })
    }

    /// The wavelength in nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.wavelength_nm
    }

    /// The pupil radius the launcher fills, in mm.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] when the stop defines none.
    fn pupil_radius_mm(&self) -> PyResult<f64> {
        self.engine()?.pupil_radius().map_err(error::seq)
    }
}

/// A spot diagram: the image points of one pupil pattern at one field.
#[pyclass(module = "taffeta", name = "SpotDiagram")]
pub struct Spot {
    /// The engine's diagram.
    inner: SeqSpot,
}

impl Spot {
    /// The engine's diagram, so an MTF can be computed from it.
    pub(crate) fn engine(&self) -> &SeqSpot {
        &self.inner
    }
}

#[pymethods]
impl Spot {
    /// Traces `pattern` at `field`.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] from the launch or the trace.
    #[staticmethod]
    fn compute(py: Python<'_>, launcher: &Launcher, field: &Field, pattern: &Pattern) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, pattern) = (field.inner, pattern.inner);
        let inner = py.detach(move || -> PyResult<SeqSpot> {
            let engine = engine_of(&system, wavelength_nm, mode, radius)?;
            SeqSpot::compute_with(&engine, field, pattern).map_err(error::seq)
        })?;
        Ok(Self { inner })
    }

    /// The RMS radius about the centroid, in mm.
    #[getter]
    fn rms_radius_mm(&self) -> f64 {
        self.inner.rms_radius_mm
    }

    /// The radius of the circle that holds every point, in mm.
    #[getter]
    fn geometric_radius_mm(&self) -> f64 {
        self.inner.geometric_radius_mm
    }

    /// The centroid `(x, y)` in mm; on a curved image, in the plane of its vertex.
    #[getter]
    fn centroid(&self) -> (f64, f64) {
        (self.inner.centroid.x, self.inner.centroid.y)
    }

    /// The chief ray's image point `(x, y)` in mm, if it reached the image.
    #[getter]
    fn chief(&self) -> Option<(f64, f64)> {
        self.inner.chief.map(|point| (point.x, point.y))
    }

    /// Rays that reached the image.
    #[getter]
    fn used(&self) -> usize {
        self.inner.used()
    }

    /// Rays the system stopped.
    #[getter]
    fn blocked(&self) -> usize {
        self.inner.blocked()
    }

    /// The image `x` of every ray that reached the image, mm.
    #[getter]
    fn x(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(
            py,
            self.inner
                .points
                .iter()
                .filter_map(|point| point.point)
                .map(|point| point.x)
                .collect(),
        )
    }

    /// The image `y` of every ray that reached the image, mm.
    #[getter]
    fn y(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(
            py,
            self.inner
                .points
                .iter()
                .filter_map(|point| point.point)
                .map(|point| point.y)
                .collect(),
        )
    }

    /// The normalised pupil `x` of every ray, in pupil order.
    #[getter]
    fn pupil_x(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.points.iter().map(|point| point.pupil.px).collect())
    }

    /// The normalised pupil `y` of every ray, in pupil order.
    #[getter]
    fn pupil_y(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.points.iter().map(|point| point.pupil.py).collect())
    }

    fn __repr__(&self) -> String {
        format!(
            "<SpotDiagram rms={:.9} mm, {}/{} rays>",
            self.inner.rms_radius_mm,
            self.inner.used(),
            self.inner.points.len()
        )
    }
}

/// A spot measured on a curved image instead of in projection.
///
/// A `SpotDiagram` projects the hits along the image's axis on the plane of its
/// vertex. This one measures them in space, and in the plane that touches the image
/// at the chief ray's hit.
#[pyclass(module = "taffeta", name = "SurfaceSpot", frozen)]
pub struct SurfaceSpot {
    /// The engine's spot.
    inner: SeqSurfaceSpot,
}

#[pymethods]
impl SurfaceSpot {
    /// Traces `pattern` at `field`.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] from the launch or the trace, without an
    /// image, or for an image without a normal everywhere.
    #[staticmethod]
    fn compute(py: Python<'_>, launcher: &Launcher, field: &Field, pattern: &Pattern) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, pattern) = (field.inner, pattern.inner);
        let inner = py.detach(move || -> PyResult<SeqSurfaceSpot> {
            let engine = engine_of(&system, wavelength_nm, mode, radius)?;
            SeqSurfaceSpot::compute_with(&engine, field, pattern).map_err(error::seq)
        })?;
        Ok(Self { inner })
    }

    /// The RMS distance in space from the centroid, in mm.
    #[getter]
    fn rms_radius_mm(&self) -> f64 {
        self.inner.rms_radius_mm
    }

    /// The largest distance in space from the centroid, in mm.
    #[getter]
    fn geometric_radius_mm(&self) -> f64 {
        self.inner.geometric_radius_mm
    }

    /// The centroid `(x, y, z)` in the image's own frame, in mm.
    #[getter]
    fn centroid(&self) -> (f64, f64, f64) {
        (self.inner.centroid.x, self.inner.centroid.y, self.inner.centroid.z)
    }

    /// Where the tangent plane touches the image, `(x, y, z)` in mm.
    #[getter]
    fn contact(&self) -> (f64, f64, f64) {
        let point = self.inner.plane.point;
        (point.x, point.y, point.z)
    }

    /// The angle in degrees between the tangent plane and the vertex plane.
    #[getter]
    fn slope_deg(&self) -> f64 {
        self.inner.plane.slope_deg()
    }

    /// The spot in the tangent plane, in mm from the contact point.
    #[getter]
    fn diagram(&self) -> Spot {
        Spot {
            inner: self.inner.diagram.clone(),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "<SurfaceSpot rms={:.9} mm, slope {:.3}°>",
            self.inner.rms_radius_mm,
            self.inner.plane.slope_deg()
        )
    }
}

/// The optical path difference over a pupil pattern: the wavefront.
#[pyclass(module = "taffeta", name = "Wavefront")]
pub struct Wavefront {
    /// The engine's wavefront.
    inner: SeqWavefront,
}

#[pymethods]
impl Wavefront {
    /// Measures the wavefront of `field` over `pattern`.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] when the system declares no stop, the
    /// chief ray is blocked, or a trace fails.
    #[staticmethod]
    fn compute(py: Python<'_>, launcher: &Launcher, field: &Field, pattern: &Pattern) -> PyResult<Self> {
        let (system, wavelength_nm, mode, radius) = launcher.parts();
        let (field, pattern) = (field.inner, pattern.inner);
        let inner = py.detach(move || -> PyResult<SeqWavefront> {
            let engine = engine_of(&system, wavelength_nm, mode, radius)?;
            SeqWavefront::compute_with(&engine, field, pattern).map_err(error::seq)
        })?;
        Ok(Self { inner })
    }

    /// The RMS wavefront error in waves.
    #[getter]
    fn rms_waves(&self) -> Option<f64> {
        self.inner.rms_waves
    }

    /// The peak-to-valley wavefront error in waves.
    #[getter]
    fn peak_to_valley_waves(&self) -> Option<f64> {
        self.inner.peak_to_valley_waves
    }

    /// The reference sphere's radius in mm.
    #[getter]
    fn reference_radius_mm(&self) -> f64 {
        self.inner.reference_radius_mm
    }

    /// The OPD of every sample that was not blocked, in waves.
    #[getter]
    fn opd_waves(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.values_waves())
    }

    /// The normalised pupil `x` of every unblocked sample.
    #[getter]
    fn pupil_x(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(
            py,
            self.inner
                .samples
                .iter()
                .filter(|s| s.opd_waves.is_some())
                .map(|s| s.pupil.px)
                .collect(),
        )
    }

    /// The normalised pupil `y` of every unblocked sample.
    #[getter]
    fn pupil_y(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(
            py,
            self.inner
                .samples
                .iter()
                .filter(|s| s.opd_waves.is_some())
                .map(|s| s.pupil.py)
                .collect(),
        )
    }

    fn __repr__(&self) -> String {
        format!("<Wavefront rms={:?} waves>", self.inner.rms_waves)
    }
}

/// The third- and fifth-order aberration sums, per surface and in total.
#[pyclass(module = "taffeta", name = "SeidelSums")]
pub struct Seidel {
    /// The engine's sums.
    inner: SeqSeidel,
}

#[pymethods]
impl Seidel {
    /// The sums at `field_angle_deg` and `wavelength_nm`, with the default
    /// options: the pupil from the stop and the F and C lines for the chromatic
    /// pair.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] when the entrance pupil is undefined
    /// or the paraxial model is degenerate.
    #[staticmethod]
    fn compute(py: Python<'_>, system: &Resolved, field_angle_deg: f64, wavelength_nm: f64) -> PyResult<Self> {
        let resolved = Arc::clone(&system.inner);
        let inner =
            py.detach(move || SeqSeidel::compute(&resolved, field_angle_deg, wavelength_nm).map_err(error::seq))?;
        Ok(Self { inner })
    }

    /// The same sums with an explicit pupil semi-diameter in mm.
    ///
    /// # Errors
    /// See [`Seidel::compute`].
    #[staticmethod]
    fn compute_with_pupil(
        py: Python<'_>,
        system: &Resolved,
        field_angle_deg: f64,
        wavelength_nm: f64,
        pupil_radius_mm: f64,
    ) -> PyResult<Self> {
        let resolved = Arc::clone(&system.inner);
        let inner = py.detach(move || {
            SeqSeidel::compute_with_pupil(&resolved, field_angle_deg, wavelength_nm, pupil_radius_mm)
                .map_err(error::seq)
        })?;
        Ok(Self { inner })
    }

    /// Spherical aberration.
    #[getter]
    fn si(&self) -> f64 {
        self.inner.total.si
    }

    /// Coma.
    #[getter]
    fn sii(&self) -> f64 {
        self.inner.total.sii
    }

    /// Astigmatism.
    #[getter]
    fn siii(&self) -> f64 {
        self.inner.total.siii
    }

    /// Petzval field curvature.
    #[getter]
    fn siv(&self) -> f64 {
        self.inner.total.siv
    }

    /// Distortion.
    #[getter]
    fn sv(&self) -> f64 {
        self.inner.total.sv
    }

    /// Axial colour.
    #[getter]
    fn ci(&self) -> f64 {
        self.inner.total.ci
    }

    /// Lateral colour.
    #[getter]
    fn cii(&self) -> f64 {
        self.inner.total.cii
    }

    /// The Petzval sum.
    #[getter]
    fn petzval_sum(&self) -> f64 {
        self.inner.petzval_sum
    }

    /// The optical invariant.
    #[getter]
    fn invariant(&self) -> f64 {
        self.inner.invariant
    }

    /// The wavelength in nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm
    }

    /// The field angle in degrees.
    #[getter]
    fn field_angle_deg(&self) -> f64 {
        self.inner.field_angle_deg
    }

    /// The pupil semi-diameter in mm.
    #[getter]
    fn pupil_radius_mm(&self) -> f64 {
        self.inner.pupil_radius_mm
    }

    /// The per-surface sums, as `(si, sii, siii, siv, sv, ci, cii)` rows.
    fn surfaces(&self, py: Python<'_>) -> PyResult<Py<numpy::PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .surfaces
            .iter()
            .map(|sum| vec![sum.si, sum.sii, sum.siii, sum.siv, sum.sv, sum.ci, sum.cii])
            .collect();
        crate::convert::array2(py, &rows, 7)
    }

    /// The five wavefront coefficients `(W040, W131, W222, W220, W311)`.
    fn wavefront_coefficients(&self) -> [f64; 5] {
        self.inner.wavefront_coefficients()
    }

    fn __repr__(&self) -> String {
        format!(
            "<SeidelSums si={:.6} sii={:.6} siii={:.6}>",
            self.inner.total.si, self.inner.total.sii, self.inner.total.siii
        )
    }
}

/// A Zernike fit of a wavefront.
#[pyclass(module = "taffeta", name = "ZernikeFit")]
pub struct Zernike {
    /// The engine's fit.
    inner: SeqZernike,
}

/// The engine's ordering enum for a name.
fn ordering(name: &str) -> PyResult<SeqOrdering> {
    match name {
        "fringe" => Ok(SeqOrdering::Fringe),
        "noll" => Ok(SeqOrdering::Noll),
        other => Err(error::argument(format!(
            "Zernike ordering must be \"fringe\" or \"noll\", got {other:?}"
        ))),
    }
}

#[pymethods]
impl Zernike {
    /// Fits the first `terms` terms of the named ordering to a wavefront.
    ///
    /// # Errors
    /// [`SeqError`][crate::error::SeqError] for fewer usable samples than terms,
    /// or a pupil sampling that does not span the disc.
    #[staticmethod]
    fn compute(py: Python<'_>, wavefront: &Wavefront, ordering_name: &str, terms: usize) -> PyResult<Self> {
        let samples = wavefront.inner.clone();
        let ordering = ordering(ordering_name)?;
        let inner = py.detach(move || SeqZernike::compute(&samples, ordering, terms).map_err(error::seq))?;
        Ok(Self { inner })
    }

    /// The fitted coefficients, term 1 first.
    #[getter]
    fn coefficients(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.coefficients.clone())
    }

    /// The RMS of the samples the fit was made from, in waves.
    #[getter]
    fn rms_waves(&self) -> f64 {
        self.inner.rms_waves
    }

    /// The RMS the fit does not explain, in waves.
    #[getter]
    fn residual_rms_waves(&self) -> f64 {
        self.inner.residual_rms_waves
    }

    /// The peak-to-valley of the samples, in waves.
    #[getter]
    fn peak_to_valley_waves(&self) -> f64 {
        self.inner.peak_to_valley_waves
    }

    /// The number of samples fitted.
    #[getter]
    fn samples(&self) -> usize {
        self.inner.samples
    }

    /// One term's `(n, m)` and value.
    fn term(&self, index: usize) -> PyResult<(u32, i32, f64)> {
        let term = self
            .inner
            .basis
            .terms()
            .get(index)
            .ok_or_else(|| error::argument(format!("term {index} is outside the fit")))?;
        Ok((term.n, term.m, self.inner.coefficient(index)))
    }

    /// The one-line summary the Rust type prints.
    fn summary(&self) -> String {
        self.inner.summary()
    }

    fn __repr__(&self) -> String {
        format!(
            "<ZernikeFit {} terms, rms {:.6} waves>",
            self.inner.len(),
            self.inner.rms_waves
        )
    }
}

/// What a batch of rays became, column by column.
///
/// The results are kept whole and the columns are built when they are asked for:
/// a caller that reads only the image points does not pay for the OPL, and the
/// trace call itself is the engine's own work.
#[pyclass(module = "taffeta", name = "TraceBatch")]
pub struct Batch {
    /// The system the rays were traced through, for the image plane's frame.
    system: Arc<ResolvedSystem>,
    /// The engine's results, in input order.
    results: Vec<taffeta::seq::TraceResult>,
}

impl Batch {
    /// Results of rays traced through `system`.
    pub(crate) fn new(system: &Arc<ResolvedSystem>, results: Vec<taffeta::seq::TraceResult>) -> Self {
        Self {
            system: Arc::clone(system),
            results,
        }
    }

    /// The image point of one result, if the light arrived.
    fn image(&self, result: &taffeta::seq::TraceResult) -> Option<(f64, f64)> {
        if result.blocked.is_some() {
            return None;
        }
        result
            .record_at_image(&self.system)
            .map(|record| (record.local.x, record.local.y))
    }
}

#[pymethods]
impl Batch {
    /// Whether each ray reached the image.
    #[getter]
    fn reach_image(&self, py: Python<'_>) -> Py<numpy::PyArray1<bool>> {
        crate::convert::array1_bool(py, self.results.iter().map(|r| self.image(r).is_some()).collect())
    }

    /// Each ray's image `x` in mm, `NaN` where it did not arrive.
    #[getter]
    fn image_x(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(
            py,
            self.results
                .iter()
                .map(|r| self.image(r).map_or(f64::NAN, |p| p.0))
                .collect(),
        )
    }

    /// Each ray's image `y` in mm, `NaN` where it did not arrive.
    #[getter]
    fn image_y(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(
            py,
            self.results
                .iter()
                .map(|r| self.image(r).map_or(f64::NAN, |p| p.1))
                .collect(),
        )
    }

    /// Each ray's optical path length in mm.
    #[getter]
    fn opl_mm(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|r| r.opl_mm).collect())
    }

    /// Each ray's geometric path length in mm.
    #[getter]
    fn path_mm(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|r| r.path_mm).collect())
    }

    /// Each ray's throughput.
    #[getter]
    fn throughput(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|r| r.throughput).collect())
    }

    /// The surface index that stopped each ray, `-1` when none did.
    #[getter]
    fn blocked_surface(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        crate::convert::array1_i64(
            py,
            self.results
                .iter()
                .map(|r| {
                    r.blocked
                        .map_or(-1, |reason| i64::try_from(reason.surface()).unwrap_or(-1))
                })
                .collect(),
        )
    }

    /// Why each ray was stopped, `""` when it was not.
    #[getter]
    fn blocked_reason(&self) -> Vec<String> {
        self.results
            .iter()
            .map(|r| r.blocked.map_or_else(String::new, |reason| reason.name().to_string()))
            .collect()
    }

    /// Total internal reflections per ray.
    #[getter]
    fn tir(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        crate::convert::array1_i64(
            py,
            self.results
                .iter()
                .map(|r| i64::try_from(r.total_internal_reflections).unwrap_or(i64::MAX))
                .collect(),
        )
    }

    fn __len__(&self) -> usize {
        self.results.len()
    }
}

/// Traces a batch of rays through a resolved system.
///
/// `origins` and `directions` are `(n, 3)` float64 arrays; the GIL is released
/// for the whole batch.
///
/// # Errors
/// [`SeqError`][crate::error::SeqError] from the trace.
#[pyfunction]
#[pyo3(signature = (system, origins, directions, wavelength_nm, energy = 1.0))]
fn trace(
    py: Python<'_>,
    system: &Resolved,
    origins: PyReadonlyArray2<'_, f64>,
    directions: PyReadonlyArray2<'_, f64>,
    wavelength_nm: f64,
    energy: f64,
) -> PyResult<Batch> {
    let rays = crate::convert::rays(
        borrowed_rows(&origins, 3, "origins")?,
        borrowed_rows(&directions, 3, "directions")?,
        wavelength_nm,
        energy,
    )?;
    let traced = Arc::clone(&system.inner);
    let tried = py.detach(move || {
        let mut tried = Vec::with_capacity(rays.len());
        for ray in &rays {
            tried.push(taffeta::seq::trace::trace(&traced, ray));
        }
        tried
    });
    let mut results = Vec::with_capacity(tried.len());
    for result in tried {
        results.push(result.map_err(error::seq)?);
    }
    Ok(Batch {
        system: Arc::clone(&system.inner),
        results,
    })
}

/// The polarized readout of one traced ray.
#[pyclass(module = "taffeta", name = "PolarizedBatch")]
pub struct Polarized {
    /// Whether the ray reached the image.
    reach_image: Vec<bool>,
    /// The transmitted power.
    power: Vec<f64>,
    /// The scalar trace's power for the same ray, for comparison.
    scalar_power: Vec<f64>,
    /// The transmission, `power / power_in`.
    transmission: Vec<f64>,
    /// The diattenuation, `NaN` where undefined.
    diattenuation: Vec<f64>,
    /// The retardance in waves (or radians, per the engine's convention).
    retardance: Vec<f64>,
    /// The signed retardance, `NaN` where undefined.
    signed_retardance: Vec<f64>,
}

#[pymethods]
impl Polarized {
    /// Whether each ray reached the image.
    #[getter]
    fn reach_image(&self, py: Python<'_>) -> Py<numpy::PyArray1<bool>> {
        crate::convert::array1_bool(py, self.reach_image.clone())
    }

    /// Each ray's transmitted power.
    #[getter]
    fn power(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.power.clone())
    }

    /// The scalar trace's power for the same ray.
    #[getter]
    fn scalar_power(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.scalar_power.clone())
    }

    /// Each ray's transmission.
    #[getter]
    fn transmission(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.transmission.clone())
    }

    /// Each ray's diattenuation, `NaN` where the engine reports none.
    #[getter]
    fn diattenuation(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.diattenuation.clone())
    }

    /// Each ray's retardance, `NaN` where the engine reports none.
    #[getter]
    fn retardance(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.retardance.clone())
    }

    /// Each ray's signed retardance, `NaN` where the engine reports none.
    #[getter]
    fn signed_retardance(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.signed_retardance.clone())
    }

    fn __len__(&self) -> usize {
        self.reach_image.len()
    }
}

/// Traces a batch of rays polarized, with an incident Jones vector.
///
/// `jones` is the incident `(s, p)` field amplitude; the default is linear in s.
///
/// # Errors
/// [`SeqError`][crate::error::SeqError] from the trace, or
/// [`CoreError`][crate::error::CoreError] for a Jones vector either component of
/// which is not finite.
#[pyfunction]
#[pyo3(signature = (system, origins, directions, wavelength_nm, jones = (1.0, 0.0)))]
fn trace_polarized(
    py: Python<'_>,
    system: &Resolved,
    origins: PyReadonlyArray2<'_, f64>,
    directions: PyReadonlyArray2<'_, f64>,
    wavelength_nm: f64,
    jones: (f64, f64),
) -> PyResult<Polarized> {
    let rays = crate::convert::rays(
        borrowed_rows(&origins, 3, "origins")?,
        borrowed_rows(&directions, 3, "directions")?,
        wavelength_nm,
        1.0,
    )?;
    let system = Arc::clone(&system.inner);
    let tracing = Arc::clone(&system);
    let jones = taffeta::core::polarization::JonesVector::from_sp(Index::new(jones.0, 0.0), Index::new(jones.1, 0.0));
    let traced = py.detach(move || {
        let mut traced = Vec::with_capacity(rays.len());
        for ray in &rays {
            traced.push(taffeta::seq::polarized::trace_polarized(&tracing, ray, &jones));
        }
        traced
    });

    let mut batch = Polarized {
        reach_image: Vec::new(),
        power: Vec::new(),
        scalar_power: Vec::new(),
        transmission: Vec::new(),
        diattenuation: Vec::new(),
        retardance: Vec::new(),
        signed_retardance: Vec::new(),
    };
    for result in traced {
        let result = result.map_err(error::seq)?;
        batch.reach_image.push(result.is_complete(&system));
        batch.power.push(result.power());
        batch.scalar_power.push(result.scalar_power());
        batch.transmission.push(result.transmission());
        batch.diattenuation.push(result.diattenuation().unwrap_or(f64::NAN));
        batch.retardance.push(result.retardance().unwrap_or(f64::NAN));
        batch
            .signed_retardance
            .push(result.signed_retardance().unwrap_or(f64::NAN));
    }
    Ok(batch)
}

/// Traces one ray through a launcher, as the analysis types do internally.
///
/// Returns `(x_mm, y_mm)` at the image, or `None` when the light did not arrive.
///
/// # Errors
/// [`SeqError`][crate::error::SeqError] from the aim or the trace.
#[pyfunction]
fn launch(
    py: Python<'_>,
    launcher: &Launcher,
    field: &Field,
    pupil_x: f64,
    pupil_y: f64,
) -> PyResult<Option<(f64, f64)>> {
    let (system, wavelength_nm, mode, radius) = launcher.parts();
    let field = field.inner;
    py.detach(move || -> PyResult<Option<(f64, f64)>> {
        let engine = engine_of(&system, wavelength_nm, mode, radius)?;
        let pupil = SeqPupil::new(pupil_x, pupil_y);
        let result = engine.trace(field, pupil).map_err(error::seq)?;
        if result.blocked.is_some() {
            return Ok(None);
        }
        Ok(result
            .record_at_image(engine.system())
            .map(|record| (record.local.x, record.local.y)))
    })
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Row>()?;
    m.add_class::<Builder>()?;
    m.add_class::<System>()?;
    m.add_class::<Resolved>()?;
    m.add_class::<Paraxial>()?;
    m.add_class::<Field>()?;
    m.add_class::<Pattern>()?;
    m.add_class::<Launcher>()?;
    m.add_class::<Spot>()?;
    m.add_class::<SurfaceSpot>()?;
    m.add_class::<Wavefront>()?;
    m.add_class::<Seidel>()?;
    m.add_class::<Zernike>()?;
    m.add_class::<Batch>()?;
    m.add_class::<Polarized>()?;
    m.add_function(wrap_pyfunction!(trace, m)?)?;
    m.add_function(wrap_pyfunction!(trace_polarized, m)?)?;
    m.add_function(wrap_pyfunction!(launch, m)?)?;
    Ok(())
}
