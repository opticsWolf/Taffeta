//! The waveguide engine: slabs, cascades, sources, the branching tracer and the
//! eyebox map.
//!
//! The builders are `taffeta-waveguide`'s own: `SlabBuilder` puts grating regions
//! on a plate, `CascadeBuilder` stacks partial mirrors between two faces, and both
//! size their edge walls from the same outline. `Tracer` walks whatever scene the
//! builder produced, and `Eyebox` bins what reached a detector.
//!
//! A scene is owned by the `Plate` or the `Cascade` that built it, so `Tracer`
//! takes the plate at trace time and `Eyebox.accumulate` takes it again — the same
//! borrow the Rust API makes, made explicitly.

use std::sync::Arc;

use numpy::{PyArray2, PyReadonlyArray2};
use pyo3::prelude::*;
use taffeta::core::coating::IdealCoating;
use taffeta::core::geometry::Conic;
use taffeta::core::interaction::Absorbing;
use taffeta::core::material::Constant;
use taffeta::core::{Aperture as CoreAperture, Frame, Surface, Vec3};
use taffeta::waveguide::eyebox::Eyebox as SeqEyebox;
use taffeta::waveguide::plate::{
    Cascade as SeqCascade, CascadeBuilder as SeqCascadeBuilder, Edge as SeqEdge, EdgeWalls,
    Face as SeqFace, MirrorSpec as SeqMirror, Plate as SeqPlate, SlabBuilder as SeqSlabBuilder,
};
use taffeta::waveguide::scene::{Scene, SceneSurface};
use taffeta::waveguide::source::{FieldGrid, PupilGrid, SourceGrid, SourceRay};
use taffeta::waveguide::trace::{TraceConfig, TraceMode, TraceResult, Tracer as SeqTracer};
use taffeta::waveguide::{GratingSpec as SeqGratingSpec, SubBin};

use crate::coatings::Coat;
use crate::convert::{array1, array1_i64, array2, borrowed_rows};
use crate::error;
use crate::materials::Material;

/// One of the two large faces of a plate.
#[pyclass(module = "taffeta", name = "Face", frozen)]
#[derive(Clone, Copy)]
pub struct Face {
    /// The engine's face.
    inner: SeqFace,
}

#[pymethods]
impl Face {
    /// The face at local `z = 0`.
    #[staticmethod]
    fn bottom() -> Self {
        Self { inner: SeqFace::Bottom }
    }

    /// The face at local `z = thickness`.
    #[staticmethod]
    fn top() -> Self {
        Self { inner: SeqFace::Top }
    }

    fn __repr__(&self) -> String {
        format!("<Face {:?}>", self.inner)
    }
}

impl Face {
    /// The engine's face.
    pub fn inner(&self) -> SeqFace {
        self.inner
    }
}

/// One of the four edge faces of a rectangular slab.
#[pyclass(module = "taffeta", name = "Edge", frozen)]
#[derive(Clone, Copy)]
pub struct Edge {
    /// The engine's edge.
    inner: SeqEdge,
}

#[pymethods]
impl Edge {
    /// Local `x = -half_width`.
    #[staticmethod]
    fn minus_x() -> Self {
        Self { inner: SeqEdge::MinusX }
    }

    /// Local `x = +half_width`.
    #[staticmethod]
    fn plus_x() -> Self {
        Self { inner: SeqEdge::PlusX }
    }

    /// Local `y = -half_height`.
    #[staticmethod]
    fn minus_y() -> Self {
        Self { inner: SeqEdge::MinusY }
    }

    /// Local `y = +half_height`.
    #[staticmethod]
    fn plus_y() -> Self {
        Self { inner: SeqEdge::PlusY }
    }

    /// The index of this edge in `Plate.walls`.
    #[getter]
    fn index(&self) -> usize {
        self.inner.index()
    }

    fn __repr__(&self) -> String {
        format!("<Edge {}>", self.inner.label())
    }
}

/// A clear aperture in a surface's local (x, y), mm.
#[pyclass(module = "taffeta", name = "Aperture", frozen)]
#[derive(Clone)]
pub struct Shaped {
    /// The engine's aperture.
    inner: CoreAperture,
}

#[pymethods]
impl Shaped {
    /// A rectangle `half_width × half_height` about the local origin.
    #[staticmethod]
    fn rectangular(half_width_mm: f64, half_height_mm: f64) -> Self {
        Self { inner: CoreAperture::rectangular(half_width_mm, half_height_mm) }
    }

    /// A disc of the given radius about the local origin.
    #[staticmethod]
    fn circular(radius_mm: f64) -> Self {
        Self { inner: CoreAperture::circular(radius_mm) }
    }

    /// The same shape, moved to `(x_mm, y_mm)`.
    #[must_use]
    fn decentered(&self, x_mm: f64, y_mm: f64) -> Self {
        Self { inner: self.inner.clone().decentered(x_mm, y_mm) }
    }

    fn __repr__(&self) -> String {
        format!("<Aperture {:?}>", self.inner)
    }
}

/// A grating patch on a face: a footprint, a period, a grating direction and the
/// orders it emits besides the guided order 0.
#[pyclass(module = "taffeta", name = "GratingSpec")]
#[derive(Clone)]
pub struct Grating {
    /// The engine's specification.
    inner: SeqGratingSpec,
}

#[pymethods]
impl Grating {
    /// A region of fixed efficiency per order, `[(order, efficiency), …]`.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a period that is not
    /// positive and finite, or an azimuth that is not finite.
    #[new]
    fn new(
        footprint: &Shaped,
        period_mm: f64,
        azimuth_rad: f64,
        orders: Vec<(i32, f64)>,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: SeqGratingSpec::with_table(
                footprint.inner.clone(),
                period_mm,
                azimuth_rad,
                orders,
            )
            .map_err(error::waveguide)?,
        })
    }

    /// The grating period in mm.
    #[getter]
    fn period_mm(&self) -> f64 {
        self.inner.period_mm
    }

    /// The grating vector's direction, radians from local `+x`.
    #[getter]
    fn azimuth_rad(&self) -> f64 {
        self.inner.azimuth_rad
    }

    /// The orders emitted besides the guided order 0.
    #[getter]
    fn orders(&self) -> Vec<i32> {
        self.inner.orders.clone()
    }
}

/// What the four edge walls of a plate do with the light that reaches them.
#[pyclass(module = "taffeta", name = "EdgeWalls", frozen)]
#[derive(Clone)]
pub struct Walls {
    /// The engine's rim.
    inner: EdgeWalls,
}

#[pymethods]
impl Walls {
    /// No walls at all: light leaving through the rim is measured as escaped.
    #[staticmethod]
    fn open() -> Self {
        Self { inner: EdgeWalls::open() }
    }

    /// Blackened walls: energy stops there and is booked as edge loss.
    #[staticmethod]
    fn absorbing() -> Self {
        Self { inner: EdgeWalls::absorbing() }
    }

    /// Polished walls: total internal reflection keeps the light guided.
    #[staticmethod]
    fn polished() -> Self {
        Self { inner: EdgeWalls::polished() }
    }
}

impl Walls {
    /// The engine's rim.
    pub fn inner(&self) -> EdgeWalls {
        self.inner.clone()
    }
}

/// A detector plane a plate's light can be binned on.
#[pyclass(module = "taffeta", name = "Detector", frozen)]
#[derive(Clone)]
pub struct Detector {
    /// The name the surface is labelled with.
    name: String,
    /// Distance along the plate's `z`, mm.
    z_mm: f64,
    /// Window half-width in mm.
    half_width_mm: f64,
    /// Window half-height in mm.
    half_height_mm: f64,
    /// Window centre along `x`, mm.
    center_x_mm: f64,
}

#[pymethods]
impl Detector {
    #[new]
    #[pyo3(signature = (name, z_mm, half_width_mm, half_height_mm, center_x_mm = 0.0))]
    fn new(
        name: &str,
        z_mm: f64,
        half_width_mm: f64,
        half_height_mm: f64,
        center_x_mm: f64,
    ) -> Self {
        Self {
            name: name.to_string(),
            z_mm,
            half_width_mm,
            half_height_mm,
            center_x_mm,
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "<Detector {:?} at z={} mm, {}×{} mm>",
            self.name,
            self.z_mm,
            2.0 * self.half_width_mm,
            2.0 * self.half_height_mm
        )
    }
}

impl Detector {
    /// The scene surface this detector is: a plane that absorbs, in air, marked
    /// as a detector and windowed to the rectangle asked for.
    fn surface(&self) -> PyResult<SceneSurface> {
        let frame = Frame::translation(Vec3::new(0.0, 0.0, self.z_mm)).map_err(error::core)?;
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(frame)
            .with_aperture(
                CoreAperture::rectangular(self.half_width_mm, self.half_height_mm)
                    .decentered(self.center_x_mm, 0.0),
            );
        let medium: Arc<dyn taffeta::core::Material> = Arc::new(Constant::real("air", 1.0));
        Ok(SceneSurface::new(surface, Arc::clone(&medium), medium)
            .detector()
            .named(self.name.clone()))
    }
}

/// The scene a plate or a cascade owns, so `Tracer` and `Eyebox` can reach it.
enum Owner {
    /// A grating plate.
    Plate(SeqPlate),
    /// A mirrored cascade.
    Cascade(SeqCascade),
}

impl Owner {
    /// The scene itself.
    fn scene(&self) -> &Scene {
        match self {
            Self::Plate(plate) => &plate.scene,
            Self::Cascade(cascade) => &cascade.scene,
        }
    }
}

/// A built grating plate with the ids of its faces.
#[pyclass(module = "taffeta", name = "Plate")]
pub struct Plate {
    /// The engine's plate.
    inner: Owner,
    /// Surface id of the bottom face.
    bottom: usize,
    /// Surface id of the top face.
    top: usize,
    /// Plate thickness in mm.
    thickness_mm: f64,
    /// Surface ids of the edge walls.
    walls: Vec<usize>,
}

#[pymethods]
impl Plate {
    /// Surface id of the bottom face.
    #[getter]
    fn bottom(&self) -> usize {
        self.bottom
    }

    /// Surface id of the top face.
    #[getter]
    fn top(&self) -> usize {
        self.top
    }

    /// The plate thickness in mm.
    #[getter]
    fn thickness_mm(&self) -> f64 {
        self.thickness_mm
    }

    /// Surface ids of the edge walls, in `Edge` order; empty for an open rim.
    #[getter]
    fn walls(&self) -> Vec<usize> {
        self.walls.clone()
    }

    /// The surface id of one edge wall, or `None` for an open rim.
    fn wall(&self, edge: &Edge) -> Option<usize> {
        self.walls.get(edge.inner.index()).copied()
    }

    /// Adds a detector to the scene and returns its surface id.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for a frame the engine refuses.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene_mut().push(surface))
    }

    /// The number of surfaces in the scene: two faces, the walls and any
    /// detector or mirror.
    fn __len__(&self) -> usize {
        self.inner.scene().len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<Plate {} mm thick, {} surfaces, {} walls>",
            self.thickness_mm,
            self.inner.scene().len(),
            self.walls.len()
        )
    }
}

impl Plate {
    /// The scene the plate owns.
    fn scene(&self) -> &Scene {
        self.inner.scene()
    }

    /// Wraps a plate another builder produced.
    pub fn wrap(plate: SeqPlate) -> Self {
        Self {
            bottom: plate.bottom,
            top: plate.top,
            thickness_mm: plate.thickness_mm,
            walls: plate.walls.clone(),
            inner: Owner::Plate(plate),
        }
    }
}

/// A built cascade with the ids of its faces and mirrors.
#[pyclass(module = "taffeta", name = "Cascade")]
pub struct Cascade {
    /// The engine's cascade.
    inner: Owner,
    /// Surface id of the bottom face.
    bottom: usize,
    /// Surface id of the top face.
    top: usize,
    /// Surface ids of the mirrors, in insertion order.
    mirrors: Vec<usize>,
    /// Surface ids of the edge walls.
    walls: Vec<usize>,
}

#[pymethods]
impl Cascade {
    /// Surface id of the bottom face.
    #[getter]
    fn bottom(&self) -> usize {
        self.bottom
    }

    /// Surface id of the top face.
    #[getter]
    fn top(&self) -> usize {
        self.top
    }

    /// Surface ids of the mirrors, in insertion order.
    #[getter]
    fn mirrors(&self) -> Vec<usize> {
        self.mirrors.clone()
    }

    /// Surface ids of the edge walls, in `Edge` order.
    #[getter]
    fn walls(&self) -> Vec<usize> {
        self.walls.clone()
    }

    /// The surface id of one edge wall, or `None` for an open rim.
    fn wall(&self, edge: &Edge) -> Option<usize> {
        self.walls.get(edge.inner.index()).copied()
    }

    /// Adds a detector to the scene and returns its surface id.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for a frame the engine refuses.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene_mut().push(surface))
    }

    /// The number of surfaces in the scene: two faces, the mirrors and the walls.
    fn __len__(&self) -> usize {
        self.inner.scene().len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<Cascade {} surfaces, {} mirrors, {} walls>",
            self.inner.scene().len(),
            self.mirrors.len(),
            self.walls.len()
        )
    }
}

impl Cascade {
    /// The scene the cascade owns.
    fn scene(&self) -> &Scene {
        self.inner.scene()
    }

    /// Wraps a cascade another builder produced.
    pub fn wrap(cascade: SeqCascade) -> Self {
        Self {
            bottom: cascade.bottom,
            top: cascade.top,
            mirrors: cascade.mirrors.clone(),
            walls: cascade.walls.clone(),
            inner: Owner::Cascade(cascade),
        }
    }
}

impl Owner {
    /// The scene, mutably, so a detector can be added.
    fn scene_mut(&mut self) -> &mut Scene {
        match self {
            Self::Plate(plate) => &mut plate.scene,
            Self::Cascade(cascade) => &mut cascade.scene,
        }
    }
}

/// A plate of thickness `d` with grating regions on its faces.
#[pyclass(module = "taffeta", name = "SlabBuilder")]
#[derive(Clone)]
pub struct Slab {
    /// The engine's builder.
    inner: SeqSlabBuilder,
}

#[pymethods]
impl Slab {
    /// A slab of `thickness_mm` between a plate material and an ambient one.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a thickness that is
    /// not positive and finite.
    #[new]
    fn new(plate: &Material, ambient: &Material, thickness_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: SeqSlabBuilder::new(plate.handle(), ambient.handle(), thickness_mm)
                .map_err(error::waveguide)?,
        })
    }

    /// The face half-width and half-height in mm.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a size that is not
    /// positive and finite.
    fn size(&self, half_width_mm: f64, half_height_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .size(half_width_mm, half_height_mm)
                .map_err(error::waveguide)?,
        })
    }

    /// A grating region on a face.
    #[must_use]
    fn region(&self, face: &Face, spec: &Grating) -> Self {
        Self { inner: self.inner.clone().region(face.inner, spec.inner.clone()) }
    }

    /// The rim treatment; absorbing by default.
    #[must_use]
    fn walls(&self, walls: &Walls) -> Self {
        Self { inner: self.inner.clone().walls(walls.inner.clone()) }
    }

    /// Solves a stack on both large faces instead of Fresnel.
    #[must_use]
    fn coat_faces(&self, coating: &Coat) -> Self {
        Self { inner: self.inner.clone().coat_faces(coating.engine()) }
    }

    /// The name prefix of the built surfaces.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self { inner: self.inner.clone().named(name) }
    }

    /// Builds the plate.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a region outside its
    /// face or a scene the engine refuses.
    fn build(&self) -> PyResult<Plate> {
        let plate = self.inner.clone().build().map_err(error::waveguide)?;
        let bottom = plate.bottom;
        let top = plate.top;
        let thickness_mm = plate.thickness_mm;
        let walls = plate.walls.clone();
        Ok(Plate { inner: Owner::Plate(plate), bottom, top, thickness_mm, walls })
    }
}

/// One partial mirror of a cascade.
#[pyclass(module = "taffeta", name = "MirrorSpec")]
#[derive(Clone)]
pub struct Mirror {
    /// The engine's mirror.
    inner: SeqMirror,
}

#[pymethods]
impl Mirror {
    /// A mirror centred at `center_mm`, `2·half_width × 2·half_height` mm, a full
    /// reflector until told otherwise.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a size that is not
    /// positive and finite.
    #[new]
    #[pyo3(signature = (center_mm, half_width_mm, half_height_mm, tilt_deg = (0.0, 0.0, 0.0)))]
    fn new(
        center_mm: (f64, f64, f64),
        half_width_mm: f64,
        half_height_mm: f64,
        tilt_deg: (f64, f64, f64),
    ) -> PyResult<Self> {
        Ok(Self {
            inner: SeqMirror::new(
                Vec3::new(center_mm.0, center_mm.1, center_mm.2),
                half_width_mm,
                half_height_mm,
                tilt_deg,
                Arc::new(IdealCoating::splitter(1.0)),
            )
            .map_err(error::waveguide)?,
        })
    }

    /// A tilt of the mirror's frame, in degrees.
    #[must_use]
    fn tilted(&self, x_deg: f64, y_deg: f64, z_deg: f64) -> Self {
        Self { inner: SeqMirror { tilt_deg: (x_deg, y_deg, z_deg), ..self.inner.clone() } }
    }

    /// A fixed reflectance, as an ideal splitter.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a reflectance outside
    /// `[0, 1]`.
    fn reflectance(&self, reflectance: f64) -> PyResult<Self> {
        if !(reflectance.is_finite() && (0.0..=1.0).contains(&reflectance)) {
            return Err(error::waveguide(format!(
                "a mirror reflectance is a power share in [0, 1], got {reflectance}"
            )));
        }
        Ok(Self {
            inner: SeqMirror {
                coating: Arc::new(IdealCoating::splitter(reflectance)),
                ..self.inner.clone()
            },
        })
    }

    /// Uses a stack the caller built, solved exactly at every hit.
    #[must_use]
    fn coating(&self, coating: &Coat) -> Self {
        Self { inner: SeqMirror { coating: coating.engine(), ..self.inner.clone() } }
    }
}

/// A stack of partial mirrors between two faces of a plate.
#[pyclass(module = "taffeta", name = "CascadeBuilder")]
#[derive(Clone)]
pub struct CascadeBuilder {
    /// The engine's builder.
    inner: SeqCascadeBuilder,
}

#[pymethods]
impl CascadeBuilder {
    /// A cascade of `thickness_mm` between a plate material and an ambient one.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a thickness that is
    /// not positive and finite.
    #[new]
    fn new(plate: &Material, ambient: &Material, thickness_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: SeqCascadeBuilder::new(plate.handle(), ambient.handle(), thickness_mm)
                .map_err(error::waveguide)?,
        })
    }

    /// The face half-width and half-height in mm.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a size that is not
    /// positive and finite.
    fn size(&self, half_width_mm: f64, half_height_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .size(half_width_mm, half_height_mm)
                .map_err(error::waveguide)?,
        })
    }

    /// Appends a mirror.
    #[must_use]
    fn mirror(&self, spec: &Mirror) -> Self {
        Self { inner: self.inner.clone().mirror(spec.inner.clone()) }
    }

    /// The rim treatment.
    #[must_use]
    fn walls(&self, walls: &Walls) -> Self {
        Self { inner: self.inner.clone().walls(walls.inner.clone()) }
    }

    /// Solves a stack on both large faces instead of Fresnel.
    #[must_use]
    fn coat_faces(&self, coating: &Coat) -> Self {
        Self { inner: self.inner.clone().coat_faces(coating.engine()) }
    }

    /// The name prefix of the built surfaces.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self { inner: self.inner.clone().named(name) }
    }

    /// Builds the cascade.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a mirror outside the
    /// plate or a scene with no mirror at all.
    fn build(&self) -> PyResult<Cascade> {
        let cascade = self.inner.clone().build().map_err(error::waveguide)?;
        let bottom = cascade.bottom;
        let top = cascade.top;
        let mirrors = cascade.mirrors.clone();
        let walls = cascade.walls.clone();
        Ok(Cascade { inner: Owner::Cascade(cascade), bottom, top, mirrors, walls })
    }
}

/// A collimated field × pupil × wavelength grid.
#[pyclass(module = "taffeta", name = "SourceGrid")]
#[derive(Clone)]
pub struct Source {
    /// The engine's grid.
    inner: SourceGrid,
}

#[pymethods]
impl Source {
    /// A source at `origin` looking along `forward`, at the given wavelengths.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a zero forward or an
    /// empty wavelength list.
    #[new]
    fn new(origin: (f64, f64, f64), forward: (f64, f64, f64), wavelengths_nm: Vec<f64>) -> PyResult<Self> {
        Ok(Self {
            inner: SourceGrid::new(
                Vec3::new(origin.0, origin.1, origin.2),
                Vec3::new(forward.0, forward.1, forward.2),
                wavelengths_nm,
            )
            .map_err(error::waveguide)?,
        })
    }

    /// The field grid.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a grid that mixes
    /// angles and heights.
    fn with_fields(&self, fields: &Fields) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().with_fields(fields.inner.clone()).map_err(error::waveguide)?,
        })
    }

    /// The pupil footprint.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a footprint that is
    /// not usable.
    fn with_pupil(&self, pupil: &Pupil) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().with_pupil(pupil.inner.clone()).map_err(error::waveguide)?,
        })
    }

    /// The total flux the grid is normalised to.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a flux that is not
    /// positive and finite.
    fn with_total_flux(&self, total_flux: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_total_flux(total_flux)
                .map_err(error::waveguide)?,
        })
    }

    /// The launched rays.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    fn rays(&self) -> PyResult<Rays> {
        let rays = self.inner.rays().map_err(error::waveguide)?;
        Ok(Rays { inner: rays })
    }

    /// The field angles in radians.
    fn field_angles(&self) -> Vec<(f64, f64)> {
        self.inner.field_angles()
    }

    /// The number of fields.
    #[getter]
    fn n_fields(&self) -> usize {
        self.inner.n_fields()
    }

    /// The number of pupil samples.
    #[getter]
    fn n_pupil(&self) -> usize {
        self.inner.n_pupil()
    }

    /// The number of wavelengths.
    #[getter]
    fn n_wavelengths(&self) -> usize {
        self.inner.n_wavelengths()
    }

    /// The number of rays the grid launches.
    fn __len__(&self) -> usize {
        self.inner.n_fields() * self.inner.n_pupil() * self.inner.n_wavelengths()
    }
}

impl Source {
    /// Wraps a grid another builder produced.
    pub fn wrap(inner: SourceGrid) -> Self {
        Self { inner }
    }
}

/// A field grid: the angles, or the heights, the source samples.
#[pyclass(module = "taffeta", name = "FieldGrid", frozen)]
#[derive(Clone)]
pub struct Fields {
    /// The engine's grid.
    inner: FieldGrid,
}

#[pymethods]
impl Fields {
    /// The on-axis field alone.
    #[staticmethod]
    fn axial() -> Self {
        Self { inner: FieldGrid::axial() }
    }

    /// `count` fields spread over `±half_angle_rad` in x.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a count of zero or a
    /// non-finite angle.
    #[staticmethod]
    fn symmetric_x(half_angle_rad: f64, count: usize) -> PyResult<Self> {
        Ok(Self { inner: FieldGrid::symmetric_x(half_angle_rad, count).map_err(error::waveguide)? })
    }

    /// Explicit `(x, y)` angles in radians.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an empty grid.
    #[staticmethod]
    fn angles(thetas_x_rad: Vec<f64>, thetas_y_rad: Vec<f64>) -> PyResult<Self> {
        Ok(Self {
            inner: FieldGrid::new(thetas_x_rad, thetas_y_rad).map_err(error::waveguide)?,
        })
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// A pupil footprint on the launch plane.
#[pyclass(module = "taffeta", name = "PupilGrid", frozen)]
#[derive(Clone)]
pub struct Pupil {
    /// The engine's grid.
    inner: PupilGrid,
}

#[pymethods]
impl Pupil {
    /// A single on-axis point.
    #[staticmethod]
    fn point() -> Self {
        Self { inner: PupilGrid::point() }
    }

    /// A `nx × ny` rectangle.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a size or count that
    /// is not usable.
    #[staticmethod]
    fn square(half_width_mm: f64, half_height_mm: f64, nx: usize, ny: usize) -> PyResult<Self> {
        Ok(Self {
            inner: PupilGrid::square(half_width_mm, half_height_mm, nx, ny)
                .map_err(error::waveguide)?,
        })
    }

    /// A disc sampled on `rings` concentric circles.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a diameter or count
    /// that is not usable.
    #[staticmethod]
    fn disc(diameter_mm: f64, rings: usize) -> PyResult<Self> {
        Ok(Self {
            inner: PupilGrid::disc(diameter_mm, rings).map_err(error::waveguide)?,
        })
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// The rays a source grid launches, as arrays.
#[pyclass(module = "taffeta", name = "Rays")]
pub struct Rays {
    /// The engine's rays, with their field and wavelength indices.
    inner: Vec<SourceRay>,
}

#[pymethods]
impl Rays {
    /// The `(n, 3)` launch points in mm.
    fn origins(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .iter()
            .map(|source| vec![source.ray.origin.x, source.ray.origin.y, source.ray.origin.z])
            .collect();
        array2(py, &rows, 3)
    }

    /// The `(n, 3)` directions, unit.
    fn directions(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .iter()
            .map(|source| {
                vec![source.ray.direction.x, source.ray.direction.y, source.ray.direction.z]
            })
            .collect();
        array2(py, &rows, 3)
    }

    /// The vacuum wavelength of each ray, in nm.
    fn wavelengths_nm(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.iter().map(|source| source.ray.wavelength_nm).collect())
    }

    /// The flux weight of each ray.
    fn energy(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.iter().map(|source| source.ray.energy).collect())
    }

    /// The field index of each ray.
    fn field_index(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(
            py,
            self.inner.iter().map(|source| i64::try_from(source.field).unwrap_or(-1)).collect(),
        )
    }

    /// The wavelength index of each ray.
    fn wavelength_index(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(
            py,
            self.inner.iter().map(|source| i64::try_from(source.wavelength).unwrap_or(-1)).collect(),
        )
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// A batch of rays, built from `(n, 3)` arrays once and reusable.
///
/// It is the `Vec<Ray>` the Rust API takes, so a caller that traces the same rays
/// more than once — or that wants the engine's own cost without the conversion —
/// pays the normalisation and the allocation once.
#[pyclass(module = "taffeta", name = "RayBatch")]
pub struct RayBatch {
    /// The engine's rays.
    inner: Vec<taffeta::core::Ray>,
}

#[pymethods]
impl RayBatch {
    /// Builds the rays from `(n, 3)` origins and directions.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for a ray the engine refuses: a
    /// non-finite point, a zero-length direction, a bad wavelength or energy.
    #[new]
    #[pyo3(signature = (origins, directions, wavelength_nm, energy = 1.0))]
    fn new(
        origins: PyReadonlyArray2<'_, f64>,
        directions: PyReadonlyArray2<'_, f64>,
        wavelength_nm: f64,
        energy: f64,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: crate::convert::rays(
                borrowed_rows(&origins, 3, "origins")?,
                borrowed_rows(&directions, 3, "directions")?,
                wavelength_nm,
                energy,
            )?,
        })
    }

    /// The `(n, 3)` origins, in mm.
    fn origins(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .iter()
            .map(|ray| vec![ray.origin.x, ray.origin.y, ray.origin.z])
            .collect();
        array2(py, &rows, 3)
    }

    /// The `(n, 3)` unit directions.
    fn directions(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .iter()
            .map(|ray| vec![ray.direction.x, ray.direction.y, ray.direction.z])
            .collect();
        array2(py, &rows, 3)
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// The limits and mode of a trace.
#[pyclass(module = "taffeta", name = "TraceConfig")]
#[derive(Clone)]
pub struct Config {
    /// The engine's configuration.
    inner: TraceConfig,
}

#[pymethods]
impl Config {
    /// A deterministic configuration with the default limits.
    #[staticmethod]
    fn deterministic() -> Self {
        Self { inner: TraceConfig::deterministic() }
    }

    /// A Russian-roulette configuration with a base seed.
    #[staticmethod]
    fn roulette(seed: u64) -> Self {
        Self { inner: TraceConfig::roulette(seed) }
    }

    /// Records up to `count` paths per trace.
    #[must_use]
    fn recording(&self, count: usize) -> Self {
        Self { inner: self.inner.clone().recording(count) }
    }

    /// The depth limit.
    #[must_use]
    fn with_max_depth(&self, depth: u32) -> Self {
        Self { inner: self.inner.clone().with_max_depth(depth) }
    }

    /// The absolute energy below which a branch is dropped.
    #[must_use]
    fn with_energy_cutoff(&self, cutoff: f64) -> Self {
        Self { inner: self.inner.clone().with_energy_cutoff(cutoff) }
    }

    /// Declares the detector an eyebox sits on.
    #[must_use]
    fn with_eyebox(&self, detector: usize) -> Self {
        Self { inner: self.inner.clone().with_eyebox(detector) }
    }

    /// `"deterministic"` or `"roulette"`.
    #[getter]
    fn mode(&self) -> &'static str {
        match self.inner.mode {
            TraceMode::Deterministic => "deterministic",
            TraceMode::RussianRoulette => "roulette",
        }
    }

    /// The absolute energy a branch is cut at.
    #[getter]
    fn energy_cutoff(&self) -> f64 {
        self.inner.energy_cutoff
    }

    /// The interaction limit of one branch.
    #[getter]
    fn max_depth(&self) -> u32 {
        self.inner.max_depth
    }

    /// The base seed of the per-ray streams.
    #[getter]
    fn seed(&self) -> u64 {
        self.inner.seed
    }
}

/// What one input ray became, as arrays.
#[pyclass(module = "taffeta", name = "WaveguideBatch")]
pub struct Batch {
    /// The engine's results, in input order.
    results: Vec<TraceResult>,
    /// The source rays, when the batch came from a source grid.
    sources: Option<Vec<SourceRay>>,
}

#[pymethods]
impl Batch {
    /// The input energy of each ray.
    #[getter]
    fn input(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|result| result.input).collect())
    }

    /// Energy removed at a detector surface, per ray.
    #[getter]
    fn delivered(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|result| result.delivered).collect())
    }

    /// Energy removed at an optical surface that is not a detector, per ray.
    #[getter]
    fn absorbed(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|result| result.absorbed).collect())
    }

    /// Energy lost through the plate's edge, per ray.
    #[getter]
    fn edge(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|result| result.edge).collect())
    }

    /// Energy dropped below the cutoff or past a limit, per ray.
    #[getter]
    fn cutoff(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|result| result.cutoff).collect())
    }

    /// Energy that left the scene, per ray.
    #[getter]
    fn escaped(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|result| result.escaped).collect())
    }

    /// `input − accounted`, per ray: zero in exact arithmetic.
    #[getter]
    fn imbalance(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(TraceResult::imbalance).collect())
    }

    /// Total-internal-reflection branches each trace followed.
    #[getter]
    fn tir_count(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(py, self.results.iter().map(|result| i64::from(result.tir_count)).collect())
    }

    /// Interactions each trace performed.
    #[getter]
    fn interactions(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(py, self.results.iter().map(|result| i64::from(result.interactions)).collect())
    }

    /// The deepest interaction of each trace.
    #[getter]
    fn max_depth(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(py, self.results.iter().map(|result| i64::from(result.max_depth)).collect())
    }

    /// Whether every ray's ledger closes within `tolerance`.
    fn closes(&self, tolerance: f64) -> bool {
        self.results.iter().all(|result| result.closes(tolerance))
    }

    /// The delivered energy over the whole batch.
    fn total_delivered(&self) -> f64 {
        self.results.iter().map(|result| result.delivered).sum()
    }

    /// The escaped energy over the whole batch.
    fn total_escaped(&self) -> f64 {
        self.results.iter().map(|result| result.escaped).sum()
    }

    fn __len__(&self) -> usize {
        self.results.len()
    }
}

/// A branching tracer over one configuration.
#[pyclass(module = "taffeta", name = "Tracer")]
pub struct Tracer {
    /// The configuration every call uses.
    config: TraceConfig,
}

impl Tracer {
    /// The engine's tracer over a scene.
    fn engine<'a>(&'a self, scene: &'a Scene) -> SeqTracer<'a> {
        SeqTracer::new(scene, &self.config)
    }
}

#[pymethods]
impl Tracer {
    #[new]
    fn new(config: &Config) -> Self {
        Self { config: config.inner.clone() }
    }

    /// Traces a batch of rays through `plate` or `cascade`.
    ///
    /// `origins` and `directions` are `(n, 3)` float64 arrays; the GIL is released
    /// for the whole batch, so rayon's threads run while Python waits.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    #[pyo3(signature = (plate, origins, directions, wavelength_nm, energy = 1.0))]
    fn trace(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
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
        let results = with_scene(plate, |scene| {
            py.detach(|| self.engine(scene).trace(&rays).map_err(error::waveguide))
        })??;
        Ok(Batch { results, sources: None })
    }

    /// Traces a batch that is already built, through `plate` or `cascade`.
    ///
    /// This is the engine's own call: no conversion, no normalisation. Its cost is
    /// `Tracer::trace` in Rust to the instruction, which makes it the honest
    /// baseline for an overhead measurement.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    fn trace_rays(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        batch: &RayBatch,
    ) -> PyResult<Batch> {
        let results = with_scene(plate, |scene| {
            py.detach(|| self.engine(scene).trace(&batch.inner).map_err(error::waveguide))
        })??;
        Ok(Batch { results, sources: None })
    }

    /// Traces every ray a source grid launches, keeping the rays' own field and
    /// wavelength indices so an eyebox can bin them.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    fn trace_source(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        source: &Source,
    ) -> PyResult<Batch> {
        let rays = source.inner.rays().map_err(error::waveguide)?;
        let to_trace: Vec<taffeta::core::Ray> = rays.iter().map(|source| source.ray).collect();
        let results = with_scene(plate, |scene| {
            py.detach(|| self.engine(scene).trace(&to_trace).map_err(error::waveguide))
        })??;
        Ok(Batch { results, sources: Some(rays) })
    }
}

/// Runs `body` on the scene of a `Plate` or a `Cascade`.
fn with_scene<T>(
    plate: &Bound<'_, PyAny>,
    body: impl FnOnce(&Scene) -> T,
) -> PyResult<T> {
    if let Ok(plate) = plate.extract::<PyRef<'_, Plate>>() {
        return Ok(body(plate.scene()));
    }
    if let Ok(cascade) = plate.extract::<PyRef<'_, Cascade>>() {
        return Ok(body(cascade.scene()));
    }
    Err(error::argument(
        "expected a Plate or a Cascade from a slab or cascade builder",
    ))
}

/// A detector-plane accumulator: bins, efficiency and uniformity.
#[pyclass(module = "taffeta", name = "Eyebox")]
pub struct Eye {
    /// The engine's accumulator.
    inner: SeqEyebox,
}

#[pymethods]
impl Eye {
    /// An accumulator for a detector and an eyebox with explicit extents.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a zero bin count, an
    /// empty extent or a zero field or wavelength count.
    #[staticmethod]
    #[pyo3(signature = (detector, bins_x, bins_y, extent_x_mm, extent_y_mm, n_fields, n_wavelengths))]
    fn new(
        detector: usize,
        bins_x: usize,
        bins_y: usize,
        extent_x_mm: (f64, f64),
        extent_y_mm: (f64, f64),
        n_fields: usize,
        n_wavelengths: usize,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: SeqEyebox::new(
                detector,
                bins_x,
                bins_y,
                extent_x_mm,
                extent_y_mm,
                n_fields,
                n_wavelengths,
            )
            .map_err(error::waveguide)?,
        })
    }

    /// An accumulator for a detector and a rectangular eyebox.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a zero bin count or an
    /// empty extent.
    #[staticmethod]
    fn from_source(
        detector: usize,
        source: &Source,
        bins_x: usize,
        bins_y: usize,
        half_width_mm: f64,
        half_height_mm: f64,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: SeqEyebox::from_source(
                detector,
                &source.inner,
                bins_x,
                bins_y,
                half_width_mm,
                half_height_mm,
            )
            .map_err(error::waveguide)?,
        })
    }

    /// Deposits each hit over the neighbouring cells by its position within its
    /// cell, instead of into the nearest one.
    #[must_use]
    fn with_sub_bin_spreading(&self) -> Self {
        Self { inner: self.inner.clone().with_sub_bin_spreading() }
    }

    /// Also accumulates the Stokes parameters of the delivered light.
    #[must_use]
    fn with_stokes(&self) -> Self {
        Self { inner: self.inner.clone().with_stokes() }
    }

    /// Bins a batch traced from a source grid.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] when the batch did not come
    /// from `Tracer.trace_source`, or the arrays disagree in length.
    fn accumulate(&mut self, plate: &Bound<'_, PyAny>, batch: &Batch) -> PyResult<()> {
        let Some(sources) = &batch.sources else {
            return Err(error::argument(
                "an eyebox bins a batch traced from a source grid; use Tracer.trace_source",
            ));
        };
        let result = with_scene(plate, |scene| {
            self.inner.accumulate_batch(scene, sources, &batch.results)
        })?;
        result.map_err(error::waveguide)?;
        Ok(())
    }

    /// The map of one field and wavelength, as `bins_y` rows of `bins_x` bins.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn map(&self, py: Python<'_>, field: usize, wavelength: usize) -> PyResult<Py<PyArray2<f64>>> {
        let map = self.inner.map(field, wavelength).map_err(error::waveguide)?;
        let bins_y = self.inner.bins_y;
        let bins_x = self.inner.bins_x;
        let rows: Vec<Vec<f64>> =
            map.chunks_exact(bins_x).map(<[f64]>::to_vec).collect();
        if rows.len() != bins_y {
            return Err(error::waveguide("the map is not bins_y rows"));
        }
        array2(py, &rows, bins_x)
    }

    /// Energy delivered into the eyebox for one field and wavelength.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn delivered(&self, field: usize, wavelength: usize) -> PyResult<f64> {
        self.inner.delivered(field, wavelength).map_err(error::waveguide)
    }

    /// Energy launched towards the eyebox for one field and wavelength.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn launched(&self, field: usize, wavelength: usize) -> PyResult<f64> {
        self.inner.launched(field, wavelength).map_err(error::waveguide)
    }

    /// Energy that reached the detector outside the eyebox extent.
    #[getter]
    fn outside(&self) -> f64 {
        self.inner.outside()
    }

    /// The efficiency of one field and wavelength.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn efficiency(&self, field: usize, wavelength: usize) -> PyResult<f64> {
        self.inner.efficiency(field, wavelength).map_err(error::waveguide)
    }

    /// The efficiency over every field and wavelength.
    #[getter]
    fn efficiency_all(&self) -> f64 {
        self.inner.efficiency_all()
    }

    /// `(min, max, min_over_max, nine_point, occupied, bins)` of one map.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn uniformity(&self, field: usize, wavelength: usize) -> PyResult<(f64, f64, f64, f64, usize, usize)> {
        let uniformity = self.inner.uniformity(field, wavelength).map_err(error::waveguide)?;
        Ok((
            uniformity.min,
            uniformity.max,
            uniformity.min_over_max,
            uniformity.nine_point,
            uniformity.occupied,
            uniformity.bins,
        ))
    }

    /// Whether every map closes against `reference` within `tolerance`.
    fn closes(&self, tolerance: f64, reference: f64) -> bool {
        self.inner.closes(tolerance, reference)
    }

    /// The bin counts `(bins_x, bins_y)`.
    #[getter]
    fn bins(&self) -> (usize, usize) {
        (self.inner.bins_x, self.inner.bins_y)
    }

    /// The number of field samples the accumulator holds.
    #[getter]
    fn n_fields(&self) -> usize {
        self.inner.n_fields
    }

    /// The number of wavelength samples the accumulator holds.
    #[getter]
    fn n_wavelengths(&self) -> usize {
        self.inner.n_wavelengths
    }

    /// How a hit is deposited into a map: `"nearest"` or `"cloud_in_cell"`.
    fn sub_bin(&self) -> String {
        match self.inner.sub_bin {
            SubBin::Nearest => "nearest".to_string(),
            SubBin::CloudInCell => "cloud_in_cell".to_string(),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "<Eyebox {}×{} bins, {} fields>",
            self.inner.bins_x, self.inner.bins_y, self.inner.n_fields
        )
    }
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Face>()?;
    m.add_class::<Edge>()?;
    m.add_class::<Shaped>()?;
    m.add_class::<Grating>()?;
    m.add_class::<Walls>()?;
    m.add_class::<Detector>()?;
    m.add_class::<Plate>()?;
    m.add_class::<Cascade>()?;
    m.add_class::<Slab>()?;
    m.add_class::<Mirror>()?;
    m.add_class::<CascadeBuilder>()?;
    m.add_class::<Source>()?;
    m.add_class::<Fields>()?;
    m.add_class::<Pupil>()?;
    m.add_class::<Rays>()?;
    m.add_class::<Config>()?;
    m.add_class::<Batch>()?;
    m.add_class::<RayBatch>()?;
    m.add_class::<Tracer>()?;
    m.add_class::<Eye>()?;
    Ok(())
}
