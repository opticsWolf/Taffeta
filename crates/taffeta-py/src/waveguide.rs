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
use std::time::Duration;

use numpy::{IntoPyArray, PyArray2, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use taffeta::core::coating::IdealCoating;
use taffeta::core::fresnel::Index;
use taffeta::core::geometry::Conic;
use taffeta::core::interaction::{Absorbing, BranchKind};
use taffeta::core::material::Constant;
use taffeta::core::nalgebra::Complex;
use taffeta::core::polarization::{JonesVector, Stokes};
use taffeta::core::snell::Side;
use taffeta::core::{Aperture as CoreAperture, Frame, Surface, Vec3};
use taffeta::waveguide::eyebox::Eyebox as SeqEyebox;
use taffeta::waveguide::path::{PathRecord as SeqPathRecord, PathStep as SeqPathStep};
use taffeta::waveguide::plate::{
    Cascade as SeqCascade, CascadeBuilder as SeqCascadeBuilder, Edge as SeqEdge, EdgeWalls,
    Face as SeqFace, MirrorSpec as SeqMirror, Plate as SeqPlate, SlabBuilder as SeqSlabBuilder,
    WallBehaviour as SeqWallBehaviour,
};
use taffeta::waveguide::scene::{Scene, SceneSurface};
use taffeta::waveguide::source::{FieldGrid, PupilGrid, SourceGrid, SourceRay};
use taffeta::waveguide::trace::{
    PolarizedTraceResult, TargetError as SeqTargetError, TargetOutcome as SeqTargetOutcome,
    TargetedTrace as SeqTargetedTrace, TraceConfig, TraceMode, TraceResult,
    Tracer as SeqTracer,
};
use taffeta::waveguide::{GratingSpec as SeqGratingSpec, SubBin};

use crate::coatings::Coat;
use crate::convert::{array1, array1_i64, array2, array2_flat, borrowed_rows};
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

impl Edge {
    /// The engine's edge, for a builder in another module of this crate.
    pub(crate) fn engine(&self) -> SeqEdge {
        self.inner
    }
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

/// What an edge face of a slab does with the light that reaches it.
#[pyclass(module = "taffeta", name = "WallBehaviour", frozen)]
#[derive(Clone)]
pub struct Wall {
    /// The engine's behaviour.
    inner: SeqWallBehaviour,
}

impl Wall {
    /// The engine's behaviour.
    pub fn inner(&self) -> SeqWallBehaviour {
        self.inner.clone()
    }
}

#[pymethods]
impl Wall {
    /// Blackened: the ray stops at the wall and its energy is booked as edge
    /// loss. This is a plate's default rim.
    #[staticmethod]
    fn absorbing() -> Self {
        Self { inner: SeqWallBehaviour::Absorbing }
    }

    /// Polished: a plain refractive face, so a ray below the critical angle
    /// refracts out of the plate and one above it reflects by total internal
    /// reflection and keeps going.
    #[staticmethod]
    fn polished() -> Self {
        Self { inner: SeqWallBehaviour::Polished }
    }

    /// Coated: the split between reflection and transmission is the coating's,
    /// and the light it reflects stays in the plate.
    #[staticmethod]
    fn coated(coating: &Coat) -> Self {
        Self { inner: SeqWallBehaviour::Coated(coating.engine()) }
    }

    /// `"absorbing"`, `"polished"` or `"coated"`.
    #[getter]
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqWallBehaviour::Absorbing => "absorbing",
            SeqWallBehaviour::Polished => "polished",
            SeqWallBehaviour::Coated(_) => "coated",
        }
    }

    fn __repr__(&self) -> String {
        format!("<WallBehaviour {}>", self.kind())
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

    /// All four walls carrying the same coating.
    #[staticmethod]
    fn coated(coating: &Coat) -> Self {
        Self { inner: EdgeWalls::coated(coating.engine()) }
    }

    /// The same walls with `edge`'s behaviour replaced, and the others kept.
    ///
    /// This is the per-edge rim: `EdgeWalls.polished().edge(Edge.minus_x(),
    /// WallBehaviour.absorbing())` polishes three edges and blackens one.
    fn edge(&self, edge: &Edge, behaviour: &Wall) -> Self {
        Self { inner: self.inner.clone().edge(edge.inner, behaviour.inner()) }
    }

    /// What one edge does: `"absorbing"`, `"polished"` or `"coated"`.
    fn behaviour(&self, edge: &Edge) -> &'static str {
        match self.inner.behaviour(edge.inner) {
            SeqWallBehaviour::Absorbing => "absorbing",
            SeqWallBehaviour::Polished => "polished",
            SeqWallBehaviour::Coated(_) => "coated",
        }
    }

    /// Whether the slab outline is open, i.e. there are no edge surfaces.
    #[getter]
    fn is_open(&self) -> bool {
        self.inner.is_open()
    }

    fn __repr__(&self) -> String {
        let edges = [
            SeqEdge::MinusX.label(),
            SeqEdge::PlusX.label(),
            SeqEdge::MinusY.label(),
            SeqEdge::PlusY.label(),
        ];
        let behaviours: Vec<&'static str> = [SeqEdge::MinusX, SeqEdge::PlusX, SeqEdge::MinusY, SeqEdge::PlusY]
            .into_iter()
            .map(|edge| match self.inner.behaviour(edge) {
                SeqWallBehaviour::Absorbing => "absorbing",
                SeqWallBehaviour::Polished => "polished",
                SeqWallBehaviour::Coated(_) => "coated",
            })
            .collect();
        let listed: Vec<String> = edges
            .iter()
            .zip(&behaviours)
            .map(|(edge, behaviour)| format!("{edge}={behaviour}"))
            .collect();
        format!(
            "<EdgeWalls {}{}>",
            if self.inner.is_open() { "open" } else { "closed" },
            listed
                .iter()
                .map(|entry| format!(" {entry}"))
                .collect::<String>()
        )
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
    pub(crate) fn surface(&self) -> PyResult<SceneSurface> {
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

    /// A Russian-roulette configuration that knows where the eye is: a draw with a
    /// base seed and the detector an eyebox sits on.
    ///
    /// This is the third scheme of a waveguide study. `deterministic` follows every
    /// branch and is exact at its cutoff; `roulette(seed)` follows one chain per
    /// hit, drawn by weight; `eyebox_aware(seed, detector)` follows the branches
    /// that can reach the eye instead of drawing for them, so the deliveries that
    /// matter are not left to chance. The two steps of that look-ahead are the
    /// tracer's own (`TraceConfig.look_ahead`), not a setting: a branch that lands
    /// on the detector, or on a face it refracts through onto the detector, is
    /// followed exactly, which is what the deterministic trace does with it, so it
    /// costs no bias.
    ///
    /// Several batches over the same rays with different seeds are independent
    /// draws; their mean is the estimate and their spread is its error.
    #[staticmethod]
    #[pyo3(signature = (seed, detector))]
    fn eyebox_aware(seed: u64, detector: usize) -> Self {
        Self { inner: TraceConfig::roulette(seed).with_eyebox(detector) }
    }

    /// The same limits as a roulette draw with this base seed.
    ///
    /// It keeps the cutoff, the depth limit and the interaction cap, so a study
    /// that compares an exact trace with a drawn one configures those once; the
    /// mode and the seed are what change. `draw(seed).with_eyebox(detector)` is the
    /// eyebox-aware draw, `draw(seed)` alone the plain one.
    #[must_use]
    fn draw(&self, seed: u64) -> Self {
        Self {
            inner: TraceConfig {
                mode: TraceMode::RussianRoulette,
                seed,
                ..self.inner.clone()
            },
        }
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

    /// The base seed of the per-ray streams: each ray's stream is a function of
    /// this and the ray's index in the batch, so a seed and a batch are a
    /// reproducible draw.
    #[must_use]
    fn with_seed(&self, seed: u64) -> Self {
        Self { inner: TraceConfig { seed, ..self.inner.clone() } }
    }

    /// The safety cap on the interactions of one trace; a branch still alive when
    /// it is reached is booked as cutoff.
    ///
    /// It is a cap and not a limit on the physics: a facet array at a fine cutoff
    /// carries thousands of branches per ray, and the count per *branch* is what
    /// `max_depth` limits.
    #[must_use]
    fn with_max_interactions(&self, count: usize) -> Self {
        Self { inner: TraceConfig { max_interactions: count, ..self.inner.clone() } }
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

    /// The cap on the interactions of one trace.
    #[getter]
    fn max_interactions(&self) -> usize {
        self.inner.max_interactions
    }

    /// The base seed of the per-ray streams.
    #[getter]
    fn seed(&self) -> u64 {
        self.inner.seed
    }

    /// The detector an eyebox sits on, or `None` for a weight-proportional draw.
    #[getter]
    fn eyebox(&self) -> Option<usize> {
        self.inner.eyebox
    }

    /// What a roulette trace looks ahead with: `"two_surface"` when an eyebox is
    /// declared, `"none"` otherwise.
    ///
    /// A draw follows a branch exactly when it can deliver: one that lands on the
    /// detector, and one that refracts through the next face onto it. Following is
    /// what the deterministic trace does with that branch, so the shorter path
    /// costs no bias and removes the variance of sampling for it. It is not a
    /// switch; declaring the eyebox is what turns it on.
    #[getter]
    fn look_ahead(&self) -> &'static str {
        match (self.inner.mode, self.inner.eyebox) {
            (TraceMode::RussianRoulette, Some(_)) => "two_surface",
            _ => "none",
        }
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

    /// Every recorded path, in trace order, each tagged with its input ray.
    ///
    /// Recording is opt-in: `TraceConfig.deterministic().recording(count)` keeps
    /// the paths that led to the first `count` detector hits of each ray, and
    /// with the default 0 this list is empty. Each entry is a
    /// [`PathRecord`], whose `surface_ids`, `kinds` and `energies` are the
    /// `(surface, interaction kind, energy)` list along that branch.
    #[getter]
    fn paths(&self) -> Vec<Record> {
        self.results
            .iter()
            .enumerate()
            .flat_map(|(ray, result)| {
                result.paths.iter().map(move |path| Record::new(path, ray))
            })
            .collect()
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

/// One interaction of a recorded path: where, how, and how much energy left it.
#[pyclass(module = "taffeta", name = "PathStep", frozen)]
#[derive(Clone)]
pub struct Step {
    /// Surface index in the scene.
    surface: usize,
    /// How the ray left the surface.
    kind: &'static str,
    /// The diffraction order, when the step was one.
    order: Option<i32>,
    /// `"transmit"` or `"reflect"`, when the step was a diffraction order.
    side: Option<&'static str>,
    /// Energy carried by the outgoing ray; `|E|²` in a polarized trace.
    energy: f64,
    /// The global hit point in mm.
    point: [f64; 3],
    /// The field the branch carried after this step, `(x, y, z)` complex, or
    /// `None` in a scalar trace.
    field: Option<[Complex<f64>; 3]>,
}

/// The branch kind of a step, as a name.
fn kind_name(kind: BranchKind) -> &'static str {
    match kind {
        BranchKind::Refracted => "refracted",
        BranchKind::Reflected => "reflected",
        BranchKind::TotalInternalReflection => "total_internal_reflection",
        BranchKind::Diffracted { .. } => "diffracted",
        BranchKind::Transmitted => "transmitted",
    }
}

/// The side a diffracted order went to, as a name.
fn side_name(side: Side) -> &'static str {
    match side {
        Side::Transmit => "transmit",
        Side::Reflect => "reflect",
    }
}

#[pymethods]
impl Step {
    /// Surface index in the scene.
    #[getter]
    fn surface(&self) -> usize {
        self.surface
    }

    /// `"refracted"`, `"reflected"`, `"total_internal_reflection"`,
    /// `"diffracted"` or `"transmitted"`.
    #[getter]
    fn kind(&self) -> &'static str {
        self.kind
    }

    /// The diffraction order, or `None` for anything else.
    #[getter]
    fn order(&self) -> Option<i32> {
        self.order
    }

    /// `"transmit"` or `"reflect"` for an order, `None` for anything else.
    #[getter]
    fn side(&self) -> Option<&'static str> {
        self.side
    }

    /// Energy carried by the outgoing ray.
    #[getter]
    fn energy(&self) -> f64 {
        self.energy
    }

    /// The global hit point `(x, y, z)` in mm.
    #[getter]
    fn point(&self) -> (f64, f64, f64) {
        (self.point[0], self.point[1], self.point[2])
    }

    /// The field the branch carried after this step, `(x, y, z)` complex, or
    /// `None` in a scalar trace.
    #[getter]
    fn field(&self) -> Option<(Complex<f64>, Complex<f64>, Complex<f64>)> {
        self.field.map(|field| (field[0], field[1], field[2]))
    }

    fn __repr__(&self) -> String {
        match self.order {
            Some(order) => format!(
                "<PathStep surface {} {} {order:+} {:.6}>",
                self.surface, self.kind, self.energy
            ),
            None => format!("<PathStep surface {} {} {:.6}>", self.surface, self.kind, self.energy),
        }
    }
}

/// The interactions one branch of a trace went through, in order.
///
/// This is the opt-in record `TraceConfig.recording(count)` turns on: it is off
/// by default because it costs an allocation per branched ray. A record carries
/// one [`Step`] per interaction, and the arrays here are that list, so
/// `(surface, kind, energy)` along a path is
/// `record.surface_ids`, `record.kinds`, `record.energies`.
#[pyclass(module = "taffeta", name = "PathRecord")]
#[derive(Clone)]
pub struct Record {
    /// The engine's record.
    inner: SeqPathRecord,
    /// The input ray this path belongs to.
    ray: usize,
}

impl Record {
    /// The engine's record wrapped for Python, tagged with its ray.
    fn new(inner: &SeqPathRecord, ray: usize) -> Self {
        Self { inner: inner.clone(), ray }
    }

    /// One step as a Python object.
    fn step(step: &SeqPathStep) -> Step {
        let (order, side) = match step.kind {
            BranchKind::Diffracted { order, side } => (Some(order), Some(side_name(side))),
            _ => (None, None),
        };
        Step {
            surface: step.surface,
            kind: kind_name(step.kind),
            order,
            side,
            energy: step.energy,
            point: [step.point.x, step.point.y, step.point.z],
            field: step.field.map(|field| [field[0], field[1], field[2]]),
        }
    }
}

#[pymethods]
impl Record {
    /// The input ray this path belongs to.
    #[getter]
    fn ray(&self) -> usize {
        self.ray
    }

    /// The steps, first interaction first.
    #[getter]
    fn steps(&self) -> Vec<Step> {
        self.inner.steps.iter().map(Self::step).collect()
    }

    /// The surface of each step, in order, as an `int64` array.
    #[getter]
    fn surface_ids(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(py, self.inner.steps.iter().map(|step| step.surface as i64).collect())
    }

    /// The branch kind of each step, in order, as names.
    #[getter]
    fn kinds(&self) -> Vec<&'static str> {
        self.inner.steps.iter().map(|step| kind_name(step.kind)).collect()
    }

    /// The diffraction order of each step, `0` where the step was not one.
    #[getter]
    fn orders(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(
            py,
            self.inner
                .steps
                .iter()
                .map(|step| match step.kind {
                    BranchKind::Diffracted { order, .. } => i64::from(order),
                    _ => 0,
                })
                .collect(),
        )
    }

    /// The outgoing energy of each step, in order.
    #[getter]
    fn energies(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.steps.iter().map(|step| step.energy).collect())
    }

    /// The hit point of each step, `(n, 3)` in mm.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] when the rows disagree.
    #[getter]
    fn points(&self, py: Python<'_>) -> PyResult<Py<numpy::PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .steps
            .iter()
            .map(|step| vec![step.point.x, step.point.y, step.point.z])
            .collect();
        array2(py, &rows, 3)
    }

    /// Energy the branch carried after the last step.
    fn final_energy(&self) -> f64 {
        self.inner.final_energy()
    }

    /// Total-internal-reflection steps.
    fn tir_count(&self) -> usize {
        self.inner.tir_count()
    }

    /// Steps that recorded a field, which is how a polarized path says so.
    fn polarized_steps(&self) -> usize {
        self.inner.polarized_steps()
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<PathRecord ray {}, {} steps, final {:.6}>",
            self.ray,
            self.inner.len(),
            self.inner.final_energy()
        )
    }
}

/// What one input ray became when its *field* was traced.
///
/// Every energy here is a field power `|E|²`, not a scalar branch weight: at a
/// coated or bare interface `r_s` and `r_p` are two operators, so the two modes
/// answer differently by design. `.ledger` is the same run read as the scalar
/// ledger, so `delivered + absorbed + edge + cutoff + escaped == power` holds
/// here too.
#[pyclass(module = "taffeta", name = "PolarizedWaveguideBatch")]
pub struct Polarized {
    /// The engine's traces, in input order, reduced to their ledgers.
    traces: Vec<TraceResult>,
    /// `|E|²` of each ray's resolved state.
    power: Vec<f64>,
    /// Stokes `(S0, S1, S2, S3)` of each ray, `None` where it met nothing.
    stokes: Vec<Option<[f64; 4]>>,
    /// Chipman's diattenuation of each ray's accumulated matrix, NaN when unset.
    diattenuation: Vec<f64>,
    /// Chipman's retardance in radians, NaN when unset.
    retardance: Vec<f64>,
    /// The source rays, when the batch came from a source grid.
    sources: Option<Vec<SourceRay>>,
}

impl Polarized {
    /// The wrapper around a traced batch of fields.
    fn new(traced: Vec<PolarizedTraceResult>, sources: Option<Vec<SourceRay>>) -> Self {
        let mut batch = Self {
            traces: Vec::with_capacity(traced.len()),
            power: Vec::with_capacity(traced.len()),
            stokes: Vec::with_capacity(traced.len()),
            diattenuation: Vec::with_capacity(traced.len()),
            retardance: Vec::with_capacity(traced.len()),
            sources,
        };
        for result in traced {
            batch.power.push(result.power());
            batch
                .stokes
                .push(result.stokes().map(|stokes| [stokes.s0, stokes.s1, stokes.s2, stokes.s3]));
            batch.diattenuation.push(result.diattenuation().unwrap_or(f64::NAN));
            batch.retardance.push(result.retardance().unwrap_or(f64::NAN));
            batch.traces.push(result.trace);
        }
        batch
    }
}

#[pymethods]
impl Polarized {
    /// `|E|²` of each ray's resolved state, per ray.
    #[getter]
    fn power(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.power.clone())
    }

    /// `S₀` of each ray, `|E|²` in the carried basis; NaN where the ray met
    /// nothing.
    #[getter]
    fn s0(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.stokes.iter().map(|s| s.map_or(f64::NAN, |s| s[0])).collect())
    }

    /// `S₁` of each ray: the linear difference along the basis axes.
    #[getter]
    fn s1(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.stokes.iter().map(|s| s.map_or(f64::NAN, |s| s[1])).collect())
    }

    /// `S₂` of each ray: the linear difference at 45°.
    #[getter]
    fn s2(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.stokes.iter().map(|s| s.map_or(f64::NAN, |s| s[2])).collect())
    }

    /// `S₃` of each ray: the circular difference.
    #[getter]
    fn s3(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.stokes.iter().map(|s| s.map_or(f64::NAN, |s| s[3])).collect())
    }

    /// The degree of polarization of each ray, in `[0, 1]`.
    #[getter]
    fn degree_of_polarization(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(
            py,
            self.stokes
                .iter()
                .map(|stokes| match stokes {
                    Some([s0, s1, s2, s3]) if *s0 > f64::MIN_POSITIVE => {
                        (s1 * s1 + s2 * s2 + s3 * s3).sqrt() / s0
                    }
                    _ => f64::NAN,
                })
                .collect(),
        )
    }

    /// Chipman's diattenuation of each ray's accumulated matrix, NaN where
    /// undefined.
    #[getter]
    fn diattenuation(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.diattenuation.clone())
    }

    /// Chipman's retardance in radians, NaN where undefined.
    #[getter]
    fn retardance(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.retardance.clone())
    }

    /// The same run as the scalar ledger: `input` is the `S₀` of each ray.
    ///
    /// It is a copy, taken when asked for, so a caller that only wants the
    /// eye-side readouts never pays for it.
    #[getter]
    fn ledger(&self) -> Batch {
        Batch { results: self.traces.clone(), sources: self.sources.clone() }
    }

    /// Whether every ray's ledger closes within `tolerance`.
    fn closes(&self, tolerance: f64) -> bool {
        self.traces.iter().all(|trace| trace.closes(tolerance))
    }

    /// The energy delivered over the whole batch.
    fn total_delivered(&self) -> f64 {
        self.traces.iter().map(|trace| trace.delivered).sum()
    }

    /// The energy that left the scene over the whole batch.
    fn total_escaped(&self) -> f64 {
        self.traces.iter().map(|trace| trace.escaped).sum()
    }

    fn __len__(&self) -> usize {
        self.traces.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<PolarizedWaveguideBatch {} rays, {:.6} delivered>",
            self.traces.len(),
            self.total_delivered()
        )
    }
}

/// What a trace to a target error produced.
///
/// The map is the mean over the batches the loop traced. `error` is the
/// estimated standard error of that mean, taken from the spread between the
/// batches and from nothing else, and `relative` is the same per bin over the
/// bin's own mean. That estimate is an internal consistency statement about the
/// draw, not a bound on its bias: a spread of zero means the batches agreed, not
/// that they are right.
///
/// `rms` is the estimated relative RMS error over the bins holding at least 1 %
/// of the map — the definition the Rust report's tables use — and it is `inf`
/// when the estimate cannot be made at all (fewer than two batches, or a map so
/// flat that no bin holds 1 % of it), so a caller never reads "no information"
/// as "met".
#[pyclass(module = "taffeta", name = "TargetedTrace")]
pub struct Targeted {
    /// The engine's answer.
    inner: SeqTargetedTrace,
    /// The accumulator's `(bins_x, bins_y)`, so a flat map comes back shaped.
    bins: (usize, usize),
}

#[pymethods]
impl Targeted {
    /// The mean map over the batches, `bins_y` rows of `bins_x` bins.
    #[getter]
    fn map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        self.channel(py, &self.inner.map, "the mean map")
    }

    /// The estimated standard error of the mean, per bin, as energy.
    #[getter]
    fn error(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        self.channel(py, &self.inner.error, "the error map")
    }

    /// The same error relative to each bin's own mean, zero where it is not
    /// positive.
    #[getter]
    fn relative(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        self.channel(py, &self.inner.relative, "the relative error map")
    }

    /// The estimated relative RMS error over the reported bins; `inf` when it
    /// cannot be estimated.
    #[getter]
    fn rms(&self) -> f64 {
        self.inner.rms
    }

    /// How many bins the RMS was taken over.
    #[getter]
    fn reported_bins(&self) -> usize {
        self.inner.bins
    }

    /// Rays traced, `batches × batch_rays`.
    #[getter]
    fn rays(&self) -> usize {
        self.inner.rays
    }

    /// Batches traced.
    #[getter]
    fn batches(&self) -> usize {
        self.inner.batches
    }

    /// Why the loop stopped: `"met"`, `"ray_cap"` or `"time_cap"`.
    #[getter]
    fn outcome(&self) -> &'static str {
        match self.inner.outcome {
            SeqTargetOutcome::Met => "met",
            SeqTargetOutcome::RayCap => "ray_cap",
            SeqTargetOutcome::TimeCap => "time_cap",
        }
    }

    /// Whether the target was met rather than capped.
    #[getter]
    fn met(&self) -> bool {
        self.inner.met()
    }

    /// Wall-clock seconds the loop took, accumulation included.
    #[getter]
    fn seconds(&self) -> f64 {
        self.inner.seconds
    }

    fn __repr__(&self) -> String {
        format!(
            "<TargetedTrace {} batches, {} rays, rms {:.4} over {} bins, {} after {:.3} s>",
            self.inner.batches,
            self.inner.rays,
            self.inner.rms,
            self.inner.bins,
            self.outcome(),
            self.inner.seconds
        )
    }
}

impl Targeted {
    /// One of the flat estimates, as a `bins_y × bins_x` array.
    ///
    /// # Errors
    /// [`PyValueError`] when the estimate is not one map of the accumulator.
    fn channel(&self, py: Python<'_>, values: &[f64], what: &str) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, values.to_vec(), self.bins.1, self.bins.0, what)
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

    /// Traces a batch polarized: every branch carries a complex field, and each
    /// interface answers with `r_s` and `r_p` instead of one weight.
    ///
    /// `jones` is the incident `(s, p)` amplitude, linear in s by default. A
    /// coating on a face (`SlabBuilder.coat_faces`) is what this mode is for: the
    /// split at the face is then the stack's, not Fresnel's.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine, or
    /// [`CoreError`][crate::error::CoreError] for a Jones vector whose components
    /// are not finite.
    #[pyo3(signature = (plate, origins, directions, wavelength_nm, energy = 1.0, jones = (1.0, 0.0)))]
    #[allow(clippy::too_many_arguments)]
    fn trace_polarized(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        origins: PyReadonlyArray2<'_, f64>,
        directions: PyReadonlyArray2<'_, f64>,
        wavelength_nm: f64,
        energy: f64,
        jones: (f64, f64),
    ) -> PyResult<Polarized> {
        let rays = crate::convert::rays(
            borrowed_rows(&origins, 3, "origins")?,
            borrowed_rows(&directions, 3, "directions")?,
            wavelength_nm,
            energy,
        )?;
        let state = jones_vector(jones)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_polarized(&rays, &state)
                    .map_err(error::waveguide)
            })
        })?;
        Ok(Polarized::new(traced?, None))
    }

    /// Traces every ray a source grid launches polarized, keeping its indices.
    ///
    /// This is the door an eyebox with a Stokes map is fed through: the batch
    /// remembers which field and wavelength each ray came from.
    ///
    /// # Errors
    /// As [`Tracer::trace_polarized`].
    #[pyo3(signature = (plate, source, jones = (1.0, 0.0)))]
    fn trace_polarized_source(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        source: &Source,
        jones: (f64, f64),
    ) -> PyResult<Polarized> {
        let rays = source.inner.rays().map_err(error::waveguide)?;
        let to_trace: Vec<taffeta::core::Ray> = rays.iter().map(|ray| ray.ray).collect();
        let state = jones_vector(jones)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_polarized(&to_trace, &state)
                    .map_err(error::waveguide)
            })
        })?;
        Ok(Polarized::new(traced?, Some(rays)))
    }

    /// Traces a pre-built batch of rays for the **two orthogonal states** an
    /// unpolarized beam is decomposed into.
    ///
    /// The two runs are incoherent: their ledgers and their Stokes vectors add.
    /// Nothing here averages them — that is the caller's, and
    /// `0.5·(s + p)` is what the scalar trace returns at a bare interface.
    ///
    /// # Errors
    /// As [`Tracer::trace_polarized`].
    fn trace_polarized_unpolarized(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        origins: PyReadonlyArray2<'_, f64>,
        directions: PyReadonlyArray2<'_, f64>,
        wavelength_nm: f64,
    ) -> PyResult<(Polarized, Polarized)> {
        let rays = crate::convert::rays(
            borrowed_rows(&origins, 3, "origins")?,
            borrowed_rows(&directions, 3, "directions")?,
            wavelength_nm,
            1.0,
        )?;
        let pair = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene).trace_polarized_unpolarized(&rays).map_err(error::waveguide)
            })
        })?;
        let pair = pair?;
        let (first, second): (Vec<PolarizedTraceResult>, Vec<PolarizedTraceResult>) = pair
            .into_iter()
            .map(|[s, p]| (s, p))
            .collect::<(Vec<_>, Vec<_>)>();
        Ok((Polarized::new(first, None), Polarized::new(second, None)))
    }

    /// Traces batches of rays until the eyebox map's estimated relative RMS error
    /// is at or below `target_rms`, or a cap is reached.
    ///
    /// This is the roulette that decides for itself how many rays it needs. Each
    /// batch is traced under a seed of its own — every batch is an independent
    /// estimate of the same map — and binned into a fresh copy of `eyebox`, so
    /// `eyebox` is a *definition* here and is left as it was. The mean and the
    /// estimated standard error of that mean are updated batch by batch, and once
    /// `min_batches` are in, the loop stops as soon as the standard error's
    /// relative RMS over the bins holding 1 % of the map is at or below the
    /// target. There is no reference map: the loop knows nothing but its own
    /// batches, which is what makes it usable where the deterministic trace is
    /// too expensive to be the answer.
    ///
    /// The rays of a batch are the first `batch_rays` of the bundle, cycled when
    /// the bundle is shorter, so every batch has the same launch composition and
    /// the spread between batches is the sampler's alone. Every traced ray is
    /// booked to field 0 and wavelength 0, so `eyebox` must hold one field and
    /// one wavelength.
    ///
    /// `min_batches` is what makes "met" mean something: the estimated standard
    /// error of `B` batches is itself a random variable with a relative 1σ of
    /// about `1/√(2(B − 1))` — 18 % at 16 batches, 13 % at 32 — so a target that
    /// exactly matches the achievable error is met on about half the runs. A
    /// setting below the trustworthiness the caller wants is allowed; it is their
    /// estimate to trust.
    ///
    /// The configuration must be a draw (`TraceConfig.draw`,
    /// `TraceConfig.roulette` or `TraceConfig.eyebox_aware`); add
    /// `with_eyebox(detector)` to have the look-ahead, which is worth an order of
    /// magnitude on a facet array.
    ///
    /// # Errors
    /// `ValueError` if a target setting is out of range, if the configuration is
    /// not a draw, or if `eyebox` is not a single field and wavelength;
    /// [`WaveguideError`][crate::error::WaveguideError] for a scene the engine
    /// refuses.
    #[pyo3(signature = (plate, origins, directions, wavelength_nm, eyebox, target_rms = 0.01, energy = 1.0, batch_rays = 25, min_batches = 16, max_rays = 100_000, max_time = None))]
    #[allow(clippy::too_many_arguments)]
    fn trace_to_target(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        origins: PyReadonlyArray2<'_, f64>,
        directions: PyReadonlyArray2<'_, f64>,
        wavelength_nm: f64,
        eyebox: &Eye,
        target_rms: f64,
        energy: f64,
        batch_rays: usize,
        min_batches: usize,
        max_rays: usize,
        max_time: Option<f64>,
    ) -> PyResult<Targeted> {
        let rays = crate::convert::rays(
            borrowed_rows(&origins, 3, "origins")?,
            borrowed_rows(&directions, 3, "directions")?,
            wavelength_nm,
            energy,
        )?;
        let target = target_error(target_rms, batch_rays, min_batches, max_rays, max_time)?;
        single_slot(eyebox)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_to_target(&rays, &eyebox.inner, &target)
                    .map_err(error::parameter)
            })
        })??;
        Ok(Targeted { inner: traced, bins: (eyebox.inner.bins_x, eyebox.inner.bins_y) })
    }

    /// [`Tracer::trace_to_target`] on the **field**, stopping on the map's `S₀`,
    /// the energy it delivers cell by cell.
    ///
    /// `jones` is carried through every batch, so this reaches a target for one
    /// input state; an unpolarized beam is the incoherent sum of the two states of
    /// an orthogonal pair, which is two loops and an addition. The accumulator is
    /// given a Stokes map whatever its definition was built with, and the estimate
    /// comes from `S₀` rather than from scalar branch weights.
    ///
    /// # Errors
    /// As [`Tracer::trace_to_target`], plus the polarized trace's own.
    #[pyo3(signature = (plate, origins, directions, wavelength_nm, eyebox, target_rms = 0.01, energy = 1.0, jones = (1.0, 0.0), batch_rays = 25, min_batches = 16, max_rays = 100_000, max_time = None))]
    #[allow(clippy::too_many_arguments)]
    fn trace_to_target_polarized(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        origins: PyReadonlyArray2<'_, f64>,
        directions: PyReadonlyArray2<'_, f64>,
        wavelength_nm: f64,
        eyebox: &Eye,
        target_rms: f64,
        energy: f64,
        jones: (f64, f64),
        batch_rays: usize,
        min_batches: usize,
        max_rays: usize,
        max_time: Option<f64>,
    ) -> PyResult<Targeted> {
        let rays = crate::convert::rays(
            borrowed_rows(&origins, 3, "origins")?,
            borrowed_rows(&directions, 3, "directions")?,
            wavelength_nm,
            energy,
        )?;
        let state = jones_vector(jones)?;
        let target = target_error(target_rms, batch_rays, min_batches, max_rays, max_time)?;
        single_slot(eyebox)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_to_target_polarized(&rays, &eyebox.inner, &state, &target)
                    .map_err(error::parameter)
            })
        })??;
        Ok(Targeted { inner: traced, bins: (eyebox.inner.bins_x, eyebox.inner.bins_y) })
    }
}

/// The target and its limits, as the engine's type.
///
/// # Errors
/// [`PyValueError`] for a setting the loop refuses; the engine checks the same
/// numbers, and checking them here names the argument rather than the field.
fn target_error(
    rms: f64,
    batch_rays: usize,
    min_batches: usize,
    max_rays: usize,
    max_time: Option<f64>,
) -> PyResult<SeqTargetError> {
    let mut target = SeqTargetError::new(rms);
    target.batch_rays = batch_rays;
    target.min_batches = min_batches;
    target.max_rays = max_rays;
    if let Some(seconds) = max_time {
        let time = Duration::try_from_secs_f64(seconds).map_err(|_| {
            PyValueError::new_err(format!(
                "a time cap is a finite, non-negative number of seconds, got {seconds}"
            ))
        })?;
        target.max_time = Some(time);
    }
    target.validate().map_err(error::parameter)?;
    Ok(target)
}

/// Rejects an accumulator a target loop cannot report on.
///
/// # Errors
/// [`PyValueError`] unless the eyebox holds one field and one wavelength — a
/// target loop books every ray to field 0 and wavelength 0, so the map it
/// reports is one slot, and a shaped array of several slots would say nothing —
/// and unless it is empty, because the loop bins into a *copy* of the definition
/// and keeps what the copy already held: an accumulator with a map in it would
/// offset every batch, and the mean it reported would be that offset plus the
/// estimate.
fn single_slot(eyebox: &Eye) -> PyResult<()> {
    if eyebox.inner.n_fields != 1 || eyebox.inner.n_wavelengths != 1 {
        return Err(PyValueError::new_err(format!(
            "a trace to a target books field 0 and wavelength 0 only; \
             the eyebox holds {} fields and {} wavelengths",
            eyebox.inner.n_fields, eyebox.inner.n_wavelengths
        )));
    }
    let binned = eyebox.inner.bins().iter().any(|bin| *bin != 0.0)
        || eyebox
            .inner
            .stokes_bins()
            .is_some_and(|cells| cells.iter().any(|cell| cell.s0 != 0.0));
    if binned {
        return Err(PyValueError::new_err(
            "a trace to a target bins into fresh copies of its eyebox, so the eyebox \
             it is given must be an empty definition; take a new one with \
             Eyebox.new (or from_source) and accumulate nothing into it",
        ));
    }
    Ok(())
}

/// The four channels of one accumulator map, `S0` through `S3`.
type StokesMaps = (
    Py<PyArray2<f64>>,
    Py<PyArray2<f64>>,
    Py<PyArray2<f64>>,
    Py<PyArray2<f64>>,
);

/// One Stokes channel of an accumulator map, as a `bins_y × bins_x` array.
///
/// # Errors
/// [`WaveguideError`][crate::error::WaveguideError] when the map's length is not
/// the grid's.
fn stokes_channel(
    py: Python<'_>,
    cells: &[Stokes],
    bins_x: usize,
    bins_y: usize,
    pick: fn(&Stokes) -> f64,
    what: &str,
) -> PyResult<Py<PyArray2<f64>>> {
    let values: Vec<f64> = cells.iter().map(pick).collect();
    numpy::ndarray::Array2::from_shape_vec((bins_y, bins_x), values)
        .map(|array| array.into_pyarray(py).unbind())
        .map_err(|error| error::waveguide(format!("{what}: {error}")))
}

/// The `(s, p)` amplitudes Python passed, as the engine's Jones vector.
///
/// # Errors
/// [`CoreError`][crate::error::CoreError] for a component that is not finite.
fn jones_vector(jones: (f64, f64)) -> PyResult<JonesVector> {
    if !jones.0.is_finite() || !jones.1.is_finite() {
        return Err(error::argument(format!(
            "the Jones amplitudes must be finite, got {jones:?}"
        )));
    }
    Ok(JonesVector::from_sp(Index::new(jones.0, 0.0), Index::new(jones.1, 0.0)))
}

/// Runs `body` on the scene of a `Plate`, a `Cascade` or a `FacetArray`.
fn with_scene<T>(    plate: &Bound<'_, PyAny>,
    body: impl FnOnce(&Scene) -> T,
) -> PyResult<T> {
    if let Ok(plate) = plate.extract::<PyRef<'_, Plate>>() {
        return Ok(body(plate.scene()));
    }
    if let Ok(cascade) = plate.extract::<PyRef<'_, Cascade>>() {
        return Ok(body(cascade.scene()));
    }
    if let Ok(array) = plate.extract::<PyRef<'_, crate::facets::FacetArray>>() {
        return Ok(body(array.scene()));
    }
    Err(error::argument(
        "expected a Plate, a Cascade or a FacetArray from a waveguide builder",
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

    /// Bins a batch traced from explicit rays, as field 0 and wavelength 0.
    ///
    /// `Tracer.trace` takes origins and directions, not a source grid, so its
    /// batch carries no field or wavelength index; this is the door for it. Use
    /// [`Eye::accumulate`] when the rays came from a `SourceGrid` and the map is
    /// per field and per wavelength.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a scene the engine
    /// refuses.
    fn accumulate_rays(&mut self, plate: &Bound<'_, PyAny>, batch: &Batch) -> PyResult<()> {
        with_scene(plate, |scene| -> PyResult<()> {
            for result in &batch.results {
                self.inner.accumulate(scene, result, 0, 0).map_err(error::waveguide)?;
            }
            Ok(())
        })?
    }

    /// Bins a batch traced polarized, so each cell also collects a Stokes vector.
    ///
    /// The accumulator must have been built with [`Eye::with_stokes`], which is
    /// what makes [`Eye::stokes_map`] non-empty. Use the batch from
    /// `Tracer.trace_polarized_source`; a scalar batch carries no field to bin and
    /// is refused.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] when the batch carries no
    /// source indices, or the arrays disagree in length.
    fn accumulate_polarized(
        &mut self,
        plate: &Bound<'_, PyAny>,
        batch: &Polarized,
    ) -> PyResult<()> {
        let Some(sources) = &batch.sources else {
            return Err(error::argument(
                "an eyebox bins a batch traced from a source grid; \
                 use Tracer.trace_polarized_source",
            ));
        };
        let result = with_scene(plate, |scene| {
            self.inner.accumulate_batch(scene, sources, &batch.traces)
        })?;
        result.map_err(error::waveguide)?;
        Ok(())
    }

    /// Bins a polarized batch traced from explicit rays, as field 0 and wavelength
    /// 0: [`Eye::accumulate_rays`] for a field trace.
    ///
    /// The accumulator must have been built with [`Eye::with_stokes`], as for
    /// [`Eye::accumulate_polarized`].
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a scene the engine
    /// refuses.
    fn accumulate_polarized_rays(
        &mut self,
        plate: &Bound<'_, PyAny>,
        batch: &Polarized,
    ) -> PyResult<()> {
        with_scene(plate, |scene| -> PyResult<()> {
            for trace in &batch.traces {
                self.inner.accumulate(scene, trace, 0, 0).map_err(error::waveguide)?;
            }
            Ok(())
        })?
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

    /// The Stokes maps of one field and wavelength, `S0` through `S3`.
    ///
    /// Each is a `bins_y × bins_x` array like [`Eye::map`], and `S0` is the
    /// energy map cell for cell. `None` when the accumulator was built without
    /// [`Eye::with_stokes`].
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn stokes_map(
        &self,
        py: Python<'_>,
        field: usize,
        wavelength: usize,
    ) -> PyResult<Option<StokesMaps>> {
        let Some(cells) = self.inner.stokes_map(field, wavelength).map_err(error::waveguide)? else {
            return Ok(None);
        };
        let (bins_x, bins_y) = (self.inner.bins_x, self.inner.bins_y);
        let channel = |pick: fn(&Stokes) -> f64, what: &str| {
            stokes_channel(py, cells, bins_x, bins_y, pick, what)
        };
        Ok(Some((
            channel(|cell| cell.s0, "the S₀ map")?,
            channel(|cell| cell.s1, "the S₁ map")?,
            channel(|cell| cell.s2, "the S₂ map")?,
            channel(|cell| cell.s3, "the S₃ map")?,
        )))
    }

    /// The Stokes vector of everything delivered to the eyebox for one field and
    /// wavelength, summed over the cells: `(S0, S1, S2, S3)`, `S0` being the
    /// energy inside the extent.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn stokes_total(
        &self,
        field: usize,
        wavelength: usize,
    ) -> PyResult<Option<(f64, f64, f64, f64)>> {
        let total = self.inner.stokes_total(field, wavelength).map_err(error::waveguide)?;
        Ok(total.map(|stokes| (stokes.s0, stokes.s1, stokes.s2, stokes.s3)))
    }

    /// The degree of polarization of everything delivered for one field and
    /// wavelength, in `[0, 1]`; `None` without a Stokes map or with nothing
    /// delivered.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn polarization_degree(&self, field: usize, wavelength: usize) -> PyResult<Option<f64>> {
        self.inner.polarization_degree(field, wavelength).map_err(error::waveguide)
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
    m.add_class::<Wall>()?;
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
    m.add_class::<Targeted>()?;
    m.add_class::<Eye>()?;
    m.add_class::<Step>()?;
    m.add_class::<Record>()?;
    m.add_class::<Polarized>()?;
    Ok(())
}
