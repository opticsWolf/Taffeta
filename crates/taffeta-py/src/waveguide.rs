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

use numpy::{IntoPyArray, PyArray2, PyArray3, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use taffeta::color::Observer;
use taffeta::core::coating::IdealCoating;
use taffeta::core::fresnel::Index;
use taffeta::core::geometry::Conic;
use taffeta::core::interaction::{Absorbing, BranchKind};
use taffeta::core::material::Constant;
use taffeta::core::nalgebra::Complex;
use taffeta::core::polarization::{JonesVector, Stokes};
use taffeta::core::snell::Side;
use taffeta::core::{Aperture as CoreAperture, Frame, Surface, Vec3};
use taffeta::waveguide::cv::{
    ControlMap as SeqControlMap, CvCoefficient as SeqCvCoefficient, CvTrace as SeqCvTrace,
    CvVarianceRatio as SeqCvVarianceRatio,
};
use taffeta::waveguide::eyebox::{
    Eyebox as SeqEyebox, Uniformity as SeqUniformity, UniformityEstimate as SeqUniformityEstimate,
    UniformityMetric as SeqUniformityMetric, pupil_power_from_map as seq_pupil_power_from_map,
    pupil_sweep_from_map as seq_pupil_sweep_from_map,
};
use taffeta::waveguide::guide::RouletteGuide as SeqRouletteGuide;
use taffeta::waveguide::hero::{
    DispersionPolicy as SeqDispersionPolicy, HeroConfig as SeqHeroConfig, HeroDensity as SeqHeroDensity,
    HeroImportance as SeqHeroImportance, HeroRay as SeqHeroRay, HeroTraceResult as SeqHeroTraceResult,
};
use taffeta::waveguide::path::{PathRecord as SeqPathRecord, PathStep as SeqPathStep};
use taffeta::waveguide::plate::{
    Cascade as SeqCascade, CascadeBuilder as SeqCascadeBuilder, Edge as SeqEdge, EdgeWalls, Face as SeqFace,
    MirrorSpec as SeqMirror, Plate as SeqPlate, SlabBuilder as SeqSlabBuilder, WallBehaviour as SeqWallBehaviour,
};
use taffeta::waveguide::scene::{Scene, SceneSurface};
use taffeta::waveguide::source::{
    FieldDomain as SeqFieldDomain, FieldGrid, PupilDomain as SeqPupilDomain, PupilGrid, SourceGrid, SourceRay,
    StochasticSource as SeqStochasticSource, WavelengthDomain as SeqWavelengthDomain,
};
use taffeta::waveguide::trace::{
    CutoffPolicy as SeqCutoffPolicy, CutoffReference as SeqCutoffReference, PolarizedTraceResult,
    RouletteSampling as SeqRouletteSampling, SampledPosition as SeqSampledPosition, SampledTrace as SeqSampledTrace,
    StopMetric as SeqStopMetric, StopRule as SeqStopRule, TargetError as SeqTargetError,
    TargetOutcome as SeqTargetOutcome, TargetedTrace as SeqTargetedTrace, TraceConfig, TraceMode, TraceResult,
    Tracer as SeqTracer,
};
use taffeta::waveguide::weight_window::{
    DEFAULT_MAX_SPLITS, DEFAULT_MIN_SURVIVAL, DEFAULT_TARGET_FRACTION, DEFAULT_WINDOW_SIZE,
    GuideAdjointImportance as SeqGuideAdjointImportance, WeightWindowConfig as SeqWeightWindowConfig,
};
use taffeta::waveguide::{GratingSpec as SeqGratingSpec, SubBin};

use crate::coatings::{Coat, CoatingSide};
use crate::convert::{array1, array1_i64, array2, array2_flat, borrowed_rows};
use crate::error;
use crate::irradiance::{
    BatchIrradianceEstimate, DifferentialEstimator, IrradianceMap, MapGrid, SubBin as PySubBin, extract_estimator,
};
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

    /// The wrapper around an engine edge, for a builder in another module.
    pub(crate) fn from_engine(inner: SeqEdge) -> Self {
        Self { inner }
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

impl Shaped {
    /// The engine's aperture.
    pub(crate) fn engine(&self) -> CoreAperture {
        self.inner.clone()
    }
}

#[pymethods]
impl Shaped {
    /// A rectangle `half_width × half_height` about the local origin.
    #[staticmethod]
    fn rectangular(half_width_mm: f64, half_height_mm: f64) -> Self {
        Self {
            inner: CoreAperture::rectangular(half_width_mm, half_height_mm),
        }
    }

    /// A disc of the given radius about the local origin.
    #[staticmethod]
    fn circular(radius_mm: f64) -> Self {
        Self {
            inner: CoreAperture::circular(radius_mm),
        }
    }

    /// The same shape, moved to `(x_mm, y_mm)`.
    #[must_use]
    fn decentered(&self, x_mm: f64, y_mm: f64) -> Self {
        Self {
            inner: self.inner.clone().decentered(x_mm, y_mm),
        }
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
    fn new(footprint: &Shaped, period_mm: f64, azimuth_rad: f64, orders: Vec<(i32, f64)>) -> PyResult<Self> {
        Ok(Self {
            inner: SeqGratingSpec::with_table(footprint.inner.clone(), period_mm, azimuth_rad, orders)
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
        Self {
            inner: SeqWallBehaviour::Absorbing,
        }
    }

    /// Polished: a plain refractive face, so a ray below the critical angle
    /// refracts out of the plate and one above it reflects by total internal
    /// reflection and keeps going.
    #[staticmethod]
    fn polished() -> Self {
        Self {
            inner: SeqWallBehaviour::Polished,
        }
    }

    /// Coated: the split between reflection and transmission is the coating's,
    /// and the light it reflects stays in the plate.
    ///
    /// The stack is listed **from the plate's side** by default, which is the
    /// inside of the rim: `side` says so explicitly, and
    /// `CoatingSide.back()` is the reading for a stack written from outside.
    #[staticmethod]
    #[pyo3(signature = (coating, side = None))]
    fn coated(coating: &Coat, side: Option<&CoatingSide>) -> Self {
        let engine = coating.engine();
        Self {
            inner: match side {
                Some(side) => SeqWallBehaviour::coated_from(side.engine(), engine),
                None => SeqWallBehaviour::coated(engine),
            },
        }
    }

    /// The side the stack is listed from, or `None` for a wall with no stack.
    #[getter]
    fn side(&self) -> Option<CoatingSide> {
        self.inner.side().map(CoatingSide::from_engine)
    }

    /// The same behaviour with its stack listed from `side`.
    fn with_side(&self, side: &CoatingSide) -> Self {
        Self {
            inner: self.inner.clone().with_side(side.engine()),
        }
    }

    /// Mirrored: an ideal reflector, `R = 1` at every angle, wavelength and
    /// polarization, so the ray leaves by specular reflection and nothing is
    /// lost here. A pentaprism's two reflecting faces need this: they are met
    /// at 22.5°, far below the critical angle.
    #[staticmethod]
    fn mirror() -> Self {
        Self {
            inner: SeqWallBehaviour::Mirror,
        }
    }

    /// An opaque coated reflector: a `MetalMirror`, a `Coating` or a `CoatingLut`.
    /// What it does not reflect is absorbed.
    ///
    /// The stack is listed from the inside unless `side` says otherwise.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for anything that is not a coating.
    #[staticmethod]
    #[pyo3(signature = (coating, side = None))]
    fn coated_mirror(coating: &Bound<'_, PyAny>, side: Option<&CoatingSide>) -> PyResult<Self> {
        Ok(Self {
            inner: SeqWallBehaviour::CoatedMirror {
                coating: crate::reweight::any_coating(coating)?,
                side: side.map_or(taffeta::core::CoatingSide::Front, CoatingSide::engine),
            },
        })
    }

    /// `"absorbing"`, `"polished"`, `"coated"`, `"mirror"`, or `"coated_mirror"`.
    #[getter]
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqWallBehaviour::Absorbing => "absorbing",
            SeqWallBehaviour::Polished => "polished",
            SeqWallBehaviour::Coated { .. } => "coated",
            SeqWallBehaviour::Mirror => "mirror",
            SeqWallBehaviour::CoatedMirror { .. } => "coated_mirror",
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
        Self {
            inner: EdgeWalls::open(),
        }
    }

    /// Blackened walls: energy stops there and is booked as edge loss.
    #[staticmethod]
    fn absorbing() -> Self {
        Self {
            inner: EdgeWalls::absorbing(),
        }
    }

    /// Polished walls: total internal reflection keeps the light guided.
    #[staticmethod]
    fn polished() -> Self {
        Self {
            inner: EdgeWalls::polished(),
        }
    }

    /// All four walls carrying the same coating.
    #[staticmethod]
    fn coated(coating: &Coat) -> Self {
        Self {
            inner: EdgeWalls::coated(coating.engine()),
        }
    }

    /// The same walls with `edge`'s behaviour replaced, and the others kept.
    ///
    /// This is the per-edge rim: `EdgeWalls.polished().edge(Edge.minus_x(),
    /// WallBehaviour.absorbing())` polishes three edges and blackens one.
    fn edge(&self, edge: &Edge, behaviour: &Wall) -> Self {
        Self {
            inner: self.inner.clone().edge(edge.inner, behaviour.inner()),
        }
    }

    /// What one edge does, using the same labels as `WallBehaviour.kind`.
    fn behaviour(&self, edge: &Edge) -> &'static str {
        match self.inner.behaviour(edge.inner) {
            SeqWallBehaviour::Absorbing => "absorbing",
            SeqWallBehaviour::Polished => "polished",
            SeqWallBehaviour::Coated { .. } => "coated",
            SeqWallBehaviour::Mirror => "mirror",
            SeqWallBehaviour::CoatedMirror { .. } => "coated_mirror",
        }
    }

    /// The same walls with `edge` left without a wall, and the others kept.
    ///
    /// This is how an end face a part goes on is cleared: the rim stays shut on
    /// the other three sides and the fourth has no wall for a ray to cross, which
    /// is where `FacetArray.attach` puts an in-coupling prism. (A `Plate` and a
    /// `Cascade` publish their walls as a flat list, so both refuse a rim with a
    /// hole in it; only a `FacetArray` keeps a slot per edge.)
    fn open_edge(&self, edge: &Edge) -> Self {
        Self {
            inner: self.inner.clone().open_edge(edge.inner),
        }
    }

    /// Whether one edge has no wall.
    fn edge_is_open(&self, edge: &Edge) -> bool {
        self.inner.edge_is_open(edge.inner)
    }

    /// Whether the slab outline is open, i.e. there are no edge surfaces at all.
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
                SeqWallBehaviour::Coated { .. } => "coated",
                SeqWallBehaviour::Mirror => "mirror",
                SeqWallBehaviour::CoatedMirror { .. } => "coated_mirror",
            })
            .collect();
        let listed: Vec<String> = edges
            .iter()
            .zip(&behaviours)
            .map(|(edge, behaviour)| format!("{edge}={behaviour}"))
            .collect();
        let open = SeqEdge::ALL
            .into_iter()
            .filter(|edge| self.inner.edge_is_open(*edge))
            .count();
        let shape = match open {
            0 => "closed",
            4 => "open",
            _ => "partly open",
        };
        format!(
            "<EdgeWalls {shape}{}>",
            listed.iter().map(|entry| format!(" {entry}")).collect::<String>()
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
///
/// It is a plane at `z_mm` in the plate's own frame, windowed to the rectangle
/// asked for, absorbing, and marked as a detector so an eyebox can bin it. The
/// three tilt angles turn the plane about its own centre, which is what a real
/// eye relief plane or a camera sensor mounted off-normal needs; their
/// convention is the engine's (`Frame.from_tilts_deg`), so a tilt about `y`
/// leans the plane's normal toward `x`.
#[pyclass(module = "taffeta", name = "Detector", frozen)]
#[derive(Clone)]
pub struct Detector {
    /// The name the surface is labelled with.
    name: String,
    /// Offset of the plane's centre along the plate's `x` and `y`, mm.
    offset_mm: (f64, f64),
    /// Distance along the plate's `z`, mm.
    z_mm: f64,
    /// Window half-width in mm.
    half_width_mm: f64,
    /// Window half-height in mm.
    half_height_mm: f64,
    /// Window centre along `x`, mm.
    center_x_mm: f64,
    /// Euler tilts of the plane about global x, y and z, in degrees.
    tilt_deg: (f64, f64, f64),
    /// The plane, or the conic of a curved detector.
    shape: Conic,
}

#[pymethods]
impl Detector {
    #[new]
    #[pyo3(signature = (name, z_mm, half_width_mm, half_height_mm, center_x_mm = 0.0, tilt_x_deg = 0.0, tilt_y_deg = 0.0, tilt_z_deg = 0.0))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        name: &str,
        z_mm: f64,
        half_width_mm: f64,
        half_height_mm: f64,
        center_x_mm: f64,
        tilt_x_deg: f64,
        tilt_y_deg: f64,
        tilt_z_deg: f64,
    ) -> Self {
        Self {
            name: name.to_string(),
            offset_mm: (0.0, 0.0),
            z_mm,
            half_width_mm,
            half_height_mm,
            center_x_mm,
            tilt_deg: (tilt_x_deg, tilt_y_deg, tilt_z_deg),
            shape: Conic::plane(),
        }
    }

    /// A detector whose centre is anywhere in the scene, mm.
    ///
    /// The tilts turn the plane about that centre, as in the constructor. A
    /// prism's exit beam needs this: `tilt_deg=(0, -90, 0)` faces a beam along
    /// `-x`.
    #[staticmethod]
    #[pyo3(signature = (name, origin_mm, half_width_mm, half_height_mm, tilt_deg = (0.0, 0.0, 0.0)))]
    fn at(
        name: &str,
        origin_mm: (f64, f64, f64),
        half_width_mm: f64,
        half_height_mm: f64,
        tilt_deg: (f64, f64, f64),
    ) -> Self {
        Self {
            name: name.to_string(),
            offset_mm: (origin_mm.0, origin_mm.1),
            z_mm: origin_mm.2,
            half_width_mm,
            half_height_mm,
            center_x_mm: 0.0,
            tilt_deg,
            shape: Conic::plane(),
        }
    }

    /// The same detector curved to a conic of revolution about its axis.
    ///
    /// The vertex stays where the plane's centre was. `radius_mm` is positive when
    /// the centre of curvature lies on the detector's `+z` side, so light along
    /// `+z` meets a concave detector for a negative radius, as in an eye.
    /// `conic_constant` is 0 for a sphere. The surface ends where its slope is
    /// vertical: a sphere is at most a hemisphere. The window is measured in the
    /// plane of the vertex.
    ///
    /// Interference needs a flat detector: `CoherenceDetector` refuses a curved
    /// one, and so does `BeamTracer`.
    ///
    /// # Errors
    /// `CoreError` for a radius that is zero or not a number.
    #[pyo3(signature = (radius_mm, conic_constant = 0.0))]
    fn with_curvature(&self, radius_mm: f64, conic_constant: f64) -> PyResult<Self> {
        Ok(Self {
            shape: Conic::from_radius(radius_mm, conic_constant).map_err(error::core)?,
            ..self.clone()
        })
    }

    /// The radius of curvature at the vertex in mm; infinite for a plane.
    #[getter]
    fn radius_mm(&self) -> f64 {
        if self.shape.curvature == 0.0 {
            f64::INFINITY
        } else {
            1.0 / self.shape.curvature
        }
    }

    /// The conic constant; 0 for a sphere and for a plane.
    #[getter]
    fn conic_constant(&self) -> f64 {
        self.shape.conic_constant
    }

    /// The centre the plane is turned about, `(x_mm, y_mm, z_mm)`.
    #[getter]
    fn origin_mm(&self) -> (f64, f64, f64) {
        (self.offset_mm.0, self.offset_mm.1, self.z_mm)
    }

    /// The Euler tilts of the plane, `(x_deg, y_deg, z_deg)`.
    #[getter]
    fn tilt_deg(&self) -> (f64, f64, f64) {
        self.tilt_deg
    }

    fn __repr__(&self) -> String {
        let (x, y, z) = self.tilt_deg;
        if self.offset_mm != (0.0, 0.0) {
            return format!(
                "<Detector {:?} at {:?} mm, {}×{} mm, tilted {x} {y} {z}°>",
                self.name,
                self.origin_mm(),
                2.0 * self.half_width_mm,
                2.0 * self.half_height_mm
            );
        }
        if x == 0.0 && y == 0.0 && z == 0.0 {
            return format!(
                "<Detector {:?} at z={} mm, {}×{} mm>",
                self.name,
                self.z_mm,
                2.0 * self.half_width_mm,
                2.0 * self.half_height_mm
            );
        }
        format!(
            "<Detector {:?} at z={} mm, {}×{} mm, tilted {} {} {}°>",
            self.name,
            self.z_mm,
            2.0 * self.half_width_mm,
            2.0 * self.half_height_mm,
            x,
            y,
            z
        )
    }
}

impl Detector {
    /// The scene surface this detector is: a plane or conic that absorbs, in air, marked
    /// as a detector and windowed to the rectangle asked for.
    pub(crate) fn surface(&self) -> PyResult<SceneSurface> {
        let origin = Vec3::new(self.offset_mm.0, self.offset_mm.1, self.z_mm);
        let (tilt_x, tilt_y, tilt_z) = self.tilt_deg;
        // A plain translation is the old surface bit for bit; the tilt only
        // enters the frame when it is asked for.
        let frame = if tilt_x == 0.0 && tilt_y == 0.0 && tilt_z == 0.0 {
            Frame::translation(origin).map_err(error::core)?
        } else {
            Frame::from_tilts_deg(origin, tilt_x, tilt_y, tilt_z).map_err(error::core)?
        };
        let surface = Surface::new(Arc::new(self.shape), Arc::new(Absorbing))
            .with_frame(frame)
            .with_aperture(
                CoreAperture::rectangular(self.half_width_mm, self.half_height_mm).decentered(self.center_x_mm, 0.0),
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
            inner: SeqSlabBuilder::new(plate.handle(), ambient.handle(), thickness_mm).map_err(error::waveguide)?,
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
        Self {
            inner: self.inner.clone().region(face.inner, spec.inner.clone()),
        }
    }

    /// The rim treatment; absorbing by default.
    #[must_use]
    fn walls(&self, walls: &Walls) -> Self {
        Self {
            inner: self.inner.clone().walls(walls.inner.clone()),
        }
    }

    /// Solves one stack on both large faces instead of Fresnel, each listed from
    /// **its own face's front**: the bottom face's front is the ambient side and
    /// the top face's is the plate's inside.
    #[must_use]
    fn coat_faces(&self, coating: &Coat) -> Self {
        Self {
            inner: self.inner.clone().coat_faces(coating.engine()),
        }
    }

    /// Solves a stack on the bottom face only, **listed from the ambient side**.
    #[must_use]
    fn coat_bottom(&self, coating: &Coat) -> Self {
        Self {
            inner: self.inner.clone().coat_bottom(coating.engine()),
        }
    }

    /// Solves a stack on the top face only, **listed from the ambient side**: the
    /// reversal the top face's frame needs is applied for you.
    #[must_use]
    fn coat_top(&self, coating: &Coat) -> Self {
        Self {
            inner: self.inner.clone().coat_top(coating.engine()),
        }
    }

    /// The name prefix of the built surfaces.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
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
        Ok(Plate {
            inner: Owner::Plate(plate),
            bottom,
            top,
            thickness_mm,
            walls,
        })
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
    #[pyo3(signature = (center_mm, half_width_mm, half_height_mm, tilt_deg = (0.0, 0.0, 0.0), side = None))]
    fn new(
        center_mm: (f64, f64, f64),
        half_width_mm: f64,
        half_height_mm: f64,
        tilt_deg: (f64, f64, f64),
        side: Option<&CoatingSide>,
    ) -> PyResult<Self> {
        let mirror = SeqMirror::new(
            Vec3::new(center_mm.0, center_mm.1, center_mm.2),
            half_width_mm,
            half_height_mm,
            tilt_deg,
            Arc::new(IdealCoating::splitter(1.0)),
        )
        .map_err(error::waveguide)?;
        Ok(Self {
            inner: match side {
                Some(side) => mirror.with_side(side.engine()),
                None => mirror,
            },
        })
    }

    /// The side the mirror's stack is listed from: `front` is the side the
    /// mirror's tilted normal points away from, and `back` the side it points to.
    #[getter]
    fn side(&self) -> CoatingSide {
        CoatingSide::from_engine(self.inner.side)
    }

    /// The same mirror with its stack listed from `side`; the tilts do not move.
    #[must_use]
    fn with_side(&self, side: &CoatingSide) -> Self {
        Self {
            inner: self.inner.clone().with_side(side.engine()),
        }
    }

    /// A tilt of the mirror's frame, in degrees.
    #[must_use]
    fn tilted(&self, x_deg: f64, y_deg: f64, z_deg: f64) -> Self {
        Self {
            inner: SeqMirror {
                tilt_deg: (x_deg, y_deg, z_deg),
                ..self.inner.clone()
            },
        }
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
        Self {
            inner: SeqMirror {
                coating: coating.engine(),
                ..self.inner.clone()
            },
        }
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
            inner: SeqCascadeBuilder::new(plate.handle(), ambient.handle(), thickness_mm).map_err(error::waveguide)?,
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
        Self {
            inner: self.inner.clone().mirror(spec.inner.clone()),
        }
    }

    /// The rim treatment.
    #[must_use]
    fn walls(&self, walls: &Walls) -> Self {
        Self {
            inner: self.inner.clone().walls(walls.inner.clone()),
        }
    }

    /// Solves one stack on both large faces instead of Fresnel, each listed from
    /// **its own face's front**: the bottom face's front is the ambient side and
    /// the top face's is the plate's inside.
    #[must_use]
    fn coat_faces(&self, coating: &Coat) -> Self {
        Self {
            inner: self.inner.clone().coat_faces(coating.engine()),
        }
    }

    /// Solves a stack on the bottom face only, **listed from the ambient side**.
    #[must_use]
    fn coat_bottom(&self, coating: &Coat) -> Self {
        Self {
            inner: self.inner.clone().coat_bottom(coating.engine()),
        }
    }

    /// Solves a stack on the top face only, **listed from the ambient side**: the
    /// reversal the top face's frame needs is applied for you.
    #[must_use]
    fn coat_top(&self, coating: &Coat) -> Self {
        Self {
            inner: self.inner.clone().coat_top(coating.engine()),
        }
    }

    /// The name prefix of the built surfaces.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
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
        Ok(Cascade {
            inner: Owner::Cascade(cascade),
            bottom,
            top,
            mirrors,
            walls,
        })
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
            inner: self
                .inner
                .clone()
                .with_fields(fields.inner.clone())
                .map_err(error::waveguide)?,
        })
    }

    /// The pupil footprint.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a footprint that is
    /// not usable.
    fn with_pupil(&self, pupil: &Pupil) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_pupil(pupil.inner.clone())
                .map_err(error::waveguide)?,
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
        Self {
            inner: FieldGrid::axial(),
        }
    }

    /// `count` fields spread over `±half_angle_rad` in x.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a count of zero or a
    /// non-finite angle.
    #[staticmethod]
    fn symmetric_x(half_angle_rad: f64, count: usize) -> PyResult<Self> {
        Ok(Self {
            inner: FieldGrid::symmetric_x(half_angle_rad, count).map_err(error::waveguide)?,
        })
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
        Self {
            inner: PupilGrid::point(),
        }
    }

    /// A `nx × ny` rectangle.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a size or count that
    /// is not usable.
    #[staticmethod]
    fn square(half_width_mm: f64, half_height_mm: f64, nx: usize, ny: usize) -> PyResult<Self> {
        Ok(Self {
            inner: PupilGrid::square(half_width_mm, half_height_mm, nx, ny).map_err(error::waveguide)?,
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

/// Where a stochastic source's pupil points land.
///
/// Both maps are measure-preserving and rejection-free, so a Sobol point is still
/// a stratified point after the map: 64 rays cover the disc evenly instead of
/// clumping at its centre, which is what lets a sampled loop reach a target in
/// fewer rays than a grid.
#[pyclass(module = "taffeta", name = "PupilDomain", frozen)]
#[derive(Clone, Copy)]
pub struct LaunchPupil {
    /// The engine's domain.
    inner: SeqPupilDomain,
}

#[pymethods]
impl LaunchPupil {
    /// A circular pupil of `radius_mm`, uniform in area (Shirley–Chiu).
    #[staticmethod]
    fn disk(radius_mm: f64) -> Self {
        Self {
            inner: SeqPupilDomain::Disk { radius_mm },
        }
    }

    /// The rectangle `[-half_x, half_x] × [-half_y, half_y]` in mm.
    #[staticmethod]
    fn rectangle(half_x_mm: f64, half_y_mm: f64) -> Self {
        Self {
            inner: SeqPupilDomain::Rectangle { half_x_mm, half_y_mm },
        }
    }

    /// `"disk"` or `"rectangle"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqPupilDomain::Disk { .. } => "disk",
            SeqPupilDomain::Rectangle { .. } => "rectangle",
        }
    }

    /// Whether two domains are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match self.inner {
            SeqPupilDomain::Disk { radius_mm } => {
                format!("<PupilDomain disk radius {radius_mm} mm>")
            }
            SeqPupilDomain::Rectangle { half_x_mm, half_y_mm } => {
                format!("<PupilDomain rectangle {half_x_mm}×{half_y_mm} mm>")
            }
        }
    }
}

impl LaunchPupil {
    /// The engine's domain.
    fn engine(&self) -> SeqPupilDomain {
        self.inner
    }
}

/// Where a stochastic source's field points land.
///
/// A cone is uniform in projected solid angle, and a rectangle is uniform in the
/// angular offsets it maps through `tan`: both are the measure a radiometric
/// average wants, not the one a linear sweep of angles gives.
#[pyclass(module = "taffeta", name = "FieldDomain", frozen)]
#[derive(Clone, Copy)]
pub struct LaunchField {
    /// The engine's domain.
    inner: SeqFieldDomain,
}

#[pymethods]
impl LaunchField {
    /// A cone of half-angle `half_angle_rad` about the source's forward axis.
    #[staticmethod]
    fn cone(half_angle_rad: f64) -> Self {
        Self {
            inner: SeqFieldDomain::Cone { half_angle_rad },
        }
    }

    /// Angular offsets `±half_x_rad` and `±half_y_rad` in the source's own frame.
    #[staticmethod]
    fn rectangle(half_x_rad: f64, half_y_rad: f64) -> Self {
        Self {
            inner: SeqFieldDomain::Rectangle { half_x_rad, half_y_rad },
        }
    }

    /// `"cone"` or `"rectangle"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqFieldDomain::Cone { .. } => "cone",
            SeqFieldDomain::Rectangle { .. } => "rectangle",
        }
    }

    /// Whether two domains are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match self.inner {
            SeqFieldDomain::Cone { half_angle_rad } => {
                format!("<FieldDomain cone half-angle {half_angle_rad} rad>")
            }
            SeqFieldDomain::Rectangle { half_x_rad, half_y_rad } => {
                format!("<FieldDomain rectangle {half_x_rad}×{half_y_rad} rad>")
            }
        }
    }
}

impl LaunchField {
    /// The engine's domain.
    fn engine(&self) -> SeqFieldDomain {
        self.inner
    }
}

/// The wavelength distribution of a stochastic source.
///
/// `fixed` is one wavelength and `band` is uniform over an interval. `spectrum`
/// inverts a tabulated density exactly, so a sampled band carries a phosphor's
/// or an LED's measured shape rather than a rectangle of it.
#[pyclass(module = "taffeta", name = "WavelengthDomain", frozen)]
#[derive(Clone)]
pub struct LaunchWavelength {
    /// The engine's domain.
    pub(crate) inner: SeqWavelengthDomain,
}

#[pymethods]
impl LaunchWavelength {
    /// A single vacuum wavelength, nm.
    #[staticmethod]
    fn fixed(wavelength_nm: f64) -> Self {
        Self {
            inner: SeqWavelengthDomain::Fixed(wavelength_nm),
        }
    }

    /// A uniform band `[min_nm, max_nm)`, nm.
    #[staticmethod]
    fn band(min_nm: f64, max_nm: f64) -> Self {
        Self {
            inner: SeqWavelengthDomain::Band { min_nm, max_nm },
        }
    }

    /// A tabulated :class:`Spectrum`, sampled through its inverse CDF.
    #[staticmethod]
    fn spectrum(spectrum: &crate::sampling::Spectrum) -> Self {
        Self {
            inner: SeqWavelengthDomain::Spectrum(spectrum.inner().clone()),
        }
    }

    /// A multi-line :class:`SpectralSource`, sampled through its continuous
    /// inverse CDF.
    #[staticmethod]
    fn spectral(source: &crate::sampling::SpectralSource) -> Self {
        Self {
            inner: SeqWavelengthDomain::Spectral(source.inner().clone()),
        }
    }

    /// `"fixed"`, `"band"`, `"spectrum"` or `"spectral"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqWavelengthDomain::Fixed(_) => "fixed",
            SeqWavelengthDomain::Band { .. } => "band",
            SeqWavelengthDomain::Spectrum(_) => "spectrum",
            SeqWavelengthDomain::Spectral(_) => "spectral",
        }
    }

    /// Whether two domains are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match &self.inner {
            SeqWavelengthDomain::Fixed(nm) => {
                format!("<WavelengthDomain fixed {nm} nm>")
            }
            SeqWavelengthDomain::Band { min_nm, max_nm } => {
                format!("<WavelengthDomain band {min_nm} to {max_nm} nm>")
            }
            SeqWavelengthDomain::Spectrum(spectrum) => {
                let (low, high) = spectrum.bounds();
                format!("<WavelengthDomain spectrum {low} to {high} nm>")
            }
            SeqWavelengthDomain::Spectral(src) => {
                let (low, high) = src.bounds();
                format!(
                    "<WavelengthDomain spectral {} lines, {low:.1} to {high:.1} nm>",
                    src.lines().len()
                )
            }
        }
    }
}

impl LaunchWavelength {
    /// The engine's domain.
    fn engine(&self) -> SeqWavelengthDomain {
        self.inner.clone()
    }
}

/// A continuous stochastic source over pupil, field and wavelength.
///
/// Each ray takes one five-dimensional point from the sequence: two numbers for
/// the pupil, two for the field angle and one for the wavelength. That is what
/// makes it a Monte Carlo source rather than a grid: the first `2^m` points of a
/// Sobol scramble are stratified in all five dimensions at once, so a batch of
/// 256 covers the launch space far more evenly than a 5 × 5 × 3 grid of the same
/// count, and it is what "N rays from the source" then honestly means.
///
/// The class is immutable: every `with_*` returns a new source, as the builders
/// do. `Sequence.sobol()` is the default because a sampled source is new here —
/// there is no recorded grid for it to keep agreeing with.
///
/// ```python
/// source = (
///     taffeta.StochasticSource((0.0, 0.0, -5.0), (0.0, 0.0, 1.0), 532.0)
///     .with_pupil(taffeta.PupilDomain.disk(0.8))
///     .with_field(taffeta.FieldDomain.cone(0.035))
///     .with_wavelength(taffeta.WavelengthDomain.band(520.0, 544.0))
/// )
/// ```
#[pyclass(module = "taffeta", name = "StochasticSource")]
#[derive(Clone)]
pub struct Stochastic {
    /// The engine's source.
    inner: SeqStochasticSource,
}

#[pymethods]
impl Stochastic {
    /// A monochromatic axial source at `origin` looking along `forward`.
    ///
    /// It starts as a point pupil and an axial field, so the first `with_pupil`
    /// and `with_field` say how wide the launch is. `forward` is normalized and
    /// an `up` axis is chosen for it, as the engine does.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a non-finite origin,
    /// a degenerate axis, a vanishing direction or a wavelength that is not
    /// positive.
    #[new]
    #[pyo3(signature = (origin, forward, wavelength_nm))]
    fn new(origin: (f64, f64, f64), forward: (f64, f64, f64), wavelength_nm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: SeqStochasticSource::new(
                crate::convert::vec3(origin),
                crate::convert::vec3(forward),
                wavelength_nm,
            )
            .map_err(error::parameter)?,
        })
    }

    /// The same, with an explicit `up` axis.
    ///
    /// # Errors
    /// As [`Stochastic.new`], plus an `up` that is parallel to `forward`.
    #[staticmethod]
    #[pyo3(signature = (origin, forward, up, wavelength_nm))]
    fn with_axes(
        origin: (f64, f64, f64),
        forward: (f64, f64, f64),
        up: (f64, f64, f64),
        wavelength_nm: f64,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: SeqStochasticSource::with_axes(
                crate::convert::vec3(origin),
                crate::convert::vec3(forward),
                crate::convert::vec3(up),
                wavelength_nm,
            )
            .map_err(error::parameter)?,
        })
    }

    /// The spatial pupil domain.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a negative radius or
    /// half-extent.
    fn with_pupil(&self, pupil: &LaunchPupil) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_pupil(pupil.engine())
                .map_err(error::parameter)?,
        })
    }

    /// Explicit orthonormal `(u_axis, v_axis)` spanning the pupil plane, for a
    /// pupil that lies on an oblique coupling face.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a degenerate or a
    /// parallel pair.
    fn with_pupil_axes(&self, u_axis: (f64, f64, f64), v_axis: (f64, f64, f64)) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_pupil_axes(crate::convert::vec3(u_axis), crate::convert::vec3(v_axis))
                .map_err(error::parameter)?,
        })
    }

    /// A back-off distance along `-direction` from the sampled pupil point, mm:
    /// rays launch inside an index-matched prism slightly before its face.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a negative or
    /// non-finite distance.
    fn with_backoff(&self, backoff_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().with_backoff(backoff_mm).map_err(error::parameter)?,
        })
    }

    /// The angular field domain.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a half-angle outside
    /// `[0, π/2]`.
    fn with_field(&self, field: &LaunchField) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_field(field.engine())
                .map_err(error::parameter)?,
        })
    }

    /// The wavelength distribution.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a wavelength that is
    /// not positive or a band whose bounds are reversed.
    fn with_wavelength(&self, wavelength: &LaunchWavelength) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_wavelength(wavelength.engine())
                .map_err(error::parameter)?,
        })
    }

    /// The point-sequence family.
    #[must_use]
    fn with_sequence(&self, sequence: &crate::sampling::Sequence) -> Self {
        Self {
            inner: self.inner.clone().with_sequence(sequence.inner()),
        }
    }

    /// The total radiometric flux of the source, spread over the rays it draws.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a negative or
    /// non-finite flux.
    fn with_total_flux(&self, total_flux: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .with_total_flux(total_flux)
                .map_err(error::parameter)?,
        })
    }

    /// The centre of the pupil on the launch plane, mm.
    #[getter]
    fn origin(&self) -> (f64, f64, f64) {
        let origin = self.inner.origin;
        (origin.x, origin.y, origin.z)
    }

    /// The nominal on-axis launch direction.
    #[getter]
    fn forward(&self) -> (f64, f64, f64) {
        let forward = self.inner.forward;
        (forward.x, forward.y, forward.z)
    }

    /// The spatial pupil domain.
    #[getter]
    fn pupil(&self) -> LaunchPupil {
        LaunchPupil {
            inner: self.inner.pupil,
        }
    }

    /// The angular field domain.
    #[getter]
    fn field(&self) -> LaunchField {
        LaunchField {
            inner: self.inner.field,
        }
    }

    /// The wavelength distribution.
    #[getter]
    fn wavelength(&self) -> LaunchWavelength {
        LaunchWavelength {
            inner: self.inner.wavelength.clone(),
        }
    }

    /// The point-sequence family.
    #[getter]
    fn sequence(&self) -> crate::sampling::Sequence {
        crate::sampling::Sequence::from_engine(self.inner.sequence)
    }

    /// The total radiometric flux the source launches.
    #[getter]
    fn total_flux(&self) -> f64 {
        self.inner.total_flux
    }

    /// Draws `count` rays under `scramble_seed`, each carrying `total_flux/count`
    /// so the batch sums to the source's flux.
    ///
    /// Stateless and index-based: the same seed and count give the same rays on
    /// any thread count, which is why the batches of a sampled loop are its
    /// independent draws.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a count of zero.
    fn sample_batch(&self, count: usize, scramble_seed: u64) -> PyResult<RayBatch> {
        Ok(RayBatch {
            inner: self
                .inner
                .sample_batch(count, scramble_seed)
                .map_err(error::parameter)?,
        })
    }

    /// Draws `count` hero-wavelength ray bundles (`N = 4` companions) under
    /// `scramble_seed` using `importance`.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for a count of zero.
    fn sample_hero_batch(
        &self,
        count: usize,
        scramble_seed: u64,
        importance: &HeroImportance,
    ) -> PyResult<HeroRayBatch> {
        Ok(HeroRayBatch {
            inner: self
                .inner
                .sample_hero_batch::<4>(count, scramble_seed, &importance.inner)
                .map_err(error::parameter)?,
        })
    }

    fn __repr__(&self) -> String {
        format!(
            "<StochasticSource {} pupil, {} field, {} wavelength, {} sequence, flux {}>",
            self.pupil().kind(),
            self.field().kind(),
            self.wavelength().kind(),
            self.sequence().label(),
            self.inner.total_flux
        )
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
            .map(|source| vec![source.ray.direction.x, source.ray.direction.y, source.ray.direction.z])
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
            self.inner
                .iter()
                .map(|source| i64::try_from(source.field).unwrap_or(-1))
                .collect(),
        )
    }

    /// The wavelength index of each ray.
    fn wavelength_index(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(
            py,
            self.inner
                .iter()
                .map(|source| i64::try_from(source.wavelength).unwrap_or(-1))
                .collect(),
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

impl RayBatch {
    /// The engine's rays, for the export.
    pub(crate) fn rays(&self) -> &[taffeta::core::Ray] {
        &self.inner
    }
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

    /// The vacuum wavelengths, in nm: one per ray, so a sampled batch that drew a
    /// band says what it drew.
    fn wavelengths_nm(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.iter().map(|ray| ray.wavelength_nm).collect())
    }

    /// The energy each ray carries.
    ///
    /// A source grid divides its flux over the grid, and a stochastic source its
    /// total over the batch, so this is what makes a batch's weight visible rather
    /// than implied by its length.
    fn energy(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.inner.iter().map(|ray| ray.energy).collect())
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// What happens to a branch whose energy falls below `TraceConfig.energy_cutoff`.
///
/// `roulette` is the engine's default for a draw, and it is what makes a roulette
/// trace unbiased down to any error target: a branch below the cutoff survives
/// with probability `E / cutoff` and carries the cutoff, so the weak paths are
/// sampled instead of thrown away, and the per-ray energy ledger still closes
/// exactly. `truncate` is the Phase H behaviour and stays available; a
/// deterministic trace always truncates whatever this says.
#[pyclass(module = "taffeta", name = "CutoffPolicy", frozen)]
#[derive(Clone, Copy)]
pub struct Cutoff {
    /// The engine's policy.
    inner: SeqCutoffPolicy,
}

#[pymethods]
impl Cutoff {
    /// Drop every branch below the cutoff and book its energy as cutoff.
    #[staticmethod]
    fn truncate() -> Self {
        Self {
            inner: SeqCutoffPolicy::Truncate,
        }
    }

    /// Play Russian roulette at the cutoff, keeping the estimate unbiased.
    #[staticmethod]
    fn roulette() -> Self {
        Self {
            inner: SeqCutoffPolicy::Roulette,
        }
    }

    /// `"truncate"` or `"roulette"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqCutoffPolicy::Truncate => "truncate",
            SeqCutoffPolicy::Roulette => "roulette",
        }
    }

    /// Whether two of these are the same setting.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<CutoffPolicy {}>", self.kind())
    }
}

impl Cutoff {
    /// The engine's policy.
    fn engine(&self) -> SeqCutoffPolicy {
        self.inner
    }
}

/// The proposal a roulette trace draws its branches with.
///
/// `eyebox_aware` is the default: it follows the branches that can deliver to the
/// eye exactly, which is what the deterministic trace does with them, and draws
/// only the rest. `guided` keeps that look-ahead and consults a
/// [`Guide`] for the rest, which J3 found paying on a fold and not on a
/// facet array — so it is opt-in. `plain` draws by power everywhere.
#[pyclass(module = "taffeta", name = "RouletteSampling", frozen)]
#[derive(Clone, Copy)]
pub struct Draw {
    /// The engine's proposal.
    inner: SeqRouletteSampling,
}

#[pymethods]
impl Draw {
    /// Draw in proportion to branch power.
    #[staticmethod]
    fn plain() -> Self {
        Self {
            inner: SeqRouletteSampling::Plain,
        }
    }

    /// Follow the deliveries a two-step look-ahead finds, then draw by power.
    #[staticmethod]
    fn eyebox_aware() -> Self {
        Self {
            inner: SeqRouletteSampling::EyeboxAware,
        }
    }

    /// Keep the look-ahead and consult a pilot-trained table for the rest.
    ///
    /// A target-error trace trains the table in a pilot pass that counts against
    /// its ray budget; `Tracer.with_guide` supplies a frozen one instead, which
    /// skips the training and reuses what a previous study learned.
    #[staticmethod]
    fn guided() -> Self {
        Self {
            inner: SeqRouletteSampling::Guided,
        }
    }

    /// `"plain"`, `"eyebox_aware"` or `"guided"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqRouletteSampling::Plain => "plain",
            SeqRouletteSampling::EyeboxAware => "eyebox_aware",
            SeqRouletteSampling::Guided => "guided",
        }
    }

    /// Whether two of these are the same setting.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<RouletteSampling {}>", self.kind())
    }
}

impl Draw {
    /// The engine's proposal.
    fn engine(&self) -> SeqRouletteSampling {
        self.inner
    }
}

/// A frozen table of eyebox continuation scores for guided roulette.
///
/// A score is the estimated root-mean-square return per unit branch power, one
/// number per surface, side, branch kind and incidence bin. It only ever chooses
/// a probability — the sample is re-weighted by the probability actually used —
/// so a table of wrong numbers still converges, just less quickly. A table full
/// of unknown cells is the ordinary draw.
///
/// `RouletteGuide(surfaces)` is empty; `set_score` fills a cell of it, and
/// `set_order_score` fills a diffraction order's. Scores must be finite and
/// nonnegative: anything else reads as unknown, which is the safe answer.
///
/// ```python
/// guide = taffeta.RouletteGuide(len(plate))
/// guide.set_order_score(plate.top, -1, "transmit", True, 0.95, 0.3)
/// tracer = taffeta.Tracer(config.with_roulette_sampling(taffeta.RouletteSampling.guided()))
/// tracer = tracer.with_guide(guide)
/// ```
#[pyclass(module = "taffeta", name = "RouletteGuide")]
#[derive(Clone)]
pub struct Guide {
    /// The engine's table.
    inner: SeqRouletteGuide,
}

#[pymethods]
impl Guide {
    /// An empty table for a scene with `surfaces` surface ids.
    #[new]
    fn new(surfaces: usize) -> Self {
        Self {
            inner: SeqRouletteGuide::new(surfaces),
        }
    }

    /// Sets one cell: the score of `kind` leaving `surface` at the given side
    /// and incidence cosine.
    ///
    /// `kind` is `"refracted"`, `"reflected"`, `"total_internal_reflection"` or
    /// `"transmitted"`, the names `PathStep.kind` reports; a diffraction order is
    /// [`Guide.set_order_score`]. `front_face` says which side of the surface the
    /// branch leaves through, and `cosine` is the absolute incidence cosine,
    /// binned into eighths.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for a kind that names no branch.
    fn set_score(&mut self, surface: usize, kind: &str, front_face: bool, cosine: f64, score: f64) -> PyResult<()> {
        let kind = branch_kind(kind)?;
        self.inner.set_score(surface, kind, front_face, cosine, narrow(score));
        Ok(())
    }

    /// The same for one diffraction order: `side` is `"transmit"` or `"reflect"`.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for a side that is neither.
    fn set_order_score(
        &mut self,
        surface: usize,
        order: i32,
        side: &str,
        front_face: bool,
        cosine: f64,
        score: f64,
    ) -> PyResult<()> {
        let side = match side {
            "transmit" => Side::Transmit,
            "reflect" => Side::Reflect,
            other => {
                return Err(error::argument(format!(
                    "a diffracted order goes to \"transmit\" or \"reflect\", not {other:?}"
                )));
            }
        };
        let kind = BranchKind::Diffracted { order, side };
        self.inner.set_score(surface, kind, front_face, cosine, narrow(score));
        Ok(())
    }

    fn __repr__(&self) -> String {
        "<RouletteGuide>".to_string()
    }
}

/// A branch kind from the name `PathStep.kind` uses.
///
/// # Errors
/// [`CoreError`][crate::error::CoreError] for a name that is not one of them, or
/// for a diffraction order, which carries which side it went to.
fn branch_kind(kind: &str) -> PyResult<BranchKind> {
    match kind {
        "refracted" => Ok(BranchKind::Refracted),
        "reflected" => Ok(BranchKind::Reflected),
        "total_internal_reflection" => Ok(BranchKind::TotalInternalReflection),
        "transmitted" => Ok(BranchKind::Transmitted),
        other => Err(error::argument(format!(
            "a guide scores a branch by kind: \"refracted\", \"reflected\", \
             \"total_internal_reflection\" or \"transmitted\", not {other:?}; \
             a diffraction order goes through set_order_score"
        ))),
    }
}

/// A score as the table stores it, `f32`.
///
/// The engine keeps a quarter of the bytes per cell this way and the score is
/// only ever a probability weight, so the narrowing costs nothing that matters.
fn narrow(score: f64) -> f32 {
    #[allow(clippy::cast_possible_truncation)]
    let narrowed = score as f32;
    narrowed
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
        Self {
            inner: TraceConfig::deterministic(),
        }
    }

    /// A Russian-roulette configuration with a base seed.
    #[staticmethod]
    fn roulette(seed: u64) -> Self {
        Self {
            inner: TraceConfig::roulette(seed),
        }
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
        Self {
            inner: TraceConfig::roulette(seed).with_eyebox(detector),
        }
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
        Self {
            inner: self.inner.clone().recording(count),
        }
    }

    /// The depth limit.
    #[must_use]
    fn with_max_depth(&self, depth: u32) -> Self {
        Self {
            inner: self.inner.clone().with_max_depth(depth),
        }
    }

    /// The energy below which a branch is dropped.
    ///
    /// Absolute by default, so a wide hero bundle, whose slots carry ``1 / N``
    /// of a ray's weight, reaches it sooner than a single-wavelength ray.
    /// ``with_relative_cutoff`` measures it against the launch weight instead.
    #[must_use]
    fn with_energy_cutoff(&self, cutoff: f64) -> Self {
        Self {
            inner: self.inner.clone().with_energy_cutoff(cutoff),
        }
    }

    /// Measures the energy cutoff against the launch weight.
    ///
    /// A branch is dropped below ``energy_cutoff * launch``: the launched
    /// ray's energy, or for a hero bundle the launch weight of each wavelength
    /// (a bundle is cut when all its wavelengths are below their own level).
    /// The result shares then do not depend on the source power. The default
    /// stays absolute.
    #[must_use]
    fn with_relative_cutoff(&self) -> Self {
        Self {
            inner: self.inner.clone().with_relative_cutoff(),
        }
    }

    /// Lets the media absorb along the path.
    ///
    /// The loss comes from `Material.bulk_extinction` and is booked as absorbed.
    /// Scalar, polarized and hero traces follow it, and so do control variates,
    /// whose control map must then absorb as well. `BeamTracer` and its
    /// re-weighting take `BeamConfig(bulk_absorption=True)`.
    #[must_use]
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

    /// Declares the detector an eyebox sits on.
    #[must_use]
    fn with_eyebox(&self, detector: usize) -> Self {
        Self {
            inner: self.inner.clone().with_eyebox(detector),
        }
    }

    /// The policy applied to a branch that falls below the energy cutoff.
    ///
    /// It is the one setting that moves a roulette estimate's bias floor: under
    /// `CutoffPolicy.roulette` the sub-cutoff branches are sampled rather than
    /// dropped, so a 0.1 % request can be met instead of stalling on the cutoff.
    /// A deterministic trace ignores it and always truncates.
    #[must_use]
    fn with_cutoff_policy(&self, policy: &Cutoff) -> Self {
        Self {
            inner: self.inner.clone().with_cutoff_policy(policy.engine()),
        }
    }

    /// The proposal a roulette trace draws with.
    ///
    /// This is the J3 opt-in: `RouletteSampling.guided()` consults a frozen
    /// [`RouletteGuide`] (or trains one in a pilot pass), and `plain()` drops the
    /// eyebox look-ahead the default has.
    #[must_use]
    fn with_roulette_sampling(&self, sampling: &Draw) -> Self {
        Self {
            inner: self.inner.clone().with_roulette_sampling(sampling.engine()),
        }
    }

    /// The base seed of the per-ray streams: each ray's stream is a function of
    /// this and the ray's index in the batch, so a seed and a batch are a
    /// reproducible draw.
    #[must_use]
    fn with_seed(&self, seed: u64) -> Self {
        Self {
            inner: TraceConfig {
                seed,
                ..self.inner.clone()
            },
        }
    }

    /// The safety cap on the interactions of one trace; a branch still alive when
    /// it is reached is booked as cutoff.
    ///
    /// It is a cap and not a limit on the physics: a facet array at a fine cutoff
    /// carries thousands of branches per ray, and the count per *branch* is what
    /// `max_depth` limits.
    #[must_use]
    fn with_max_interactions(&self, count: usize) -> Self {
        Self {
            inner: TraceConfig {
                max_interactions: count,
                ..self.inner.clone()
            },
        }
    }

    /// `"deterministic"` or `"roulette"`.
    #[getter]
    fn mode(&self) -> &'static str {
        match self.inner.mode {
            TraceMode::Deterministic => "deterministic",
            TraceMode::RussianRoulette => "roulette",
        }
    }

    /// The energy a branch is cut at; a fraction of the launch weight when
    /// ``cutoff_reference`` is ``"launch"``.
    #[getter]
    fn energy_cutoff(&self) -> f64 {
        self.inner.energy_cutoff
    }

    /// `"absolute"` or `"launch"`: what `energy_cutoff` is measured against.
    #[getter]
    fn cutoff_reference(&self) -> &'static str {
        match self.inner.cutoff_reference {
            SeqCutoffReference::Absolute => "absolute",
            SeqCutoffReference::Launch => "launch",
        }
    }

    /// `"truncate"` or `"roulette"`: what happens below the cutoff.
    ///
    /// It reads `"roulette"` under a deterministic trace too, where the mode
    /// ignores it; `deterministic` truncates whatever the policy says.
    #[getter]
    fn cutoff_policy(&self) -> &'static str {
        match self.inner.cutoff_policy {
            SeqCutoffPolicy::Truncate => "truncate",
            SeqCutoffPolicy::Roulette => "roulette",
        }
    }

    /// `"plain"`, `"eyebox_aware"` or `"guided"`: how a draw picks its branches.
    #[getter]
    fn roulette_sampling(&self) -> &'static str {
        match self.inner.roulette_sampling {
            SeqRouletteSampling::Plain => "plain",
            SeqRouletteSampling::EyeboxAware => "eyebox_aware",
            SeqRouletteSampling::Guided => "guided",
        }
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

/// Which uniformity figure a target or an error bar selects.
///
/// `min_over_max` and `nine_point` are the extreme-value figures an eyebox study
/// quotes, and `cv` is the coefficient of variation over the lit bins. All three
/// are computed on the pooled mean map, never averaged from noisy per-batch
/// values, which is what keeps the jackknife error bar honest.
#[pyclass(module = "taffeta", name = "UniformityMetric", frozen)]
#[derive(Clone, Copy)]
pub struct Metric {
    /// The engine's metric.
    inner: SeqUniformityMetric,
}

#[pymethods]
impl Metric {
    /// `min / max` over the occupied bins.
    #[staticmethod]
    fn min_over_max() -> Self {
        Self {
            inner: SeqUniformityMetric::MinOverMax,
        }
    }

    /// `min / max` over the nine ISO/ANSI sample points.
    #[staticmethod]
    fn nine_point() -> Self {
        Self {
            inner: SeqUniformityMetric::NinePoint,
        }
    }

    /// The coefficient of variation, `std / mean`, over the occupied bins.
    #[staticmethod]
    fn cv() -> Self {
        Self {
            inner: SeqUniformityMetric::Cv,
        }
    }

    /// `"min_over_max"`, `"nine_point"` or `"cv"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqUniformityMetric::MinOverMax => "min_over_max",
            SeqUniformityMetric::NinePoint => "nine_point",
            SeqUniformityMetric::Cv => "cv",
        }
    }

    /// Whether two of these are the same setting.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<UniformityMetric {}>", self.kind())
    }
}

impl Metric {
    /// The engine's metric.
    fn engine(&self) -> SeqUniformityMetric {
        self.inner
    }
}

/// The rule a target-error loop stops on.
///
/// `estimate` stops on the first crossing of the standard-error estimate, which
/// is median-calibrated and cheapest. `conservative` stops only once an inflated
/// upper bound clears the target, which costs about 2.4 times the rays and holds
/// at least 87.5 % of seeds inside 1.1 times the request. It is opt-in: J3 left
/// it out of the default so a study's ray count does not change under it.
#[pyclass(module = "taffeta", name = "StopRule", frozen)]
#[derive(Clone, Copy)]
pub struct Stopping {
    /// The engine's rule.
    inner: SeqStopRule,
}

#[pymethods]
impl Stopping {
    /// Stop on the first crossing of the uninflated estimate.
    #[staticmethod]
    fn estimate() -> Self {
        Self {
            inner: SeqStopRule::Estimate,
        }
    }

    /// Stop once an inflated upper bound clears the target.
    #[staticmethod]
    fn conservative() -> Self {
        Self {
            inner: SeqStopRule::Conservative,
        }
    }

    /// `"estimate"` or `"conservative"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqStopRule::Estimate => "estimate",
            SeqStopRule::Conservative => "conservative",
        }
    }

    /// Whether two of these are the same setting.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<StopRule {}>", self.kind())
    }
}

impl Stopping {
    /// The engine's rule.
    fn engine(&self) -> SeqStopRule {
        self.inner
    }
}

/// Which error a sampled target-error loop measures.
///
/// `map_rms` is the energy-weighted relative RMS of the eyebox map, the Phase H
/// definition. The two uniformity forms stop on a jackknife standard error
/// instead — relative to the metric, or in its own units — which is what makes
/// "the uniformity is right to ±0.02" a thing you can ask for.
#[pyclass(module = "taffeta", name = "StopMetric", frozen)]
#[derive(Clone, Copy)]
pub struct SamplingMetric {
    /// The engine's metric.
    inner: SeqStopMetric,
}

#[pymethods]
impl SamplingMetric {
    /// The relative RMS error of the eyebox map.
    #[staticmethod]
    fn map_rms() -> Self {
        Self {
            inner: SeqStopMetric::MapRms,
        }
    }

    /// `SE(metric) / |metric|` on the pooled map.
    #[staticmethod]
    fn uniformity_relative(metric: &Metric) -> Self {
        Self {
            inner: SeqStopMetric::UniformityRelative(metric.engine()),
        }
    }

    /// `SE(metric)` on the pooled map, in the metric's own units.
    #[staticmethod]
    fn uniformity_absolute(metric: &Metric) -> Self {
        Self {
            inner: SeqStopMetric::UniformityAbsolute(metric.engine()),
        }
    }

    /// `"map_rms"`, `"uniformity_relative"` or `"uniformity_absolute"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqStopMetric::MapRms => "map_rms",
            SeqStopMetric::UniformityRelative(_) => "uniformity_relative",
            SeqStopMetric::UniformityAbsolute(_) => "uniformity_absolute",
        }
    }

    /// The uniformity figure this stops on, or `None` for `map_rms`.
    fn metric(&self) -> Option<Metric> {
        match self.inner {
            SeqStopMetric::MapRms => None,
            SeqStopMetric::UniformityRelative(metric) | SeqStopMetric::UniformityAbsolute(metric) => {
                Some(Metric { inner: metric })
            }
        }
    }

    /// Whether two metrics are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match self.metric() {
            Some(metric) => format!("<StopMetric {} of {}>", self.kind(), metric.kind()),
            None => format!("<StopMetric {}>", self.kind()),
        }
    }
}

impl SamplingMetric {
    /// The engine's metric.
    fn engine(&self) -> SeqStopMetric {
        self.inner
    }

    /// The wrapper around a metric the engine handed back.
    fn from_engine(inner: SeqStopMetric) -> Self {
        Self { inner }
    }
}

/// A target relative error on an eyebox map, and the limits of the loop that
/// reaches it.
///
/// The loop traces independent batches, averages their maps, and stops when the
/// *estimated* error of that mean — taken from the spread between the batches and
/// from nothing else — is at or below `rms`. That estimate is an internal
/// consistency statement, not a bound on the bias: it says the draw has settled,
/// not that it is right.
///
/// `TargetError.sampled` is the sampled loop's form: 256-ray power-of-two
/// batches (which is what keeps Sobol's stratification inside a batch), four
/// batches before the estimate is trusted, and a 100 000-ray cap. Asking for a
/// uniformity metric raises `min_batches` to [`MIN_UNIFORMITY_BATCHES`](taffeta::waveguide::MIN_UNIFORMITY_BATCHES), because a
/// jackknife over fewer batches understates its own error.
///
/// ```python
/// target = taffeta.TargetError.sampled(0.01).with_batch_rays(256).with_max_rays(8192)
/// traced = tracer.trace_to_target_sampled(plate, source, eyebox, target)
/// ```
#[pyclass(module = "taffeta", name = "TargetError")]
#[derive(Clone, Copy)]
pub struct Target {
    /// The engine's target and limits.
    inner: SeqTargetError,
}

#[pymethods]
impl Target {
    /// A target of `rms` with the grid loop's defaults: 25 rays a batch, 16
    /// batches, 100 000 rays and no time cap.
    #[new]
    fn new(rms: f64) -> Self {
        Self {
            inner: SeqTargetError::new(rms),
        }
    }

    /// A target configured for the sampled loop: 256 rays a batch, 4 batches,
    /// 100 000 rays.
    ///
    /// At 256 rays and 4 batches the floor is 1 024 rays, and the floor is what a
    /// small array or a loose target meets first. Pass a smaller power of two
    /// through `with_batch_rays` to realise the Sobol ray reduction there.
    #[staticmethod]
    fn sampled(rms: f64) -> Self {
        Self {
            inner: SeqTargetError::sampled(rms),
        }
    }

    /// The rays of one batch.
    #[must_use]
    fn with_batch_rays(&self, rays: usize) -> Self {
        Self {
            inner: self.inner.with_batch_rays(rays),
        }
    }

    /// The batches to trace before the estimate is trusted.
    #[must_use]
    fn with_min_batches(&self, batches: usize) -> Self {
        Self {
            inner: self.inner.with_min_batches(batches),
        }
    }

    /// The ray cap.
    #[must_use]
    fn with_max_rays(&self, rays: usize) -> Self {
        Self {
            inner: self.inner.with_max_rays(rays),
        }
    }

    /// The wall-clock cap, in seconds.
    ///
    /// # Errors
    /// ``ValueError`` for a time that is not a finite,
    /// non-negative number of seconds.
    fn with_max_time(&self, seconds: f64) -> PyResult<Self> {
        let time = Duration::try_from_secs_f64(seconds).map_err(|_| {
            PyValueError::new_err(format!(
                "a time cap is a finite, non-negative number of seconds, got {seconds}"
            ))
        })?;
        Ok(Self {
            inner: self.inner.with_max_time(time),
        })
    }

    /// The stopping rule, `StopRule.estimate()` by default.
    #[must_use]
    fn with_stop_rule(&self, rule: &Stopping) -> Self {
        Self {
            inner: self.inner.with_stop_rule(rule.engine()),
        }
    }

    /// The metric the sampled loop tracks, `StopMetric.map_rms()` by default.
    ///
    /// Selecting a uniformity metric raises `min_batches` to
    /// [`MIN_UNIFORMITY_BATCHES`](taffeta::waveguide::MIN_UNIFORMITY_BATCHES) so the jackknife standard error is calibrated,
    /// and the loop enforces the same floor whatever is set here.
    #[must_use]
    fn with_stop_metric(&self, metric: &SamplingMetric) -> Self {
        Self {
            inner: self.inner.with_stop_metric(metric.engine()),
        }
    }

    /// Checks the loop can run at all, so the error names the argument rather
    /// than a field of it.
    ///
    /// # Errors
    /// ``ValueError`` for an `rms` that is not positive
    /// and finite, an empty batch, fewer than two batches, or a ray cap below one
    /// batch.
    fn validate(&self) -> PyResult<()> {
        self.inner.validate().map_err(|error| match error {
            taffeta::waveguide::Error::InvalidParameter(message) => PyValueError::new_err(message),
            other => error::waveguide(other),
        })
    }

    /// The target relative RMS error, as a fraction.
    #[getter]
    fn rms(&self) -> f64 {
        self.inner.rms
    }

    /// Rays in one batch.
    #[getter]
    fn batch_rays(&self) -> usize {
        self.inner.batch_rays
    }

    /// Batches traced before the estimate is trusted.
    #[getter]
    fn min_batches(&self) -> usize {
        self.inner.min_batches
    }

    /// The ray cap.
    #[getter]
    fn max_rays(&self) -> usize {
        self.inner.max_rays
    }

    /// The wall-clock cap in seconds, or `None` for no cap.
    #[getter]
    fn max_time(&self) -> Option<f64> {
        self.inner.max_time.map(|time| time.as_secs_f64())
    }

    /// `"estimate"` or `"conservative"`.
    #[getter]
    fn stop_rule(&self) -> &'static str {
        match self.inner.stop_rule {
            SeqStopRule::Estimate => "estimate",
            SeqStopRule::Conservative => "conservative",
        }
    }

    /// `"map_rms"`, `"uniformity_relative"` or `"uniformity_absolute"`.
    #[getter]
    fn stop_metric(&self) -> SamplingMetric {
        SamplingMetric::from_engine(self.inner.stop_metric)
    }

    fn __repr__(&self) -> String {
        format!(
            "<TargetError rms {}, {} rays a batch, {} batches, stop {} on {}, cap {} rays>",
            self.inner.rms,
            self.inner.batch_rays,
            self.inner.min_batches,
            self.stop_rule(),
            self.stop_metric().kind(),
            self.inner.max_rays
        )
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

    /// Energy taken from pumped elements, per ray; see `Tracer.with_gain`.
    #[getter]
    fn gained(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        array1(py, self.results.iter().map(|result| result.gained).collect())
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
        array1_i64(
            py,
            self.results.iter().map(|result| i64::from(result.tir_count)).collect(),
        )
    }

    /// Interactions each trace performed.
    #[getter]
    fn interactions(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(
            py,
            self.results
                .iter()
                .map(|result| i64::from(result.interactions))
                .collect(),
        )
    }

    /// The deepest interaction of each trace.
    #[getter]
    fn max_depth(&self, py: Python<'_>) -> Py<numpy::PyArray1<i64>> {
        array1_i64(
            py,
            self.results.iter().map(|result| i64::from(result.max_depth)).collect(),
        )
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
            .flat_map(|(ray, result)| result.paths.iter().map(move |path| Record::new(path, ray)))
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
    /// The unit direction the branch left the surface in, world coordinates.
    direction: [f64; 3],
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

    /// The unit direction the branch left the surface in, `(x, y, z)`.
    ///
    /// The segment between two steps runs from the previous step's point along
    /// this direction, so a path's geometry and its directions are both on the
    /// record.
    #[getter]
    fn direction(&self) -> (f64, f64, f64) {
        (self.direction[0], self.direction[1], self.direction[2])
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
        Self {
            inner: inner.clone(),
            ray,
        }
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
            direction: [step.direction.x, step.direction.y, step.direction.z],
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
            batch.stokes.push(
                result
                    .stokes()
                    .map(|stokes| [stokes.s0, stokes.s1, stokes.s2, stokes.s3]),
            );
            batch.diattenuation.push(result.diattenuation().unwrap_or(f64::NAN));
            batch.retardance.push(result.retardance().unwrap_or(f64::NAN));
            batch.traces.push(result.trace);
        }
        batch
    }

    /// The engine's traces, in input order.
    pub(crate) fn traces(&self) -> &[TraceResult] {
        &self.traces
    }

    /// The vacuum wavelength of each ray in nm, when the batch came from a source
    /// grid.
    pub(crate) fn wavelengths_nm(&self) -> Option<Vec<f64>> {
        let sources = self.sources.as_ref()?;
        Some(sources.iter().map(|source| source.ray.wavelength_nm).collect())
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
                    Some([s0, s1, s2, s3]) if *s0 > f64::MIN_POSITIVE => (s1 * s1 + s2 * s2 + s3 * s3).sqrt() / s0,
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
        Batch {
            results: self.traces.clone(),
            sources: self.sources.clone(),
        }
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

/// A flatness figure of merit over an eyebox map.
///
/// `min` and `max` are taken over the *occupied* bins: a dark corner is not a
/// brightness variation but a different failure, and `occupied` against `bins`
/// reports it. `nine_point` does count a dark sample as zero, which is why a comb
/// of lit teeth among dark gaps fails it.
#[pyclass(module = "taffeta", name = "Uniformity", frozen)]
#[derive(Clone, Copy)]
pub struct Flatness {
    /// The engine's figures.
    inner: SeqUniformity,
}

#[pymethods]
impl Flatness {
    /// The figures of one map, `bins_y` rows of `bins_x` bins.
    ///
    /// # Errors
    /// ``ValueError`` for an array that is not a two-dimensional C-contiguous
    /// `float64` grid.
    #[staticmethod]
    fn of(map: numpy::PyReadonlyArray2<'_, f64>) -> PyResult<Self> {
        let shape = map.shape();
        if shape.len() != 2 {
            return Err(PyValueError::new_err(format!(
                "a map is a (bins_y, bins_x) float64 array, found shape {shape:?}"
            )));
        }
        let (bins_y, bins_x) = (shape[0], shape[1]);
        let values = crate::convert::rows2(&map, bins_x, "the map")?;
        Ok(Self {
            inner: SeqUniformity::of(&values, bins_x, bins_y),
        })
    }

    /// Uniformity metrics computed directly from an [`IrradianceMap`].
    #[staticmethod]
    fn from_irradiance(map: &IrradianceMap) -> Self {
        Self {
            inner: SeqUniformity::from_irradiance(&map.inner),
        }
    }

    /// Smallest occupied bin.
    #[getter]
    fn min(&self) -> f64 {
        self.inner.min
    }

    /// Largest bin.
    #[getter]
    fn max(&self) -> f64 {
        self.inner.max
    }

    /// `min / max`: 1.0 for a perfectly flat map, 0 when empty.
    #[getter]
    fn min_over_max(&self) -> f64 {
        self.inner.min_over_max
    }

    /// `min / max` over the nine points at 10 %, 50 % and 90 % of each axis.
    #[getter]
    fn nine_point(&self) -> f64 {
        self.inner.nine_point
    }

    /// The coefficient of variation, `std / mean`, over the occupied bins.
    #[getter]
    fn cv(&self) -> f64 {
        self.inner.cv
    }

    /// Bins holding any energy.
    #[getter]
    fn occupied(&self) -> usize {
        self.inner.occupied
    }

    /// Total bins in the map.
    #[getter]
    fn bins(&self) -> usize {
        self.inner.bins
    }

    /// Whether two figures are the same numbers.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!(
            "<Uniformity min {:.6} max {:.6}, min/max {:.4}, nine-point {:.4}, cv {:.4}, {} of {} bins>",
            self.inner.min,
            self.inner.max,
            self.inner.min_over_max,
            self.inner.nine_point,
            self.inner.cv,
            self.inner.occupied,
            self.inner.bins
        )
    }
}

impl Flatness {
    /// The engine's figures.
    fn from_engine(inner: SeqUniformity) -> Self {
        Self { inner }
    }
}

/// The pooled-map uniformity with leave-one-batch-out jackknife error bars.
///
/// The figures in `value` come from the pooled mean map rather than from an
/// average of noisy per-batch values, so they do not carry the Jensen bias that
/// averaging `min / max` or `std / mean` does. The standard errors come from
/// deleting each batch in turn: unlike the delta method, that needs no full
/// bin covariance matrix, and it handles the order-statistic metrics as well as
/// it handles `cv`. They need at least [`MIN_UNIFORMITY_BATCHES`](taffeta::waveguide::MIN_UNIFORMITY_BATCHES) batches to be
/// worth quoting, which the sampled loop enforces when one of them is the target.
#[pyclass(module = "taffeta", name = "UniformityEstimate", frozen)]
#[derive(Clone, Copy)]
pub struct Bars {
    /// The engine's estimate.
    inner: SeqUniformityEstimate,
}

#[pymethods]
impl Bars {
    /// The pooled-map uniformity figures.
    #[getter]
    fn value(&self) -> Flatness {
        Flatness::from_engine(self.inner.value)
    }

    /// The jackknife standard error of `min_over_max`, zero until two batches.
    #[getter]
    fn min_over_max_se(&self) -> f64 {
        self.inner.min_over_max_se
    }

    /// The jackknife standard error of `nine_point`.
    #[getter]
    fn nine_point_se(&self) -> f64 {
        self.inner.nine_point_se
    }

    /// The jackknife standard error of `cv`.
    #[getter]
    fn cv_se(&self) -> f64 {
        self.inner.cv_se
    }

    /// Independent batches folded into the estimate.
    #[getter]
    fn batches(&self) -> usize {
        self.inner.batches
    }

    /// The pooled value of one metric.
    fn metric_value(&self, metric: &Metric) -> f64 {
        self.inner.metric_value(metric.engine())
    }

    /// The jackknife standard error of one metric, or `inf` under two batches.
    fn absolute_se(&self, metric: &Metric) -> f64 {
        self.inner.absolute_se(metric.engine())
    }

    /// `SE(metric) / |metric|`, or `inf` under two batches or at a zero metric.
    fn relative_se(&self, metric: &Metric) -> f64 {
        self.inner.relative_se(metric.engine())
    }

    /// Whether two estimates are the same figures and bars.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!(
            "<UniformityEstimate min/max {:.4} ± {:.4}, cv {:.4} ± {:.4} over {} batches>",
            self.inner.value.min_over_max,
            self.inner.min_over_max_se,
            self.inner.value.cv,
            self.inner.cv_se,
            self.inner.batches
        )
    }
}

impl Bars {
    /// The engine's estimate.
    fn from_engine(inner: SeqUniformityEstimate) -> Self {
        Self { inner }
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

    /// Guided pilot rays included in `rays`, and excluded from the error estimate;
    /// zero unless guided roulette trained a table first.
    #[getter]
    fn pilot_rays(&self) -> usize {
        self.inner.pilot_rays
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

/// What a sampled trace to a target error produced: the map, its error bars, and
/// the uniformity figures with jackknife bars.
///
/// The map is the mean over the independent scrambled batches, normalized to the
/// source's flux, so it is the eyebox map the source delivers and the numbers are
/// the delivered fraction. `error` is the standard error of that mean and
/// `relative` the same per bin; `rms` is the estimated relative RMS error over the
/// bins holding at least 1 % of the map.
///
/// `uniformity` is the figure a paper would quote, with its own error bar, and
/// `per_batch_uniformity` is the history it came from: averaging those instead of
/// pooling the maps carries a Jensen bias, which is why the estimator does not.
#[pyclass(module = "taffeta", name = "SampledTrace")]
pub struct Sampled {
    /// The engine's answer.
    inner: SeqSampledTrace,
    /// The accumulator's `(bins_x, bins_y)`, so a flat map comes back shaped.
    grid: (usize, usize),
}

#[pymethods]
impl Sampled {
    /// The mean map over the batches, `bins_y` rows of `bins_x` bins.
    #[getter]
    fn map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, self.inner.map.clone(), self.grid.1, self.grid.0, "the mean map")
    }

    /// The estimated standard error of the mean, per bin.
    #[getter]
    fn error(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, self.inner.error.clone(), self.grid.1, self.grid.0, "the error map")
    }

    /// The same relative to each bin's mean, zero where it is not positive.
    #[getter]
    fn relative(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.relative.clone(),
            self.grid.1,
            self.grid.0,
            "the relative error map",
        )
    }

    /// The estimated relative RMS error over the reported bins; `inf` when it
    /// cannot be estimated.
    #[getter]
    fn rms(&self) -> f64 {
        self.inner.rms
    }

    /// How many bins the RMS was taken over: those holding at least 1 % of the map.
    #[getter]
    fn bins(&self) -> usize {
        self.inner.bins
    }

    /// The pooled-map uniformity with its jackknife error bars.
    #[getter]
    fn uniformity(&self) -> Bars {
        Bars::from_engine(self.inner.uniformity)
    }

    /// The per-batch uniformity figures, in batch order.
    #[getter]
    fn per_batch_uniformity(&self) -> Vec<Flatness> {
        self.inner
            .per_batch_uniformity
            .iter()
            .map(|value| Flatness::from_engine(*value))
            .collect()
    }

    /// Rays traced across every batch, pilot included.
    #[getter]
    fn rays(&self) -> usize {
        self.inner.rays
    }

    /// Guided pilot rays included in `rays`; zero unless guided roulette ran.
    #[getter]
    fn pilot_rays(&self) -> usize {
        self.inner.pilot_rays
    }

    /// Independent scrambled batches traced.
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

    /// Wall-clock seconds the loop took, the trace included.
    #[getter]
    fn seconds(&self) -> f64 {
        self.inner.seconds
    }

    fn __repr__(&self) -> String {
        format!(
            "<SampledTrace {} batches, {} rays, rms {:.4} over {} bins, min/max {:.4} ± {:.4}, {} after {:.3} s>",
            self.inner.batches,
            self.inner.rays,
            self.inner.rms,
            self.inner.bins,
            self.inner.uniformity.value.min_over_max,
            self.inner.uniformity.min_over_max_se,
            self.outcome(),
            self.inner.seconds
        )
    }
}

/// One eye-pupil position's map and uniformity from `Tracer.trace_sampled_positions`.
///
/// Every position of one call is binned from the *same* traced rays, so the three
/// maps are not three independent runs: they are three windows on one draw. The
/// error bars still come from the batch spread, and they agree bit for bit with
/// tracing that position on its own under the same seed.
#[pyclass(module = "taffeta", name = "SampledPosition")]
pub struct Position {
    /// The engine's answer.
    inner: SeqSampledPosition,
    /// The accumulator's `(bins_x, bins_y)`, so a flat map comes back shaped.
    grid: (usize, usize),
}

#[pymethods]
impl Position {
    /// The mean map at this position, `bins_y` rows of `bins_x` bins.
    #[getter]
    fn map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, self.inner.map.clone(), self.grid.1, self.grid.0, "the mean map")
    }

    /// The estimated standard error of the mean, per bin.
    #[getter]
    fn error(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, self.inner.error.clone(), self.grid.1, self.grid.0, "the error map")
    }

    /// The same relative to each bin's mean, zero where it is not positive.
    #[getter]
    fn relative(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.relative.clone(),
            self.grid.1,
            self.grid.0,
            "the relative error map",
        )
    }

    /// The estimated relative RMS error over the reported bins.
    #[getter]
    fn rms(&self) -> f64 {
        self.inner.rms
    }

    /// How many bins the RMS was taken over.
    #[getter]
    fn bins(&self) -> usize {
        self.inner.bins
    }

    /// The pooled-map uniformity with its jackknife error bars.
    #[getter]
    fn uniformity(&self) -> Bars {
        Bars::from_engine(self.inner.uniformity)
    }

    /// Mean efficiency at this position: delivered inside the window over the
    /// source's flux.
    #[getter]
    fn efficiency(&self) -> f64 {
        self.inner.efficiency
    }

    /// Independent batches accumulated.
    #[getter]
    fn batches(&self) -> usize {
        self.inner.batches
    }

    fn __repr__(&self) -> String {
        format!(
            "<SampledPosition efficiency {:.6}, {} batches, rms {:.4}, min/max {:.4} ± {:.4}>",
            self.inner.efficiency,
            self.inner.batches,
            self.inner.rms,
            self.inner.uniformity.value.min_over_max,
            self.inner.uniformity.min_over_max_se
        )
    }
}

/// Configuration for Adjoint-Driven Russian Roulette and Splitting (M3 ADRRS).
#[pyclass(module = "taffeta", name = "WeightWindowConfig", frozen)]
#[derive(Clone)]
pub struct WeightWindowConfig {
    /// The engine's weight-window configuration.
    inner: SeqWeightWindowConfig,
}

#[pymethods]
impl WeightWindowConfig {
    /// Creates a weight-window configuration backed by a learned `RouletteGuide`.
    #[staticmethod]
    #[pyo3(signature = (
        guide,
        window_size = DEFAULT_WINDOW_SIZE,
        max_splits = DEFAULT_MAX_SPLITS,
        min_survival = DEFAULT_MIN_SURVIVAL,
        target_fraction = DEFAULT_TARGET_FRACTION,
        target_contribution = None,
    ))]
    fn from_guide(
        guide: &Guide,
        window_size: f64,
        max_splits: usize,
        min_survival: f64,
        target_fraction: f64,
        target_contribution: Option<f64>,
    ) -> PyResult<Self> {
        let importance = Arc::new(SeqGuideAdjointImportance::new(guide.inner.clone()));
        let mut cfg = SeqWeightWindowConfig::new(importance)
            .with_window_size(window_size)
            .with_max_splits(max_splits)
            .with_min_survival(min_survival)
            .with_target_fraction(target_fraction);
        if let Some(tc) = target_contribution {
            cfg = cfg.with_target_contribution(tc);
        }
        cfg.validate().map_err(error::waveguide)?;
        Ok(Self { inner: cfg })
    }

    /// Weight-window width ratio `d_high / d_low`.
    #[getter]
    fn window_size(&self) -> f64 {
        self.inner.window_size
    }

    /// Hard cap on copies spawned at a single splitting event.
    #[getter]
    fn max_splits(&self) -> usize {
        self.inner.max_splits
    }

    /// Defensive minimum survival probability for Russian roulette.
    #[getter]
    fn min_survival(&self) -> f64 {
        self.inner.min_survival
    }

    /// Multiplier on launch importance when `target_contribution` is unset.
    #[getter]
    fn target_fraction(&self) -> f64 {
        self.inner.target_fraction
    }

    fn __repr__(&self) -> String {
        format!(
            "<WeightWindowConfig window_size={} max_splits={} min_survival={}>",
            self.inner.window_size, self.inner.max_splits, self.inner.min_survival
        )
    }
}

/// Exact per-cell control expectation `E[g]` on an `Eyebox` grid (M2).
#[pyclass(module = "taffeta", name = "ControlMap", frozen)]
#[derive(Clone)]
pub struct ControlMap {
    /// The engine's control map.
    inner: SeqControlMap,
}

#[pymethods]
impl ControlMap {
    /// Builds a control map from an [`IrradianceMap`] on `eyebox`'s grid.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] if `map` does not match `eyebox`.
    #[staticmethod]
    fn from_irradiance_map(map: &IrradianceMap, eyebox: &Eye) -> PyResult<Self> {
        Ok(Self {
            inner: SeqControlMap::from_irradiance_map(&map.inner, &eyebox.inner).map_err(error::waveguide)?,
        })
    }

    /// Builds a control map directly from a `(bins_y, bins_x)` array of expected
    /// cell energies and the matching [`SubBin`] rule.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] or `ValueError` for invalid shapes.
    #[staticmethod]
    #[pyo3(signature = (values, sub_bin = None))]
    fn from_bins(values: PyReadonlyArray2<'_, f64>, sub_bin: Option<&PySubBin>) -> PyResult<Self> {
        let shape = values.shape();
        if shape.len() != 2 {
            return Err(PyValueError::new_err(format!(
                "control map values must be a (bins_y, bins_x) float64 array, found shape {shape:?}"
            )));
        }
        let (bins_y, bins_x) = (shape[0], shape[1]);
        let flat = crate::convert::rows2(&values, bins_x, "control map values")?;
        let mode = sub_bin.map_or(SubBin::Nearest, |s| s.inner);
        Ok(Self {
            inner: SeqControlMap::from_bins(flat, bins_x, bins_y, mode).map_err(error::waveguide)?,
        })
    }

    /// Expected cell energies, shape `(bins_y, bins_x)`.
    #[getter]
    fn values(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.values.clone(),
            self.inner.bins_y,
            self.inner.bins_x,
            "control map",
        )
    }

    /// Total expected energy inside the eyebox.
    #[getter]
    fn total(&self) -> f64 {
        self.inner.total
    }

    fn __repr__(&self) -> String {
        format!(
            "<ControlMap {}x{} total={:.6}>",
            self.inner.bins_x, self.inner.bins_y, self.inner.total
        )
    }
}

/// Control-variate coefficient rule `β` (M2).
#[pyclass(module = "taffeta", name = "CvCoefficient", frozen)]
#[derive(Clone, Copy)]
pub struct CvCoefficient {
    /// The engine's coefficient choice.
    inner: SeqCvCoefficient,
}

#[pymethods]
impl CvCoefficient {
    /// Fixed unit coefficient `β = 1.0`.
    #[staticmethod]
    fn unit() -> Self {
        Self {
            inner: SeqCvCoefficient::Unit,
        }
    }

    /// Fixed scalar coefficient `β`.
    #[staticmethod]
    fn fixed(beta: f64) -> Self {
        Self {
            inner: SeqCvCoefficient::Fixed(beta),
        }
    }

    /// Per-cell optimal `β` estimated on `pilot_batches` independent pilot batches.
    #[staticmethod]
    #[pyo3(signature = (pilot_batches = 4))]
    fn pilot_optimal(pilot_batches: usize) -> Self {
        Self {
            inner: SeqCvCoefficient::PilotOptimal { pilot_batches },
        }
    }

    fn __repr__(&self) -> String {
        format!("<CvCoefficient {:?}>", self.inner)
    }
}

/// Variance ratios `Var(plain) / Var(cv)` at equal ray count (M2).
#[pyclass(module = "taffeta", name = "CvVarianceRatio", frozen)]
#[derive(Clone)]
pub struct CvVarianceRatio {
    /// The engine's ratios.
    inner: SeqCvVarianceRatio,
    bins_x: usize,
    bins_y: usize,
}

#[pymethods]
impl CvVarianceRatio {
    /// Ratio of squared energy-weighted relative map RMS errors.
    #[getter]
    fn map_rms(&self) -> f64 {
        self.inner.map_rms
    }

    /// Ratio of eyebox efficiency variances.
    #[getter]
    fn efficiency(&self) -> f64 {
        self.inner.efficiency
    }

    /// Ratio of `min / max` uniformity jackknife variances.
    #[getter]
    fn min_over_max(&self) -> f64 {
        self.inner.min_over_max
    }

    /// Ratio of nine-point uniformity jackknife variances.
    #[getter]
    fn nine_point(&self) -> f64 {
        self.inner.nine_point
    }

    /// Ratio of coefficient-of-variation uniformity jackknife variances.
    #[getter]
    fn cv(&self) -> f64 {
        self.inner.cv
    }

    /// Per-cell variance ratio, shape `(bins_y, bins_x)`.
    #[getter]
    fn per_bin(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(
            py,
            self.inner.per_bin.clone(),
            self.bins_y,
            self.bins_x,
            "CV variance ratio",
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "<CvVarianceRatio efficiency={:.2}x map_rms={:.2}x>",
            self.inner.efficiency, self.inner.map_rms
        )
    }
}

/// Output of a control-variate target-error trace (M2).
#[pyclass(module = "taffeta", name = "CvTrace", frozen)]
pub struct CvTrace {
    /// The engine's CV trace result.
    inner: SeqCvTrace,
    bins_x: usize,
    bins_y: usize,
}

#[pymethods]
impl CvTrace {
    /// Control-variate-corrected mean eyebox map, shape `(bins_y, bins_x)`.
    #[getter]
    fn map(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, self.inner.map.clone(), self.bins_y, self.bins_x, "CV map")
    }

    /// Per-cell standard error, shape `(bins_y, bins_x)`.
    #[getter]
    fn error(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        array2_flat(py, self.inner.error.clone(), self.bins_y, self.bins_x, "CV error")
    }

    /// Energy-weighted relative RMS error of the CV map.
    #[getter]
    fn rms(&self) -> f64 {
        self.inner.rms
    }

    /// Plain (uncontrolled) relative RMS error at equal ray count.
    #[getter]
    fn plain_rms(&self) -> f64 {
        self.inner.plain_rms
    }

    /// Control-variate eyebox efficiency.
    #[getter]
    fn efficiency(&self) -> f64 {
        self.inner.efficiency
    }

    /// Standard error of `efficiency`.
    #[getter]
    fn efficiency_se(&self) -> f64 {
        self.inner.efficiency_se
    }

    /// Plain (uncontrolled) eyebox efficiency.
    #[getter]
    fn plain_efficiency(&self) -> f64 {
        self.inner.plain_efficiency
    }

    /// Standard error of `plain_efficiency`.
    #[getter]
    fn plain_efficiency_se(&self) -> f64 {
        self.inner.plain_efficiency_se
    }

    /// Variance ratios `Var(plain) / Var(cv)` at equal ray count.
    #[getter]
    fn variance_ratio(&self) -> CvVarianceRatio {
        CvVarianceRatio {
            inner: self.inner.variance_ratio.clone(),
            bins_x: self.bins_x,
            bins_y: self.bins_y,
        }
    }

    /// Total rays traced (including pilot batches).
    #[getter]
    fn rays(&self) -> usize {
        self.inner.rays
    }

    /// Batches accumulated (excluding pilot batches).
    #[getter]
    fn batches(&self) -> usize {
        self.inner.batches
    }

    /// Whether the target error was met before hitting a cap.
    #[getter]
    fn met(&self) -> bool {
        self.inner.met()
    }

    /// Elapsed wall-clock time in seconds.
    #[getter]
    fn seconds(&self) -> f64 {
        self.inner.seconds
    }

    fn __repr__(&self) -> String {
        format!(
            "<CvTrace rays={} rms={:.4} efficiency={:.6}±{:.6} met={}>",
            self.inner.rays,
            self.inner.rms,
            self.inner.efficiency,
            self.inner.efficiency_se,
            self.inner.met()
        )
    }
}

/// A branching tracer over one configuration.
#[pyclass(module = "taffeta", name = "Tracer")]
pub struct Tracer {
    /// The configuration every call uses.
    config: TraceConfig,
    /// The frozen guide a guided draw consults, when one was supplied.
    guide: Option<SeqRouletteGuide>,
    /// Whether per-ray differential footprint propagation is enabled (L4).
    differentials: bool,
    /// Explicit cell area in mm² for differential launch footprints.
    differential_cell_area: Option<f64>,
    /// Optional ADRRS weight-window configuration (M3).
    weight_window: Option<SeqWeightWindowConfig>,
    /// The pumped elements, when there are any.
    gain: Option<crate::gain::SceneGain>,
}

impl Tracer {
    /// The engine's tracer over a scene (used by non-differential target loops).
    fn engine<'a>(&'a self, scene: &'a Scene) -> SeqTracer<'a> {
        let mut tracer = SeqTracer::new(scene, &self.config);
        if let Some(guide) = &self.guide {
            tracer = tracer.with_guide(guide);
        }
        if let Some(area) = self.differential_cell_area {
            tracer = tracer.with_differential_cell_area(area);
        }
        if let Some(ww) = &self.weight_window {
            tracer = tracer.with_weight_window(ww);
        }
        if let Some(gain) = &self.gain {
            tracer = tracer.with_gain(gain.engine());
        }
        tracer
    }

    /// The engine's tracer for raw ray batches (`trace`, `trace_rays`,
    /// `trace_polarized`): refuses differentials when no explicit `cell_area_mm2`
    /// was supplied, rather than guessing `1.0 mm²`.
    fn engine_for_raw_rays<'a>(&'a self, scene: &'a Scene) -> PyResult<SeqTracer<'a>> {
        if self.differentials && self.differential_cell_area.is_none() {
            return Err(PyValueError::new_err(
                "differentials require an explicit cell_area_mm2 for raw ray batches \
                 (pass Tracer.with_differentials(cell_area_mm2)); only trace_source / \
                 trace_polarized_source can derive it from a SourceGrid",
            ));
        }
        Ok(self.engine(scene))
    }

    /// The engine's tracer for a `SourceGrid` trace: when differentials are
    /// enabled without an explicit `cell_area_mm2`, derives the exact mean
    /// launch cell area from `source.pupil`.
    fn engine_for_source<'a>(&'a self, scene: &'a Scene, source: &Source) -> PyResult<SeqTracer<'a>> {
        let mut tracer = self.engine(scene);
        if self.differentials && self.differential_cell_area.is_none() {
            let mesh = source.inner.pupil.tube_mesh().map_err(error::waveguide)?;
            let areas = mesh.source_areas(&source.inner.pupil.points);
            if areas.is_empty() {
                return Err(PyValueError::new_err(
                    "cannot derive differential cell area from an empty PupilGrid; pass cell_area_mm2 explicitly",
                ));
            }
            #[allow(clippy::cast_precision_loss)]
            let mean_area = areas.iter().sum::<f64>() / areas.len() as f64;
            if !(mean_area.is_finite() && mean_area > 0.0) {
                return Err(PyValueError::new_err(
                    "cannot derive a positive differential cell area from this PupilGrid; pass cell_area_mm2 explicitly",
                ));
            }
            tracer = tracer.with_differential_cell_area(mean_area);
        }
        Ok(tracer)
    }
}

#[pymethods]
impl Tracer {
    #[new]
    fn new(config: &Config) -> Self {
        Self {
            config: config.inner.clone(),
            guide: None,
            differentials: false,
            differential_cell_area: None,
            weight_window: None,
            gain: None,
        }
    }

    /// Supplies a frozen [`RouletteGuide`] for guided roulette.
    ///
    /// It is what a [`TraceConfig.with_roulette_sampling`] of
    /// `RouletteSampling.guided()` consults: with a guide supplied the trace skips
    /// the pilot pass that would train one, which is how a table learned on a
    /// converged study is reused. The table is owned by the tracer, so this
    /// returns a new one.
    #[must_use]
    fn with_guide(&self, guide: &Guide) -> Self {
        Self {
            config: self.config.clone(),
            guide: Some(guide.inner.clone()),
            differentials: self.differentials,
            differential_cell_area: self.differential_cell_area,
            weight_window: self.weight_window.clone(),
            gain: self.gain.clone(),
        }
    }

    /// Pumps elements of the scene, so light that crosses them is amplified.
    ///
    /// Every trace of this tracer applies the gain, except the control-variate
    /// one, which refuses it.
    #[must_use]
    fn with_gain(&self, gain: &crate::gain::SceneGain) -> Self {
        Self {
            config: self.config.clone(),
            guide: self.guide.clone(),
            differentials: self.differentials,
            differential_cell_area: self.differential_cell_area,
            weight_window: self.weight_window.clone(),
            gain: Some(gain.clone()),
        }
    }

    /// Enables opt-in per-ray differential footprint propagation (L4).
    ///
    /// Pass `cell_area_mm2` for raw ray batches (`trace`, `trace_rays`,
    /// `trace_polarized`); leave it `None` only for `trace_source` /
    /// `trace_polarized_source`, which derive the cell area from the
    /// `SourceGrid`'s `PupilGrid`.
    ///
    /// # Errors
    /// `ValueError` if `cell_area_mm2` is provided and is not finite and positive.
    #[pyo3(signature = (cell_area_mm2 = None))]
    fn with_differentials(&self, cell_area_mm2: Option<f64>) -> PyResult<Self> {
        if let Some(a) = cell_area_mm2
            && !(a.is_finite() && a > 0.0)
        {
            return Err(PyValueError::new_err(format!(
                "cell_area_mm2 must be finite and positive, got {a}"
            )));
        }
        Ok(Self {
            config: self.config.clone(),
            guide: self.guide.clone(),
            differentials: true,
            differential_cell_area: cell_area_mm2.or(self.differential_cell_area),
            weight_window: self.weight_window.clone(),
            gain: self.gain.clone(),
        })
    }

    /// Enables opt-in ray differentials with an explicit launch cell area in mm².
    ///
    /// # Errors
    /// `ValueError` if `cell_area_mm2` is not finite and positive.
    fn with_differential_cell_area(&self, cell_area_mm2: f64) -> PyResult<Self> {
        self.with_differentials(Some(cell_area_mm2))
    }

    /// Enables Adjoint-Driven Russian Roulette and Splitting (M3 ADRRS).
    #[must_use]
    fn with_weight_window(&self, window: &WeightWindowConfig) -> Self {
        Self {
            config: self.config.clone(),
            guide: self.guide.clone(),
            differentials: self.differentials,
            differential_cell_area: self.differential_cell_area,
            weight_window: Some(window.inner.clone()),
            gain: self.gain.clone(),
        }
    }

    /// Shared-path polarized-vs-scalar control-variate target-error trace on a
    /// continuous `StochasticSource` (M2).
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] or [`CoreError`][crate::error::CoreError].
    #[pyo3(signature = (plate, source, eyebox, target, control, jones = (1.0, 0.0), coeff = None))]
    #[allow(clippy::too_many_arguments)]
    fn trace_to_target_sampled_cv(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        source: &Stochastic,
        eyebox: &Eye,
        target: &Target,
        control: &ControlMap,
        jones: (f64, f64),
        coeff: Option<&CvCoefficient>,
    ) -> PyResult<CvTrace> {
        let state = JonesVector::new(Complex::new(jones.0, 0.0), Complex::new(jones.1, 0.0));
        let c = coeff.map_or(SeqCvCoefficient::Unit, |x| x.inner);
        let result = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_to_target_sampled_cv(&source.inner, &eyebox.inner, &state, &target.inner, &control.inner, c)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(CvTrace {
            inner: result,
            bins_x: eyebox.inner.bins_x,
            bins_y: eyebox.inner.bins_y,
        })
    }

    /// Traces a batch of rays through `plate`, `cascade`, `facet array` or `prism`.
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
            let engine = self.engine_for_raw_rays(scene)?;
            py.detach(|| engine.trace(&rays).map_err(error::waveguide))
        })??;
        Ok(Batch { results, sources: None })
    }

    /// Traces a batch that is already built, through `plate`, `cascade`, `facet array`
    /// or `prism`.
    ///
    /// This is the engine's own call: no conversion, no normalisation. Its cost is
    /// `Tracer::trace` in Rust to the instruction, which makes it the honest
    /// baseline for an overhead measurement.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    fn trace_rays(&self, py: Python<'_>, plate: &Bound<'_, PyAny>, batch: &RayBatch) -> PyResult<Batch> {
        let results = with_scene(plate, |scene| {
            let engine = self.engine_for_raw_rays(scene)?;
            py.detach(|| engine.trace(&batch.inner).map_err(error::waveguide))
        })??;
        Ok(Batch { results, sources: None })
    }

    /// Traces a batch of hero-wavelength ray bundles (`N = 4` companions) in
    /// scalar mode, releasing the GIL.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    #[pyo3(signature = (plate, batch, hero_config=None))]
    fn trace_hero(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        batch: &HeroRayBatch,
        hero_config: Option<&HeroConfig>,
    ) -> PyResult<HeroTraceBatch> {
        let hcfg = hero_config.map_or_else(SeqHeroConfig::for_colour, |c| c.inner);
        let results = with_scene(plate, |scene| {
            let engine = self.engine_for_raw_rays(scene)?;
            py.detach(|| engine.trace_hero(&batch.inner, &hcfg).map_err(error::waveguide))
        })??;
        Ok(HeroTraceBatch { results })
    }

    /// Traces a batch of hero-wavelength ray bundles (`N = 4` companions) in
    /// polarized mode for input Jones amplitudes `jones`, releasing the GIL.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    #[pyo3(signature = (plate, batch, jones=(1.0, 0.0), hero_config=None))]
    fn trace_hero_polarized(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        batch: &HeroRayBatch,
        jones: (f64, f64),
        hero_config: Option<&HeroConfig>,
    ) -> PyResult<HeroTraceBatch> {
        let hcfg = hero_config.map_or_else(SeqHeroConfig::for_colour, |c| c.inner);
        let state = jones_vector(jones)?;
        let results = with_scene(plate, |scene| {
            let engine = self.engine_for_raw_rays(scene)?;
            py.detach(|| {
                engine
                    .trace_hero_polarized(&batch.inner, &state, &hcfg)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(HeroTraceBatch { results })
    }

    /// Traces every ray a source grid launches, keeping the rays' own field and
    /// wavelength indices so an eyebox can bin them.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] from the engine.
    fn trace_source(&self, py: Python<'_>, plate: &Bound<'_, PyAny>, source: &Source) -> PyResult<Batch> {
        let rays = source.inner.rays().map_err(error::waveguide)?;
        let to_trace: Vec<taffeta::core::Ray> = rays.iter().map(|source| source.ray).collect();
        let results = with_scene(plate, |scene| {
            let engine = self.engine_for_source(scene, source)?;
            py.detach(|| engine.trace(&to_trace).map_err(error::waveguide))
        })??;
        Ok(Batch {
            results,
            sources: Some(rays),
        })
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
            let engine = self.engine_for_raw_rays(scene)?;
            py.detach(|| engine.trace_polarized(&rays, &state).map_err(error::waveguide))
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
            let engine = self.engine_for_source(scene, source)?;
            py.detach(|| engine.trace_polarized(&to_trace, &state).map_err(error::waveguide))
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
                self.engine(scene)
                    .trace_polarized_unpolarized(&rays)
                    .map_err(error::waveguide)
            })
        })?;
        let pair = pair?;
        let (first, second): (Vec<PolarizedTraceResult>, Vec<PolarizedTraceResult>) =
            pair.into_iter().map(|[s, p]| (s, p)).collect::<(Vec<_>, Vec<_>)>();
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
        Ok(Targeted {
            inner: traced,
            bins: (eyebox.inner.bins_x, eyebox.inner.bins_y),
        })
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
        Ok(Targeted {
            inner: traced,
            bins: (eyebox.inner.bins_x, eyebox.inner.bins_y),
        })
    }

    /// [`Tracer::trace_to_target_sampled`] on a continuous
    /// [`StochasticSource`]: fresh scrambled batches until the map's estimated
    /// error reaches the target.
    ///
    /// Each batch draws `target.batch_rays` new points from its own scramble, so
    /// the batches are independent and the spread between them is the error. That
    /// is the whole of the estimate: it says the draw has settled, not that it is
    /// right.
    ///
    /// With `Sequence.sobol()` the batch must be a power of two, which
    /// [`TargetError.sampled`] is; Sobol's stratification holds inside a batch and
    /// `2^m` points are what it wants. The loop works in a deterministic trace too,
    /// where the source is the only randomness — the owner's main use — and in a
    /// draw, where the roulette stays on its own per-ray stream.
    ///
    /// # Errors
    /// ``ValueError`` for a non-power-of-two Sobol batch or a setting the loop
    /// refuses, if `eyebox` is not a single field and wavelength or has been
    /// accumulated into; [`WaveguideError`][crate::error::WaveguideError] for a
    /// scene the engine refuses.
    #[pyo3(signature = (plate, source, eyebox, target))]
    fn trace_to_target_sampled(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        source: &Stochastic,
        eyebox: &Eye,
        target: &Target,
    ) -> PyResult<Sampled> {
        single_slot(eyebox)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_to_target_sampled(&source.inner, &eyebox.inner, &target.inner)
                    .map_err(error::parameter)
            })
        })??;
        Ok(Sampled {
            inner: traced,
            grid: (eyebox.inner.bins_x, eyebox.inner.bins_y),
        })
    }

    /// [`Tracer::trace_to_target_sampled`] on the **field**, stopping on the map's
    /// `S₀`, the energy it delivers cell by cell.
    ///
    /// `jones` is carried through every batch, so this reaches a target for one
    /// input state; an unpolarized beam is the incoherent sum of two orthogonal
    /// states, which is two loops and an addition.
    ///
    /// # Errors
    /// As [`Tracer::trace_to_target_sampled`], plus the polarized trace's own.
    #[pyo3(signature = (plate, source, eyebox, target, jones = (1.0, 0.0)))]
    fn trace_to_target_sampled_polarized(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        source: &Stochastic,
        eyebox: &Eye,
        target: &Target,
        jones: (f64, f64),
    ) -> PyResult<Sampled> {
        let state = jones_vector(jones)?;
        single_slot(eyebox)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_to_target_sampled_polarized(&source.inner, &eyebox.inner, &state, &target.inner)
                    .map_err(error::parameter)
            })
        })??;
        Ok(Sampled {
            inner: traced,
            grid: (eyebox.inner.bins_x, eyebox.inner.bins_y),
        })
    }

    /// One sampled run evaluated at several eye-pupil positions, each from the
    /// **same** rays.
    ///
    /// This is the many-position study: `eyeboxes` comes from
    /// [`Eyebox.at_positions`], each batch is traced once and binned into every
    /// window, and the answer is one [`SampledPosition`] per window. It agrees bit
    /// for bit with tracing each position on its own under the same seed, which is
    /// what makes it a saving and not an approximation.
    ///
    /// # Errors
    /// ``ValueError`` for an empty position list, a window that is not a single
    /// field and wavelength or has been accumulated into, a zero `batch_rays` or
    /// `batches`, or a non-power-of-two `batch_rays` for Sobol;
    /// [`WaveguideError`][crate::error::WaveguideError] for a scene the engine
    /// refuses.
    fn trace_sampled_positions(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        source: &Stochastic,
        eyeboxes: &Bound<'_, PyAny>,
        batch_rays: usize,
        batches: usize,
    ) -> PyResult<Vec<Position>> {
        let (windows, grids) = sampled_windows(eyeboxes)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_sampled_positions(&source.inner, &windows, batch_rays, batches)
                    .map_err(error::parameter)
            })
        })??;
        Ok(join_positions(traced, grids))
    }

    /// Polarized form of [`Tracer::trace_sampled_positions`].
    ///
    /// # Errors
    /// As [`Tracer::trace_sampled_positions`], plus the polarized trace's own.
    #[pyo3(signature = (plate, source, eyeboxes, batch_rays, batches, jones = (1.0, 0.0)))]
    #[allow(clippy::too_many_arguments)]
    fn trace_sampled_positions_polarized(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        source: &Stochastic,
        eyeboxes: &Bound<'_, PyAny>,
        batch_rays: usize,
        batches: usize,
        jones: (f64, f64),
    ) -> PyResult<Vec<Position>> {
        let state = jones_vector(jones)?;
        let (windows, grids) = sampled_windows(eyeboxes)?;
        let traced = with_scene(plate, |scene| {
            py.detach(|| {
                self.engine(scene)
                    .trace_sampled_positions_polarized(&source.inner, &windows, &state, batch_rays, batches)
                    .map_err(error::parameter)
            })
        })??;
        Ok(join_positions(traced, grids))
    }
}

/// The windows of a multi-position run, and the grid each one bins on.
type Windows = (Vec<SeqEyebox>, Vec<(usize, usize)>);

/// The accumulators of a multi-position call, as the engine's own, with their grid
/// sizes.
///
/// A `PyRef` cannot cross into a region that releases the GIL, so each window is
/// copied out first: they are small definitions, not results. Every window is held
/// to the same rules a single-position loop holds one to, so a mistyped
/// accumulator is named with its own message rather than at the first batch.
///
/// # Errors
/// ``ValueError`` for an item that is not an [`Eye`], an empty list, or a window
/// that fails [`single_slot`].
fn sampled_windows(eyeboxes: &Bound<'_, PyAny>) -> PyResult<Windows> {
    let mut windows = Vec::new();
    let mut grids = Vec::new();
    for item in eyeboxes.try_iter()? {
        let item = item?;
        let eye = item
            .extract::<PyRef<'_, Eye>>()
            .map_err(|_| error::argument("expected the Eyebox list Eyebox.at_positions returns"))?;
        single_slot(&eye)?;
        grids.push((eye.inner.bins_x, eye.inner.bins_y));
        windows.push(eye.inner.clone());
    }
    if windows.is_empty() {
        return Err(PyValueError::new_err(
            "a multi-position run needs at least one eyebox; take them from Eyebox.at_positions",
        ));
    }
    Ok((windows, grids))
}

/// The engine's per-position answers, paired with the grid each one was binned on.
fn join_positions(traced: Vec<SeqSampledPosition>, grids: Vec<(usize, usize)>) -> Vec<Position> {
    traced
        .into_iter()
        .zip(grids)
        .map(|(inner, grid)| Position { inner, grid })
        .collect()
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
pub(crate) fn with_scene<T>(plate: &Bound<'_, PyAny>, body: impl FnOnce(&Scene) -> T) -> PyResult<T> {
    if let Ok(plate) = plate.extract::<PyRef<'_, Plate>>() {
        return Ok(body(plate.scene()));
    }
    if let Ok(cascade) = plate.extract::<PyRef<'_, Cascade>>() {
        return Ok(body(cascade.scene()));
    }
    if let Ok(array) = plate.extract::<PyRef<'_, crate::facets::FacetArray>>() {
        return Ok(body(array.scene()));
    }
    if let Ok(prism) = plate.extract::<PyRef<'_, crate::prism::Prism>>() {
        return Ok(body(prism.scene()));
    }
    if let Ok(pentaprism) = plate.extract::<PyRef<'_, crate::prism::Pentaprism>>() {
        return Ok(body(pentaprism.scene()));
    }
    if let Ok(roof) = plate.extract::<PyRef<'_, crate::prism::RoofPrism>>() {
        return Ok(body(roof.scene()));
    }
    if let Ok(assembly) = plate.extract::<PyRef<'_, crate::assembly::Assembly>>() {
        return Ok(body(assembly.scene()));
    }
    if let Ok(solid) = plate.extract::<PyRef<'_, crate::assembly::Polyhedron>>() {
        return Ok(body(solid.scene()));
    }
    Err(error::argument(
        "expected a Plate, a Cascade, a FacetArray, a Prism, a Pentaprism or a RoofPrism from a waveguide builder, an Assembly or a Polyhedron",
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

    /// One accumulator per eye-pupil position, for `Tracer.trace_sampled_positions`.
    ///
    /// `positions_mm` are the centres of the windows on the detector, and each
    /// window is the same rectangle there, so a study of an eyebox along a line or
    /// over a grid is one call and one shared ray set.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an empty position
    /// list, a non-finite centre, or an extent or bin count the engine refuses.
    #[staticmethod]
    #[pyo3(signature = (detector, positions_mm, half_width_mm, half_height_mm, bins_x, bins_y))]
    fn at_positions(
        detector: usize,
        positions_mm: Vec<(f64, f64)>,
        half_width_mm: f64,
        half_height_mm: f64,
        bins_x: usize,
        bins_y: usize,
    ) -> PyResult<Vec<Self>> {
        let windows = SeqEyebox::at_positions(detector, &positions_mm, half_width_mm, half_height_mm, bins_x, bins_y)
            .map_err(error::parameter)?;
        Ok(windows.into_iter().map(|inner| Self { inner }).collect())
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
            inner: SeqEyebox::from_source(detector, &source.inner, bins_x, bins_y, half_width_mm, half_height_mm)
                .map_err(error::waveguide)?,
        })
    }

    /// Deposits each hit over the neighbouring cells by its position within its
    /// cell, instead of into the nearest one.
    #[must_use]
    fn with_sub_bin_spreading(&self) -> Self {
        Self {
            inner: self.inner.clone().with_sub_bin_spreading(),
        }
    }

    /// Also accumulates the Stokes parameters of the delivered light.
    #[must_use]
    fn with_stokes(&self) -> Self {
        Self {
            inner: self.inner.clone().with_stokes(),
        }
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
    fn accumulate_polarized(&mut self, plate: &Bound<'_, PyAny>, batch: &Polarized) -> PyResult<()> {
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
    fn accumulate_polarized_rays(&mut self, plate: &Bound<'_, PyAny>, batch: &Polarized) -> PyResult<()> {
        with_scene(plate, |scene| -> PyResult<()> {
            for trace in &batch.traces {
                self.inner.accumulate(scene, trace, 0, 0).map_err(error::waveguide)?;
            }
            Ok(())
        })?
    }

    /// Accumulates hero-wavelength detector hits into a CIE XYZ map of shape
    /// `(bins_y, bins_x, 3)`.
    ///
    /// `observer` is `"1931_2deg"` (default), `"1964_10deg"`, `"2006_2deg"`,
    /// or `"2006_10deg"`.
    #[pyo3(signature = (plate, batch, observer="1931_2deg"))]
    fn xyz_map_from_hero(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        batch: &HeroTraceBatch,
        observer: &str,
    ) -> PyResult<Py<PyArray3<f64>>> {
        let obs = parse_observer(observer)?;
        let map = with_scene(plate, |scene| {
            self.inner
                .xyz_map_from_hero(scene, &batch.results, obs)
                .map_err(error::waveguide)
        })??;
        let mut flat = Vec::with_capacity(map.ny * map.nx * 3);
        for c in &map.xyz {
            flat.extend_from_slice(c);
        }
        let arr = numpy::ndarray::Array3::from_shape_vec((map.ny, map.nx, 3), flat)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Reconstructs an [`IrradianceMap`] from a hero trace batch carrying
    /// per-companion ray-differential footprints (`Tracer.with_differentials`).
    /// Each companion with a positive weight is splatted with its own footprint.
    ///
    /// Releases the GIL.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError].
    fn irradiance_map_hero_differentials(
        &self,
        py: Python<'_>,
        estimator: &DifferentialEstimator,
        plate: &Bound<'_, PyAny>,
        batch: &HeroTraceBatch,
    ) -> PyResult<IrradianceMap> {
        let map = with_scene(plate, |scene| {
            py.detach(|| {
                self.inner
                    .irradiance_map_hero_differentials(&estimator.inner, scene, &batch.results)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(IrradianceMap { inner: map })
    }

    /// Builds a complete per-cell [`ColourMap`] from a hero-wavelength trace
    /// batch (scalar or polarized) in one call.
    ///
    /// Releases the GIL while accumulating hits and running KDE/colour metrics.
    #[pyo3(signature = (plate, batch, config=None))]
    fn colour_map_from_hero(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        batch: &HeroTraceBatch,
        config: Option<&crate::colour::ColourReportConfig>,
    ) -> PyResult<crate::colour::ColourMap> {
        let cfg = config.map_or_else(taffeta::waveguide::ColourReportConfig::default, |c| c.inner);
        let results = &batch.results;
        let map = with_scene(plate, |scene| {
            py.detach(|| self.inner.colour_map_from_hero(scene, results, &cfg))
                .map_err(error::waveguide)
        })??;
        Ok(crate::colour::ColourMap { inner: map })
    }

    /// Builds a [`ColourMap`] with per-cell standard errors and 95 % summary
    /// confidence intervals from two or more independent hero trace batches.
    ///
    /// Releases the GIL during accumulation and leave-one-batch-out jackknife.
    #[pyo3(signature = (plate, batches, config=None))]
    fn colour_map_from_hero_batches(
        &self,
        py: Python<'_>,
        plate: &Bound<'_, PyAny>,
        batches: Vec<PyRef<'_, HeroTraceBatch>>,
        config: Option<&crate::colour::ColourReportConfig>,
    ) -> PyResult<crate::colour::ColourMap> {
        let cfg = config.map_or_else(taffeta::waveguide::ColourReportConfig::default, |c| c.inner);
        let owned: Vec<Vec<taffeta::waveguide::HeroTraceResult<4>>> =
            batches.iter().map(|b| b.results.clone()).collect();
        let map = with_scene(plate, |scene| {
            py.detach(|| self.inner.colour_map_from_hero_batches(scene, &owned, &cfg))
                .map_err(error::waveguide)
        })??;
        Ok(crate::colour::ColourMap { inner: map })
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
        let rows: Vec<Vec<f64>> = map.chunks_exact(bins_x).map(<[f64]>::to_vec).collect();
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
    /// Each is a `bins_y × bins_x` array like [`Eye::map`]. Fields are rotated
    /// from their arrival directions to detector-local +z along the shortest
    /// arc, then read on detector x/y. For an absorbing detector, `S0` is the
    /// energy map cell for cell. Returns `None` without [`Eye::with_stokes`].
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn stokes_map(&self, py: Python<'_>, field: usize, wavelength: usize) -> PyResult<Option<StokesMaps>> {
        let Some(cells) = self.inner.stokes_map(field, wavelength).map_err(error::waveguide)? else {
            return Ok(None);
        };
        let (bins_x, bins_y) = (self.inner.bins_x, self.inner.bins_y);
        let channel = |pick: fn(&Stokes) -> f64, what: &str| stokes_channel(py, cells, bins_x, bins_y, pick, what);
        Ok(Some((
            channel(|cell| cell.s0, "the S₀ map")?,
            channel(|cell| cell.s1, "the S₁ map")?,
            channel(|cell| cell.s2, "the S₂ map")?,
            channel(|cell| cell.s3, "the S₃ map")?,
        )))
    }

    /// The Stokes vector of everything delivered to the eyebox for one field and
    /// wavelength, summed over the cells in detector x/y coordinates.
    /// For an absorbing detector, `S0` is the energy inside the extent.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] for an index outside the
    /// grid.
    fn stokes_total(&self, field: usize, wavelength: usize) -> PyResult<Option<(f64, f64, f64, f64)>> {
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
        self.inner
            .polarization_degree(field, wavelength)
            .map_err(error::waveguide)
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

    /// The detector [`MapGrid`] matching this eyebox's extent and bin counts.
    #[getter]
    fn grid(&self) -> MapGrid {
        MapGrid {
            inner: self.inner.grid(),
        }
    }

    /// Reconstructs an [`IrradianceMap`] for `(field, wavelength)` using any
    /// estimator (`Binning`, `RayTubes`, `DifferentialEstimator`, or `AdaptiveKde`).
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] or `TypeError`.
    #[pyo3(signature = (estimator, plate, source, batch, field = 0, wavelength = 0))]
    #[allow(clippy::too_many_arguments)]
    fn irradiance_map(
        &self,
        py: Python<'_>,
        estimator: &Bound<'_, PyAny>,
        plate: &Bound<'_, PyAny>,
        source: &Source,
        batch: &Batch,
        field: usize,
        wavelength: usize,
    ) -> PyResult<IrradianceMap> {
        let est = extract_estimator(estimator)?;
        let map = with_scene(plate, |scene| {
            py.detach(|| {
                self.inner
                    .irradiance_map(est.as_ref(), scene, &source.inner, &batch.results, field, wavelength)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(IrradianceMap { inner: map })
    }

    /// Reconstructs one [`IrradianceMap`] per `(field, wavelength)` slot in
    /// `[field * n_wavelengths + wavelength]` order.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError] or `TypeError`.
    fn irradiance_maps(
        &self,
        py: Python<'_>,
        estimator: &Bound<'_, PyAny>,
        plate: &Bound<'_, PyAny>,
        source: &Source,
        batch: &Batch,
    ) -> PyResult<Vec<IrradianceMap>> {
        let est = extract_estimator(estimator)?;
        let maps = with_scene(plate, |scene| {
            py.detach(|| {
                self.inner
                    .irradiance_maps(est.as_ref(), scene, &source.inner, &batch.results)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(maps.into_iter().map(|inner| IrradianceMap { inner }).collect())
    }

    /// Reconstructs an [`IrradianceMap`] from any `WaveguideBatch` whose hits
    /// carry ray-differential footprints (`Tracer.with_differentials`).
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError].
    fn irradiance_map_differentials(
        &self,
        py: Python<'_>,
        estimator: &DifferentialEstimator,
        plate: &Bound<'_, PyAny>,
        batch: &Batch,
    ) -> PyResult<IrradianceMap> {
        let map = with_scene(plate, |scene| {
            py.detach(|| {
                self.inner
                    .irradiance_map_differentials(&estimator.inner, scene, &batch.results)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(IrradianceMap { inner: map })
    }

    /// Reconstructs a stochastic [`BatchIrradianceEstimate`] with per-cell
    /// Student-t 95 % CIs across independent differential `WaveguideBatch`es.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError].
    fn irradiance_map_batches(
        &self,
        py: Python<'_>,
        estimator: &DifferentialEstimator,
        plate: &Bound<'_, PyAny>,
        batches: Vec<PyRef<'_, Batch>>,
    ) -> PyResult<BatchIrradianceEstimate> {
        let owned: Vec<Vec<TraceResult>> = batches.iter().map(|b| b.results.clone()).collect();
        let est = with_scene(plate, |scene| {
            py.detach(|| {
                self.inner
                    .irradiance_map_batches(&estimator.inner, scene, &owned)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(BatchIrradianceEstimate { inner: est })
    }

    /// Reconstructs an [`IrradianceMap`] from a `PolarizedWaveguideBatch`
    /// carrying ray-differential footprints.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError].
    fn irradiance_map_polarized_differentials(
        &self,
        py: Python<'_>,
        estimator: &DifferentialEstimator,
        plate: &Bound<'_, PyAny>,
        batch: &Polarized,
    ) -> PyResult<IrradianceMap> {
        let map = with_scene(plate, |scene| {
            py.detach(|| {
                self.inner
                    .irradiance_map_differentials(&estimator.inner, scene, &batch.traces)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(IrradianceMap { inner: map })
    }

    /// Reconstructs a stochastic [`BatchIrradianceEstimate`] across independent
    /// polarized differential `PolarizedWaveguideBatch`es.
    ///
    /// # Errors
    /// [`WaveguideError`][crate::error::WaveguideError].
    fn irradiance_map_polarized_batches(
        &self,
        py: Python<'_>,
        estimator: &DifferentialEstimator,
        plate: &Bound<'_, PyAny>,
        batches: Vec<PyRef<'_, Polarized>>,
    ) -> PyResult<BatchIrradianceEstimate> {
        let owned: Vec<Vec<TraceResult>> = batches.iter().map(|b| b.traces.clone()).collect();
        let est = with_scene(plate, |scene| {
            py.detach(|| {
                self.inner
                    .irradiance_map_batches(&estimator.inner, scene, &owned)
                    .map_err(error::waveguide)
            })
        })??;
        Ok(BatchIrradianceEstimate { inner: est })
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

/// Integrates an [`IrradianceMap`] over a circular eye pupil at `centre` with
/// `radius` in mm.
#[pyfunction]
fn pupil_power_from_map(map: &IrradianceMap, centre: (f64, f64), radius: f64) -> f64 {
    seq_pupil_power_from_map(&map.inner, centre, radius)
}

/// Integrates an [`IrradianceMap`] over circular eye pupils at every position
/// in `positions`, returning a 1-D `float64` NumPy array.
#[pyfunction]
fn pupil_sweep_from_map(
    py: Python<'_>,
    map: &IrradianceMap,
    positions: Vec<(f64, f64)>,
    radius: f64,
) -> Py<numpy::PyArray1<f64>> {
    let powers = seq_pupil_sweep_from_map(&map.inner, &positions, radius);
    array1(py, powers)
}

pub(crate) fn parse_observer(name: &str) -> PyResult<Observer> {
    match name {
        "1931_2deg" => Ok(Observer::Cie1931_2deg),
        "1964_10deg" => Ok(Observer::Cie1964_10deg),
        "2006_2deg" => Ok(Observer::Cie2006_2deg),
        "2006_10deg" => Ok(Observer::Cie2006_10deg),
        other => Err(PyValueError::new_err(format!(
            "unknown observer '{other}': expected '1931_2deg', '1964_10deg', '2006_2deg', or '2006_10deg'"
        ))),
    }
}

/// Importance sampling density for hero-wavelength tracing.
#[pyclass(module = "taffeta", name = "HeroDensity", frozen)]
#[derive(Clone)]
pub struct HeroDensity {
    inner: SeqHeroDensity,
}

#[pymethods]
impl HeroDensity {
    /// Product density `p(λ) ∝ S(λ) · (x̄ + ȳ + z̄)(λ)` for CIE colour metrics.
    #[staticmethod]
    #[pyo3(signature = (observer="1931_2deg"))]
    fn color(observer: &str) -> PyResult<Self> {
        Ok(Self {
            inner: SeqHeroDensity::Color {
                observer: parse_observer(observer)?,
            },
        })
    }

    /// Product density `p(λ) ∝ S(λ) · V(λ)` for photometry.
    #[staticmethod]
    fn photometry() -> Self {
        Self {
            inner: SeqHeroDensity::Photometry,
        }
    }

    /// Source density `p(λ) = S(λ)` for radiometry.
    #[staticmethod]
    fn radiometry() -> Self {
        Self {
            inner: SeqHeroDensity::Radiometry,
        }
    }

    /// Product density `p(λ) ∝ S(λ) · R(λ)` for a user-supplied detector
    /// response :class:`Spectrum`.
    #[staticmethod]
    fn response(spectrum: &crate::sampling::Spectrum) -> Self {
        Self {
            inner: SeqHeroDensity::Response(spectrum.inner().clone()),
        }
    }

    /// Closed-form visible density (Radziszewski et al. 2009) on 360–830 nm.
    #[staticmethod]
    fn visible_fallback() -> Self {
        Self {
            inner: SeqHeroDensity::VisibleFallback,
        }
    }

    fn __repr__(&self) -> String {
        let label = match self.inner {
            SeqHeroDensity::Color { .. } => "color",
            SeqHeroDensity::Photometry => "photometry",
            SeqHeroDensity::Radiometry => "radiometry",
            SeqHeroDensity::Response(_) => "response",
            SeqHeroDensity::VisibleFallback => "visible_fallback",
        };
        format!("<HeroDensity {label}>")
    }
}

/// Precomputed hero-wavelength importance sampler built from a source
/// :class:`WavelengthDomain` and a :class:`HeroDensity`.
#[pyclass(module = "taffeta", name = "HeroImportance", frozen)]
#[derive(Clone)]
pub struct HeroImportance {
    inner: SeqHeroImportance,
}

#[pymethods]
impl HeroImportance {
    /// Compiles an importance sampler on a 0.1 nm grid for `domain` and
    /// `density`.
    #[new]
    fn new(domain: &LaunchWavelength, density: &HeroDensity) -> PyResult<Self> {
        Ok(Self {
            inner: SeqHeroImportance::new(&domain.inner, &density.inner).map_err(error::waveguide)?,
        })
    }

    /// Fallback importance sampler for an unspecified flat white source on
    /// 360–830 nm.
    #[staticmethod]
    fn visible_white() -> Self {
        Self {
            inner: SeqHeroImportance::visible_white(),
        }
    }

    fn __repr__(&self) -> &'static str {
        "<HeroImportance>"
    }
}

/// Configuration for hero-wavelength tracing (branch-aware dispersion policy
/// and tolerance).
#[pyclass(module = "taffeta", name = "HeroConfig")]
#[derive(Clone, Copy)]
pub struct HeroConfig {
    inner: SeqHeroConfig,
}

#[pymethods]
impl HeroConfig {
    /// Default configuration for colour metrics (`policy="split"`).
    #[staticmethod]
    fn for_colour() -> Self {
        Self {
            inner: SeqHeroConfig::for_colour(),
        }
    }

    /// Default configuration for flux-only runs (`policy="terminate"`).
    #[staticmethod]
    fn for_flux() -> Self {
        Self {
            inner: SeqHeroConfig::for_flux(),
        }
    }

    /// Returns a new config with `policy` (`"split"` or `"terminate"`).
    fn with_policy(&self, policy: &str) -> PyResult<Self> {
        let p = match policy {
            "split" => SeqDispersionPolicy::Split,
            "terminate" => SeqDispersionPolicy::Terminate,
            other => {
                return Err(PyValueError::new_err(format!(
                    "unknown dispersion policy '{other}': expected 'split' or 'terminate'"
                )));
            }
        };
        Ok(Self {
            inner: self.inner.with_policy(p),
        })
    }

    /// Returns a new config with refractive-index / direction dispersion
    /// tolerance `tol`.
    fn with_dispersion_tol(&self, tol: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.with_dispersion_tol(tol).map_err(error::waveguide)?,
        })
    }

    /// `"split"` or `"terminate"`.
    #[getter]
    fn policy(&self) -> &'static str {
        match self.inner.policy {
            SeqDispersionPolicy::Split => "split",
            SeqDispersionPolicy::Terminate => "terminate",
        }
    }

    /// Dispersion tolerance.
    #[getter]
    fn dispersion_tol(&self) -> f64 {
        self.inner.dispersion_tol
    }

    fn __repr__(&self) -> String {
        format!(
            "<HeroConfig policy={}, tol={:.1e}>",
            self.policy(),
            self.inner.dispersion_tol
        )
    }
}

/// A batch of sampled hero-wavelength ray bundles (`N = 4` companions).
#[pyclass(module = "taffeta", name = "HeroRayBatch")]
pub struct HeroRayBatch {
    inner: Vec<SeqHeroRay<4>>,
}

#[pymethods]
impl HeroRayBatch {
    /// Sampled wavelengths in nm, shape `(count, 4)`.
    fn wavelengths_nm(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let n = self.inner.len();
        let mut flat = Vec::with_capacity(n * 4);
        for r in &self.inner {
            flat.extend_from_slice(&r.wavelengths.wavelengths_nm);
        }
        let arr =
            numpy::ndarray::Array2::from_shape_vec((n, 4), flat).map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Initial per-wavelength weights, shape `(count, 4)`.
    fn weights(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let n = self.inner.len();
        let mut flat = Vec::with_capacity(n * 4);
        for r in &self.inner {
            flat.extend_from_slice(&r.weights);
        }
        let arr =
            numpy::ndarray::Array2::from_shape_vec((n, 4), flat).map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __repr__(&self) -> String {
        format!("<HeroRayBatch {} bundles × 4>", self.inner.len())
    }
}

/// Results of tracing a :class:`HeroRayBatch`.
#[pyclass(module = "taffeta", name = "HeroTraceBatch")]
pub struct HeroTraceBatch {
    results: Vec<SeqHeroTraceResult<4>>,
}

#[pymethods]
impl HeroTraceBatch {
    /// Total energy taken from pumped elements; see `Tracer.with_gain`.
    fn total_gained(&self) -> f64 {
        self.results.iter().flat_map(|r| r.gained).sum()
    }

    /// Total CIE `(X, Y, Z)` delivered across all detector hits.
    #[pyo3(signature = (observer="1931_2deg"))]
    fn total_xyz(&self, observer: &str) -> PyResult<(f64, f64, f64)> {
        let obs = parse_observer(observer)?;
        let mut tot = [0.0; 3];
        for r in &self.results {
            let c = r.total_xyz(obs);
            tot[0] += c[0];
            tot[1] += c[1];
            tot[2] += c[2];
        }
        Ok((tot[0], tot[1], tot[2]))
    }

    /// Total scalar energy delivered across all wavelengths and bundles.
    fn total_delivered(&self) -> f64 {
        self.results.iter().map(SeqHeroTraceResult::total_delivered).sum()
    }

    /// Total number of dispersive separation events across the batch.
    fn terminations(&self) -> u64 {
        self.results.iter().map(|r| u64::from(r.terminations)).sum()
    }

    /// Total number of dispersive split events across the batch.
    fn splits(&self) -> u64 {
        self.results.iter().map(|r| u64::from(r.splits)).sum()
    }

    /// The ray-differential footprints of the hits, in the row order of
    /// `hit_points`. Empty when the tracer carried no differentials.
    fn detector_footprints(&self) -> crate::hero_footprints::HeroFootprints {
        crate::hero_footprints::collect(&self.results)
    }

    /// Total number of detector hits across all bundles.
    fn hit_count(&self) -> usize {
        self.results.iter().map(|r| r.detector_hits.len()).sum()
    }

    /// Per-hit wavelengths in nm, shape `(hit_count, 4)`.
    fn hit_wavelengths_nm(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let h = self.hit_count();
        let mut flat = Vec::with_capacity(h * 4);
        for r in &self.results {
            for hit in &r.detector_hits {
                flat.extend_from_slice(&hit.wavelengths_nm);
            }
        }
        let arr =
            numpy::ndarray::Array2::from_shape_vec((h, 4), flat).map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Per-hit delivered weights, shape `(hit_count, 4)`.
    fn hit_weights(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let h = self.hit_count();
        let mut flat = Vec::with_capacity(h * 4);
        for r in &self.results {
            for hit in &r.detector_hits {
                flat.extend_from_slice(&hit.weights);
            }
        }
        let arr =
            numpy::ndarray::Array2::from_shape_vec((h, 4), flat).map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    /// Global hit coordinates in mm, shape `(hit_count, 3)`.
    fn hit_points(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let h = self.hit_count();
        let mut flat = Vec::with_capacity(h * 3);
        for r in &self.results {
            for hit in &r.detector_hits {
                flat.extend_from_slice(&[hit.point.x, hit.point.y, hit.point.z]);
            }
        }
        let arr =
            numpy::ndarray::Array2::from_shape_vec((h, 3), flat).map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(arr.into_pyarray(py).unbind())
    }

    fn __len__(&self) -> usize {
        self.results.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<HeroTraceBatch {} bundles, {} hits, {} terminations>",
            self.results.len(),
            self.hit_count(),
            self.terminations()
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
    m.add_class::<LaunchPupil>()?;
    m.add_class::<LaunchField>()?;
    m.add_class::<LaunchWavelength>()?;
    m.add_class::<Stochastic>()?;
    m.add_class::<RayBatch>()?;
    m.add_class::<HeroDensity>()?;
    m.add_class::<HeroImportance>()?;
    m.add_class::<HeroConfig>()?;
    m.add_class::<HeroRayBatch>()?;
    m.add_class::<HeroTraceBatch>()?;
    m.add_class::<Cutoff>()?;
    m.add_class::<Draw>()?;
    m.add_class::<Guide>()?;
    m.add_class::<WeightWindowConfig>()?;
    m.add_class::<ControlMap>()?;
    m.add_class::<CvCoefficient>()?;
    m.add_class::<CvVarianceRatio>()?;
    m.add_class::<CvTrace>()?;
    m.add_class::<Metric>()?;
    m.add_class::<Stopping>()?;
    m.add_class::<SamplingMetric>()?;
    m.add_class::<Flatness>()?;
    m.add_class::<Bars>()?;
    m.add_class::<Config>()?;
    m.add_class::<Batch>()?;
    m.add_class::<Tracer>()?;
    m.add_class::<Target>()?;
    m.add_class::<Targeted>()?;
    m.add_class::<Sampled>()?;
    m.add_class::<Position>()?;
    m.add_class::<Eye>()?;
    m.add_class::<Step>()?;
    m.add_class::<Record>()?;
    m.add_class::<Polarized>()?;
    m.add_function(wrap_pyfunction!(pupil_power_from_map, m)?)?;
    m.add_function(wrap_pyfunction!(pupil_sweep_from_map, m)?)?;
    // The batch of batches a uniformity error bar needs before it is calibrated.
    m.add("MIN_UNIFORMITY_BATCHES", taffeta::waveguide::MIN_UNIFORMITY_BATCHES)?;
    Ok(())
}
