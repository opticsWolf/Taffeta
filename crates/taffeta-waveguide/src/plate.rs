//! Builders for the two waveguide families: a grating slab and a
//! partial-mirror cascade.
//!
//! [`SlabBuilder`] makes a plate of thickness `d` with an in-coupler, folds
//! and an out-coupler as [`GratingSpec`] footprints on either face, which is
//! MANIFEST §5.1: one body, several named 2-D regions per face, each with its
//! own grating vector and order set. The two large faces carry the optics; the
//! four edge faces of the rectangle are real surfaces too ([`EdgeWalls`]), so a
//! guided ray that reaches the rim is stopped by a wall instead of quietly
//! leaving the outline. With an absorbing rim — the default — that energy is
//! booked as loss at the edge, in its own bucket, rather than as an optical
//! loss. The guided beam itself is the order-0 branch of a
//! [`GuidedGrating`] plus total internal
//! reflection everywhere else — the loop the collected sources cannot express
//! (MANIFEST §5.3).
//!
//! [`CascadeBuilder`] makes the reflective family: `N` tilted embedded
//! partially reflecting surfaces inside a slab, each with its own
//! [`Coating`], which is MANIFEST §5.4.
//!
//! Both builders derive the medium on each side of a face from the geometry
//! instead of asking for it: the slab's inside is always the plate material
//! and its outside the ambient one.

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Coated, OrderEfficiency, Reflective, Refractive};
use taffeta_core::nalgebra::Rotation3;
use taffeta_core::phase::LinearGrating;
use taffeta_core::{Aperture, Coating, CoatingSide, Frame, Interaction, Material, Reversed, Surface, Vec3};

use crate::coupler::{Coupler, PlateView};
use crate::error::{Error, Result, positive};
use crate::grating::{GuidedGrating, Regional};
use crate::scene::{Scene, SceneSurface, SurfaceRole};

/// Which face of a slab a region sits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Face {
    /// The face at local z = 0.
    Bottom,
    /// The face at local z = `thickness`.
    Top,
}

/// The stacks on the two large faces of a slab, each already oriented for its
/// own face.
///
/// Both faces have the plate's `+z` as their local `+z`, so the bottom face's
/// front (local −z) is the ambient side and the top face's front is the plate's
/// inside. A stack written from the ambient side therefore needs a [`Reversed`]
/// wrapper on the top face and none on the bottom, and this type is what
/// applies that once, at build time, instead of at every hit.
#[derive(Debug, Clone, Default)]
struct FaceCoating {
    /// The stack on the bottom face, oriented for that face's frame.
    bottom: Option<Arc<dyn Coating>>,
    /// The stack on the top face, oriented for that face's frame.
    top: Option<Arc<dyn Coating>>,
}

impl FaceCoating {
    /// One stack on both faces, each listed from its own face's front.
    fn both(coating: Arc<dyn Coating>) -> Self {
        Self {
            bottom: Some(coating.clone()),
            top: Some(coating),
        }
    }

    /// `coating`, listed **from the ambient side**, on `face`.
    fn with_ambient_side(mut self, face: Face, coating: Arc<dyn Coating>) -> Self {
        match face {
            // The bottom face's front is the ambient side already.
            Face::Bottom => self.bottom = Some(coating),
            // The top face's front is the plate's inside, so a stack written
            // from the ambient side is listed from its back.
            Face::Top => self.top = Some(Arc::new(Reversed::new(coating))),
        }
        self
    }

    /// The stack on one face, oriented for it.
    fn on(&self, face: Face) -> Option<&Arc<dyn Coating>> {
        match face {
            Face::Bottom => self.bottom.as_ref(),
            Face::Top => self.top.as_ref(),
        }
    }
}

/// One of the four edge faces of a rectangular slab.
///
/// The edges are the side walls of the plate, perpendicular to the two large
/// faces and closing the rectangle of the outline. [`Edge::ALL`] is the order
/// [`Plate::walls`] uses, and [`Edge::outward`] is the direction each one looks
/// in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Edge {
    /// The edge at local x = `−half_width`.
    MinusX,
    /// The edge at local x = `+half_width`.
    PlusX,
    /// The edge at local y = `−half_height`.
    MinusY,
    /// The edge at local y = `+half_height`.
    PlusY,
}

impl Edge {
    /// The four edges, in the order the builder creates them.
    pub const ALL: [Self; 4] = [Self::MinusX, Self::PlusX, Self::MinusY, Self::PlusY];

    /// Position of the edge in [`Edge::ALL`], which is also its index in
    /// [`Plate::walls`].
    #[must_use]
    pub const fn index(self) -> usize {
        match self {
            Self::MinusX => 0,
            Self::PlusX => 1,
            Self::MinusY => 2,
            Self::PlusY => 3,
        }
    }

    /// The outward normal of the edge in the slab's frame: the direction the
    /// wall faces, away from the plate's interior.
    #[must_use]
    pub fn outward(self) -> Vec3 {
        match self {
            Self::MinusX => -Vec3::x(),
            Self::PlusX => Vec3::x(),
            Self::MinusY => -Vec3::y(),
            Self::PlusY => Vec3::y(),
        }
    }

    /// The name used in the surface's label, `slab.edge.plus_x` and so on.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::MinusX => "minus_x",
            Self::PlusX => "plus_x",
            Self::MinusY => "minus_y",
            Self::PlusY => "plus_y",
        }
    }
}

/// What an edge face of a slab does to the light that reaches it.
///
/// A real plate has a rim, and what happens there decides whether the guided
/// light that overshoots the out-coupler comes back into the guide, leaves the
/// part, or is swallowed by a blackened edge.
#[derive(Debug, Clone)]
pub enum WallBehaviour {
    /// The default: the ray stops at the wall and its energy is booked as loss
    /// at the edge, in [`TraceResult::edge`](crate::TraceResult::edge).
    Absorbing,
    /// A polished rim: a plain refractive face, so a ray below the critical
    /// angle refracts out of the plate and one above it reflects by total
    /// internal reflection and stays guided.
    Polished,
    /// A coated rim: the split between reflection and transmission is the
    /// coating's, and the light it reflects stays in the plate.
    ///
    /// The stack is listed **from the plate's side** by default, because that is
    /// the side a rim is asked about: a wall's local `+z` is its outward normal
    /// (see `EdgeWalls::surface`), so the wall's **front** — the local `−z` side
    /// a [`Coating`] means — is the plate's inside, and a stack written from the
    /// inside is the raw stack. [`WallBehaviour::coated`] is that default;
    /// [`WallBehaviour::with_side`] says otherwise for a stack written from the
    /// outside, installing it behind [`Reversed`].
    ///
    /// Nothing about a rim's numbers changes by default: `Front` hands the
    /// interaction the coating itself, unwrapped, so a scene built before this
    /// field existed is built the same way now.
    Coated {
        /// The stack the rim carries.
        coating: Arc<dyn Coating>,
        /// The side of the wall the stack is listed from.
        side: CoatingSide,
    },
    /// A mirrored face: an **ideal** reflector, `R = 1` for every angle,
    /// wavelength and polarization, so the ray leaves by specular reflection and
    /// nothing is lost here.
    ///
    /// This is [`Reflective`] with no coating. Use [`Self::CoatedMirror`]
    /// to model a physical coating on a mirror.
    ///
    /// It exists because a pentaprism's two reflecting faces are met at 22.5° —
    /// far below the critical angle — so leaving them polished sends most of the
    /// beam straight through. A polarized trace sees no phase and no
    /// diattenuation here, which is what an ideal mirror is.
    Mirror,
    /// An opaque specular reflector with a physical coating. Unreflected
    /// power is absorbed at the face.
    CoatedMirror {
        /// Coating that supplies the reflection amplitudes and powers.
        coating: Arc<dyn Coating>,
        /// Side from which the coating is specified.
        side: CoatingSide,
    },
}

impl WallBehaviour {
    /// A coated rim whose stack is listed **from the plate's side**: the reading
    /// a rim's stack has always had here, and the one
    /// [`WallBehaviour::Coated`] carries.
    #[must_use]
    pub fn coated(coating: Arc<dyn Coating>) -> Self {
        Self::Coated {
            coating,
            side: CoatingSide::Front,
        }
    }

    /// A coated rim whose stack is listed from `side`.
    ///
    /// [`CoatingSide::Back`] is the reading for a stack written from the
    /// **outside** of the plate: a wall's front is the plate's inside, so the
    /// outside is its back and the stack goes in behind
    /// [`Reversed`]. `FacingDirection(v)` resolves
    /// against the wall's outward normal the same way.
    #[must_use]
    pub fn coated_from(side: CoatingSide, coating: Arc<dyn Coating>) -> Self {
        Self::Coated { coating, side }
    }

    /// The same behaviour with its stack listed from `side`; a behaviour with no
    /// stack of its own comes back unchanged.
    #[must_use]
    pub fn with_side(self, side: CoatingSide) -> Self {
        match self {
            Self::Coated { coating, .. } => Self::Coated { coating, side },
            Self::CoatedMirror { coating, .. } => Self::CoatedMirror { coating, side },
            other => other,
        }
    }

    /// The stack this behaviour carries, if it carries one.
    #[must_use]
    pub fn coating(&self) -> Option<&Arc<dyn Coating>> {
        match self {
            Self::Coated { coating, .. } | Self::CoatedMirror { coating, .. } => Some(coating),
            Self::Absorbing | Self::Polished | Self::Mirror => None,
        }
    }

    /// The side this behaviour's stack is listed from, if it carries one.
    #[must_use]
    pub const fn side(&self) -> Option<CoatingSide> {
        match self {
            Self::Coated { side, .. } | Self::CoatedMirror { side, .. } => Some(*side),
            Self::Absorbing | Self::Polished | Self::Mirror => None,
        }
    }

    /// The interaction this behaviour installs on a surface whose local `+z` is
    /// `axis`, which is what tells a stack listed from the plate's side that the
    /// surface's front is the inside.
    pub fn interaction(&self, axis: Vec3) -> Arc<dyn Interaction> {
        match self {
            // No branches at all, which is how an interaction says "absorbed".
            Self::Absorbing => Arc::new(Absorbing),
            Self::Polished => Arc::new(Refractive { branching: true }),
            Self::Coated { coating, side } => Arc::new(Coated::new(
                Arc::new(Refractive { branching: true }),
                side.orient(coating.clone(), axis),
            )),
            Self::Mirror => Arc::new(Reflective { branching: false }),
            Self::CoatedMirror { coating, side } => Arc::new(Coated::new(
                Arc::new(Reflective { branching: false }),
                side.orient(coating.clone(), axis),
            )),
        }
    }

    /// What energy removed here means for the ledger.
    pub fn role(&self) -> SurfaceRole {
        match self {
            Self::Absorbing => SurfaceRole::Edge,
            Self::Polished | Self::Coated { .. } | Self::Mirror | Self::CoatedMirror { .. } => SurfaceRole::Optical,
        }
    }

    /// The word used in a wall surface's label.
    pub(crate) const fn label(&self) -> &'static str {
        match self {
            Self::Absorbing => "absorbing",
            Self::Polished => "polished",
            Self::Coated { .. } => "coated",
            Self::Mirror => "mirror",
            Self::CoatedMirror { .. } => "coated_mirror",
        }
    }
}

/// The edge treatment of a slab: one [`WallBehaviour`] per [`Edge`].
///
/// [`SlabBuilder`] builds an absorbing rim unless told otherwise, because a
/// plate whose guided light silently leaves through the rim reports an
/// efficiency that no physical part would have. A study of the guided loop
/// alone can opt out with [`EdgeWalls::open`], the pre-wall behaviour, and then
/// the leftover finds its way into
/// [`TraceResult::escaped`](crate::TraceResult::escaped).
#[derive(Debug, Clone)]
pub struct EdgeWalls {
    /// Behaviour per edge, indexed by [`Edge::index`]. Ignored on an edge that
    /// is open, which has no surface for it to describe.
    behaviours: [WallBehaviour; 4],
    /// Which edges have no wall, indexed by [`Edge::index`].
    ///
    /// This is a flag per edge rather than a variant of [`WallBehaviour`]: an
    /// open edge has no surface at all, so there is no interaction, role or
    /// label for it to answer with, and a behaviour that answered anyway would
    /// be a fifth variant every match had to carry without ever using.
    open: [bool; 4],
}

impl Default for EdgeWalls {
    fn default() -> Self {
        Self::absorbing()
    }
}

impl EdgeWalls {
    /// The same behaviour on all four edges.
    fn uniform(behaviour: WallBehaviour, open: bool) -> Self {
        Self {
            behaviours: core::array::from_fn(|_| behaviour.clone()),
            open: [open; 4],
        }
    }

    /// Four absorbing walls, the default.
    #[must_use]
    pub fn absorbing() -> Self {
        Self::uniform(WallBehaviour::Absorbing, false)
    }

    /// Four polished walls: Fresnel refraction, or total internal reflection
    /// for the guided beam.
    #[must_use]
    pub fn polished() -> Self {
        Self::uniform(WallBehaviour::Polished, false)
    }

    /// Four walls carrying the same coating, each stack listed from the plate's
    /// side (see [`WallBehaviour::Coated`]).
    #[must_use]
    pub fn coated(coating: Arc<dyn Coating>) -> Self {
        Self::uniform(WallBehaviour::coated(coating), false)
    }

    /// Four walls carrying the same coating, each stack listed from `side`.
    ///
    /// [`CoatingSide::Back`] is the reading for stacks written from the
    /// **outside** of the plate.
    #[must_use]
    pub fn coated_from(side: CoatingSide, coating: Arc<dyn Coating>) -> Self {
        Self::uniform(WallBehaviour::coated_from(side, coating), false)
    }

    /// No walls at all: the slab outline is open, as it was before walls
    /// existed, and light reaching the rim leaves the scene.
    #[must_use]
    pub fn open() -> Self {
        Self::uniform(WallBehaviour::Absorbing, true)
    }

    /// Sets the behaviour of one edge, keeping the others.
    #[must_use]
    pub fn edge(mut self, edge: Edge, behaviour: WallBehaviour) -> Self {
        self.behaviours[edge.index()] = behaviour;
        self
    }

    /// Leaves one edge without a wall, keeping the others.
    ///
    /// This is how a part that goes on an end face — an in-coupling prism
    /// ([`IncouplingPrism`](crate::IncouplingPrism)), or a face of the user's
    /// own — takes that edge over: the rim is shut on the other three sides and
    /// the fourth is where the light goes in, with no wall cut through it. A
    /// [`FacetArray`] keeps its slots per edge, so the wall is simply absent and
    /// a later [`FacetArray::attach`] either fills the hole or replaces the wall
    /// it finds there.
    ///
    /// [`SlabBuilder`] and [`CascadeBuilder`] publish their walls as a list in
    /// [`Edge::ALL`] order, which cannot hold a hole without renumbering the
    /// walls after it, so both refuse a partly open rim.
    #[must_use]
    pub fn open_edge(mut self, edge: Edge) -> Self {
        self.open[edge.index()] = true;
        self
    }

    /// The behaviour of one edge.
    ///
    /// Meaningful only where the edge has a wall
    /// ([`EdgeWalls::edge_is_open`]); an open edge's behaviour is never asked
    /// for a surface.
    #[must_use]
    pub fn behaviour(&self, edge: Edge) -> &WallBehaviour {
        &self.behaviours[edge.index()]
    }

    /// Whether one edge has no wall.
    #[must_use]
    pub const fn edge_is_open(&self, edge: Edge) -> bool {
        self.open[edge.index()]
    }

    /// Whether the slab has no edge surfaces at all.
    #[must_use]
    pub fn is_open(&self) -> bool {
        self.open.iter().all(|open| *open)
    }

    /// The first edge with no wall, when only some of the rim is open.
    ///
    /// `None` both for a closed rim and for one that is open all round, which
    /// are the two shapes the walls of a [`Plate`] or a [`Cascade`] can be.
    #[must_use]
    pub(crate) fn gap(&self) -> Option<Edge> {
        if self.is_open() {
            return None;
        }
        Edge::ALL.into_iter().find(|edge| self.edge_is_open(*edge))
    }

    /// One edge wall of a slab of the given outline: a plane on the outline
    /// looking outward, spanned by the thickness and by the face side it
    /// closes.
    ///
    /// The wall's local `+z` is its outward normal, so the plate material is on
    /// its front side and the ambient behind it, and its role follows its
    /// behaviour — an absorbing rim books its loss at the edge, a polished or
    /// coated one is an optical surface like any other.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    fn surface(
        &self,
        edge: Edge,
        name: &str,
        outline: Outline,
        plate_material: &Arc<dyn Material>,
        ambient: &Arc<dyn Material>,
    ) -> Result<SceneSurface> {
        let half_thickness = outline.thickness_mm / 2.0;
        // The wall is centred at half thickness so its local (x, y) spans
        // exactly `z ∈ [0, d]` and the whole side of the rectangle.
        let (origin, aperture) = match edge {
            Edge::MinusX => (
                Vec3::new(-outline.half_width_mm, 0.0, half_thickness),
                Aperture::rectangular(half_thickness, outline.half_height_mm),
            ),
            Edge::PlusX => (
                Vec3::new(outline.half_width_mm, 0.0, half_thickness),
                Aperture::rectangular(half_thickness, outline.half_height_mm),
            ),
            Edge::MinusY => (
                Vec3::new(0.0, -outline.half_height_mm, half_thickness),
                Aperture::rectangular(outline.half_width_mm, half_thickness),
            ),
            Edge::PlusY => (
                Vec3::new(0.0, outline.half_height_mm, half_thickness),
                Aperture::rectangular(outline.half_width_mm, half_thickness),
            ),
        };
        let behaviour = self.behaviour(edge);
        let frame = Frame::looking_along(origin, edge.outward())?;
        // Local +z points out of the plate, so the plate material is on
        // the wall's front (−z, inward) side and the ambient behind it — and a
        // stack listed from the plate's side is the raw stack, because that
        // front is the side it was written from.
        let surface = Surface::new(Arc::new(Conic::plane()), behaviour.interaction(frame.axis()))
            .with_frame(frame)
            .with_aperture(aperture);
        Ok(SceneSurface::new(surface, plate_material.clone(), ambient.clone())
            .with_role(behaviour.role())
            .named(format!("{name}.edge.{}.{}", edge.label(), behaviour.label())))
    }
}

/// The rectangle one family of slabs occupies: two parallel faces of
/// `half_width_mm × half_height_mm` a `thickness_mm` apart, and the four sides
/// that close them.
///
/// Both builders size their edge walls from it, so a wall of a cascade is the
/// same surface as a wall of a grating plate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Outline {
    /// Face half-width in mm.
    pub(crate) half_width_mm: f64,
    /// Face half-height in mm.
    pub(crate) half_height_mm: f64,
    /// Distance between the faces in mm.
    pub(crate) thickness_mm: f64,
}

/// Refuses a rim with a hole in it, where the built type keeps its walls as a
/// flat list.
///
/// A [`Plate`] and a [`Cascade`] publish the walls they built in [`Edge::ALL`]
/// order, which cannot hold a hole without silently renumbering the walls after
/// it — so an end face that a part is going to take over must be attached with
/// [`FacetArray::attach`], whose slots are per edge. Both builders close all
/// four edges or none.
///
/// # Errors
/// [`Error::InvalidParameter`] naming the edge that is open.
fn closed_or_absent(walls: &EdgeWalls, what: &str) -> Result<()> {
    match walls.gap() {
        None => Ok(()),
        Some(edge) => Err(Error::InvalidParameter(format!(
            "a {what} closes all four edges or none, and the {} edge is open; use an open rim or an \
             EdgeWalls::open_edge on a FacetArray instead",
            edge.label()
        ))),
    }
}

/// A grating patch on a face.
///
/// The footprint is an [`Aperture`] in the face's own local (x, y), so a
/// region is a rectangle, polygon, annulus or circle (MANIFEST §5.1), and the
/// grating is a straight one of `period_mm` whose vector points at
/// `azimuth_rad` from the local +x axis — the grating vector model Optiland
/// supplies in `optiland/phase/linear_grating.py` (translated as an idea, not
/// copied).
#[derive(Debug, Clone)]
pub struct GratingSpec {
    /// Footprint in the face's local (x, y), mm.
    pub footprint: Aperture,
    /// Grating period in mm.
    pub period_mm: f64,
    /// Direction of the grating vector, radians from local +x.
    pub azimuth_rad: f64,
    /// Orders emitted besides the guided order 0.
    pub orders: Vec<i32>,
    /// Efficiency per order, in the face's frame.
    pub efficiency: Arc<dyn OrderEfficiency>,
}

impl GratingSpec {
    /// A transmission grating region.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the period is not positive and finite.
    pub fn new(
        footprint: Aperture,
        period_mm: f64,
        azimuth_rad: f64,
        orders: Vec<i32>,
        efficiency: Arc<dyn OrderEfficiency>,
    ) -> Result<Self> {
        positive(period_mm, "grating period")?;
        if !azimuth_rad.is_finite() {
            return Err(Error::InvalidParameter("grating azimuth must be finite".into()));
        }
        Ok(Self {
            footprint,
            period_mm,
            azimuth_rad,
            orders,
            efficiency,
        })
    }

    /// A region with a fixed efficiency per order.
    ///
    /// # Errors
    /// See [`GratingSpec::new`].
    pub fn with_table(footprint: Aperture, period_mm: f64, azimuth_rad: f64, orders: Vec<(i32, f64)>) -> Result<Self> {
        let numbers = orders.iter().map(|&(order, _)| order).collect();
        let efficiency = Arc::new(taffeta_core::interaction::TableEfficiency { orders });
        Self::new(footprint, period_mm, azimuth_rad, numbers, efficiency)
    }

    /// The interaction this region installs on the face.
    #[must_use]
    pub fn interaction(&self) -> Arc<dyn Interaction> {
        Arc::new(GuidedGrating::new(
            Arc::new(LinearGrating {
                period_mm: self.period_mm,
                angle_rad: self.azimuth_rad,
            }),
            self.orders.clone(),
            self.efficiency.clone(),
        ))
    }
}

/// A built grating plate with the ids of its faces.
#[derive(Debug)]
pub struct Plate {
    /// The scene: the two large faces and, unless the rim is
    /// [`EdgeWalls::open`], the four edge walls.
    pub scene: Scene,
    /// Surface id of the bottom face.
    pub bottom: usize,
    /// Surface id of the top face.
    pub top: usize,
    /// Plate thickness in mm.
    pub thickness_mm: f64,
    /// Surface ids of the edge walls, indexed by [`Edge::index`]. Empty when
    /// the slab was built open.
    pub walls: Vec<usize>,
}

impl Plate {
    /// Surface id of one edge wall, or `None` when the slab is open.
    #[must_use]
    pub fn wall(&self, edge: Edge) -> Option<usize> {
        self.walls.get(edge.index()).copied()
    }
}

/// A plate of thickness `d` with grating regions on its faces.
///
/// The plate occupies local `z ∈ [0, d]` and the faces are rectangles of
/// `half_width × half_height` about the local origin; a region's footprint is
/// in the same (x, y). The four edges of that rectangle are surfaces too, see
/// [`EdgeWalls`].
#[derive(Debug, Clone)]
pub struct SlabBuilder {
    /// Material between the faces.
    plate_material: Arc<dyn Material>,
    /// Material outside.
    ambient: Arc<dyn Material>,
    /// Thickness in mm.
    thickness_mm: f64,
    /// Face half-width in mm.
    half_width_mm: f64,
    /// Face half-height in mm.
    half_height_mm: f64,
    /// Regions on the bottom face, in insertion order.
    bottom: Vec<GratingSpec>,
    /// Regions on the top face, in insertion order.
    top: Vec<GratingSpec>,
    /// Stacks on the two faces, oriented for each.
    face_coating: FaceCoating,
    /// Edge treatment of the four side walls.
    walls: EdgeWalls,
    /// Name prefix for the faces.
    name: String,
}

impl SlabBuilder {
    /// A slab of `thickness_mm` of `plate_material` in `ambient`.
    ///
    /// The faces default to a 20 × 10 mm rectangle, which a grating study
    /// usually overrides with [`SlabBuilder::size`].
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the thickness is not positive and
    /// finite.
    pub fn new(plate_material: Arc<dyn Material>, ambient: Arc<dyn Material>, thickness_mm: f64) -> Result<Self> {
        Ok(Self {
            plate_material,
            ambient,
            thickness_mm: positive(thickness_mm, "plate thickness")?,
            half_width_mm: 10.0,
            half_height_mm: 5.0,
            bottom: Vec::new(),
            top: Vec::new(),
            face_coating: FaceCoating::default(),
            walls: EdgeWalls::default(),
            name: "slab".to_string(),
        })
    }

    /// Sets the face half-sizes in mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either is not positive and finite.
    pub fn size(mut self, half_width_mm: f64, half_height_mm: f64) -> Result<Self> {
        self.half_width_mm = positive(half_width_mm, "face half-width")?;
        self.half_height_mm = positive(half_height_mm, "face half-height")?;
        Ok(self)
    }

    /// Names the faces `name.bottom` and `name.top`.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// Adds a grating region to a face.
    #[must_use]
    pub fn region(mut self, face: Face, spec: GratingSpec) -> Self {
        match face {
            Face::Bottom => self.bottom.push(spec),
            Face::Top => self.top.push(spec),
        }
        self
    }

    /// Coats both faces with one stack, each listed from **its own face's
    /// front**.
    ///
    /// The bottom face's front is the ambient side and the top face's front is
    /// the plate's inside, so one stack written air → glass is right on the
    /// bottom and met reversed from the top's front side. That is what lets a
    /// single [`Arc`] — and so a single tabulated stack — serve both faces, and
    /// it is unchanged from when it was the only way to coat a face.
    ///
    /// A stack that must be listed from the ambient side on both faces wants
    /// [`SlabBuilder::coat_bottom`] and [`SlabBuilder::coat_top`], which apply
    /// the reversal the top face needs.
    #[must_use]
    pub fn coat_faces(mut self, coating: Arc<dyn Coating>) -> Self {
        self.face_coating = FaceCoating::both(coating);
        self
    }

    /// Coats the bottom face with a stack **listed from the ambient side**: the
    /// first layer is the one the ambient material meets.
    #[must_use]
    pub fn coat_bottom(mut self, coating: Arc<dyn Coating>) -> Self {
        let face_coating = self.face_coating;
        self.face_coating = face_coating.with_ambient_side(Face::Bottom, coating);
        self
    }

    /// Coats the top face with a stack **listed from the ambient side**, the
    /// same way round as [`SlabBuilder::coat_bottom`].
    ///
    /// The top face's front is the plate's inside, so the stack is installed
    /// behind a [`Reversed`] wrapper: written once, air first, and read the same
    /// from either side of the plate.
    ///
    /// Each of the three calls sets one face, so a call after
    /// [`SlabBuilder::coat_faces`] replaces that face's stack: coating the two
    /// faces differently is `coat_bottom` and `coat_top`, in either order.
    #[must_use]
    pub fn coat_top(mut self, coating: Arc<dyn Coating>) -> Self {
        let face_coating = self.face_coating;
        self.face_coating = face_coating.with_ambient_side(Face::Top, coating);
        self
    }

    /// Sets the edge treatment of the four side walls.
    ///
    /// A slab without this call has an absorbing rim; [`EdgeWalls::open`] is
    /// the opt-out.
    #[must_use]
    pub fn walls(mut self, walls: EdgeWalls) -> Self {
        self.walls = walls;
        self
    }

    /// The face surface of one side.
    fn face_surface(&self, face: Face) -> Result<SceneSurface> {
        let (z_mm, regions, front, back) = match face {
            Face::Bottom => (0.0, &self.bottom, self.ambient.clone(), self.plate_material.clone()),
            Face::Top => (
                self.thickness_mm,
                &self.top,
                self.plate_material.clone(),
                self.ambient.clone(),
            ),
        };
        // Branching: the bare face's Fresnel reflection is real light the
        // waveguide follows, not a loss.
        let mut interaction: Arc<dyn Interaction> = Arc::new(Refractive { branching: true });
        if !regions.is_empty() {
            let mut regional = Regional::new(interaction);
            for spec in regions {
                regional = regional.region(spec.footprint.clone(), spec.interaction());
            }
            interaction = Arc::new(regional);
        }
        let mut surface = Surface::new(Arc::new(Conic::plane()), interaction)
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z_mm))?)
            .with_aperture(Aperture::rectangular(self.half_width_mm, self.half_height_mm));
        if let Some(coating) = self.face_coating.on(face) {
            surface = surface.with_coating(coating.clone());
        }
        let side = match face {
            Face::Bottom => "bottom",
            Face::Top => "top",
        };
        Ok(SceneSurface::new(surface, front, back).named(format!("{}.{side}", self.name)))
    }

    /// The rectangle this slab occupies.
    fn outline(&self) -> Outline {
        Outline {
            half_width_mm: self.half_width_mm,
            half_height_mm: self.half_height_mm,
            thickness_mm: self.thickness_mm,
        }
    }

    /// One edge wall of this slab, built by its rim's behaviour.
    fn wall_surface(&self, edge: Edge) -> Result<SceneSurface> {
        self.walls
            .surface(edge, &self.name, self.outline(), &self.plate_material, &self.ambient)
    }

    /// Builds the scene.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub fn build(self) -> Result<Plate> {
        closed_or_absent(&self.walls, "slab")?;
        let mut scene = Scene::new();
        let bottom = scene.push(self.face_surface(Face::Bottom)?);
        let top = scene.push(self.face_surface(Face::Top)?);
        let mut walls = Vec::new();
        if !self.walls.is_open() {
            for edge in Edge::ALL {
                walls.push(scene.push(self.wall_surface(edge)?));
            }
        }
        Ok(Plate {
            scene,
            bottom,
            top,
            thickness_mm: self.thickness_mm,
            walls,
        })
    }
}

/// One tilted partial mirror embedded in a slab.
#[derive(Debug, Clone)]
pub struct MirrorSpec {
    /// Centre in global mm.
    pub center: Vec3,
    /// Half-width along the mirror's local x, mm.
    pub half_width_mm: f64,
    /// Half-height along the mirror's local y, mm.
    pub half_height_mm: f64,
    /// Euler tilts about global x, y, z in degrees.
    pub tilt_deg: (f64, f64, f64),
    /// The stack that splits the beam at this mirror.
    pub coating: Arc<dyn Coating>,
    /// Which side of the mirror [`MirrorSpec::coating`] is listed from.
    ///
    /// The mirror's local `+z` comes from its Euler tilts, and a [`Coating`]
    /// calls the local `−z` side its front, so the side the tilted normal points
    /// to is the **back**. [`CoatingSide::Front`] — the default — leaves the
    /// stack as given; see [`FacetSpec`] for the convention in full.
    pub side: CoatingSide,
}

impl MirrorSpec {
    /// A mirror at `center`, tilted by `tilt_deg`, with `coating`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a size is not positive and finite.
    pub fn new(
        center: Vec3,
        half_width_mm: f64,
        half_height_mm: f64,
        tilt_deg: (f64, f64, f64),
        coating: Arc<dyn Coating>,
    ) -> Result<Self> {
        Ok(Self {
            center,
            half_width_mm: positive(half_width_mm, "mirror half-width")?,
            half_height_mm: positive(half_height_mm, "mirror half-height")?,
            tilt_deg,
            coating,
            side: CoatingSide::Front,
        })
    }

    /// The side [`MirrorSpec::coating`] is listed from.
    ///
    /// [`CoatingSide::Front`] is the mirror's own front, the side the tilted
    /// normal points away from, and any other side wraps the coating so it is
    /// read the other way round. The mirror does not move.
    #[must_use]
    pub fn with_side(mut self, side: CoatingSide) -> Self {
        self.side = side;
        self
    }

    /// The same surface as a [`FacetSpec`]: the mirror's frame, its two
    /// half-sizes and its coating, and the same side.
    ///
    /// The Euler tilts give a [`Frame`], and the facet takes that frame's axes —
    /// local `+z` as its normal and local `+x` as its in-plane axis — so the two
    /// place one surface in one place: the frame the facet rebuilds is the frame
    /// the tilts gave, to the last bit for a single-axis tilt and to rounding
    /// otherwise. `half_width_mm` is the span along local `+x` and
    /// `half_height_mm` the length along local `+y`, the same way round in a
    /// [`FacetSpec`].
    ///
    /// This is what lets [`CascadeBuilder`] be a [`FacetArrayBuilder`] with a
    /// cascade's defaults: a mirror is a facet whose frame was written as tilts.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] or a frame error if the tilts are not finite,
    /// and the facet's own validation of the half-sizes and axes.
    pub fn to_facet(&self) -> Result<FacetSpec> {
        let (tilt_x, tilt_y, tilt_z) = self.tilt_deg;
        let rotation = Frame::from_tilts_deg(self.center, tilt_x, tilt_y, tilt_z)?.rotation_matrix();
        Ok(FacetSpec::new(
            self.center,
            self.half_width_mm,
            self.half_height_mm,
            rotation.column(2).into_owned(),
            rotation.column(0).into_owned(),
            self.coating.clone(),
        )?
        .with_side(self.side))
    }
}

/// A built cascade with the ids of its faces and mirrors.
#[derive(Debug)]
pub struct Cascade {
    /// The scene: two faces, the mirrors between them and, unless the rim is
    /// [`EdgeWalls::open`], the four edge walls.
    pub scene: Scene,
    /// Surface id of the bottom face.
    pub bottom: usize,
    /// Surface id of the top face.
    pub top: usize,
    /// Surface ids of the mirrors, in insertion order.
    pub mirrors: Vec<usize>,
    /// Surface ids of the edge walls, indexed by [`Edge::index`]. Empty when
    /// the cascade was built open.
    pub walls: Vec<usize>,
}

impl Cascade {
    /// Surface id of one edge wall, or `None` when the cascade is open.
    #[must_use]
    pub fn wall(&self, edge: Edge) -> Option<usize> {
        self.walls.get(edge.index()).copied()
    }
}

/// A slab with a cascade of tilted partial mirrors inside it.
#[derive(Debug, Clone)]
pub struct CascadeBuilder {
    /// Material between the faces and around the mirrors.
    plate_material: Arc<dyn Material>,
    /// Material outside.
    ambient: Arc<dyn Material>,
    /// Thickness in mm.
    thickness_mm: f64,
    /// Face half-width in mm.
    half_width_mm: f64,
    /// Face half-height in mm.
    half_height_mm: f64,
    /// Mirrors, in insertion order.
    mirrors: Vec<MirrorSpec>,
    /// Stacks on the two faces, oriented for each.
    face_coating: FaceCoating,
    /// Edge treatment of the four side walls.
    walls: EdgeWalls,
    /// Name prefix.
    name: String,
}

impl CascadeBuilder {
    /// A slab of `thickness_mm` with no mirrors yet.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the thickness is not positive and
    /// finite.
    pub fn new(plate_material: Arc<dyn Material>, ambient: Arc<dyn Material>, thickness_mm: f64) -> Result<Self> {
        Ok(Self {
            plate_material,
            ambient,
            thickness_mm: positive(thickness_mm, "plate thickness")?,
            half_width_mm: 10.0,
            half_height_mm: 5.0,
            mirrors: Vec::new(),
            face_coating: FaceCoating::default(),
            walls: EdgeWalls::open(),
            name: "cascade".to_string(),
        })
    }

    /// Sets the face half-sizes in mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either is not positive and finite.
    pub fn size(mut self, half_width_mm: f64, half_height_mm: f64) -> Result<Self> {
        self.half_width_mm = positive(half_width_mm, "face half-width")?;
        self.half_height_mm = positive(half_height_mm, "face half-height")?;
        Ok(self)
    }

    /// Names the surfaces `name.bottom`, `name.top`, `name.mirror<i>`.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// Adds a partial mirror.
    #[must_use]
    pub fn mirror(mut self, spec: MirrorSpec) -> Self {
        self.mirrors.push(spec);
        self
    }

    /// Coats both faces with one stack, each listed from **its own face's
    /// front**: the bottom face's front is the ambient side, the top face's is
    /// the plate's inside (see [`SlabBuilder::coat_faces`]). An AR stack, or an
    /// ideal `IdealCoating::splitter(0.0)` for a design study that should see
    /// only the mirrors.
    #[must_use]
    pub fn coat_faces(mut self, coating: Arc<dyn Coating>) -> Self {
        self.face_coating = FaceCoating::both(coating);
        self
    }

    /// Coats the bottom face with a stack **listed from the ambient side**.
    #[must_use]
    pub fn coat_bottom(mut self, coating: Arc<dyn Coating>) -> Self {
        let face_coating = self.face_coating;
        self.face_coating = face_coating.with_ambient_side(Face::Bottom, coating);
        self
    }

    /// Coats the top face with a stack **listed from the ambient side**, the
    /// same way round as [`Self::coat_bottom`]; the reversal the top face's
    /// frame needs is applied here.
    #[must_use]
    pub fn coat_top(mut self, coating: Arc<dyn Coating>) -> Self {
        let face_coating = self.face_coating;
        self.face_coating = face_coating.with_ambient_side(Face::Top, coating);
        self
    }

    /// Sets the edge treatment of the four side walls.
    ///
    /// The walls are the ones [`SlabBuilder::walls`] builds, from the same
    /// [`EdgeWalls`]: the same orientation, the same medium on each side and
    /// the same role per behaviour. Unlike the slab, a cascade without this
    /// call has **no** rim: the mirrors are embedded in a slab and the ladder
    /// they form is what a study of the cascade measures, so the outline is
    /// open unless it is asked for.
    #[must_use]
    pub fn walls(mut self, walls: EdgeWalls) -> Self {
        self.walls = walls;
        self
    }

    /// Builds the scene, through [`FacetArrayBuilder`].
    ///
    /// The faces are refractive surfaces that branch: an uncoated face reflects
    /// its Fresnel part and the tracer follows it, a coated one
    /// ([`Self::coat_faces`], [`Self::coat_top`], [`Self::coat_bottom`]) splits
    /// by its coating.
    ///
    /// A cascade is a [`FacetArrayBuilder`] holding two of that builder's
    /// defaults differently — no rim unless [`Self::walls`] asks for one, and no
    /// in-coupling face at all — and every mirror is a facet by
    /// [`MirrorSpec::to_facet`]. The surfaces are therefore the ones a cascade
    /// has always built, in the same order and under the same names: the two
    /// faces, then `name.mirror<i>` in insertion order, then the walls.
    ///
    /// # Errors
    /// Propagates a mirror whose tilts make no frame, and frame construction
    /// errors from the faces.
    pub fn build(self) -> Result<Cascade> {
        closed_or_absent(&self.walls, "cascade")?;
        let facets = self
            .mirrors
            .iter()
            .map(MirrorSpec::to_facet)
            .collect::<Result<Vec<_>>>()?;
        let array = FacetArrayBuilder {
            plate_material: self.plate_material,
            ambient: self.ambient,
            thickness_mm: self.thickness_mm,
            half_width_mm: self.half_width_mm,
            half_height_mm: self.half_height_mm,
            facets,
            face_coating: self.face_coating,
            walls: self.walls,
            name: self.name,
            facet_label: "mirror",
        }
        .build()?;
        Ok(Cascade {
            scene: array.scene,
            bottom: array.bottom,
            top: array.top,
            mirrors: array.facets,
            // The rim was refused upstairs if it had a hole in it, so every wall
            // the cascade asked for is there and the array's slots are in
            // `Edge::ALL` order.
            walls: array.walls.iter().flatten().copied().collect(),
        })
    }
}

/// One plane facet embedded in a slab: a tilted partial mirror the guided beam
/// crosses, and the beam it crosses is split by `coating`.
///
/// The facet is a rectangle in its own frame: `half_span_mm` along
/// [`FacetSpec::in_plane`] and `half_length_mm` along `normal × in_plane`.
///
/// # Which side the stack is listed from
///
/// The facet's local `+z` is [`FacetSpec::normal`], and a [`Coating`] calls the
/// surface's **front** its local `−z` side — the side a ray travelling along
/// local `+z` arrives from. So the facet's front is the side its normal points
/// *away* from, and a beam that arrives from the side the normal points to
/// meets the **back** of the stack and sees the layers reversed. That is the
/// convention, and it is the same one every surface of every family below
/// follows: flipping a normal moves the coating's front with it.
///
/// A stack is listed from the incident medium toward the exit, first layer
/// first — [`taffeta_core::coating`] states that once for every door — so the
/// side a facet's stack is listed from is the medium on its local `−z` side.
///
/// A stack written for a beam arriving from the normal's own side must
/// therefore say so, and [`FacetSpec::side`] is where it does:
/// [`CoatingSide::Back`] — or, equivalently, `FacingDirection(normal)` — lists
/// the stack from the side the normal points to, and
/// [`CoatingSide::FacingDirection`] of the beam's own direction lists it from
/// the side that beam arrives from. The default, [`CoatingSide::Front`], leaves
/// the coating exactly as it was given: the side `normal` points away from.
#[derive(Debug, Clone)]
pub struct FacetSpec {
    /// Centre in the plate's frame, mm.
    pub center: Vec3,
    /// Half-extent along [`FacetSpec::in_plane`], mm.
    pub half_span_mm: f64,
    /// Half-extent along `normal × in_plane`, mm.
    pub half_length_mm: f64,
    /// The facet's local `+z`: the axis the aperture spans, and the direction
    /// from the face the coating calls its front (`−z`) to its back (`+z`).
    pub normal: Vec3,
    /// An in-plane direction, the axis of [`FacetSpec::half_span_mm`]. It is
    /// projected onto the facet's plane, so it only has to be transverse
    /// enough to define an axis.
    pub in_plane: Vec3,
    /// What splits the beam where the guided light crosses this facet.
    pub coating: Arc<dyn Coating>,
    /// Which side of the facet [`FacetSpec::coating`] is listed from;
    /// [`CoatingSide::Front`] leaves it as given, the facet's own front.
    pub side: CoatingSide,
}

impl FacetSpec {
    /// A facet at `center` of the given half-sizes and orientation, with its
    /// coating listed from the facet's own front
    /// ([`CoatingSide::Front`]).
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a half-size is not positive and finite,
    /// or if `normal` and `in_plane` do not span a plane.
    pub fn new(
        center: Vec3,
        half_span_mm: f64,
        half_length_mm: f64,
        normal: Vec3,
        in_plane: Vec3,
        coating: Arc<dyn Coating>,
    ) -> Result<Self> {
        Ok(Self {
            center,
            half_span_mm: positive(half_span_mm, "facet half-span")?,
            half_length_mm: positive(half_length_mm, "facet half-length")?,
            normal: unit(normal, "facet normal")?,
            in_plane: unit(in_plane, "facet in-plane axis")?,
            coating,
            side: CoatingSide::Front,
        })
    }

    /// The side [`FacetSpec::coating`] is listed from.
    ///
    /// See the type documentation: [`CoatingSide::Front`] is the facet's own
    /// front, the side the normal points away from, and any other side wraps
    /// the coating so it is read the other way round. The geometry does not
    /// move.
    #[must_use]
    pub fn with_side(mut self, side: CoatingSide) -> Self {
        self.side = side;
        self
    }

    /// The facet's frame: local +z is the normal, local x is `in_plane`
    /// projected onto the facet's plane, local y completes the right-handed
    /// set.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `in_plane` is parallel to the normal.
    fn frame(&self) -> Result<Frame> {
        let z = self.normal;
        let x = unit(self.in_plane - z * self.in_plane.dot(&z), "facet in-plane axis")?;
        let y = z.cross(&x);
        let rotation = Rotation3::from_matrix_unchecked(taffeta_core::nalgebra::Matrix3::from_columns(&[x, y, z]));
        Ok(Frame::from_rotation(self.center, &rotation)?)
    }

    /// The scene surface this facet becomes.
    ///
    /// The coating is oriented for the frame this builds: the side
    /// [`FacetSpec::side`] names is turned into the `front` flag by
    /// [`CoatingSide::orient`], so a stack listed from the back is read the
    /// right way round without the facet turning over.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    fn surface(&self, name: &str, plate_material: &Arc<dyn Material>) -> Result<SceneSurface> {
        let frame = self.frame()?;
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective { branching: true }))
            .with_frame(frame)
            .with_aperture(Aperture::rectangular(self.half_span_mm, self.half_length_mm))
            .with_coating(self.side.orient(self.coating.clone(), frame.axis()));
        Ok(SceneSurface::new(surface, plate_material.clone(), plate_material.clone()).named(name))
    }
}

/// One row of parallel facets inside a slab.
///
/// This is the stipple of a reflective waveguide: `count` copies of one facet,
/// each with its own coating, spaced `pitch_mm` apart from `first_center` along
/// `step`. A row is a 1-D out-coupler; two rows at right angles in one plate are
/// the 2-D expander (`tests/facet_array.rs` and §17 of the milestone report).
#[derive(Debug, Clone)]
pub struct FacetRow {
    /// Centre of the first facet in the plate's frame, mm.
    pub first_center: Vec3,
    /// The direction the row steps along; need not be unit.
    pub step: Vec3,
    /// Centre-to-centre spacing along `step`, mm.
    pub pitch_mm: f64,
    /// Facets in the row.
    pub count: usize,
    /// The facets' shared local `+z`. Each facet's front is the side this
    /// points away from; see [`FacetSpec`] for the convention and
    /// [`FacetRow::side`] for listing a stack the other way round.
    pub normal: Vec3,
    /// Half-extent across the row, along `normal × through`, mm. (`through` is
    /// the plate's thickness direction projected onto the facet.)
    pub half_length_mm: f64,
    /// One coating per facet, in row order.
    pub coatings: Vec<Arc<dyn Coating>>,
    /// Which side of each facet the stacks in [`FacetRow::coatings`] are listed
    /// from: the same side for every facet in the row.
    pub side: CoatingSide,
}

impl FacetRow {
    /// A row of `count` facets from `coatings`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the pitch or the half-length is not
    /// positive, if `step` or `normal` is degenerate, or if the coatings do not
    /// number one per facet.
    pub fn new(
        first_center: Vec3,
        step: Vec3,
        pitch_mm: f64,
        count: usize,
        normal: Vec3,
        half_length_mm: f64,
        coatings: Vec<Arc<dyn Coating>>,
    ) -> Result<Self> {
        if count == 0 {
            return Err(Error::InvalidParameter("a facet row needs at least one facet".into()));
        }
        if coatings.len() != count {
            return Err(Error::InvalidParameter(format!(
                "a facet row of {count} needs one coating per facet, got {}",
                coatings.len()
            )));
        }
        Ok(Self {
            first_center,
            step: unit(step, "facet row step")?,
            pitch_mm: positive(pitch_mm, "facet row pitch")?,
            count,
            normal: unit(normal, "facet normal")?,
            half_length_mm: positive(half_length_mm, "facet half-length")?,
            coatings,
            side: CoatingSide::Front,
        })
    }

    /// The side every stack in the row is listed from.
    ///
    /// The facets of a row share a normal, so they share a front as well: this
    /// is [`FacetSpec::with_side`] for the whole row, and
    /// [`CoatingSide::Front`] — the facets' own front, the side the normal
    /// points away from — unless it is called.
    #[must_use]
    pub fn with_side(mut self, side: CoatingSide) -> Self {
        self.side = side;
        self
    }

    /// The row's facets, each spanning the plate's thickness.
    ///
    /// The span through the thickness is derived, not asked for: a facet's
    /// `through` direction is the plate normal projected onto the facet, and the
    /// half-span is `(t/2)/|through · ẑ|` plus [`FACET_EDGE_MARGIN_MM`], so the
    /// facet reaches the two large faces however steeply it is tilted. A facet
    /// that must stop short of a face is a [`FacetSpec`] of its own.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a facet would be parallel to the plate's
    /// faces, where that projection has no direction.
    fn facets(&self, thickness_mm: f64) -> Result<Vec<FacetSpec>> {
        let z = Vec3::z();
        let projection = z - self.normal * self.normal.dot(&z);
        let along_thickness = projection.norm();
        if along_thickness <= 1e-9 {
            return Err(Error::InvalidParameter(
                "a facet parallel to the plate's faces has no thickness to span".into(),
            ));
        }
        let through = projection / along_thickness;
        let half_span = thickness_mm / 2.0 / along_thickness + FACET_EDGE_MARGIN_MM;
        let mut facets = Vec::with_capacity(self.count);
        for (index, coating) in self.coatings.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let offset = self.pitch_mm * index as f64;
            facets.push(
                FacetSpec::new(
                    self.first_center + self.step * offset,
                    half_span,
                    self.half_length_mm,
                    self.normal,
                    through,
                    coating.clone(),
                )?
                .with_side(self.side),
            );
        }
        Ok(facets)
    }
}

/// How far past the two large faces a [`FacetRow`]'s facets reach, mm.
///
/// A facet that stops exactly on a face can lose the hit that grazes it; the
/// overshoot is inside the plate's faces and changes no aperture the beam can
/// reach, because the parts of the facet beyond a face are outside the slab.
pub const FACET_EDGE_MARGIN_MM: f64 = 0.05;

/// A built facet-array waveguide.
///
/// The arrays the builder makes have no in-coupler: a part that puts light in
/// is a value of its own ([`Coupler`]), and [`FacetArray::attach`] is where it
/// meets the plate. A built array therefore describes a slab with its faces, its
/// facets and its rim — and, once a coupler is attached, an end face instead of
/// that edge's wall.
#[derive(Debug)]
pub struct FacetArray {
    /// The scene: the two large faces, the facets, the edge walls and, once one
    /// is attached, the in-coupler's face.
    pub scene: Scene,
    /// Surface id of the bottom face.
    pub bottom: usize,
    /// Surface id of the top face.
    pub top: usize,
    /// Surface ids of the facets, in the order they were added.
    pub facets: Vec<usize>,
    /// Surface id of the in-coupler's face, once [`FacetArray::attach`] has put
    /// one on.
    pub coupler: Option<usize>,
    /// Surface ids of the edge walls, indexed by [`Edge::index`]; `None` where
    /// no wall was built, which is an edge opened with
    /// [`EdgeWalls::open_edge`] and an edge an attached coupler closed.
    pub walls: [Option<usize>; 4],
    /// The direction the launch rays must have inside the prism, once a coupler
    /// is attached.
    pub input_direction: Option<Vec3>,
    /// The guided beam's design direction inside the plate (unit, in the plate's
    /// frame), once a coupler is attached.
    pub guided_direction: Option<Vec3>,
    /// Plate thickness, mm.
    pub thickness_mm: f64,
    /// Material between the two faces.
    pub plate_material: Arc<dyn Material>,
    /// Face half-width, mm.
    pub half_width_mm: f64,
    /// Face half-height, mm.
    pub half_height_mm: f64,
    /// The name prefix the surfaces carry, `name.bottom` and so on.
    pub name: String,
}

impl FacetArray {
    /// Surface id of one edge wall, or `None` when that edge has no wall.
    #[must_use]
    pub fn wall(&self, edge: Edge) -> Option<usize> {
        self.walls[edge.index()]
    }

    /// The guided beam's design angle from the plate normal, radians, once a
    /// coupler is attached.
    #[must_use]
    pub fn guided_angle_rad(&self) -> Option<f64> {
        self.guided_direction.map(|d| d.z.clamp(-1.0, 1.0).acos())
    }

    /// Attaches an in-coupler to this plate, and returns the id of its face.
    ///
    /// The part takes over the edge it names ([`Coupler::edge`]): its face goes
    /// **in place of** the wall standing there, keeping that wall's id, or into
    /// the slot if the edge was opened with [`EdgeWalls::open_edge`]. Either way
    /// the plate closes on its other three edges as it did, the edge carries one
    /// surface and not two, and no gap is left for a ray to slip through. The
    /// edge's slot in [`FacetArray::walls`] becomes `None` in both cases, because
    /// what closes it is a coupler and not a wall; the id is in
    /// [`FacetArray::coupler`].
    ///
    /// The launch directions follow from the plate's own index at the coupler's
    /// design wavelength ([`Coupler::launch`]), and are recorded in
    /// [`FacetArray::input_direction`] and [`FacetArray::guided_direction`]. The
    /// geometry does not move: this decides how the part is launched, not what
    /// the part is.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if this array already has a coupler — a plate
    /// has one way in — or if the part cannot couple the beam it was built for,
    /// which [`Coupler::launch`] reports.
    pub fn attach(&mut self, coupler: impl Into<Coupler>) -> Result<usize> {
        let coupler = coupler.into();
        if self.coupler.is_some() {
            return Err(Error::InvalidParameter(
                "this array already has an in-coupler, and a plate has one way in".into(),
            ));
        }
        let plate_index = self.plate_material.nk(coupler.wavelength_nm()).re;
        let launch = coupler.launch(plate_index)?;
        let view = PlateView {
            outline: Outline {
                half_width_mm: self.half_width_mm,
                half_height_mm: self.half_height_mm,
                thickness_mm: self.thickness_mm,
            },
            plate_material: &self.plate_material,
            name: &self.name,
        };
        let face = coupler.surface(&view)?;
        let edge = coupler.edge();
        let id = match self.walls[edge.index()].take() {
            Some(wall) => {
                self.scene.replace(wall, face);
                wall
            }
            None => self.scene.push(face),
        };
        self.coupler = Some(id);
        self.input_direction = Some(launch.input);
        self.guided_direction = Some(launch.guided);
        Ok(id)
    }
}

/// A slab whose pupil expansion is a row of tilted partial mirrors inside it:
/// the reflective waveguide family.
///
/// The slab guides by total internal reflection between two large faces —
/// [`Refractive`] faces that branch, so the guided beam's own Fresnel split is
/// traced and its escape is in the ledger — and the facets are [`Reflective`]
/// surfaces with a coating each, which split every crossing into a reflected
/// part (towards the eye, or back into the guide) and a transmitted part that
/// keeps going. Where [`CascadeBuilder`] makes a ladder the beam walks once,
/// this makes the array a beam crosses repeatedly, from both sides: that is the
/// design that has 20 or more facets in it, and the one whose ray tree
/// multiplies.
///
/// Nothing here decides the geometry's physics for the caller: the tilt, the
/// pitch and the reflectances are given, and [`out_coupling_facet`] derives the
/// tilt that sends a guided beam at the plate normal.
///
/// # Design numbers that work (see `tests/facet_array.rs`, report §17)
///
/// A 2.0 mm slab of n = 1.75 at λ = 532 nm, guided by `n sin θ = 1.40`
/// (θ = 53.13°), with facets tilted 26.57° from the plate normal — exactly
/// θ/2, the tilt that out-couples to the plate normal — pitched 2.0 mm along x,
/// each carrying one SiO2 film between 10 nm and 250 nm thick, in air with an
/// in-coupling prism of n = 1.70 on the −x end face.
#[derive(Debug, Clone)]
pub struct FacetArrayBuilder {
    /// Material between the faces.
    plate_material: Arc<dyn Material>,
    /// Material outside.
    ambient: Arc<dyn Material>,
    /// Thickness in mm.
    thickness_mm: f64,
    /// Face half-width in mm.
    half_width_mm: f64,
    /// Face half-height in mm.
    half_height_mm: f64,
    /// Facets, in insertion order.
    facets: Vec<FacetSpec>,
    /// Stacks on the two faces, oriented for each.
    face_coating: FaceCoating,
    /// Edge treatment of the side walls.
    walls: EdgeWalls,
    /// Name prefix.
    name: String,
    /// The word the facets' names carry: `facet`, or `mirror` for a cascade.
    facet_label: &'static str,
}

impl FacetArrayBuilder {
    /// A slab of `thickness_mm` with no facets yet.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the thickness is not positive and finite.
    pub fn new(plate_material: Arc<dyn Material>, ambient: Arc<dyn Material>, thickness_mm: f64) -> Result<Self> {
        Ok(Self {
            plate_material,
            ambient,
            thickness_mm: positive(thickness_mm, "plate thickness")?,
            half_width_mm: 10.0,
            half_height_mm: 5.0,
            facets: Vec::new(),
            face_coating: FaceCoating::default(),
            walls: EdgeWalls::default(),
            name: "facets".to_string(),
            facet_label: "facet",
        })
    }

    /// Sets the face half-sizes in mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either is not positive and finite.
    pub fn size(mut self, half_width_mm: f64, half_height_mm: f64) -> Result<Self> {
        self.half_width_mm = positive(half_width_mm, "face half-width")?;
        self.half_height_mm = positive(half_height_mm, "face half-height")?;
        Ok(self)
    }

    /// Names the surfaces `name.bottom`, `name.top`, `name.facet<i>`,
    /// `name.coupler` and `name.edge.<edge>`.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// Adds one facet.
    #[must_use]
    pub fn facet(mut self, spec: FacetSpec) -> Self {
        self.facets.push(spec);
        self
    }

    /// Adds a row of parallel facets, each spanning the plate's thickness.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the row is degenerate; see
    /// [`FacetRow::new`] and its span rule.
    pub fn row(mut self, row: FacetRow) -> Result<Self> {
        self.facets.extend(row.facets(self.thickness_mm)?);
        Ok(self)
    }
    /// Coats both large faces with one stack, each listed from **its own face's
    /// front**: the bottom face's front is the ambient side, the top face's is
    /// the plate's inside (see [`SlabBuilder::coat_faces`]). An AR stack, or an
    /// ideal splitter for a study that should see only the facets.
    #[must_use]
    pub fn coat_faces(mut self, coating: Arc<dyn Coating>) -> Self {
        self.face_coating = FaceCoating::both(coating);
        self
    }

    /// Coats the bottom face with a stack **listed from the ambient side**.
    #[must_use]
    pub fn coat_bottom(mut self, coating: Arc<dyn Coating>) -> Self {
        let face_coating = self.face_coating;
        self.face_coating = face_coating.with_ambient_side(Face::Bottom, coating);
        self
    }

    /// Coats the top face with a stack **listed from the ambient side**, the
    /// same way round as [`Self::coat_bottom`]; the reversal the top face's
    /// frame needs is applied here.
    #[must_use]
    pub fn coat_top(mut self, coating: Arc<dyn Coating>) -> Self {
        let face_coating = self.face_coating;
        self.face_coating = face_coating.with_ambient_side(Face::Top, coating);
        self
    }

    /// Sets the edge treatment of the side walls.
    ///
    /// A built array has an absorbing rim unless told otherwise, as
    /// [`SlabBuilder`] does, because a plate whose guided light leaves silently
    /// through the rim reports an efficiency no part would have. An edge can be
    /// left out of the rim with [`EdgeWalls::open_edge`]: that is the edge an
    /// in-coupler is going on, and [`FacetArray::attach`] fills it.
    #[must_use]
    pub fn walls(mut self, walls: EdgeWalls) -> Self {
        self.walls = walls;
        self
    }

    /// One large face.
    fn face_surface(&self, face: Face) -> Result<SceneSurface> {
        let (z_mm, front, back) = match face {
            Face::Bottom => (0.0, self.ambient.clone(), self.plate_material.clone()),
            Face::Top => (self.thickness_mm, self.plate_material.clone(), self.ambient.clone()),
        };
        // Branching: the guided beam's total internal reflection *is* this
        // surface, so the face cannot be a pass-through.
        let mut surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z_mm))?)
            .with_aperture(Aperture::rectangular(self.half_width_mm, self.half_height_mm));
        if let Some(coating) = self.face_coating.on(face) {
            surface = surface.with_coating(coating.clone());
        }
        let side = match face {
            Face::Bottom => "bottom",
            Face::Top => "top",
        };
        Ok(SceneSurface::new(surface, front, back).named(format!("{}.{side}", self.name)))
    }
    /// Builds the scene.
    ///
    /// The array is the slab and its optics: the two faces, the facets, and the
    /// rim [`FacetArrayBuilder::walls`] asked for, minus any edge opened with
    /// [`EdgeWalls::open_edge`]. It has no in-coupler, which is a part of its own
    /// ([`FacetArray::attach`]).
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub fn build(self) -> Result<FacetArray> {
        let mut scene = Scene::new();
        let bottom = scene.push(self.face_surface(Face::Bottom)?);
        let top = scene.push(self.face_surface(Face::Top)?);
        let mut facets = Vec::with_capacity(self.facets.len());
        for (index, spec) in self.facets.iter().enumerate() {
            let name = format!("{}.{}{index}", self.name, self.facet_label);
            facets.push(scene.push(spec.surface(&name, &self.plate_material)?));
        }
        let mut walls = [None; 4];
        let outline = Outline {
            half_width_mm: self.half_width_mm,
            half_height_mm: self.half_height_mm,
            thickness_mm: self.thickness_mm,
        };
        for edge in Edge::ALL {
            if self.walls.edge_is_open(edge) {
                continue;
            }
            walls[edge.index()] = Some(scene.push(self.walls.surface(
                edge,
                &self.name,
                outline,
                &self.plate_material,
                &self.ambient,
            )?));
        }
        Ok(FacetArray {
            scene,
            bottom,
            top,
            facets,
            coupler: None,
            walls,
            input_direction: None,
            guided_direction: None,
            thickness_mm: self.thickness_mm,
            plate_material: self.plate_material,
            half_width_mm: self.half_width_mm,
            half_height_mm: self.half_height_mm,
            name: self.name,
        })
    }
}

/// The orientation of a facet that out-couples a guided beam to the plate
/// normal, and the tilt it implies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutCouplingFacet {
    /// The face normal, oriented against the guided beam so the coating's front
    /// is the side the guided light meets first.
    pub normal: Vec3,
    /// The in-plane direction that crosses the plate's thickness: the facet's
    /// long axis.
    pub through: Vec3,
    /// Tilt of the facet from the plate normal, radians — half the guided
    /// angle.
    pub tilt_rad: f64,
}

/// The facet that out-couples a beam guided along `+x` to the plate normal.
///
/// The reflection bisects the guided direction and `+z`, so the facet's normal
/// is `normalize(ẑ − d)` and its tilt from the plate normal is `θ/2`, with
/// `sin θ = guided_sin` the beam's in-plane momentum over the plate's index.
/// This is the whole geometry of a reflective waveguide's out-coupler: at
/// `guided_sin = 1.40/1.75` the tilt is 26.57°, and the guided beam meets the
/// facet at `90° − θ/2` on its way up (63.43°) and at `θ + θ/2` — the same
/// facet, from the other band — on its way down (10.33°, since 90° − 79.7°).
///
/// # Errors
/// [`Error::InvalidParameter`] if `guided_sin` is outside `[0, 1)`, where there
/// is no guided beam to out-couple.
pub fn out_coupling_facet(guided_sin: f64) -> Result<OutCouplingFacet> {
    if !(0.0..1.0).contains(&guided_sin) {
        return Err(Error::InvalidParameter(format!(
            "a guided sine of {guided_sin} is outside [0, 1)"
        )));
    }
    let guided = Vec3::new(guided_sin, 0.0, (1.0 - guided_sin * guided_sin).sqrt());
    let normal = unit(Vec3::z() - guided, "out-coupling normal")?;
    let through = unit(Vec3::z() - normal * normal.dot(&Vec3::z()), "out-coupling through")?;
    Ok(OutCouplingFacet {
        normal,
        through,
        tilt_rad: 0.5 * guided_sin.clamp(-1.0, 1.0).asin(),
    })
}

/// The normal of a plane that reflects `incoming` onto `outgoing`, oriented
/// against the incoming beam.
///
/// A reflection leaves the mean of the two directions fixed, so the normal is
/// the bisector `normalize(outgoing − incoming)` — and since it points back
/// along the incoming beam, the coating it carries is listed from the side that
/// beam meets first.
///
/// # Errors
/// [`Error::InvalidParameter`] if the two directions are the same, where there
/// is no reflection, or if either is degenerate.
pub fn turning_normal(incoming: Vec3, outgoing: Vec3) -> Result<Vec3> {
    let incoming = unit(incoming, "incoming direction")?;
    let outgoing = unit(outgoing, "outgoing direction")?;
    unit(outgoing - incoming, "reflection bisector")
}

/// A unit vector, or an error naming what was degenerate.
///
/// # Errors
/// [`Error::InvalidParameter`] if the vector is not finite or has no length.
fn unit(value: Vec3, what: &str) -> Result<Vec3> {
    if !value.iter().all(|c| c.is_finite()) {
        return Err(Error::InvalidParameter(format!("{what} must be finite, got {value:?}")));
    }
    match value.try_normalize(0.0) {
        Some(unit) => Ok(unit),
        None => Err(Error::InvalidParameter(format!("{what} has no direction"))),
    }
}

/// Reflectances that make `n` cascaded mirrors deliver equal output.
///
/// With `R_k = 1/(n − k)` the beam reaching mirror `k` is `Π(1 − R_j)` and the
/// reflected share is always `1/n`, the discrete inverse of the geometric
/// series — the same ladder that makes a graded out-coupler uniform
/// ([`crate::grating::Table1D`]). The last mirror reflects everything left.
#[must_use]
pub fn equal_output_reflectances(n: usize) -> Vec<f64> {
    (0..n).map(|k| 1.0 / (n - k) as f64).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::material::Constant;

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn glass() -> Arc<dyn Material> {
        Arc::new(Constant::real("glass", 1.8))
    }

    #[test]
    fn slab_derives_the_media_from_the_faces() -> Result<()> {
        let plate = SlabBuilder::new(glass(), air(), 1.0)?.size(5.0, 2.0)?.build()?;
        // Two large faces and the four edge walls.
        assert_eq!(plate.scene.len(), 6);
        assert_eq!(plate.walls.len(), 4);
        let bottom = plate
            .scene
            .surface(plate.bottom)
            .ok_or(Error::InvalidParameter("bottom".into()))?;
        let top = plate
            .scene
            .surface(plate.top)
            .ok_or(Error::InvalidParameter("top".into()))?;
        // The bottom face's -z side is outside, the top face's -z side is inside.
        assert!((bottom.front.nk(550.0).re - 1.0).abs() < 1e-12);
        assert!((bottom.back.nk(550.0).re - 1.8).abs() < 1e-12);
        assert!((top.front.nk(550.0).re - 1.8).abs() < 1e-12);
        assert!((top.back.nk(550.0).re - 1.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn every_edge_wall_looks_outward_with_the_plate_inside() -> Result<()> {
        let plate = SlabBuilder::new(glass(), air(), 1.0)?.size(5.0, 2.0)?.build()?;
        for edge in Edge::ALL {
            let id = plate
                .wall(edge)
                .ok_or(Error::InvalidParameter(format!("{edge:?} wall")))?;
            let wall = plate.scene.surface(id).ok_or(Error::InvalidParameter("wall".into()))?;
            // The frame's +z is the outward normal, so the plate material is on
            // the front side and the ambient behind the wall.
            assert!(
                (wall.surface.frame.axis() - edge.outward()).norm() < 1e-12,
                "{edge:?} faces out"
            );
            assert!(
                (wall.front.nk(550.0).re - 1.8).abs() < 1e-12,
                "{edge:?} inside is the plate"
            );
            assert!(
                (wall.back.nk(550.0).re - 1.0).abs() < 1e-12,
                "{edge:?} outside is the ambient"
            );
            assert_eq!(wall.role, SurfaceRole::Edge, "{edge:?} books its loss at the edge");
        }
        Ok(())
    }

    #[test]
    fn an_open_slab_has_no_edge_walls() -> Result<()> {
        let plate = SlabBuilder::new(glass(), air(), 1.0)?
            .size(5.0, 2.0)?
            .walls(EdgeWalls::open())
            .build()?;
        assert_eq!(plate.scene.len(), 2);
        assert!(plate.walls.is_empty());
        assert!(plate.wall(Edge::PlusX).is_none());
        Ok(())
    }

    #[test]
    fn a_wall_takes_the_behaviour_of_its_edge() -> Result<()> {
        let coating: Arc<dyn Coating> = Arc::new(taffeta_core::coating::IdealCoating::splitter(0.5));
        let walls = EdgeWalls::polished()
            .edge(Edge::PlusX, WallBehaviour::Absorbing)
            .edge(Edge::MinusY, WallBehaviour::coated(coating));
        assert!(matches!(walls.behaviour(Edge::MinusX), WallBehaviour::Polished));
        assert!(matches!(walls.behaviour(Edge::PlusX), WallBehaviour::Absorbing));
        assert!(matches!(walls.behaviour(Edge::MinusY), WallBehaviour::Coated { .. }));
        assert!(!walls.is_open());
        // The default rim is absorbing on all four edges.
        let default = EdgeWalls::default();
        assert!(
            Edge::ALL
                .iter()
                .all(|e| matches!(default.behaviour(*e), WallBehaviour::Absorbing))
        );

        // A polished wall is a plain refractive face, and an absorbing one
        // removes: the ids exist and the roles follow the behaviour.
        let plate = SlabBuilder::new(glass(), air(), 1.0)?
            .size(5.0, 2.0)?
            .walls(walls)
            .build()?;
        let plus_x = plate
            .scene
            .surface(plate.wall(Edge::PlusX).ok_or(Error::InvalidParameter("wall".into()))?);
        assert!(plus_x.is_some_and(|w| w.role == SurfaceRole::Edge));
        let minus_x = plate
            .scene
            .surface(plate.wall(Edge::MinusX).ok_or(Error::InvalidParameter("wall".into()))?);
        assert!(minus_x.is_some_and(|w| w.role == SurfaceRole::Optical));
        Ok(())
    }

    #[test]
    fn regions_land_on_the_requested_face() -> Result<()> {
        let spec = GratingSpec::with_table(Aperture::rectangular(1.0, 1.0), 380e-6, 0.0, vec![(1, 0.5)])?;
        let other = GratingSpec::with_table(Aperture::circular(1.0), 400e-6, 1.0, vec![(-1, 0.5)])?;
        let plate = SlabBuilder::new(glass(), air(), 1.0)?
            .region(Face::Top, spec)
            .region(Face::Bottom, other)
            .build()?;
        // Both faces carry a Regional wrapper now, which the default check
        // distinguishes from a bare Refractive.
        assert!(
            !plate
                .scene
                .surface(plate.top)
                .map(|s| s.surface.aperture.is_none())
                .unwrap_or(true)
        );
        Ok(())
    }

    #[test]
    fn equal_output_reflectances_are_the_inverse_series() {
        let r = equal_output_reflectances(4);
        assert_eq!(r.len(), 4);
        assert!((r[0] - 0.25).abs() < 1e-15);
        assert!((r[3] - 1.0).abs() < 1e-15);
        // Walking the beam: each reflected share is 1/n.
        let mut beam = 1.0;
        for reflectance in &r {
            assert!((beam * reflectance - 0.25).abs() < 1e-15);
            beam *= 1.0 - reflectance;
        }
        assert!(beam.abs() < 1e-15);
    }

    #[test]
    fn a_mirror_becomes_the_facet_its_tilts_describe() -> Result<()> {
        // What makes the cascade a facet array: the facet has to rebuild the
        // frame the Euler tilts gave, or every surface of the cascade would move
        // by rounding. A mirror's normal is that frame's local +z and its
        // in-plane axis its local +x.
        let center = Vec3::new(1.0, 2.0, 3.0);
        for tilts in [
            (0.0, 0.0, 0.0),
            (0.0, 45.0, 0.0),
            (10.0, 20.0, 30.0),
            (-7.5, 33.0, 12.25),
            (90.0, 0.0, 0.0),
            (0.0, 90.0, 0.0),
        ] {
            let spec = MirrorSpec::new(
                center,
                2.0,
                4.0,
                tilts,
                Arc::new(taffeta_core::coating::IdealCoating::splitter(0.3)),
            )?;
            let facet = spec.to_facet()?;
            // The half-sizes keep their axes: width along local x, height along y.
            assert!((facet.half_span_mm - 2.0).abs() < 1e-15, "{tilts:?} span");
            assert!((facet.half_length_mm - 4.0).abs() < 1e-15, "{tilts:?} length");
            let want = Frame::from_tilts_deg(center, tilts.0, tilts.1, tilts.2)?;
            let got = facet.frame()?;
            let (want_origin, got_origin) = (want.origin(), got.origin());
            for axis in 0..3 {
                assert!(
                    (want_origin[axis] - got_origin[axis]).abs() < 1e-15,
                    "{tilts:?}: origin {want_origin:?} against {got_origin:?}"
                );
            }
            let (want_rotation, got_rotation) = (want.rotation_matrix(), got.rotation_matrix());
            let worst = want_rotation
                .iter()
                .zip(got_rotation.iter())
                .fold(0.0_f64, |worst, (want, got)| worst.max((want - got).abs()));
            assert!(worst < 1e-15, "{tilts:?}: the frames differ by {worst:e}");
            // The cascade's own geometry is a single tilt about y, and there the
            // two frames agree bit for bit — which is why the 40-mirror trace
            // does not move.
            if tilts == (0.0, 45.0, 0.0) {
                assert!(
                    want_rotation
                        .iter()
                        .zip(got_rotation.iter())
                        .all(|(want, got)| want.to_bits() == got.to_bits()),
                    "a 45° tilt must rebuild the same frame to the last bit"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn cascade_mirrors_are_embedded_in_the_plate() -> Result<()> {
        let spec = MirrorSpec::new(
            Vec3::new(0.0, 0.0, 0.5),
            2.0,
            2.0,
            (0.0, 45.0, 0.0),
            Arc::new(taffeta_core::coating::IdealCoating::splitter(0.3)),
        )?;
        let cascade = CascadeBuilder::new(glass(), air(), 1.0)?.mirror(spec).build()?;
        assert_eq!(cascade.scene.len(), 3);
        assert_eq!(cascade.mirrors.len(), 1);
        let mirror = cascade
            .scene
            .surface(cascade.mirrors[0])
            .ok_or(Error::InvalidParameter("mirror".into()))?;
        assert!((mirror.front.nk(550.0).re - 1.8).abs() < 1e-12);
        assert!((mirror.back.nk(550.0).re - 1.8).abs() < 1e-12);
        assert!(mirror.surface.coating.is_some());
        Ok(())
    }
}
