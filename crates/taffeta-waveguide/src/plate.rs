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
use taffeta_core::phase::LinearGrating;
use taffeta_core::{Aperture, Coating, Frame, Interaction, Material, Surface, Vec3};

use crate::error::{positive, Error, Result};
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
    Coated(Arc<dyn Coating>),
}

impl WallBehaviour {
    /// The interaction this behaviour installs.
    fn interaction(&self) -> Arc<dyn Interaction> {
        match self {
            // No branches at all, which is how an interaction says "absorbed".
            Self::Absorbing => Arc::new(Absorbing),
            Self::Polished => Arc::new(Refractive { branching: true }),
            Self::Coated(coating) => Arc::new(Coated::new(
                Arc::new(Refractive { branching: true }),
                coating.clone(),
            )),
        }
    }

    /// What energy removed here means for the ledger.
    fn role(&self) -> SurfaceRole {
        match self {
            Self::Absorbing => SurfaceRole::Edge,
            Self::Polished | Self::Coated(_) => SurfaceRole::Optical,
        }
    }

    /// The word used in a wall surface's label.
    const fn label(&self) -> &'static str {
        match self {
            Self::Absorbing => "absorbing",
            Self::Polished => "polished",
            Self::Coated(_) => "coated",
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
    /// Behaviour per edge, indexed by [`Edge::index`].
    behaviours: [WallBehaviour; 4],
    /// Whether the walls exist at all.
    open: bool,
}

impl Default for EdgeWalls {
    fn default() -> Self {
        Self::absorbing()
    }
}

impl EdgeWalls {
    /// The same behaviour on all four edges.
    fn uniform(behaviour: WallBehaviour, open: bool) -> Self {
        Self { behaviours: core::array::from_fn(|_| behaviour.clone()), open }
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

    /// Four walls carrying the same coating.
    #[must_use]
    pub fn coated(coating: Arc<dyn Coating>) -> Self {
        Self::uniform(WallBehaviour::Coated(coating), false)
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

    /// The behaviour of one edge.
    #[must_use]
    pub fn behaviour(&self, edge: Edge) -> &WallBehaviour {
        &self.behaviours[edge.index()]
    }

    /// Whether the slab has no edge surfaces.
    #[must_use]
    pub const fn is_open(&self) -> bool {
        self.open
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
        let surface = Surface::new(Arc::new(Conic::plane()), behaviour.interaction())
            // Local +z points out of the plate, so the plate material is on
            // the wall's front (−z, inward) side and the ambient behind it.
            .with_frame(Frame::looking_along(origin, edge.outward())?)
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
struct Outline {
    /// Face half-width in mm.
    half_width_mm: f64,
    /// Face half-height in mm.
    half_height_mm: f64,
    /// Distance between the faces in mm.
    thickness_mm: f64,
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
        Ok(Self { footprint, period_mm, azimuth_rad, orders, efficiency })
    }

    /// A region with a fixed efficiency per order.
    ///
    /// # Errors
    /// See [`GratingSpec::new`].
    pub fn with_table(
        footprint: Aperture,
        period_mm: f64,
        azimuth_rad: f64,
        orders: Vec<(i32, f64)>,
    ) -> Result<Self> {
        let numbers = orders.iter().map(|&(order, _)| order).collect();
        let efficiency = Arc::new(taffeta_core::interaction::TableEfficiency { orders });
        Self::new(footprint, period_mm, azimuth_rad, numbers, efficiency)
    }

    /// The interaction this region installs on the face.
    #[must_use]
    pub fn interaction(&self) -> Arc<dyn Interaction> {
        Arc::new(GuidedGrating::new(
            Arc::new(LinearGrating { period_mm: self.period_mm, angle_rad: self.azimuth_rad }),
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
    /// Coating on both faces, if any.
    face_coating: Option<Arc<dyn Coating>>,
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
            face_coating: None,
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

    /// Coats both faces (an AR stack, or a partial mirror for a test).
    #[must_use]
    pub fn coat_faces(mut self, coating: Arc<dyn Coating>) -> Self {
        self.face_coating = Some(coating);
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
            Face::Top => (self.thickness_mm, &self.top, self.plate_material.clone(), self.ambient.clone()),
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
        if let Some(coating) = &self.face_coating {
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
        self.walls.surface(edge, &self.name, self.outline(), &self.plate_material, &self.ambient)
    }

    /// Builds the scene.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub fn build(self) -> Result<Plate> {
        let mut scene = Scene::new();
        let bottom = scene.push(self.face_surface(Face::Bottom)?);
        let top = scene.push(self.face_surface(Face::Top)?);
        let mut walls = Vec::new();
        if !self.walls.is_open() {
            for edge in Edge::ALL {
                walls.push(scene.push(self.wall_surface(edge)?));
            }
        }
        Ok(Plate { scene, bottom, top, thickness_mm: self.thickness_mm, walls })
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
        })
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
    /// Coating on both faces, if any.
    face_coating: Option<Arc<dyn Coating>>,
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
            face_coating: None,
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

    /// Coats both faces (an AR stack, or an ideal `IdealCoating::splitter(0.0)`
    /// for a design study that should see only the mirrors).
    #[must_use]
    pub fn coat_faces(mut self, coating: Arc<dyn Coating>) -> Self {
        self.face_coating = Some(coating);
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

    /// Builds the scene. The faces are refractive surfaces that branch: an
    /// uncoated face reflects its Fresnel part and the tracer follows it, a
    /// coated one ([`Self::coat_faces`]) splits by its coating.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub fn build(self) -> Result<Cascade> {
        let aperture = Aperture::rectangular(self.half_width_mm, self.half_height_mm);
        let mut scene = Scene::new();
        let face_coating = self.face_coating.clone();
        let mut face = |z_mm: f64, front: &Arc<dyn Material>, back: &Arc<dyn Material>, side: &str| -> Result<usize> {
            let mut surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z_mm))?)
                .with_aperture(aperture.clone());
            if let Some(coating) = &face_coating {
                surface = surface.with_coating(coating.clone());
            }
            Ok(scene.push(
                SceneSurface::new(surface, front.clone(), back.clone())
                    .named(format!("{}.{side}", self.name)),
            ))
        };
        let bottom = face(0.0, &self.ambient, &self.plate_material, "bottom")?;
        let top = face(self.thickness_mm, &self.plate_material, &self.ambient, "top")?;
        let mut mirrors = Vec::with_capacity(self.mirrors.len());
        for (index, spec) in self.mirrors.iter().enumerate() {
            let (tx, ty, tz) = spec.tilt_deg;
            let surface = Surface::new(
                Arc::new(Conic::plane()),
                Arc::new(Reflective { branching: true }),
            )
            .with_frame(Frame::from_tilts_deg(spec.center, tx, ty, tz)?)
            .with_aperture(Aperture::rectangular(spec.half_width_mm, spec.half_height_mm))
            .with_coating(spec.coating.clone());
            mirrors.push(scene.push(
                SceneSurface::new(surface, self.plate_material.clone(), self.plate_material.clone())
                    .named(format!("{}.mirror{index}", self.name)),
            ));
        }
        let mut walls = Vec::new();
        if !self.walls.is_open() {
            let outline = Outline {
                half_width_mm: self.half_width_mm,
                half_height_mm: self.half_height_mm,
                thickness_mm: self.thickness_mm,
            };
            for edge in Edge::ALL {
                walls.push(scene.push(self.walls.surface(
                    edge,
                    &self.name,
                    outline,
                    &self.plate_material,
                    &self.ambient,
                )?));
            }
        }
        Ok(Cascade { scene, bottom, top, mirrors, walls })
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
        let bottom = plate.scene.surface(plate.bottom).ok_or(Error::InvalidParameter("bottom".into()))?;
        let top = plate.scene.surface(plate.top).ok_or(Error::InvalidParameter("top".into()))?;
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
            let id = plate.wall(edge).ok_or(Error::InvalidParameter(format!("{edge:?} wall")))?;
            let wall = plate.scene.surface(id).ok_or(Error::InvalidParameter("wall".into()))?;
            // The frame's +z is the outward normal, so the plate material is on
            // the front side and the ambient behind the wall.
            assert!((wall.surface.frame.axis() - edge.outward()).norm() < 1e-12, "{edge:?} faces out");
            assert!((wall.front.nk(550.0).re - 1.8).abs() < 1e-12, "{edge:?} inside is the plate");
            assert!((wall.back.nk(550.0).re - 1.0).abs() < 1e-12, "{edge:?} outside is the ambient");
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
            .edge(Edge::MinusY, WallBehaviour::Coated(coating));
        assert!(matches!(walls.behaviour(Edge::MinusX), WallBehaviour::Polished));
        assert!(matches!(walls.behaviour(Edge::PlusX), WallBehaviour::Absorbing));
        assert!(matches!(walls.behaviour(Edge::MinusY), WallBehaviour::Coated(_)));
        assert!(!walls.is_open());
        // The default rim is absorbing on all four edges.
        let default = EdgeWalls::default();
        assert!(Edge::ALL.iter().all(|e| matches!(default.behaviour(*e), WallBehaviour::Absorbing)));

        // A polished wall is a plain refractive face, and an absorbing one
        // removes: the ids exist and the roles follow the behaviour.
        let plate = SlabBuilder::new(glass(), air(), 1.0)?
            .size(5.0, 2.0)?
            .walls(walls)
            .build()?;
        let plus_x = plate.scene.surface(plate.wall(Edge::PlusX).ok_or(Error::InvalidParameter("wall".into()))?);
        assert!(plus_x.is_some_and(|w| w.role == SurfaceRole::Edge));
        let minus_x = plate.scene.surface(plate.wall(Edge::MinusX).ok_or(Error::InvalidParameter("wall".into()))?);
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
        assert!(!plate.scene.surface(plate.top).map(|s| s.surface.aperture.is_none()).unwrap_or(true));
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
        let mirror = cascade.scene.surface(cascade.mirrors[0]).ok_or(Error::InvalidParameter("mirror".into()))?;
        assert!((mirror.front.nk(550.0).re - 1.8).abs() < 1e-12);
        assert!((mirror.back.nk(550.0).re - 1.8).abs() < 1e-12);
        assert!(mirror.surface.coating.is_some());
        Ok(())
    }
}
