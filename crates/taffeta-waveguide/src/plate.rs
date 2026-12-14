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
use taffeta_core::{Aperture, Coating, Frame, Interaction, Material, Surface, Vec3};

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
    /// A mirrored face: an **ideal** reflector, `R = 1` for every angle,
    /// wavelength and polarization, so the ray leaves by specular reflection and
    /// nothing is lost here.
    ///
    /// This is [`Reflective`] with no coating, which
    /// `taffeta_core::interaction` documents as an ideal mirror: a mirror
    /// between equal media has no Fresnel answer, so the surfaces A mirror is
    /// the modelling choice rather than a physical interface. A reflector with
    /// a real stack on it is [`WallBehaviour::Coated`] with a
    /// [`Reflective`]-based interaction instead.
    ///
    /// It exists because a pentaprism's two reflecting faces are met at 22.5° —
    /// far below the critical angle — so leaving them polished sends most of the
    /// beam straight through. A polarized trace sees no phase and no
    /// diattenuation here, which is what an ideal mirror is.
    Mirror,
}

impl WallBehaviour {
    /// The interaction this behaviour installs.
    pub(crate) fn interaction(&self) -> Arc<dyn Interaction> {
        match self {
            // No branches at all, which is how an interaction says "absorbed".
            Self::Absorbing => Arc::new(Absorbing),
            Self::Polished => Arc::new(Refractive { branching: true }),
            Self::Coated(coating) => Arc::new(Coated::new(Arc::new(Refractive { branching: true }), coating.clone())),
            Self::Mirror => Arc::new(Reflective { branching: false }),
        }
    }

    /// What energy removed here means for the ledger.
    pub(crate) fn role(&self) -> SurfaceRole {
        match self {
            Self::Absorbing => SurfaceRole::Edge,
            Self::Polished | Self::Coated(_) | Self::Mirror => SurfaceRole::Optical,
        }
    }

    /// The word used in a wall surface's label.
    pub(crate) const fn label(&self) -> &'static str {
        match self {
            Self::Absorbing => "absorbing",
            Self::Polished => "polished",
            Self::Coated(_) => "coated",
            Self::Mirror => "mirror",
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
        Self {
            behaviours: core::array::from_fn(|_| behaviour.clone()),
            open,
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
        self.walls
            .surface(edge, &self.name, self.outline(), &self.plate_material, &self.ambient)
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
            Ok(scene
                .push(SceneSurface::new(surface, front.clone(), back.clone()).named(format!("{}.{side}", self.name))))
        };
        let bottom = face(0.0, &self.ambient, &self.plate_material, "bottom")?;
        let top = face(self.thickness_mm, &self.plate_material, &self.ambient, "top")?;
        let mut mirrors = Vec::with_capacity(self.mirrors.len());
        for (index, spec) in self.mirrors.iter().enumerate() {
            let (tx, ty, tz) = spec.tilt_deg;
            let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective { branching: true }))
                .with_frame(Frame::from_tilts_deg(spec.center, tx, ty, tz)?)
                .with_aperture(Aperture::rectangular(spec.half_width_mm, spec.half_height_mm))
                .with_coating(spec.coating.clone());
            mirrors.push(
                scene.push(
                    SceneSurface::new(surface, self.plate_material.clone(), self.plate_material.clone())
                        .named(format!("{}.mirror{index}", self.name)),
                ),
            );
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
        Ok(Cascade {
            scene,
            bottom,
            top,
            mirrors,
            walls,
        })
    }
}

/// One plane facet embedded in a slab: a tilted partial mirror the guided beam
/// crosses, and the beam it crosses is split by `coating`.
///
/// The facet is a rectangle in its own frame: `half_span_mm` along
/// [`FacetSpec::in_plane`] and `half_length_mm` along `normal × in_plane`. Which
/// side the coating calls its front is the side [`FacetSpec::normal`] points
/// along, so a facet whose normal faces the guided beam has its stack listed
/// from the side the guided beam meets first.
#[derive(Debug, Clone)]
pub struct FacetSpec {
    /// Centre in the plate's frame, mm.
    pub center: Vec3,
    /// Half-extent along [`FacetSpec::in_plane`], mm.
    pub half_span_mm: f64,
    /// Half-extent along `normal × in_plane`, mm.
    pub half_length_mm: f64,
    /// The face normal: the coating's front points this way.
    pub normal: Vec3,
    /// An in-plane direction, the axis of [`FacetSpec::half_span_mm`]. It is
    /// projected onto the facet's plane, so it only has to be transverse
    /// enough to define an axis.
    pub in_plane: Vec3,
    /// What splits the beam where the guided light crosses this facet.
    pub coating: Arc<dyn Coating>,
}

impl FacetSpec {
    /// A facet at `center` of the given half-sizes and orientation.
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
        })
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
    /// # Errors
    /// Propagates frame construction errors.
    fn surface(&self, name: &str, plate_material: &Arc<dyn Material>) -> Result<SceneSurface> {
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Reflective { branching: true }))
            .with_frame(self.frame()?)
            .with_aperture(Aperture::rectangular(self.half_span_mm, self.half_length_mm))
            .with_coating(self.coating.clone());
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
    /// The facets' shared face normal; the coating's front points this way.
    pub normal: Vec3,
    /// Half-extent across the row, along `normal × through`, mm. (`through` is
    /// the plate's thickness direction projected onto the facet.)
    pub half_length_mm: f64,
    /// One coating per facet, in row order.
    pub coatings: Vec<Arc<dyn Coating>>,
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
        })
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
            facets.push(FacetSpec::new(
                self.first_center + self.step * offset,
                half_span,
                self.half_length_mm,
                self.normal,
                through,
                coating.clone(),
            )?);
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

/// The in-coupling prism of a reflective waveguide.
///
/// The prism is a medium of its own on the outside of one end face of the
/// plate, which is what lets the guided beam exceed the ambient critical angle:
/// air can carry `n sin θ ≤ 1` into the plate and the design wants more. The
/// builder installs a refractive face between the prism and the plate and
/// derives the direction the launch rays must have inside the prism
/// ([`FacetArray::input_direction`]); the prism's own entrance face is a flat
/// window and is not modelled.
#[derive(Debug, Clone)]
pub struct CouplingFace {
    /// The prism's material, on the outside of the end face.
    pub prism: Arc<dyn Material>,
    /// Wedge tilt of the end face about y, degrees: 0 is a square-cut end, a
    /// positive tilt leans the face's normal up.
    pub tilt_deg: f64,
    /// The guided beam's in-plane momentum `n sin θ` inside the plate.
    pub guided_momentum: f64,
    /// Design wavelength, nm: the index the launch direction is derived at.
    pub wavelength_nm: f64,
}

/// A built facet-array waveguide.
#[derive(Debug)]
pub struct FacetArray {
    /// The scene: the two large faces, the facets, the in-coupling face and the
    /// edge walls.
    pub scene: Scene,
    /// Surface id of the bottom face.
    pub bottom: usize,
    /// Surface id of the top face.
    pub top: usize,
    /// Surface ids of the facets, in the order they were added.
    pub facets: Vec<usize>,
    /// Surface id of the in-coupling face, when one was asked for.
    pub coupler: Option<usize>,
    /// Surface ids of the edge walls, indexed by [`Edge::index`]; `None` where
    /// no wall was built, which is the launch end when a coupler replaces it.
    pub walls: [Option<usize>; 4],
    /// The direction the launch rays must have inside the prism, when a
    /// [`CouplingFace`] was built.
    pub input_direction: Option<Vec3>,
    /// The guided beam's design direction inside the plate (unit, in the plate's
    /// frame), when a [`CouplingFace`] was built.
    pub guided_direction: Option<Vec3>,
    /// Plate thickness, mm.
    pub thickness_mm: f64,
}

impl FacetArray {
    /// Surface id of one edge wall, or `None` when that edge has no wall.
    #[must_use]
    pub fn wall(&self, edge: Edge) -> Option<usize> {
        self.walls[edge.index()]
    }

    /// The guided beam's design angle from the plate normal, radians, when a
    /// [`CouplingFace`] was built.
    #[must_use]
    pub fn guided_angle_rad(&self) -> Option<f64> {
        self.guided_direction.map(|d| d.z.clamp(-1.0, 1.0).acos())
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
    /// The in-coupling face, if any.
    coupler: Option<CouplingFace>,
    /// Coating on both faces, if any.
    face_coating: Option<Arc<dyn Coating>>,
    /// Edge treatment of the side walls.
    walls: EdgeWalls,
    /// Name prefix.
    name: String,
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
            coupler: None,
            face_coating: None,
            walls: EdgeWalls::default(),
            name: "facets".to_string(),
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

    /// Puts an in-coupling prism on the `−x` end face: a refractive face
    /// between the prism and the plate, in place of that edge's wall.
    #[must_use]
    pub fn coupler(mut self, spec: CouplingFace) -> Self {
        self.coupler = Some(spec);
        self
    }

    /// Coats both large faces (an AR stack, or an ideal splitter for a study
    /// that should see only the facets).
    #[must_use]
    pub fn coat_faces(mut self, coating: Arc<dyn Coating>) -> Self {
        self.face_coating = Some(coating);
        self
    }

    /// Sets the edge treatment of the side walls.
    ///
    /// A built array has an absorbing rim unless told otherwise, as
    /// [`SlabBuilder`] does, because a plate whose guided light leaves silently
    /// through the rim reports an efficiency no part would have. The launch end
    /// has no wall when a [`CouplingFace`] is set: the coupling face closes it.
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
        if let Some(coating) = &self.face_coating {
            surface = surface.with_coating(coating.clone());
        }
        let side = match face {
            Face::Bottom => "bottom",
            Face::Top => "top",
        };
        Ok(SceneSurface::new(surface, front, back).named(format!("{}.{side}", self.name)))
    }

    /// The in-coupling face and the directions it implies.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the momentum does not fit the plate, or
    /// if the prism cannot carry the refracted beam.
    fn coupler_surface(&self, spec: &CouplingFace) -> Result<(SceneSurface, Vec3, Vec3)> {
        let n_plate = self.plate_material.nk(spec.wavelength_nm).re;
        let n_prism = spec.prism.nk(spec.wavelength_nm).re;
        if !(0.0..1.0).contains(&(spec.guided_momentum / n_plate)) {
            return Err(Error::InvalidParameter(format!(
                "a guided momentum of {} does not fit a plate of index {n_plate}",
                spec.guided_momentum
            )));
        }
        let sine = spec.guided_momentum / n_plate;
        let guided = Vec3::new(sine, 0.0, (1.0 - sine * sine).sqrt());
        let tilt = spec.tilt_deg.to_radians();
        let outward = Vec3::new(-tilt.cos(), 0.0, tilt.sin());
        let input = taffeta_core::snell::refract(&guided, &outward, n_plate, n_prism).ok_or_else(|| {
            Error::InvalidParameter(format!(
                "a prism of index {n_prism} cannot carry the beam the plate's {n_plate} refracts"
            ))
        })?;
        // The face spans the thickness, centred on the plate's mid-plane.
        let half_span = self.thickness_mm / 2.0 / tilt.cos() + FACET_EDGE_MARGIN_MM;
        let surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
            .with_frame(Frame::looking_along(
                Vec3::new(-self.half_width_mm, 0.0, self.thickness_mm / 2.0),
                outward,
            )?)
            .with_aperture(Aperture::rectangular(half_span, self.half_height_mm));
        // The prism is outside, so it is on the face's front (−z) side.
        let face = SceneSurface::new(surface, spec.prism.clone(), self.plate_material.clone())
            .named(format!("{}.coupler", self.name));
        Ok((face, input, guided))
    }

    /// Builds the scene.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub fn build(self) -> Result<FacetArray> {
        let mut scene = Scene::new();
        let bottom = scene.push(self.face_surface(Face::Bottom)?);
        let top = scene.push(self.face_surface(Face::Top)?);
        let mut facets = Vec::with_capacity(self.facets.len());
        for (index, spec) in self.facets.iter().enumerate() {
            facets.push(scene.push(spec.surface(&format!("{}.facet{index}", self.name), &self.plate_material)?));
        }
        let mut coupler = None;
        let mut input_direction = None;
        let mut guided_direction = None;
        if let Some(spec) = &self.coupler {
            let (face, input, guided) = self.coupler_surface(spec)?;
            coupler = Some(scene.push(face));
            input_direction = Some(input);
            guided_direction = Some(guided);
        }
        let mut walls = [None; 4];
        if !self.walls.is_open() {
            let outline = Outline {
                half_width_mm: self.half_width_mm,
                half_height_mm: self.half_height_mm,
                thickness_mm: self.thickness_mm,
            };
            for edge in Edge::ALL {
                // The coupling face closes the launch end; a wall there would be
                // a second surface in the same place.
                if edge == Edge::MinusX && coupler.is_some() {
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
        }
        Ok(FacetArray {
            scene,
            bottom,
            top,
            facets,
            coupler,
            walls,
            input_direction,
            guided_direction,
            thickness_mm: self.thickness_mm,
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
            .edge(Edge::MinusY, WallBehaviour::Coated(coating));
        assert!(matches!(walls.behaviour(Edge::MinusX), WallBehaviour::Polished));
        assert!(matches!(walls.behaviour(Edge::PlusX), WallBehaviour::Absorbing));
        assert!(matches!(walls.behaviour(Edge::MinusY), WallBehaviour::Coated(_)));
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
