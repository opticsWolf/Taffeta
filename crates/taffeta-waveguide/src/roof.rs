//! Roof prisms: one side face of an extruded section replaced by two faces
//! meeting at a ridge.
//!
//! A roof is not an extrusion. Take an extruded section and replace one
//! rectangular side face by two faces that meet at a **ridge** at the ridge
//! angle: the section's other faces and its two ends are untouched, and the
//! solid is no longer an extrusion of any section, which is why it is built as a
//! general [`Polyhedron`] and not as a [`Prism`].
//!
//! # Where the ridge lies, and why
//!
//! The ridge runs along the face's **edge** — the direction in the section's
//! plane, not the extrusion — through the face's **mid-plane** (`z = 0`, the
//! extrusion's mid-plane), and it stands `(length/2)·tan(θ/2)` *outside* the
//! plane the face used to be in, with `θ = 90°` the ridge angle. Each roof face
//! then runs from the ridge back to one of the original face's long edges, so the
//! tent it forms adds material, the solid stays convex, its two ends stay
//! planar, and every other face stays a rectangle.
//!
//! That orientation is not a free choice. The two roof faces are two mirror
//! planes whose intersection line is the ridge, so two reflections compose to a
//! rotation about the ridge by twice the dihedral angle — `180°` for a 90° roof.
//! A roof erects the image only if that rotation carries the incoming beam to
//! the outgoing one, and for a right-angle prism whose hypotenuse is roofed
//! (light in along `+y`, out along `−x`) the only such axis is the hypotenuse's
//! own edge direction. The alternative — a ridge along the extrusion — would put
//! the roof planes parallel to the two legs of a 90° right-angle prism, where a
//! roof is geometrically impossible.
//!
//! Because the ridge lies across the extrusion, a beam in the section's plane at
//! `z = 0` lands exactly on the ridge — a measure-zero case — and every other
//! beam meets one roof face first and the other second. That is the origin of a
//! roof's double image when the ridge angle is wrong: the two orders are the two
//! beams a ridge error separates, and both orders exist because the ridge splits
//! the aperture.
//!
//! # What the two roof faces do
//!
//! They are [`WallBehaviour`]s like any other face, so each is polished (real
//! refraction, real total internal reflection) or mirrored by the caller. For an
//! Amici roof on N-BK7 both are total internal reflection; a roof pentaprism's
//! roof faces are past the critical angle too, but they are built mirrored,
//! because the *unroofed* reflector they replace is below it and the part is
//! silvered. `tests/roof_prism.rs` checks both conditions against the critical
//! angle and states the numbers.
//!
//! [`Prism`]: crate::Prism

use std::sync::Arc;

use taffeta_core::coating::CoatingSide;
use taffeta_core::material::Constant;
use taffeta_core::{Coating, Material, Vec3};

use crate::error::{Error, Result, positive};
use crate::plate::WallBehaviour;
use crate::prism::{PentaprismFace, PrismSection};
use crate::scene::Scene;
use crate::solid::{HalfSpace, Polyhedron, PolyhedronBuilder};

/// The ridge angle a roof is built at unless told otherwise: `90°`, the angle
/// that makes the two roof faces meet at a right angle.
pub const DEFAULT_RIDGE_ANGLE_DEG: f64 = 90.0;

/// N-BK7's refractive index at the helium d line (587.5618 nm).
///
/// The convenience constructors build their glass at this index, non-dispersive,
/// so that a closed-form critical angle is a single exact number. A real,
/// dispersive N-BK7 is a [`Material`] from `taffeta-materials` handed to
/// [`amici_roof_in`] or [`roof_pentaprism_in`]; `tests/roof_prism.rs` checks the
/// critical angle both ways.
pub const N_BK7_ND: f64 = 1.5168;

/// Air at unit index.
fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

/// N-BK7 at its d-line index, as a non-dispersive stand-in.
fn n_bk7() -> Arc<dyn Material> {
    Arc::new(Constant::real("N-BK7 (nd, non-dispersive)", N_BK7_ND))
}

/// Optical treatment shared by the two faces of a prism roof.
#[derive(Debug, Clone, Default)]
pub enum RoofCoating {
    /// Polished interface with its ordinary Fresnel phase.
    #[default]
    Bare,
    /// Lossless specular reference with identical s and p reflection phases.
    IdealPhaseCorrected,
    /// A physical coating, typically a thin-film stack or its lookup table.
    Stack {
        /// Coating evaluated at each roof face's local incidence.
        coating: Arc<dyn Coating>,
        /// The side from which the coating is specified.
        side: CoatingSide,
    },
    /// An opaque coated reflector, such as a thick metallic deposit.
    Mirror {
        /// Coating evaluated at each roof face's local incidence.
        coating: Arc<dyn Coating>,
        /// The side from which the coating is specified.
        side: CoatingSide,
    },
}

/// A face of a roofed prism, named.
///
/// Not every roofed prism has every role: an Amici roof has no truncation and no
/// unroofed reflector, so [`RoofPrism::surface`] answers `None` for those. The
/// role is also the face's surface label, so
/// [`Polyhedron::surface_named`] finds the same surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RoofedFace {
    /// The face the beam enters, perpendicular to it.
    Entrance,
    /// The face the beam leaves, perpendicular to it.
    Exit,
    /// The unroofed reflector: the pentaprism's other 22.5° face.
    Reflecting,
    /// The flat between the pentaprism's two reflectors.
    Truncation,
    /// The roof face a beam at `+z` meets first.
    RoofA,
    /// The roof face a beam at `−z` meets first.
    RoofB,
}

impl RoofedFace {
    /// Every role, in report order.
    pub const ALL: [Self; 6] = [
        Self::Entrance,
        Self::Exit,
        Self::Reflecting,
        Self::Truncation,
        Self::RoofA,
        Self::RoofB,
    ];

    /// The word used in a surface's label, and the key a role is stored under.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Entrance => "entrance",
            Self::Exit => "exit",
            Self::Reflecting => "reflecting",
            Self::Truncation => "truncation",
            Self::RoofA => "roof_a",
            Self::RoofB => "roof_b",
        }
    }

    /// Whether this role is a roof face, i.e. one of the pair the ridge joins.
    #[must_use]
    pub const fn is_roof(self) -> bool {
        matches!(self, Self::RoofA | Self::RoofB)
    }
}

/// A built roof prism: the solid, and which face is which.
#[derive(Debug)]
pub struct RoofPrism {
    /// The solid: a scene of plane facets, ready for a detector and a trace.
    solid: Polyhedron,
    /// The surface each role names, in [`RoofedFace::ALL`] order.
    roles: Vec<(RoofedFace, usize)>,
    /// The ridge's two ends in world mm, ordered along the ridge.
    ridge: [Vec3; 2],
    /// The ridge angle the roof was built at, degrees.
    ridge_angle_deg: f64,
}

impl RoofPrism {
    /// The solid: its scene, its vertices, its faces.
    #[must_use]
    pub fn solid(&self) -> &Polyhedron {
        &self.solid
    }

    /// The surface id of the face a role names, or `None` if this solid has no
    /// such face.
    #[must_use]
    pub fn surface(&self, role: RoofedFace) -> Option<usize> {
        self.roles.iter().find(|(named, _)| *named == role).map(|(_, id)| *id)
    }

    /// Every role this solid has, with the surface id it names.
    #[must_use]
    pub fn roles(&self) -> &[(RoofedFace, usize)] {
        &self.roles
    }

    /// The ridge's two ends in world coordinates, mm.
    ///
    /// The ridge is where the two roof faces meet: it lies in the extrusion's
    /// mid-plane, `(length/2)·tan(θ/2)` outside the face it roofed, and it runs
    /// as long as the *solid* allows, which for a roof over a face whose
    /// neighbours are not parallel to it is longer than the face's own edge.
    #[must_use]
    pub fn ridge(&self) -> [Vec3; 2] {
        self.ridge
    }

    /// The ridge angle the roof was built at, in degrees.
    #[must_use]
    pub fn ridge_angle_deg(&self) -> f64 {
        self.ridge_angle_deg
    }

    /// The scene holding the solid's faces, ready to add a detector and trace.
    #[must_use]
    pub fn scene(&self) -> &Scene {
        &self.solid.scene
    }

    /// The scene, mutably, so a fixture can push a detector onto it.
    #[must_use]
    pub fn scene_mut(&mut self) -> &mut Scene {
        &mut self.solid.scene
    }
}

/// Builds a [`RoofPrism`]: an extruded [`PrismSection`] with one side face
/// replaced by two faces meeting at a ridge.
#[derive(Debug, Clone)]
pub struct RoofPrismBuilder {
    /// The glass of the solid.
    material: Arc<dyn Material>,
    /// The medium outside it.
    ambient: Arc<dyn Material>,
    /// The 2-D section, in the scene's x–y.
    section: PrismSection,
    /// Extrusion length along z, mm.
    length_mm: f64,
    /// Which side face is roofed, by section edge index.
    roofed_face: Option<usize>,
    /// The ridge angle in degrees: the dihedral between the two roof faces.
    ridge_angle_deg: f64,
    /// Behaviour per side face, indexed by section edge. The roofed face's
    /// entry is the roof pair's.
    faces: Vec<WallBehaviour>,
    /// Behaviour of both ends.
    ends: WallBehaviour,
    /// Role per side face, indexed by section edge.
    roles: Vec<Option<RoofedFace>>,
    /// Name the surfaces are labelled with.
    name: String,
}

impl RoofPrismBuilder {
    /// Configures the standard roof pentaprism with caller-supplied media.
    ///
    /// The remaining reflector starts as an ideal mirror. Use
    /// [`Self::roof_coating`] to configure the roof pair and [`Self::face`]
    /// to configure the separate reflector.
    ///
    /// # Errors
    /// The face size must be positive and finite.
    pub fn pentaprism(prism_material: Arc<dyn Material>, ambient: Arc<dyn Material>, face_mm: f64) -> Result<Self> {
        let section = PrismSection::pentaprism(face_mm)?;
        Self::new(prism_material, ambient, section)
            .roof(PentaprismFace::ReflectingA.index(), DEFAULT_RIDGE_ANGLE_DEG)?
            .face(PentaprismFace::ReflectingB.index(), WallBehaviour::Mirror)?
            .role(PentaprismFace::Entrance.index(), RoofedFace::Entrance)?
            .role(PentaprismFace::Exit.index(), RoofedFace::Exit)?
            .role(PentaprismFace::ReflectingB.index(), RoofedFace::Reflecting)?
            .role(PentaprismFace::Truncation.index(), RoofedFace::Truncation)
            .map(|builder| builder.named("roof_pentaprism"))
    }

    /// A roofed solid of `section` in `ambient`, with no roof yet and a 20 mm
    /// extrusion.
    ///
    /// [`RoofPrismBuilder::roof`] is what makes it a roof prism: nothing else
    /// knows which face is replaced.
    #[must_use]
    pub fn new(prism_material: Arc<dyn Material>, ambient: Arc<dyn Material>, section: PrismSection) -> Self {
        let count = section.faces();
        Self {
            material: prism_material,
            ambient,
            section,
            length_mm: 20.0,
            roofed_face: None,
            ridge_angle_deg: DEFAULT_RIDGE_ANGLE_DEG,
            faces: vec![WallBehaviour::Polished; count],
            ends: WallBehaviour::Absorbing,
            roles: vec![None; count],
            name: "roof".to_string(),
        }
    }

    /// Roofs side face `face` at `ridge_angle_deg`, and drops any role that face
    /// had: it is the roof pair now.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the section has no such face, or if the
    /// ridge angle is not inside `(0°, 180°)`.
    pub fn roof(mut self, face: usize, ridge_angle_deg: f64) -> Result<Self> {
        let count = self.faces.len();
        if face >= count {
            return Err(Error::InvalidParameter(format!(
                "face {face} of a {count}-face section is out of range"
            )));
        }
        if !(ridge_angle_deg.is_finite() && ridge_angle_deg > 0.0 && ridge_angle_deg < 180.0) {
            return Err(Error::InvalidParameter(format!(
                "a ridge angle is a dihedral in (0°, 180°), got {ridge_angle_deg}°"
            )));
        }
        self.roofed_face = Some(face);
        self.ridge_angle_deg = ridge_angle_deg;
        if let Some(slot) = self.roles.get_mut(face) {
            *slot = None;
        }
        Ok(self)
    }

    /// Sets the extrusion length along z, in mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if it is not positive and finite.
    pub fn length_mm(mut self, length_mm: f64) -> Result<Self> {
        self.length_mm = positive(length_mm, "roof length")?;
        Ok(self)
    }

    /// Sets the behaviour of one side face, indexed by section vertex. The
    /// roofed face's behaviour is the roof pair's.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the section has no such face.
    pub fn face(mut self, index: usize, behaviour: WallBehaviour) -> Result<Self> {
        let count = self.faces.len();
        let slot = self.faces.get_mut(index).ok_or_else(|| {
            Error::InvalidParameter(format!("face {index} of a {count}-face section is out of range"))
        })?;
        *slot = behaviour;
        Ok(self)
    }

    /// Applies a coating option to both roof faces.
    ///
    /// # Errors
    /// The builder must first designate an edge with [`Self::roof`].
    pub fn roof_coating(self, coating: RoofCoating) -> Result<Self> {
        let edge = self
            .roofed_face
            .ok_or_else(|| Error::InvalidParameter("call RoofPrismBuilder::roof before roof_coating".into()))?;
        let face = match coating {
            RoofCoating::Bare => WallBehaviour::Polished,
            RoofCoating::IdealPhaseCorrected => WallBehaviour::Mirror,
            RoofCoating::Stack { coating, side } => WallBehaviour::coated_from(side, coating),
            RoofCoating::Mirror { coating, side } => WallBehaviour::CoatedMirror { coating, side },
        };
        self.face(edge, face)
    }

    /// Coats the separate reflector of a roof pentaprism.
    ///
    /// The face remains an opaque specular reflector. The roof pair retains
    /// the treatment selected by [`Self::roof_coating`].
    ///
    /// # Errors
    /// The builder must have a face with [`RoofedFace::Reflecting`].
    pub fn reflector_coating(self, coating: Arc<dyn Coating>, side: CoatingSide) -> Result<Self> {
        let edge = self
            .roles
            .iter()
            .position(|&role| role == Some(RoofedFace::Reflecting))
            .ok_or_else(|| Error::InvalidParameter("the prism has no separate reflector".into()))?;
        self.face(edge, WallBehaviour::CoatedMirror { coating, side })
    }

    /// Sets the behaviour of both ends.
    #[must_use]
    pub fn ends(mut self, behaviour: WallBehaviour) -> Self {
        self.ends = behaviour;
        self
    }

    /// Names the surfaces `name.face.N.*`.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// Names a side face's role, so [`RoofPrism::surface`] finds it.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the section has no such face, or if that
    /// face is the roofed one (its roles are [`RoofedFace::RoofA`] and
    /// [`RoofedFace::RoofB`], which the roof itself names).
    pub fn role(mut self, index: usize, role: RoofedFace) -> Result<Self> {
        let count = self.faces.len();
        if self.roofed_face == Some(index) {
            return Err(Error::InvalidParameter(format!(
                "face {index} is the roofed one; its roles are roof_a and roof_b"
            )));
        }
        let slot = self.roles.get_mut(index).ok_or_else(|| {
            Error::InvalidParameter(format!("face {index} of a {count}-face section is out of range"))
        })?;
        *slot = Some(role);
        Ok(self)
    }

    /// The half-space of one section edge: the plane through the edge, outward.
    fn edge_space(&self, index: usize) -> HalfSpace {
        let edge = self.section.edge(index);
        HalfSpace {
            normal: edge.outward,
            offset: edge.outward.dot(&edge.origin),
            behaviour: self.faces[index].clone(),
            label: self.roles[index].map(|role| role.label().to_string()),
        }
    }

    /// The two half-spaces one roofed edge becomes.
    ///
    /// The parent face is `n·x = c` with the glass on the inward side. Rotating
    /// that plane about the ridge's own direction (the edge's direction) by
    /// `±θ/2` gives the two roof planes, and each is placed to pass through the
    /// parent face's long edge at `z = ±h`, so together they are the tent whose
    /// ridge stands `h·tan(θ/2)` outside the parent plane.
    fn roof_spaces(&self, index: usize) -> [HalfSpace; 2] {
        let edge = self.section.edge(index);
        let half_length = self.length_mm / 2.0;
        let half = 0.5 * self.ridge_angle_deg.to_radians();
        let (sin, cos) = half.sin_cos();
        let (normal, offset) = (edge.outward, edge.outward.dot(&edge.origin));
        [(1.0, RoofedFace::RoofA), (-1.0, RoofedFace::RoofB)].map(|(sign, role)| HalfSpace {
            // The face that meets a beam at `+z` first leans toward `+z`.
            normal: normal * cos + Vec3::z() * (sign * sin),
            offset: cos * offset + sin * half_length,
            behaviour: self.faces[index].clone(),
            label: Some(role.label().to_string()),
        })
    }

    /// The ridge the built solid has: the two vertices its roof faces share.
    fn ridge_of(solid: &Polyhedron) -> Option<[Vec3; 2]> {
        let first = solid.surface_named(RoofedFace::RoofA.label())?;
        let second = solid.surface_named(RoofedFace::RoofB.label())?;
        let loop_of = |surface: usize| solid.faces().iter().position(|&id| id == surface);
        let a = solid.face_loop(loop_of(first)?)?;
        let b = solid.face_loop(loop_of(second)?)?;
        let shared: Vec<Vec3> = a
            .iter()
            .filter(|index| b.contains(index))
            .filter_map(|&index| solid.vertices().get(index).copied())
            .collect();
        if shared.len() != 2 {
            return None;
        }
        Some([shared[0], shared[1]])
    }

    /// Builds the roofed solid.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if no face has been roofed, if a roof plane
    /// does not meet the solid (a ridge angle so shallow that a roof face falls
    /// outside every other face), or if a half-space is redundant; propagates
    /// frame construction errors.
    pub fn build(self) -> Result<RoofPrism> {
        let roofed = self.roofed_face.ok_or_else(|| {
            Error::InvalidParameter("a roof prism needs a roofed face; call RoofPrismBuilder::roof".into())
        })?;
        let half_length = self.length_mm / 2.0;
        let mut spaces = Vec::with_capacity(self.section.faces() + 4);
        for index in 0..self.section.faces() {
            if index != roofed {
                spaces.push(self.edge_space(index));
            }
        }
        spaces.extend(self.roof_spaces(roofed));
        // The ends: the section polygon itself, at z = ±half_length.
        for (sign, label) in [(1.0, "end.plus"), (-1.0, "end.minus")] {
            spaces.push(HalfSpace {
                normal: Vec3::z() * sign,
                offset: half_length,
                behaviour: self.ends.clone(),
                label: Some(label.to_string()),
            });
        }
        let solid = PolyhedronBuilder::from_half_spaces(self.material, self.ambient, spaces)?
            .named(&self.name)
            .build()?;
        let ridge = Self::ridge_of(&solid).ok_or_else(|| {
            Error::InvalidParameter(
                "the two roof faces share no edge, so the solid has no ridge: the ridge angle leaves \
                 one of them outside every other face"
                    .into(),
            )
        })?;
        let mut roles = Vec::new();
        for role in RoofedFace::ALL {
            if let Some(surface) = solid.surface_named(role.label()) {
                roles.push((role, surface));
            }
        }
        Ok(RoofPrism {
            solid,
            roles,
            ridge,
            ridge_angle_deg: self.ridge_angle_deg,
        })
    }
}

/// The Amici roof prism: a right-angle prism whose hypotenuse is roofed.
///
/// Built on N-BK7 at its d-line index ([`N_BK7_ND`]) and non-dispersive.
/// `length_mm` is the extrusion, so the ridge stands `length_mm/2` outside the
/// hypotenuse for a 90° roof. The beam enters the `x` leg (face 0), is
/// reflected twice by the roof on the hypotenuse and leaves the `y` leg (face 2)
/// along `−x`: 90° of deviation, and a direction map of determinant `+1` where
/// the plain right-angle prism's is `−1` — the roof erects the image.
///
/// Each roof face is met at 60° by an axial beam, so on N-BK7 (`n = 1.5168`,
/// critical angle 41.24°) both reflect by total internal reflection. The roof
/// faces are therefore [`WallBehaviour::Polished`], which is the honest
/// modelling: nothing is coated. [`amici_roof_in`] is the same solid with the
/// media the caller chooses.
///
/// # Errors
/// [`Error::InvalidParameter`] if either size is not positive and finite.
pub fn amici_roof(leg_mm: f64, length_mm: f64) -> Result<RoofPrism> {
    amici_roof_in(n_bk7(), air(), leg_mm, length_mm)
}

/// [`amici_roof`] with the ridge angle set, which is how a ridge-angle error is
/// modelled: `amici_roof_at(leg, length, 90.0 + 1.0 / 60.0)` is a roof a
/// minute of arc off the right angle.
///
/// The roof's two faces are `θ/2` from the hypotenuse, so a dihedral error `ε`
/// puts each `ε/2` off 45°. The two ways through the roof are then rotations about
/// the ridge by `±(180° + 2ε)`, and the axial beam — at 45° to the ridge — comes out
/// of the two of them `n·√2·sin(2ε)` apart, across the section:
/// `2√2·n·ε` for the small errors a real part has.
/// `tests/roof_prism.rs` measures that against the oracle walk and against the
/// closed form.
///
/// # Errors
/// [`Error::InvalidParameter`] if a size is not positive and finite, or if the
/// ridge angle is not inside `(0°, 180°)`.
pub fn amici_roof_at(leg_mm: f64, length_mm: f64, ridge_angle_deg: f64) -> Result<RoofPrism> {
    build_amici(n_bk7(), air(), leg_mm, length_mm, ridge_angle_deg, RoofCoating::Bare)
}

/// An [`amici_roof`] with an explicit treatment on its two roof faces.
///
/// # Errors
/// As [`amici_roof`].
pub fn amici_roof_with_coating(leg_mm: f64, length_mm: f64, coating: RoofCoating) -> Result<RoofPrism> {
    build_amici(n_bk7(), air(), leg_mm, length_mm, DEFAULT_RIDGE_ANGLE_DEG, coating)
}

/// [`amici_roof`] with the media the caller chooses.
///
/// # Errors
/// [`Error::InvalidParameter`] if either size is not positive and finite.
pub fn amici_roof_in(
    prism_material: Arc<dyn Material>,
    ambient: Arc<dyn Material>,
    leg_mm: f64,
    length_mm: f64,
) -> Result<RoofPrism> {
    build_amici(
        prism_material,
        ambient,
        leg_mm,
        length_mm,
        DEFAULT_RIDGE_ANGLE_DEG,
        RoofCoating::Bare,
    )
}

fn build_amici(
    prism_material: Arc<dyn Material>,
    ambient: Arc<dyn Material>,
    leg_mm: f64,
    length_mm: f64,
    ridge_angle_deg: f64,
    coating: RoofCoating,
) -> Result<RoofPrism> {
    let leg = positive(leg_mm, "amici leg")?;
    let length = positive(length_mm, "amici length")?;
    let section = PrismSection::right_angle(leg)?;
    RoofPrismBuilder::new(prism_material, ambient, section)
        .roof(1, ridge_angle_deg)?
        .roof_coating(coating)?
        .length_mm(length)?
        .face(0, WallBehaviour::Polished)?
        .face(2, WallBehaviour::Polished)?
        .role(0, RoofedFace::Entrance)?
        .role(2, RoofedFace::Exit)?
        .named("amici_roof")
        .build()
}

/// A pentaprism with one reflecting face roofed.
///
/// The section is [`PrismSection::pentaprism`], 20 mm long, and its reflecting
/// face A (the first of the two 22.5° reflectors, [`PentaprismFace::ReflectingA`])
/// carries the roof. The remaining reflector is mirrored — a pentaprism's
/// reflectors are below the critical angle, so it must be — and the entrance and
/// exit faces are polished, so the Fresnel ghost of each is real.
///
/// The **roof pair stays polished**, which is what makes it a roof and not two
/// silvered plates: a 90° roof over a face met at 22.5° is itself met at
/// `acos(cos 22.5° · cos 45°) = 49.21°`, past N-BK7's 41.24° critical angle, so
/// the roof reflects by total internal reflection — losslessly, and with the
/// retardance a TIR at that angle carries. That is the uncoated part's physics,
/// and it is what a real roof pentaprism's most common build has; a P-coated
/// roof can be configured with [`RoofPrismBuilder::roof_coating`] on
/// [`RoofPrismBuilder::pentaprism`].
/// [`roof_pentaprism_in`] takes the media.
///
/// # Errors
/// [`Error::InvalidParameter`] if the face is not positive and finite.
pub fn roof_pentaprism(face_mm: f64) -> Result<RoofPrism> {
    roof_pentaprism_in(n_bk7(), air(), face_mm, 20.0)
}

/// [`roof_pentaprism`] with the media, the face size and the extrusion the caller
/// chooses.
///
/// # Errors
/// [`Error::InvalidParameter`] if a size is not positive and finite.
pub fn roof_pentaprism_in(
    prism_material: Arc<dyn Material>,
    ambient: Arc<dyn Material>,
    face_mm: f64,
    length_mm: f64,
) -> Result<RoofPrism> {
    RoofPrismBuilder::pentaprism(prism_material, ambient, face_mm)?
        .length_mm(length_mm)?
        .build()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_convenience_constructors_have_the_faces_they_name() -> Result<()> {
        let amici = amici_roof(30.0, 20.0)?;
        let roles: Vec<RoofedFace> = amici.roles().iter().map(|(role, _)| *role).collect();
        assert_eq!(
            roles,
            vec![
                RoofedFace::Entrance,
                RoofedFace::Exit,
                RoofedFace::RoofA,
                RoofedFace::RoofB
            ]
        );
        assert_eq!(amici.solid().len(), 6);

        let pentaprism = roof_pentaprism(25.0)?;
        let roles: Vec<RoofedFace> = pentaprism.roles().iter().map(|(role, _)| *role).collect();
        assert_eq!(
            roles,
            vec![
                RoofedFace::Entrance,
                RoofedFace::Exit,
                RoofedFace::Reflecting,
                RoofedFace::Truncation,
                RoofedFace::RoofA,
                RoofedFace::RoofB
            ]
        );
        Ok(())
    }

    #[test]
    fn a_roof_needs_a_roofed_face() -> Result<()> {
        let section = PrismSection::right_angle(30.0)?;
        let builder = RoofPrismBuilder::new(n_bk7(), air(), section);
        assert!(builder.build().is_err());
        Ok(())
    }

    #[test]
    fn a_ridge_angle_outside_the_hinge_is_rejected() -> Result<()> {
        let section = PrismSection::right_angle(30.0)?;
        let builder = RoofPrismBuilder::new(n_bk7(), air(), section);
        assert!(builder.clone().roof(1, 0.0).is_err());
        assert!(builder.clone().roof(1, 180.0).is_err());
        assert!(builder.clone().roof(1, f64::NAN).is_err());
        assert!(builder.clone().roof(7, 90.0).is_err());
        Ok(())
    }
}
