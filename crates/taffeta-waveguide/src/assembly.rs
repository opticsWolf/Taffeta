//! Compound prisms: convex solids joined at declared faces.
//!
//! [`AssemblyBuilder`] takes finished [`Prism`]s and [`Polyhedron`]s and a list
//! of [`Joint`]s, and merges them into one [`Scene`]. The point of it is what
//! happens at a joint. Two cemented parts each bring their own copy of the face
//! they meet at, and leaving both in the scene would put two boundaries where
//! there is one. A contact joint therefore becomes **exactly one** surface: the
//! first part's face, with the first part's material on its front (local −z)
//! side and the second part's on its back.
//!
//! - [`Joint::cemented`]: a bare interface, Snell and Fresnel between the two
//!   solids.
//! - [`Joint::coated`]: the same single interface carrying a coating, listed
//!   from a [`CoatingSide`]. [`CoatingSide::Front`] is the first part's side.
//! - [`Joint::air_gap`]: the parts do not touch. Both faces stay in the scene
//!   untouched and the declared gap is checked against the geometry.
//!
//! # What a contact joint replaces
//!
//! The joint decides what the interface does, so the [`WallBehaviour`] either
//! part was built with on that face is discarded, coatings included. The same
//! holds for the default absorbing ends of a prism. An air gap discards nothing.
//!
//! # What the caller does, and what is not checked
//!
//! - **The caller positions the parts.** Nothing is moved or snapped: the parts
//!   are used in the scene coordinates they were built in, and a joint only
//!   verifies that its two faces are where it says they are.
//! - **Full faces only.** The two footprints must agree corner for corner. A
//!   small prism cemented to part of a larger face is refused.
//! - **Declared joints only.** There is no global collision check: parts that
//!   overlap elsewhere, or that touch at a face no joint names, are not
//!   detected.
//! - A cement layer has no thickness of its own. Model a thin one as a coating.
//! - Each part keeps the ambient medium it was built with on its free faces.
//!   Only an air gap checks that its two sides name the same medium.
//!
//! # Surface order
//!
//! Parts are written in the order they were added, each as its faces in face
//! order followed, for a prism, by its `−z` and `+z` ends. A contact interface
//! takes the place of the first part's face; the second part's copy is left out.

use std::collections::HashMap;
use std::sync::Arc;

use taffeta_core::aperture::ApertureShape;
use taffeta_core::coating::CoatingSide;
use taffeta_core::{Coating, Material, Vec3};

use crate::error::{Error, Result, positive};
use crate::plate::WallBehaviour;
use crate::prism::Prism;
use crate::scene::{Rehit, Scene, SceneSurface};
use crate::solid::Polyhedron;

/// Relative geometric tolerance and minimum length tolerance in mm.
const JOINT_TOLERANCE: f64 = 1e-9;

/// Wavelengths, in nm, at which the two sides of an air gap must agree.
const GAP_MEDIUM_CHECK_NM: [f64; 3] = [450.0, 587.5618, 700.0];

/// Which face of a part a [`FaceRef`] names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PartFace {
    /// A face by index: a prism's side face in section edge order
    /// ([`Prism::faces`]), or a polyhedron's face loop ([`Polyhedron::faces`]).
    Index(usize),
    /// The `−z` end of a prism. A polyhedron has no ends.
    EndMinus,
    /// The `+z` end of a prism. A polyhedron has no ends.
    EndPlus,
}

/// One face of one part, by the order the parts were added in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FaceRef {
    /// Index of the part: 0 for the first one added.
    pub part: usize,
    /// The face of that part.
    pub face: PartFace,
}

impl FaceRef {
    /// Face `index` of part `part`; see [`PartFace::Index`].
    #[must_use]
    pub const fn new(part: usize, index: usize) -> Self {
        Self {
            part,
            face: PartFace::Index(index),
        }
    }

    /// The `−z` end of the prism `part`.
    #[must_use]
    pub const fn end_minus(part: usize) -> Self {
        Self {
            part,
            face: PartFace::EndMinus,
        }
    }

    /// The `+z` end of the prism `part`.
    #[must_use]
    pub const fn end_plus(part: usize) -> Self {
        Self {
            part,
            face: PartFace::EndPlus,
        }
    }
}

impl core::fmt::Display for FaceRef {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self.face {
            PartFace::Index(index) => write!(f, "part {} face {index}", self.part),
            PartFace::EndMinus => write!(f, "part {} end minus", self.part),
            PartFace::EndPlus => write!(f, "part {} end plus", self.part),
        }
    }
}

/// What sits between the two faces of a [`Joint`].
#[derive(Debug, Clone)]
enum JointKind {
    /// Contact: one interface with this behaviour.
    Contact(WallBehaviour),
    /// Two separate boundaries this far apart, mm.
    AirGap(f64),
}

/// Two faces that meet, and how.
#[derive(Debug, Clone)]
pub struct Joint {
    /// The face whose part owns a contact interface.
    first: FaceRef,
    /// The face it meets.
    second: FaceRef,
    /// Contact or gap.
    kind: JointKind,
    /// The interface's surface name.
    name: Option<String>,
}

impl Joint {
    /// A bare cemented interface: the two solids in contact, nothing between.
    #[must_use]
    pub const fn cemented(first: FaceRef, second: FaceRef) -> Self {
        Self {
            first,
            second,
            kind: JointKind::Contact(WallBehaviour::Polished),
            name: None,
        }
    }

    /// A cemented interface carrying `coating`, whose stack is listed from
    /// `side`.
    ///
    /// The interface's local `+z` is the first face's outward normal, so
    /// [`CoatingSide::Front`] lists the stack from the first part and
    /// [`CoatingSide::Back`] from the second.
    #[must_use]
    pub fn coated(first: FaceRef, second: FaceRef, side: CoatingSide, coating: Arc<dyn Coating>) -> Self {
        Self {
            first,
            second,
            kind: JointKind::Contact(WallBehaviour::coated_from(side, coating)),
            name: None,
        }
    }

    /// Two faces separated by `gap_mm` along the first face's normal, each
    /// staying a boundary of its own.
    #[must_use]
    pub const fn air_gap(first: FaceRef, second: FaceRef, gap_mm: f64) -> Self {
        Self {
            first,
            second,
            kind: JointKind::AirGap(gap_mm),
            name: None,
        }
    }

    /// Names a contact joint's surface. The default is
    /// `<first part>+<second part>.joint.<index>`. An air gap has no surface of
    /// its own, so its two faces keep their names.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = Some(name.into());
        self
    }
}

/// A part waiting to be assembled.
#[derive(Debug, Clone)]
struct PartSpec {
    /// The part's name.
    name: String,
    /// The indexed faces, followed by the two ends if `has_ends`.
    surfaces: Vec<SceneSurface>,
    /// Whether the last two surfaces are a prism's `−z` and `+z` ends.
    has_ends: bool,
}

impl PartSpec {
    /// The number of faces [`PartFace::Index`] reaches.
    fn indexed(&self) -> usize {
        self.surfaces.len() - if self.has_ends { 2 } else { 0 }
    }

    /// The position of a face in [`Self::surfaces`].
    fn slot(&self, face: PartFace) -> Option<usize> {
        match face {
            PartFace::Index(index) => (index < self.indexed()).then_some(index),
            PartFace::EndMinus => self.has_ends.then(|| self.indexed()),
            PartFace::EndPlus => self.has_ends.then(|| self.indexed() + 1),
        }
    }
}

/// A plane face as the joint checks see it.
#[derive(Debug)]
struct Footprint {
    /// Unit outward normal.
    normal: Vec3,
    /// Corners in scene coordinates, mm.
    corners: Vec<Vec3>,
}

impl Footprint {
    /// The footprint of a plane surface with a rectangular or polygonal
    /// aperture, or `None` for any other surface.
    fn of(surface: &SceneSurface) -> Option<Self> {
        let surface = &surface.surface;
        let aperture = surface.aperture.as_ref()?;
        if aperture.is_obscuration || Rehit::of(surface) != Rehit::Never {
            return None;
        }
        let local = match &aperture.shape {
            ApertureShape::Rectangular {
                half_width_mm: w,
                half_height_mm: h,
            } => vec![(-w, -h), (*w, -h), (*w, *h), (-w, *h)],
            ApertureShape::Polygonal { vertices } => vertices.clone(),
            _ => return None,
        };
        let &[first, second, third, ..] = local.as_slice() else {
            return None;
        };
        if local.iter().any(|&(x, y)| !x.is_finite() || !y.is_finite()) {
            return None;
        }
        let edge = |(x, y): (f64, f64)| (x - first.0, y - first.1);
        let twice_area = local[1..].windows(2).fold(0.0, |sum, pair| {
            let (ax, ay) = edge(pair[0]);
            let (bx, by) = edge(pair[1]);
            sum + ax * by - ay * bx
        });
        if first == second || second == third || !twice_area.is_finite() || twice_area == 0.0 {
            return None;
        }
        let corners: Vec<_> = local
            .into_iter()
            .map(|(x, y)| {
                surface
                    .frame
                    .to_global_point(Vec3::new(x + aperture.decenter_x_mm, y + aperture.decenter_y_mm, 0.0))
            })
            .collect();
        if corners
            .iter()
            .any(|corner| !corner.iter().all(|coordinate| coordinate.is_finite()))
        {
            return None;
        }
        Some(Self {
            normal: surface.frame.axis(),
            corners,
        })
    }
}

/// The joint tolerance, in mm, for geometry with these corners.
fn tolerance_mm<'a>(corners: impl IntoIterator<Item = &'a Vec3>) -> f64 {
    let mut corners = corners.into_iter();
    let Some(anchor) = corners.next() else {
        return JOINT_TOLERANCE;
    };
    let mut extent: f64 = 1.0;
    let mut world_scale = anchor.amax();
    for corner in corners {
        extent = extent.max((corner - anchor).amax());
        world_scale = world_scale.max(corner.amax());
    }
    // Translation changes representational round-off, not the physical fit
    // tolerance. Scale the latter with the joint extent.
    (JOINT_TOLERANCE * extent).max(16.0 * f64::EPSILON * world_scale)
}

/// Whether every corner of `a`, moved by `shift`, has its own partner in `b`.
fn corners_match(a: &[Vec3], b: &[Vec3], shift: Vec3, tolerance: f64) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut free: Vec<&Vec3> = b.iter().collect();
    a.iter().all(|corner| {
        let target = corner + shift;
        free.iter()
            .position(|other| (*other - target).norm() <= tolerance)
            .map(|index| free.swap_remove(index))
            .is_some()
    })
}

/// Whether two media are the same one, as far as a gap check can tell.
fn same_medium(a: &Arc<dyn Material>, b: &Arc<dyn Material>) -> bool {
    Arc::ptr_eq(a, b)
        || (a.name() == b.name()
            && GAP_MEDIUM_CHECK_NM.iter().all(|&wavelength_nm| {
                let (a, b) = (a.nk(wavelength_nm), b.nk(wavelength_nm));
                a.re.to_bits() == b.re.to_bits() && a.im.to_bits() == b.im.to_bits()
            }))
}

/// Merges caller-positioned convex parts into one scene, with one surface per
/// cemented joint. See the [module documentation](self) for the rules.
///
/// ```
/// use std::sync::Arc;
/// use taffeta_core::material::{Constant, Vacuum};
/// use taffeta_waveguide::{AssemblyBuilder, FaceRef, Joint, PrismBuilder, PrismSection};
///
/// # fn main() -> Result<(), taffeta_waveguide::Error> {
/// let crown = Arc::new(Constant::real("crown", 1.5));
/// let flint = Arc::new(Constant::real("flint", 1.7));
/// // Two halves of a 10 mm square, already where they belong.
/// let lower = PrismBuilder::new(crown, Arc::new(Vacuum), PrismSection::right_angle(10.0)?).build()?;
/// let upper_section = PrismSection::new(vec![(10.0, 0.0), (10.0, 10.0), (0.0, 10.0)])?;
/// let upper = PrismBuilder::new(flint, Arc::new(Vacuum), upper_section).build()?;
///
/// let cube = AssemblyBuilder::new()
///     .prism("lower", &lower)?
///     .prism("upper", &upper)?
///     .joint(Joint::cemented(FaceRef::new(0, 1), FaceRef::new(1, 2)).named("cement"))
///     .build()?;
/// // Five surfaces each, less the one they share.
/// assert_eq!(cube.scene.len(), 9);
/// assert_eq!(cube.surface(FaceRef::new(0, 1)), cube.surface(FaceRef::new(1, 2)));
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone, Default)]
pub struct AssemblyBuilder {
    /// The parts, in the order they were added.
    parts: Vec<PartSpec>,
    /// The joints, in the order they were added.
    joints: Vec<Joint>,
}

impl AssemblyBuilder {
    /// An assembly with no parts yet.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a prism where it stands. Its faces are its side faces and its two
    /// ends.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the name is taken, the prism is not
    /// convex, or its scene holds anything besides its own faces (add detectors
    /// to the finished assembly instead).
    pub fn prism(self, name: impl Into<String>, prism: &Prism) -> Result<Self> {
        let ids: Vec<usize> = prism.faces().iter().copied().chain(prism.ends()).collect();
        self.part(name.into(), &prism.scene, &ids, true)
    }

    /// Adds a polyhedron where it stands. Its faces are its face loops, in
    /// order.
    ///
    /// # Errors
    /// As [`AssemblyBuilder::prism`].
    pub fn polyhedron(self, name: impl Into<String>, solid: &Polyhedron) -> Result<Self> {
        self.part(name.into(), &solid.scene, solid.faces(), false)
    }

    /// Adds a joint. It is checked by [`AssemblyBuilder::build`], so joints and
    /// parts may be added in any order.
    #[must_use]
    pub fn joint(mut self, joint: Joint) -> Self {
        self.joints.push(joint);
        self
    }

    /// Checks one part and stores its surfaces in slot order.
    fn part(mut self, name: String, scene: &Scene, ids: &[usize], has_ends: bool) -> Result<Self> {
        if self.parts.iter().any(|part| part.name == name) {
            return Err(Error::InvalidParameter(format!(
                "the assembly already has a part named `{name}`"
            )));
        }
        let surfaces: Vec<SceneSurface> = ids.iter().filter_map(|&id| scene.surface(id).cloned()).collect();
        if surfaces.len() != ids.len() || scene.len() != ids.len() {
            return Err(Error::InvalidParameter(format!(
                "the scene of part `{name}` holds {} surfaces for {} faces; add detectors and other surfaces to \
                 the finished assembly, not to a part",
                scene.len(),
                ids.len()
            )));
        }
        let footprints = surfaces
            .iter()
            .map(Footprint::of)
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| {
                Error::InvalidParameter(format!(
                    "every face of part `{name}` must be a plane with a rectangular or polygonal aperture"
                ))
            })?;
        let corners = || footprints.iter().flat_map(|face| &face.corners);
        let tolerance = tolerance_mm(corners());
        for (slot, face) in footprints.iter().enumerate() {
            let anchor = &face.corners[0];
            if corners().any(|corner| (corner - anchor).dot(&face.normal) > tolerance) {
                return Err(Error::InvalidParameter(format!(
                    "part `{name}` is not convex: it reaches past the plane of its surface {slot}"
                )));
            }
        }
        self.parts.push(PartSpec {
            name,
            surfaces,
            has_ends,
        });
        Ok(self)
    }

    /// The surface slot a reference names.
    fn slot(&self, face: FaceRef) -> Result<(usize, usize)> {
        let part = self.parts.get(face.part).ok_or_else(|| {
            Error::InvalidParameter(format!(
                "{face}: the assembly has {} parts, numbered from 0",
                self.parts.len()
            ))
        })?;
        let slot = part.slot(face.face).ok_or_else(|| {
            Error::InvalidParameter(format!(
                "{face}: part `{}` has {} indexed faces and {} ends",
                part.name,
                part.indexed(),
                if part.has_ends { "two" } else { "no" }
            ))
        })?;
        Ok((face.part, slot))
    }

    /// Checks that a joint's two faces are opposed, the declared distance apart
    /// and equal in outline.
    fn check_geometry(&self, joint: &Joint, first: (usize, usize), second: (usize, usize)) -> Result<()> {
        let (first_ref, second_ref) = (joint.first, joint.second);
        let first = &self.parts[first.0].surfaces[first.1];
        let second = &self.parts[second.0].surfaces[second.1];
        // `part` has already refused a face with no footprint.
        let (Some(a), Some(b)) = (Footprint::of(first), Footprint::of(second)) else {
            return Err(Error::InvalidParameter(format!(
                "{first_ref} and {second_ref} must both be plane polygons to be joined"
            )));
        };
        let tolerance = tolerance_mm(a.corners.iter().chain(&b.corners));
        let gap = match joint.kind {
            JointKind::Contact(_) => 0.0,
            JointKind::AirGap(gap_mm) => {
                let gap = positive(gap_mm, "air gap")?;
                if gap <= tolerance {
                    return Err(Error::InvalidParameter(format!(
                        "an air gap of {gap} mm between {first_ref} and {second_ref} is within the {tolerance} mm \
                         position tolerance, so it cannot be told from contact"
                    )));
                }
                gap
            }
        };
        if (a.normal + b.normal).norm() > JOINT_TOLERANCE {
            return Err(Error::InvalidParameter(format!(
                "{first_ref} and {second_ref} do not face each other: their outward normals must be opposite, got \
                 {:?} and {:?}",
                a.normal.as_slice(),
                b.normal.as_slice()
            )));
        }
        // Largest departure from the declared distance over the second face, so
        // a part that is shifted reports a distance and not an outline.
        let distance = b
            .corners
            .iter()
            .map(|corner| (corner - a.corners[0]).dot(&a.normal))
            .fold(gap, |worst: f64, d| {
                if (d - gap).abs() > (worst - gap).abs() {
                    d
                } else {
                    worst
                }
            });
        if (distance - gap).abs() > tolerance {
            return Err(Error::InvalidParameter(format!(
                "{second_ref} lies {distance} mm in front of {first_ref}, but the joint declares {gap} mm \
                 (negative means the parts overlap)"
            )));
        }
        if !corners_match(&a.corners, &b.corners, a.normal * gap, tolerance) {
            return Err(Error::InvalidParameter(format!(
                "{first_ref} and {second_ref} do not have the same outline: only full matching faces can be joined"
            )));
        }
        if matches!(joint.kind, JointKind::AirGap(_)) && !same_medium(&first.back, &second.back) {
            return Err(Error::InvalidParameter(format!(
                "the gap between {first_ref} and {second_ref} has two media: `{}` on one side and `{}` on the other",
                first.back.name(),
                second.back.name()
            )));
        }
        Ok(())
    }

    /// Checks every joint and builds the scene.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if there are no parts, or if a joint names a
    /// part or face that does not exist, joins a part to itself, reuses a face
    /// another joint has taken, or joins faces that are not opposed, are not the
    /// declared distance apart, or differ in outline; also for a gap that is not
    /// positive or whose two sides are in different media.
    pub fn build(self) -> Result<Assembly> {
        if self.parts.is_empty() {
            return Err(Error::InvalidParameter("an assembly needs at least one part".into()));
        }
        let mut slots = Vec::with_capacity(self.joints.len());
        let mut used: HashMap<(usize, usize), usize> = HashMap::new();
        for (index, joint) in self.joints.iter().enumerate() {
            let pair = [self.slot(joint.first)?, self.slot(joint.second)?];
            if pair[0].0 == pair[1].0 {
                return Err(Error::InvalidParameter(format!(
                    "joint {index} joins {} to {}: a part cannot be joined to itself",
                    joint.first, joint.second
                )));
            }
            for (slot, face) in pair.into_iter().zip([joint.first, joint.second]) {
                if let Some(earlier) = used.insert(slot, index) {
                    return Err(Error::InvalidParameter(format!(
                        "joint {index} reuses {face}, which joint {earlier} already joins"
                    )));
                }
            }
            self.check_geometry(joint, pair[0], pair[1])?;
            slots.push(pair);
        }

        // The interfaces by the slot that owns them, and the copies to drop.
        let mut interfaces: HashMap<(usize, usize), SceneSurface> = HashMap::new();
        let mut dropped: HashMap<(usize, usize), (usize, usize)> = HashMap::new();
        for (index, (joint, &[first, second])) in self.joints.iter().zip(&slots).enumerate() {
            let JointKind::Contact(behaviour) = &joint.kind else {
                continue;
            };
            let own = &self.parts[first.0].surfaces[first.1];
            let other = &self.parts[second.0].surfaces[second.1];
            let mut surface = own.surface.clone();
            surface.coating = None;
            surface.interaction = behaviour.interaction(surface.frame.axis());
            let name = joint.name.clone().unwrap_or_else(|| {
                format!(
                    "{}+{}.joint.{index}",
                    self.parts[first.0].name, self.parts[second.0].name
                )
            });
            interfaces.insert(
                first,
                SceneSurface::new(surface, own.front.clone(), other.front.clone())
                    .with_role(behaviour.role())
                    .named(name),
            );
            dropped.insert(second, first);
        }

        let mut scene = Scene::new();
        let mut ids: HashMap<(usize, usize), usize> = HashMap::new();
        for (part_index, part) in self.parts.iter().enumerate() {
            for (slot, surface) in part.surfaces.iter().enumerate() {
                let key = (part_index, slot);
                if !dropped.contains_key(&key) {
                    let surface = interfaces.remove(&key).unwrap_or_else(|| surface.clone());
                    ids.insert(key, scene.push(surface));
                }
            }
        }
        // A dropped copy resolves to the interface that replaced it, which may
        // belong to a later part, so this waits until every surface has its id.
        let id_of = |key: (usize, usize)| ids[dropped.get(&key).unwrap_or(&key)];
        let parts = self
            .parts
            .iter()
            .enumerate()
            .map(|(part_index, part)| AssembledPart {
                name: part.name.clone(),
                surfaces: (0..part.surfaces.len()).map(|slot| id_of((part_index, slot))).collect(),
                owned: (0..part.surfaces.len())
                    .map(|slot| !dropped.contains_key(&(part_index, slot)))
                    .collect(),
                has_ends: part.has_ends,
            })
            .collect();
        let joints = slots.iter().map(|pair| pair.map(&id_of)).collect();
        Ok(Assembly { scene, parts, joints })
    }
}

/// One part of a built [`Assembly`], with its surface ids in the assembly's
/// scene.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssembledPart {
    /// The part's name.
    name: String,
    /// The surface bounding the part at each face, ends last; a shared
    /// interface appears in both parts.
    surfaces: Vec<usize>,
    /// Whether the part owns each of those surfaces.
    owned: Vec<bool>,
    /// Whether the last two entries are a prism's ends.
    has_ends: bool,
}

impl AssembledPart {
    /// The part's name.
    #[must_use]
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The surface at each indexed face, in face order. A shared interface is
    /// listed by both of the parts it bounds.
    #[must_use]
    pub fn faces(&self) -> &[usize] {
        &self.surfaces[..self.surfaces.len() - if self.has_ends { 2 } else { 0 }]
    }

    /// The indexed faces this part owns, in face order: [`Self::faces`] without
    /// the interfaces owned by the other part of a joint. Over all parts, these
    /// and the ends owned count every surface once.
    pub fn owned_faces(&self) -> impl Iterator<Item = usize> + '_ {
        self.faces()
            .iter()
            .zip(&self.owned)
            .filter_map(|(&id, &owned)| owned.then_some(id))
    }

    /// A prism's `−z` and `+z` ends; `None` for a polyhedron.
    #[must_use]
    pub fn ends(&self) -> Option<[usize; 2]> {
        match self.surfaces.as_slice() {
            [.., minus, plus] if self.has_ends => Some([*minus, *plus]),
            _ => None,
        }
    }
}

/// Convex parts merged into one traceable [`Scene`] by [`AssemblyBuilder`].
#[derive(Debug)]
pub struct Assembly {
    /// The merged scene, ready to add a detector and trace.
    pub scene: Scene,
    /// The parts, in the order they were added.
    parts: Vec<AssembledPart>,
    /// The surfaces of each joint's two faces, in the order they were added.
    joints: Vec<[usize; 2]>,
}

impl Assembly {
    /// The parts, in the order they were added.
    #[must_use]
    pub fn parts(&self) -> &[AssembledPart] {
        &self.parts
    }

    /// The surfaces of each joint's first and second face, in the order the
    /// joints were added. The two are the same id for a contact joint, and
    /// different for an air gap.
    #[must_use]
    pub fn joints(&self) -> &[[usize; 2]] {
        &self.joints
    }

    /// The surface at a part's face, shared or not.
    #[must_use]
    pub fn surface(&self, face: FaceRef) -> Option<usize> {
        let part = self.parts.get(face.part)?;
        match face.face {
            PartFace::Index(index) => part.faces().get(index).copied(),
            PartFace::EndMinus => part.ends().map(|ends| ends[0]),
            PartFace::EndPlus => part.ends().map(|ends| ends[1]),
        }
    }
}
