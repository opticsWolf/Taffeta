//! Classical prisms: a closed solid of plane facets.
//!
//! A prism is a 2-D section extruded along z. Every side face is the rectangle
//! spanned by one edge of the section, and the two ends are the section polygon
//! itself, so the solid is the same construction [`SlabBuilder`] uses for a
//! plate — a slab is the section that happens to be a rectangle — and it needs
//! no new tracer: a prism lives in a [`Scene`] beside the waveguides, and
//! [`Refractive`](taffeta_core::interaction::Refractive) gives its faces real
//! Snell refraction and real total internal reflection, critical angle and all.
//!
//! [`PrismSection`] carries the 2-D geometry on its own — counter-clockwise,
//! vertices in order, the section's own x–y — and the three classical sections
//! are built by name: [`PrismSection::equilateral`],
//! [`PrismSection::right_angle`] and [`PrismSection::dove`]. Anything else with
//! straight faces (a wedge, a Littrow prism, a pentaprism) is
//! [`PrismSection::new`] with its vertices.
//!
//! The section is pure 2-D geometry with no scene in it, so a later sequential
//! builder (a dispersing wedge in a row stack, say) can take the same vertices
//! and derive its coordinate breaks from them without a second definition of
//! each prism.
//!
//! # Which medium is where
//!
//! Each face's local `+z` is its outward normal, so the prism material is on
//! its front (−z, inward) side and the ambient on its back — the same
//! convention [`SlabBuilder`] uses for a plate's faces and [`EdgeWalls`] for
//! its rim. The optical path therefore needs no bookkeeping: a ray inside the
//! glass meets the face from the front side, and the tracer reads the indices
//! from the two sides it finds.
//!
//! # What a ray can do at a face
//!
//! The working faces are [`WallBehaviour::Polished`] by default — refraction
//! with the Fresnel reflection as a real branch, which is the ghost a coated
//! prism still shows — and [`PrismBuilder::face`] changes any one of them to
//! absorbing or coated. The two ends are [`WallBehaviour::Absorbing`] by
//! default, because light that reaches an end of the section left the intended
//! beam: the loss is booked in [`TraceResult::edge`](crate::TraceResult::edge)
//! rather than mixed into the optical losses, exactly as an absorbing rim is.
//!
//! # Watertightness
//!
//! Neighbouring faces share an edge exactly: both take the aperture from the two
//! section vertices they have in common, so the rectangles tile the solid and
//! the section's aperture test counts a point on the boundary as inside. A ray
//! aimed exactly at a vertex is a measure-zero case the search resolves by
//! surface id, as it does everywhere else.
//!
//! [`SlabBuilder`]: crate::SlabBuilder
//! [`EdgeWalls`]: crate::EdgeWalls

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::nalgebra::{Matrix3, Rotation3};
use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};

use crate::error::{Error, Result, positive};
use crate::plate::WallBehaviour;
use crate::scene::{Scene, SceneSurface};

/// A closed prism section in the x–y plane, in mm.
///
/// The vertices are counter-clockwise and are not repeated at the end: the
/// polygon closes implicitly. The winding is not a style choice — a face's
/// outward normal is `(dy, −dx)` of its edge, which points out of the solid
/// only for a counter-clockwise section — so [`PrismSection::new`] rejects a
/// clockwise one instead of building a prism with its media inverted.
#[derive(Debug, Clone, PartialEq)]
pub struct PrismSection {
    /// Vertices in order, counter-clockwise, mm.
    vertices: Vec<(f64, f64)>,
}

impl PrismSection {
    /// A section through the given vertices, counter-clockwise and closed
    /// implicitly.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if there are fewer than three vertices, a
    /// coordinate is not finite, two consecutive vertices coincide, the first
    /// vertex is repeated at the end, the section is clockwise, or its edges
    /// cross.
    pub fn new(vertices: Vec<(f64, f64)>) -> Result<Self> {
        if vertices.len() < 3 {
            return Err(Error::InvalidParameter(format!(
                "a prism section needs at least three vertices, got {}",
                vertices.len()
            )));
        }
        if vertices.iter().any(|(x, y)| !x.is_finite() || !y.is_finite()) {
            return Err(Error::InvalidParameter("a prism section vertex must be finite".into()));
        }
        if vertices.first() == vertices.last() {
            return Err(Error::InvalidParameter(
                "a prism section is closed implicitly; do not repeat the first vertex".into(),
            ));
        }
        for (index, pair) in vertices.windows(2).enumerate() {
            if pair[0] == pair[1] {
                return Err(Error::InvalidParameter(format!(
                    "prism section vertices {index} and {} coincide, so that edge has no direction",
                    index + 1
                )));
            }
        }
        let area = signed_area(&vertices);
        if area <= 0.0 {
            return Err(Error::InvalidParameter(format!(
                "a prism section must be counter-clockwise; this one has signed area {area} mm², \
                 so it is clockwise (reverse the vertices) or degenerate"
            )));
        }
        if let Some((a, b)) = crossing_edges(&vertices) {
            return Err(Error::InvalidParameter(format!(
                "prism section edges {a} and {b} cross, so the section is not a single closed \
                 outline"
            )));
        }
        Ok(Self { vertices })
    }

    /// The equilateral section: one base on `y = 0` from `−side/2` to `+side/2`
    /// and the apex above its centre, so all three face angles are 60°.
    ///
    /// Face 0 is the base, face 1 the edge that rises to the right, face 2 the
    /// edge that rises to the left.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the side is not positive and finite.
    pub fn equilateral(side_mm: f64) -> Result<Self> {
        let side = positive(side_mm, "prism side")?;
        let half = side / 2.0;
        let apex = side * 3.0_f64.sqrt() / 2.0;
        Self::new(vec![(-half, 0.0), (half, 0.0), (0.0, apex)])
    }

    /// The 45–45–90 section: the right angle at the origin with both legs of
    /// `leg_mm` along `+x` and `+y`, and the hypotenuse between their ends.
    ///
    /// Face 0 is the `x` leg (outward normal −y), face 1 the hypotenuse, face 2
    /// the `y` leg (outward normal −x). A beam entering face 0 along `+y` meets
    /// the hypotenuse at 45° and leaves along −x: the 90° turn a right-angle
    /// prism makes by total internal reflection.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the leg is not positive and finite.
    pub fn right_angle(leg_mm: f64) -> Result<Self> {
        let leg = positive(leg_mm, "prism leg")?;
        Self::new(vec![(0.0, 0.0), (leg, 0.0), (0.0, leg)])
    }

    /// The Dove section: a trapezoid with its long face on `y = 0`, a parallel
    /// face `height_mm` above it, and both ends cut at 45°.
    ///
    /// The long face runs from `x = 0` to `x = bottom_mm` and the short one from
    /// `x = height` to `x = bottom − height`, so face 0 is the long (reflecting)
    /// face, faces 1 and 3 are the two 45° ends, and face 2 is the short face.
    /// A beam that enters one 45° end parallel to the long face is refracted
    /// toward it, totally internally reflected, and leaves the other 45° end
    /// parallel to where it came from — the section that inverts an image.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if either size is not positive and finite,
    /// or if the bottom is not longer than `2 × height`.
    pub fn dove(bottom_mm: f64, height_mm: f64) -> Result<Self> {
        let bottom = positive(bottom_mm, "dove bottom")?;
        let height = positive(height_mm, "dove height")?;
        if bottom <= 2.0 * height {
            return Err(Error::InvalidParameter(format!(
                "a dove prism needs a bottom ({bottom} mm) longer than twice its height \
                 ({height} mm), or its 45° ends meet before the short face has any length"
            )));
        }
        Self::new(vec![
            (0.0, 0.0),
            (bottom, 0.0),
            (bottom - height, height),
            (height, height),
        ])
    }

    /// The pentaprism section: the five-sided section that turns a beam through
    /// exactly 90° at constant deviation.
    ///
    /// The interior angles are `90°, 112.5°, 112.5°, 112.5°, 112.5°`: the one
    /// right angle is the corner where the **entrance** and the **exit** faces
    /// meet, so those two faces are perpendicular to each other, and the two
    /// faces at 45° to one another are the **reflecting** pair. The fifth face,
    /// between the two reflectors, is the **truncation** — the flat that cuts
    /// off the corner where the two reflector planes meet, and the reason the
    /// section has five sides instead of four. [`PentaprismFace`] names them.
    ///
    /// `face_mm` is the length of the entrance, exit and both reflecting faces;
    /// the truncation's length then follows from closure and is
    /// `√2·(1 + sin 22.5° − cos 22.5°)·face_mm = 0.648 848…·face_mm`. The
    /// vertices, with `s = sin 22.5°` and `c = cos 22.5°`, are
    ///
    /// ```text
    /// v0 = (0, 0)                 the right angle, entrance ∩ exit
    /// v1 = (L, 0)                 the far end of the entrance face
    /// v2 = (L(1 + s), L·c)        the far end of reflecting face A
    /// v3 = (L·c, L(1 + s))        the far end of reflecting face B
    /// v4 = (0, L)                 the far end of the exit face
    /// ```
    ///
    /// which are symmetric about `y = x` — the section's own axis of symmetry,
    /// the bisector of the right angle, along which the truncation's outward
    /// normal points. Reflecting face A runs `v1 → v2` (outward normal at
    /// −22.5° to the `x` axis) and reflecting face B runs `v3 → v4` (outward
    /// normal at 112.5°); the two reflector planes meet at 45°, so a beam inside
    /// the glass meets each of them at 22.5°.
    ///
    /// # Why the deviation is exactly constant
    ///
    /// Both reflector planes contain the extrusion axis, so they meet along a
    /// line parallel to `z`, and the composition of the two reflections is a
    /// rotation by `2 × 45° = 90°` about that line — for **every** input
    /// direction, not just for the design ray. Refraction at the two refracting
    /// faces then cancels exactly, and the reason is geometric: the exit face is
    /// the entrance face *carried by the same rotation*. Rotating the entrance
    /// plane by the reflectors' own rotation gives the exit plane, and rotating
    /// the beam that leaves the entrance face by it gives the beam that arrives
    /// at the exit face — at the same angle of incidence, with the two media
    /// exchanged. Refraction is reversible, so the exit refraction undoes exactly
    /// what the entrance refraction did, in the rotated frame, and the beam
    /// leaves along `R(90°)·k` for any `k` inside the acceptance cone. That is
    /// what "constant deviation" means here, and `tests/pentaprism.rs` measures
    /// it to `1e-12` in and out of the section plane.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the face is not positive and finite.
    pub fn pentaprism(face_mm: f64) -> Result<Self> {
        let face = positive(face_mm, "pentaprism face")?;
        let turn = core::f64::consts::FRAC_PI_8;
        let (s, c) = (turn.sin(), turn.cos());
        Self::new(vec![
            (0.0, 0.0),
            (face, 0.0),
            (face * (1.0 + s), face * c),
            (face * c, face * (1.0 + s)),
            (0.0, face),
        ])
    }

    /// The vertices, in order.
    #[must_use]
    pub fn vertices(&self) -> &[(f64, f64)] {
        &self.vertices
    }

    /// The number of side faces, one per edge.
    #[must_use]
    pub fn faces(&self) -> usize {
        self.vertices.len()
    }

    /// The area of the section in mm².
    #[must_use]
    pub fn area_mm2(&self) -> f64 {
        signed_area(&self.vertices)
    }

    /// The perimeter of the section in mm, which is the total width of the
    /// working faces across the extrusion.
    #[must_use]
    pub fn perimeter_mm(&self) -> f64 {
        self.edges().map(|edge| edge.length_mm).sum()
    }

    /// One edge of the section, closing from the last vertex to the first.
    pub(crate) fn edge(&self, index: usize) -> Edge {
        let count = self.vertices.len();
        let (x0, y0) = self.vertices[index];
        let (x1, y1) = self.vertices[(index + 1) % count];
        let (dx, dy) = (x1 - x0, y1 - y0);
        let length_mm = dx.hypot(dy);
        Edge {
            origin: Vec3::new(f64::midpoint(x0, x1), f64::midpoint(y0, y1), 0.0),
            // Local x runs along the edge and local y along the extrusion, so
            // the right-handed set gives `+z = x̂ × ŷ = (dy, −dx)`, the outward
            // normal of a counter-clockwise polygon.
            along: Vec3::new(dx / length_mm, dy / length_mm, 0.0),
            outward: Vec3::new(dy / length_mm, -dx / length_mm, 0.0),
            length_mm,
        }
    }

    /// Every edge, in vertex order.
    fn edges(&self) -> impl Iterator<Item = Edge> + '_ {
        (0..self.vertices.len()).map(|index| self.edge(index))
    }
}

/// One edge of a section, placed in the section's plane.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Edge {
    /// Midpoint of the edge at the extrusion's own mid-plane.
    pub(crate) origin: Vec3,
    /// Unit direction along the edge.
    pub(crate) along: Vec3,
    /// Unit outward normal, in the section's plane.
    pub(crate) outward: Vec3,
    /// Length of the edge in mm.
    pub(crate) length_mm: f64,
}

impl Edge {
    /// The frame of the face this edge spans: local x along the edge, local y
    /// along the extrusion, local z outward.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    fn frame(&self) -> Result<Frame> {
        let rotation = Rotation3::from_matrix_unchecked(Matrix3::from_columns(&[self.along, Vec3::z(), self.outward]));
        Ok(Frame::from_rotation(self.origin, &rotation)?)
    }
}

/// The signed area of a polygon in mm²: positive for a counter-clockwise
/// winding, negative for a clockwise one, zero for a degenerate outline.
fn signed_area(vertices: &[(f64, f64)]) -> f64 {
    let mut sum = 0.0;
    for (index, (x0, y0)) in vertices.iter().enumerate() {
        let (x1, y1) = vertices[(index + 1) % vertices.len()];
        sum += x0 * y1 - x1 * y0;
    }
    sum / 2.0
}

/// The interior angle of a polygon at vertex `index`, in radians, in `(0, π)`.
///
/// A section is convex, so the angle between the two edges that meet at the
/// vertex, measured inside, is `π` minus the turn they make: the turn is the
/// signed angle from the incoming edge to the outgoing one, which is positive
/// for a counter-clockwise outline.
fn interior_angle(vertices: &[(f64, f64)], index: usize) -> f64 {
    let count = vertices.len();
    let unit = |from: (f64, f64), to: (f64, f64)| {
        let length = (to.0 - from.0).hypot(to.1 - from.1);
        ((to.0 - from.0) / length, (to.1 - from.1) / length)
    };
    let (previous, here, next) = (
        vertices[(index + count - 1) % count],
        vertices[index],
        vertices[(index + 1) % count],
    );
    let incoming = unit(previous, here);
    let outgoing = unit(here, next);
    let cross = incoming.0 * outgoing.1 - incoming.1 * outgoing.0;
    let dot = incoming.0 * outgoing.0 + incoming.1 * outgoing.1;
    // `atan2` of the turn, then `π` minus it: the inside is on the left.
    core::f64::consts::PI - cross.atan2(dot)
}

/// The first pair of non-adjacent edges that cross, if any.
fn crossing_edges(vertices: &[(f64, f64)]) -> Option<(usize, usize)> {
    let count = vertices.len();
    for a in 0..count {
        for b in (a + 2)..count {
            // The first and the last edge share a vertex, which is adjacency.
            if a == 0 && b == count - 1 {
                continue;
            }
            let (a0, a1) = (vertices[a], vertices[(a + 1) % count]);
            let (b0, b1) = (vertices[b], vertices[(b + 1) % count]);
            if segments_cross(a0, a1, b0, b1) {
                return Some((a, b));
            }
        }
    }
    None
}

/// Whether two segments cross at a point interior to both.
fn segments_cross(a0: (f64, f64), a1: (f64, f64), b0: (f64, f64), b1: (f64, f64)) -> bool {
    let side = |p: (f64, f64), q: (f64, f64), r: (f64, f64)| (q.0 - p.0) * (r.1 - p.1) - (q.1 - p.1) * (r.0 - p.0);
    let d1 = side(b0, b1, a0);
    let d2 = side(b0, b1, a1);
    let d3 = side(a0, a1, b0);
    let d4 = side(a0, a1, b1);
    ((d1 > 0.0) != (d2 > 0.0)) && ((d3 > 0.0) != (d4 > 0.0))
}

/// An extruded prism: a closed solid of plane facets in a [`Scene`].
#[derive(Debug)]
pub struct Prism {
    /// The scene holding the prism's faces, ready to add a source and trace.
    pub scene: Scene,
    /// Surface ids of the side faces, in section vertex order.
    faces: Vec<usize>,
    /// Surface ids of the two ends: `−z` first, `+z` second.
    ends: [usize; 2],
    /// The section the prism was built from.
    section: PrismSection,
    /// Half the extrusion length in mm.
    half_length_mm: f64,
}

impl Prism {
    /// Surface ids of the side faces, in section vertex order.
    #[must_use]
    pub fn faces(&self) -> &[usize] {
        &self.faces
    }

    /// The surface id of one side face.
    #[must_use]
    pub fn face(&self, index: usize) -> Option<usize> {
        self.faces.get(index).copied()
    }

    /// Surface ids of the two ends: `−z` first, `+z` second.
    #[must_use]
    pub fn ends(&self) -> [usize; 2] {
        self.ends
    }

    /// The section the prism was built from.
    #[must_use]
    pub fn section(&self) -> &PrismSection {
        &self.section
    }

    /// Half the extrusion length in mm.
    #[must_use]
    pub fn half_length_mm(&self) -> f64 {
        self.half_length_mm
    }
}

/// Builds a [`Prism`] from a [`PrismSection`], a material and an ambient.
///
/// Lengths are millimetres. The section is placed in the scene's own x–y plane
/// and the extrusion runs along z, centred on the origin, so a section whose
/// coordinates already put the prism where it belongs needs no placement step —
/// [`PrismSection::new`] takes the vertices in scene coordinates.
#[derive(Debug, Clone)]
pub struct PrismBuilder {
    /// The glass of the solid.
    prism_material: Arc<dyn Material>,
    /// The medium outside it.
    ambient: Arc<dyn Material>,
    /// The 2-D section, in the scene's x–y.
    section: PrismSection,
    /// Extrusion length along z, mm.
    length_mm: f64,
    /// Behaviour per side face, indexed by section edge.
    faces: Vec<WallBehaviour>,
    /// Behaviour of both ends.
    ends: WallBehaviour,
    /// Name the surfaces are labelled with.
    name: String,
}

impl PrismBuilder {
    /// A prism of `section` in `ambient`, extruded 20 mm along z.
    ///
    /// The default extrusion suits a study aimed at a section a few tens of
    /// millimetres across; [`PrismBuilder::length_mm`] sets the one a beam
    /// actually needs.
    #[must_use]
    pub fn new(prism_material: Arc<dyn Material>, ambient: Arc<dyn Material>, section: PrismSection) -> Self {
        let faces = vec![WallBehaviour::Polished; section.faces()];
        Self {
            prism_material,
            ambient,
            section,
            length_mm: 20.0,
            faces,
            ends: WallBehaviour::Absorbing,
            name: "prism".to_string(),
        }
    }

    /// Sets the extrusion length along z, in mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if it is not positive and finite.
    pub fn length_mm(mut self, length_mm: f64) -> Result<Self> {
        self.length_mm = positive(length_mm, "prism length")?;
        Ok(self)
    }

    /// Sets the behaviour of one side face, indexed by section vertex.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the section has no such face.
    pub fn face(mut self, index: usize, behaviour: WallBehaviour) -> Result<Self> {
        let count = self.faces.len();
        let slot = self
            .faces
            .get_mut(index)
            .ok_or_else(|| Error::InvalidParameter(format!("face {index} of a {count}-face prism is out of range")))?;
        *slot = behaviour;
        Ok(self)
    }

    /// Sets the behaviour of both ends.
    #[must_use]
    pub fn ends(mut self, behaviour: WallBehaviour) -> Self {
        self.ends = behaviour;
        self
    }

    /// Names the surfaces `name.face.N` and `name.end.minus` / `name.end.plus`.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// One side face: a rectangle spanning the edge and the extrusion.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    fn face_surface(&self, index: usize) -> Result<SceneSurface> {
        let edge = self.section.edge(index);
        let behaviour = &self.faces[index];
        let frame = edge.frame()?;
        let surface = Surface::new(Arc::new(Conic::plane()), behaviour.interaction(frame.axis()))
            .with_frame(frame)
            .with_aperture(Aperture::rectangular(edge.length_mm / 2.0, self.length_mm / 2.0));
        Ok(
            SceneSurface::new(surface, self.prism_material.clone(), self.ambient.clone())
                .with_role(behaviour.role())
                .named(format!("{}.face.{index}.{}", self.name, behaviour.label())),
        )
    }

    /// One end of the extrusion: the section polygon, facing away from the
    /// glass.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    fn end_surface(&self, plus: bool) -> Result<SceneSurface> {
        let half_length = self.length_mm / 2.0;
        // The +z end's local axes are the scene's; the −z end turns about x, so
        // its local +z is the outward normal too and its local +y is flipped.
        let (origin, rotation, vertices) = if plus {
            (
                Vec3::new(0.0, 0.0, half_length),
                Rotation3::identity(),
                self.section.vertices().to_vec(),
            )
        } else {
            (
                Vec3::new(0.0, 0.0, -half_length),
                Rotation3::from_matrix_unchecked(Matrix3::from_columns(&[Vec3::x(), -Vec3::y(), -Vec3::z()])),
                self.section.vertices().iter().map(|(x, y)| (*x, -y)).collect(),
            )
        };
        let frame = Frame::from_rotation(origin, &rotation)?;
        let surface = Surface::new(Arc::new(Conic::plane()), self.ends.interaction(frame.axis()))
            .with_frame(frame)
            .with_aperture(Aperture::polygon(vertices));
        let end = if plus { "plus" } else { "minus" };
        Ok(
            SceneSurface::new(surface, self.prism_material.clone(), self.ambient.clone())
                .with_role(self.ends.role())
                .named(format!("{}.end.{end}.{}", self.name, self.ends.label())),
        )
    }

    /// Builds the prism's scene.
    ///
    /// # Errors
    /// Propagates frame construction errors.
    pub fn build(self) -> Result<Prism> {
        let mut scene = Scene::new();
        let mut faces = Vec::with_capacity(self.faces.len());
        for index in 0..self.faces.len() {
            faces.push(scene.push(self.face_surface(index)?));
        }
        let minus = scene.push(self.end_surface(false)?);
        let plus = scene.push(self.end_surface(true)?);
        Ok(Prism {
            scene,
            faces,
            ends: [minus, plus],
            section: self.section,
            half_length_mm: self.length_mm / 2.0,
        })
    }

    /// A pentaprism of `face_mm`, with its two reflecting faces already mirrored.
    ///
    /// A pentaprism's reflectors are met at 22.5° — far below the 41.8° critical
    /// angle of an n = 1.5 glass, and below N-BK7's 41.1° too — so a
    /// [`WallBehaviour::Polished`] reflector would send most of the beam
    /// straight out of the part. Real pentaprisms are silvered or dielectrically
    /// coated instead, and this constructor installs the ideal reflector
    /// ([`WallBehaviour::Mirror`]) as the modelling default: `R = 1` at every
    /// angle, so what the section is defined by is what the fixture measures.
    /// [`PrismBuilder::face`] replaces any of them, which is how a fixture
    /// measures the leakage of a polished one.
    ///
    /// The surfaces are named `pentaprism.face.N.*`, and [`PentaprismFace`] maps
    /// the roles onto `N`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the face is not positive and finite.
    pub fn pentaprism(prism_material: Arc<dyn Material>, ambient: Arc<dyn Material>, face_mm: f64) -> Result<Self> {
        let mut builder = Self::new(prism_material, ambient, PrismSection::pentaprism(face_mm)?);
        for role in [PentaprismFace::ReflectingA, PentaprismFace::ReflectingB] {
            builder = builder.face(role.index(), WallBehaviour::Mirror)?;
        }
        Ok(builder.named("pentaprism"))
    }
}

/// Which working face of a pentaprism a role names.
///
/// The index is the section edge the face spans, so it is also the index
/// [`PrismBuilder::face`] takes and the position of the face in
/// [`Prism::faces`]. The order around the section is entrance, reflecting A,
/// truncation, reflecting B, exit: the beam enters the **entrance** face, meets
/// reflecting **B** first and then reflecting **A**, and leaves through the
/// **exit** face, which is the entrance face carried by the 90° rotation the
/// pair of reflectors performs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PentaprismFace {
    /// The face the beam enters, perpendicular to it. Edge 0, `v0 → v1`.
    Entrance,
    /// The first reflector the beam meets, at 22.5°. Edge 1, `v1 → v2`.
    ReflectingA,
    /// The flat between the two reflectors, which no beam reaches. Edge 2,
    /// `v2 → v3`.
    Truncation,
    /// The second reflector the beam meets, at 22.5°. Edge 3, `v3 → v4`.
    ReflectingB,
    /// The face the beam leaves, perpendicular to it and perpendicular to the
    /// entrance face. Edge 4, `v4 → v0`.
    Exit,
}

impl PentaprismFace {
    /// Every role, in section edge order.
    pub const ALL: [Self; 5] = [
        Self::Entrance,
        Self::ReflectingA,
        Self::Truncation,
        Self::ReflectingB,
        Self::Exit,
    ];

    /// The section edge this role names, which is also the face index
    /// [`PrismBuilder::face`] and [`Prism::face`] take.
    #[must_use]
    pub const fn index(self) -> usize {
        match self {
            Self::Entrance => 0,
            Self::ReflectingA => 1,
            Self::Truncation => 2,
            Self::ReflectingB => 3,
            Self::Exit => 4,
        }
    }

    /// The word used in a report.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Entrance => "entrance",
            Self::ReflectingA => "reflecting_a",
            Self::Truncation => "truncation",
            Self::ReflectingB => "reflecting_b",
            Self::Exit => "exit",
        }
    }

    /// Whether the beam is mirrored by this face: the two reflectors, which a
    /// pentaprism must have mirrored because 22.5° is below the critical angle.
    #[must_use]
    pub const fn is_reflecting(self) -> bool {
        matches!(self, Self::ReflectingA | Self::ReflectingB)
    }
}

/// A built pentaprism, with its five working faces named.
///
/// The solid is a plain [`Prism`] — a pentaprism is an extruded section and
/// needs no new geometry — so everything a [`Prism`] can do (add a detector,
/// trace, read a face's id) it can do too, through [`Pentaprism::prism`]. What
/// this adds is the role map: [`PentaprismFace::Entrance`] is the surface a
/// fixture launches at, and the two reflectors are the surfaces a fixture reads
/// the incidence at.
#[derive(Debug)]
pub struct Pentaprism {
    /// The extruded solid.
    prism: Prism,
}

impl Pentaprism {
    /// A pentaprism of `face_mm` and `length_mm` in `ambient`, with its two
    /// reflecting faces mirrored.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a size is not positive and finite, or
    /// propagates a frame construction error.
    pub fn new(
        prism_material: Arc<dyn Material>,
        ambient: Arc<dyn Material>,
        face_mm: f64,
        length_mm: f64,
    ) -> Result<Self> {
        let prism = PrismBuilder::pentaprism(prism_material, ambient, face_mm)?
            .length_mm(length_mm)?
            .build()?;
        Ok(Self { prism })
    }

    /// Wraps an already-built prism, checking that its section is a pentaprism.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the section does not have the pentaprism's
    /// five angles: `90°, 112.5°, 112.5°, 112.5°, 112.5°` at `v0 … v4`.
    pub fn from_prism(prism: Prism) -> Result<Self> {
        let section = prism.section();
        let vertices = section.vertices();
        let expected = [90.0, 112.5, 112.5, 112.5, 112.5];
        if vertices.len() != expected.len() {
            return Err(Error::InvalidParameter(format!(
                "a pentaprism section has five vertices, this one has {}",
                vertices.len()
            )));
        }
        for (index, want_deg) in expected.into_iter().enumerate() {
            let got_deg = interior_angle(vertices, index).to_degrees();
            if (got_deg - want_deg).abs() > 1e-9 {
                return Err(Error::InvalidParameter(format!(
                    "a pentaprism's interior angle at v{index} is {want_deg}°, this section's is \
                     {got_deg}°"
                )));
            }
        }
        Ok(Self { prism })
    }

    /// The surface id of the face a role names.
    #[must_use]
    pub fn surface(&self, role: PentaprismFace) -> usize {
        // A pentaprism has five side faces, and `Prism::build` pushes one per
        // section edge in order, so the role's index is always in range.
        self.prism.faces()[role.index()]
    }

    /// Every role with the surface id it names, in section edge order.
    #[must_use]
    pub fn roles(&self) -> [(PentaprismFace, usize); 5] {
        PentaprismFace::ALL.map(|role| (role, self.surface(role)))
    }

    /// The extruded solid: its scene, its section, its ends.
    #[must_use]
    pub fn prism(&self) -> &Prism {
        &self.prism
    }

    /// The scene holding the prism's faces, ready to add a detector and trace.
    #[must_use]
    pub fn scene(&self) -> &Scene {
        &self.prism.scene
    }

    /// The scene, mutably, so a fixture can push a detector onto it.
    #[must_use]
    pub fn scene_mut(&mut self) -> &mut Scene {
        &mut self.prism.scene
    }

    /// The two ends of the extrusion: `−z` first, `+z` second.
    #[must_use]
    pub fn ends(&self) -> [usize; 2] {
        self.prism.ends()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::aperture::ApertureShape;
    use taffeta_core::material::Constant;

    use crate::scene::Rehit;

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn glass() -> Arc<dyn Material> {
        Arc::new(Constant::real("glass", 1.5))
    }

    fn prism(section: PrismSection, length_mm: f64) -> Result<Prism> {
        PrismBuilder::new(glass(), air(), section).length_mm(length_mm)?.build()
    }

    /// The global corners of a rectangle aperture on a surface's frame.
    fn corners(frame: &Frame, half_width_mm: f64, half_height_mm: f64) -> Vec<Vec3> {
        let mut out = Vec::with_capacity(4);
        for x in [-half_width_mm, half_width_mm] {
            for y in [-half_height_mm, half_height_mm] {
                out.push(frame.to_global_point(Vec3::new(x, y, 0.0)));
            }
        }
        out
    }

    fn assert_close(actual: f64, expected: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= 1e-9,
            "{what}: {actual} differs from {expected}"
        );
    }

    #[test]
    fn the_classical_sections_are_the_size_and_shape_they_promise() -> Result<()> {
        let equilateral = PrismSection::equilateral(40.0)?;
        assert_eq!(equilateral.faces(), 3);
        assert_close(equilateral.area_mm2(), 40.0 * 40.0 * 3.0_f64.sqrt() / 4.0, "area");
        assert_close(equilateral.perimeter_mm(), 120.0, "perimeter");

        let right = PrismSection::right_angle(30.0)?;
        assert_eq!(right.faces(), 3);
        assert_close(right.area_mm2(), 450.0, "area");
        assert_close(right.perimeter_mm(), 60.0 + 30.0 * 2.0_f64.sqrt(), "perimeter");

        let dove = PrismSection::dove(60.0, 10.0)?;
        assert_eq!(dove.faces(), 4);
        // Trapezoid: (60 + 40) / 2 × 10.
        assert_close(dove.area_mm2(), 500.0, "area");
        Ok(())
    }

    #[test]
    fn every_face_normal_points_out_of_the_section() -> Result<()> {
        for section in [
            PrismSection::equilateral(40.0)?,
            PrismSection::right_angle(30.0)?,
            PrismSection::dove(60.0, 10.0)?,
        ] {
            let (cx, cy) = section
                .vertices()
                .iter()
                .fold((0.0, 0.0), |(x, y), (vx, vy)| (x + vx, y + vy));
            let count = section.faces() as f64;
            let centre = Vec3::new(cx / count, cy / count, 0.0);
            for edge in section.edges() {
                assert!(
                    edge.outward.dot(&(edge.origin - centre)) > 0.0,
                    "the outward normal of a {}-face section points inward",
                    section.faces()
                );
            }
        }
        Ok(())
    }

    #[test]
    fn a_section_that_is_not_a_counter_clockwise_outline_is_rejected() {
        // Clockwise: the same triangle with the winding reversed.
        assert!(PrismSection::new(vec![(0.0, 0.0), (0.0, 30.0), (30.0, 0.0)]).is_err());
        // A repeated vertex, and a repeated first vertex closing the loop.
        assert!(PrismSection::new(vec![(0.0, 0.0), (30.0, 0.0), (30.0, 0.0)]).is_err());
        assert!(PrismSection::new(vec![(0.0, 0.0), (30.0, 0.0), (0.0, 30.0), (0.0, 0.0)]).is_err());
        // A bow tie: the address order is counter-clockwise either way, but the
        // edges cross, so no winding can describe one solid.
        assert!(PrismSection::new(vec![(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]).is_err());
        // Fewer than three vertices.
        assert!(PrismSection::new(vec![(0.0, 0.0), (10.0, 0.0)]).is_err());
        // A non-finite coordinate.
        assert!(PrismSection::new(vec![(0.0, 0.0), (f64::NAN, 0.0), (0.0, 10.0)]).is_err());
    }

    #[test]
    fn the_sizes_a_preset_needs_are_checked() {
        assert!(PrismSection::equilateral(0.0).is_err());
        assert!(PrismSection::right_angle(-1.0).is_err());
        // 45° ends that meet before the short face has any length.
        assert!(PrismSection::dove(20.0, 10.0).is_err());
        assert!(PrismSection::dove(21.0, 10.0).is_ok());
    }

    #[test]
    fn the_face_apertures_tile_the_solid() -> Result<()> {
        let section = PrismSection::dove(60.0, 10.0)?;
        let length = 20.0;
        let half_length = length / 2.0;
        let prism = prism(section.clone(), length)?;
        assert_eq!(prism.scene.len(), section.faces() + 2);

        // Every corner of the solid, from the section and the extrusion.
        let expected: Vec<Vec3> = section
            .vertices()
            .iter()
            .flat_map(|(x, y)| [Vec3::new(*x, *y, -half_length), Vec3::new(*x, *y, half_length)])
            .collect();
        let mut hits = vec![0usize; expected.len()];

        for index in 0..section.faces() {
            let id = prism.face(index).ok_or(Error::InvalidParameter("face".into()))?;
            let surface = prism.scene.surface(id).ok_or(Error::InvalidParameter("face".into()))?;
            let ApertureShape::Rectangular {
                half_width_mm,
                half_height_mm,
            } = surface
                .surface
                .aperture
                .as_ref()
                .ok_or(Error::InvalidParameter("aperture".into()))?
                .shape
            else {
                return Err(Error::InvalidParameter("a side face is not rectangular".into()));
            };
            assert_close(half_height_mm, half_length, "half extrusion");
            let edge = section.edge(index);
            assert_close(half_width_mm, edge.length_mm / 2.0, "half edge");
            // The face as built must be the solid's own edge at both ends.
            for corner in corners(&surface.surface.frame, half_width_mm, half_height_mm) {
                let matched = expected
                    .iter()
                    .position(|want| (corner - want).norm() <= 1e-9)
                    .ok_or_else(|| Error::InvalidParameter(format!("{corner} is not a corner of the solid")))?;
                hits[matched] += 1;
            }
        }
        // Every corner is shared by exactly two faces, which is what makes the
        // section watertight: no gap and no overlap.
        for (index, want) in expected.iter().enumerate() {
            assert_eq!(hits[index], 2, "corner {want} is on {} faces", hits[index]);
        }

        // The ends are the section itself, at the two ends of the extrusion.
        for (id, z) in [(prism.ends()[0], -half_length), (prism.ends()[1], half_length)] {
            let surface = prism.scene.surface(id).ok_or(Error::InvalidParameter("end".into()))?;
            let ApertureShape::Polygonal { vertices } = &surface
                .surface
                .aperture
                .as_ref()
                .ok_or(Error::InvalidParameter("aperture".into()))?
                .shape
            else {
                return Err(Error::InvalidParameter("an end is not the section polygon".into()));
            };
            assert_eq!(vertices.len(), section.vertices().len());
            for (vertex, (x, y)) in vertices.iter().zip(section.vertices()) {
                let global = surface
                    .surface
                    .frame
                    .to_global_point(Vec3::new(vertex.0, vertex.1, 0.0));
                assert!((global - Vec3::new(*x, *y, z)).norm() <= 1e-9, "end vertex {global}");
            }
        }
        Ok(())
    }

    #[test]
    fn the_prism_material_is_on_the_inside_of_every_face() -> Result<()> {
        let glass = glass();
        let air = air();
        let prism =
            PrismBuilder::new(Arc::clone(&glass), Arc::clone(&air), PrismSection::right_angle(30.0)?).build()?;
        for id in prism.faces().iter().chain(prism.ends().iter()) {
            let surface = prism
                .scene
                .surface(*id)
                .ok_or(Error::InvalidParameter("surface".into()))?;
            assert!(
                Arc::ptr_eq(&surface.front, &glass),
                "the glass is not on the front (inward) side of surface {id}"
            );
            assert!(
                Arc::ptr_eq(&surface.back, &air),
                "the ambient is not on the back (outward) side of surface {id}"
            );
            // A plane cannot be met twice by a straight ray, which is what lets
            // the scene search leave it out by id instead of by an epsilon.
            assert_eq!(surface.rehit, Rehit::Never);
        }
        Ok(())
    }
}
