//! A closed convex solid of plane facets: vertices, face loops, and one
//! [`WallBehaviour`] per face.
//!
//! [`PolyhedronBuilder`] is the general form the extruded [`Prism`] is a special
//! case of. A prism's side faces are rectangles spanned by an edge of a 2-D
//! section and the extrusion, and its ends are the section polygon; a roof
//! prism's roof faces are neither, because a roof ridge lies *across* the
//! extrusion, so the solid is no longer an extrusion of one section. What both
//! have in common — and all a plane-facet solid needs — is a list of vertices
//! and, per face, the loop of vertex indices that bounds it.
//!
//! [`PolyhedronBuilder`] therefore asks for exactly that: **shared vertices,
//! named once**, and each face as a loop of indices into them. Two neighbouring
//! faces name the same indices for the edge they share, so the solid is
//! watertight by construction rather than by agreeing numerals, and a face's
//! polygon aperture is the projection of those same vertices into the face's own
//! frame.
//!
//! # Conventions, inherited unchanged from [`PrismBuilder`]
//!
//! - Lengths are millimetres and the solid lives in the scene's own global
//!   coordinates; there is no placement step.
//! - A face's local `+z` is its **outward** normal, so the solid's material is on
//!   its front (local −z) side and the ambient on its back. [`SceneSurface`] then
//!   reads the media off the geometry with no bookkeeping, exactly as it does for
//!   a prism's faces.
//! - A face loop is **counter-clockwise seen from outside**. The winding is
//!   checked, not trusted: a loop that runs the other way would build a plane
//!   whose outward normal points into the solid, and the media with it.
//! - The face's own frame is `x̂` along its first edge, `ŷ = ẑ × x̂`, `ẑ` the
//!   outward normal, with the origin at the loop's first vertex. The aperture is
//!   the loop's vertices in that frame.
//!
//! # Why a polyhedron and not half-spaces
//!
//! A convex solid is also an intersection of half-spaces, and that form makes
//! "is this point inside" trivial. It is the wrong form here: the tracer needs an
//! [`Aperture`] per face — a polygon with a point-in-polygon test — and it needs
//! the *same* vertex shared by the faces that meet at it, bit for bit, because
//! two apertures that disagree in the last digit leave a crack a ray can slip
//! through. Loops over a shared vertex list give both, and the half-space form
//! would have to be converted per face anyway.
//!
//! [`Prism`]: crate::Prism
//! [`PrismBuilder`]: crate::PrismBuilder

use std::sync::Arc;

use taffeta_core::geometry::Conic;
use taffeta_core::nalgebra::{Matrix3, Rotation3};
use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};

use crate::error::{Error, Result};
use crate::plate::WallBehaviour;
use crate::scene::{Scene, SceneSurface};

/// How far a face's vertices may stray from one plane, in mm.
///
/// A face loop comes from arithmetic on shared vertices, so its points are
/// coplanar to round-off and not exactly: this is the tolerance that separates
/// "round-off" from "the loop is not a plane". It is a length, and the faces of
/// these fixtures are tens of millimetres across, so it is far below any real
/// departure and far above `f64`'s.
/// A face's frame, its aperture polygon in that frame, and its outward normal.
type FaceFrame = (Frame, Vec<(f64, f64)>, Vec3);

const PLANAR_TOLERANCE_MM: f64 = 1e-9;

/// A closed convex solid of plane facets in a [`Scene`].
#[derive(Debug)]
pub struct Polyhedron {
    /// The scene holding the solid's faces, ready to add a source and trace.
    pub scene: Scene,
    /// Surface ids in face order, parallel to [`Polyhedron::face_loops`].
    faces: Vec<usize>,
    /// The solid's vertices, in the order the builder was given them, mm.
    vertices: Vec<Vec3>,
    /// The vertex loop of each face, in the same order as [`Self::faces`].
    face_loops: Vec<Vec<usize>>,
    /// The name each face was given, if any.
    labels: Vec<Option<String>>,
}

impl Polyhedron {
    /// Surface ids in face order.
    #[must_use]
    pub fn faces(&self) -> &[usize] {
        &self.faces
    }

    /// The surface id of one face.
    #[must_use]
    pub fn face(&self, index: usize) -> Option<usize> {
        self.faces.get(index).copied()
    }

    /// The solid's vertices, in the order the builder was given them, mm.
    #[must_use]
    pub fn vertices(&self) -> &[Vec3] {
        &self.vertices
    }

    /// The vertex loop of one face.
    #[must_use]
    pub fn face_loop(&self, index: usize) -> Option<&[usize]> {
        self.face_loops.get(index).map(Vec::as_slice)
    }

    /// The surface id of the face with this label.
    ///
    /// The label is the one [`PolyhedronBuilder::named_face`] gave, which is how
    /// a roofed prism exposes its roles — [`RoofedFace::label`] is the same word.
    ///
    /// [`RoofedFace::label`]: crate::RoofedFace::label
    #[must_use]
    pub fn surface_named(&self, label: &str) -> Option<usize> {
        let index = self.labels.iter().position(|name| name.as_deref() == Some(label))?;
        self.faces.get(index).copied()
    }

    /// The number of faces.
    #[must_use]
    pub fn len(&self) -> usize {
        self.faces.len()
    }

    /// Whether the solid has no faces at all.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.faces.is_empty()
    }

    /// The volume in mm³ by the divergence theorem, `⅓∮ x·n̂ dA`.
    ///
    /// Each face contributes `⅓ (c · n̂) A`, with `c` any point of the face,
    /// which is exact for a plane facet whose `n̂` and `A` come from its own
    /// vertices: this is the closed form a test compares the solid's *declared*
    /// volume against, computed from the geometry rather than from the shape it
    /// was meant to be.
    #[must_use]
    pub fn volume_mm3(&self) -> f64 {
        let mut total = 0.0;
        for (&surface_id, loop_indices) in self.faces.iter().zip(&self.face_loops) {
            let Some(surface) = self.scene.surface(surface_id) else {
                continue;
            };
            let normal = surface.surface.frame.axis();
            let polygon: Vec<Vec3> = loop_indices
                .iter()
                .filter_map(|&i| self.vertices.get(i).copied())
                .collect();
            if polygon.len() < 3 {
                continue;
            }
            let area = polygon_area(&polygon, &normal);
            let centroid = polygon.iter().fold(Vec3::zeros(), |sum, p| sum + p) / polygon.len() as f64;
            total += centroid.dot(&normal) * area / 3.0;
        }
        total
    }
}

/// The area of a planar polygon with unit normal `normal`, in mm².
fn polygon_area(polygon: &[Vec3], normal: &Vec3) -> f64 {
    let mut sum = Vec3::zeros();
    for (index, point) in polygon.iter().enumerate() {
        let next = polygon[(index + 1) % polygon.len()];
        sum += point.cross(&next);
    }
    sum.dot(normal).abs() / 2.0
}

/// One face of a solid given as the intersection of half-spaces:
/// `normal · x ≤ offset`, with the region on the inward side.
///
/// This is the form a roof prism is natural in: the extruded section's side
/// faces are its edges' half-spaces, the ends are `|z| ≤ h`, and replacing one
/// side face by two tilted ones is replacing one constraint by two — the
/// intersection stays convex, and the vertices and face loops follow from the
/// planes instead of being written out by hand.
#[derive(Debug, Clone)]
pub struct HalfSpace {
    /// Unit outward normal: the region is `normal · x ≤ offset`.
    pub normal: Vec3,
    /// Distance of the bounding plane from the origin along `normal`, mm.
    pub offset: f64,
    /// What the face does to light that reaches it.
    pub behaviour: WallBehaviour,
    /// The face's role, so a caller can find its surface by name.
    pub label: Option<String>,
}

impl HalfSpace {
    /// A face on the plane `normal · x = offset`, polished by default.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the normal is not a finite, non-zero
    /// vector, or the offset is not finite.
    pub fn new(normal: Vec3, offset: f64, behaviour: WallBehaviour) -> Result<Self> {
        let length = normal.norm();
        if !length.is_finite() || length <= f64::MIN_POSITIVE {
            return Err(Error::InvalidParameter(
                "a half-space needs a finite, non-zero normal".into(),
            ));
        }
        if !offset.is_finite() {
            return Err(Error::InvalidParameter("a half-space offset must be finite".into()));
        }
        Ok(Self {
            normal: normal / length,
            offset,
            behaviour,
            label: None,
        })
    }

    /// Names this face.
    #[must_use]
    pub fn named(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }
}

/// Builds a [`Polyhedron`] from shared vertices, face loops, a material and an
/// ambient.
///
/// ```text
/// let cube = PolyhedronBuilder::new(glass(), air())
///     .vertices(vec![... 8 corners ...])
///     .face([0, 1, 2, 3], WallBehaviour::Polished)?
///     ...
///     .build()?;
/// ```
#[derive(Debug, Clone)]
pub struct PolyhedronBuilder {
    /// The solid's material.
    material: Arc<dyn Material>,
    /// The medium outside it.
    ambient: Arc<dyn Material>,
    /// The shared vertex list.
    vertices: Vec<Vec3>,
    /// The faces: a vertex loop, a behaviour and an optional label, in build
    /// order.
    faces: Vec<FaceSpec>,
    /// Name the surfaces are labelled with.
    name: String,
}

/// One face of a polyhedron under construction.
#[derive(Debug, Clone)]
struct FaceSpec {
    /// Indices into the shared vertex list.
    loop_indices: Vec<usize>,
    /// What the face does to the light that reaches it.
    behaviour: WallBehaviour,
    /// The face's role, if it has one.
    label: Option<String>,
}

impl PolyhedronBuilder {
    /// A solid of `material` in `ambient`, with no vertices and no faces yet.
    #[must_use]
    pub fn new(material: Arc<dyn Material>, ambient: Arc<dyn Material>) -> Self {
        Self {
            material,
            ambient,
            vertices: Vec::new(),
            faces: Vec::new(),
            name: "solid".to_string(),
        }
    }

    /// The solid that is the intersection of `spaces`, each a face on the plane
    /// `normal · x = offset` with the solid on the inward side.
    ///
    /// The vertices are the triple-plane intersections that satisfy every other
    /// half-space, each computed once and shared by the faces that meet at it;
    /// each face's loop is then those of its vertices that lie on its own plane,
    /// sorted counter-clockwise about its outward normal. A face whose plane
    /// meets the solid in fewer than three vertices is not a face of the solid
    /// at all — a redundant constraint — and is refused rather than built as a
    /// sliver.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the spaces are fewer than four, if a face
    /// is not touched by the solid, or if the solid is degenerate (no interior
    /// point, or a face's loop is not a polygon).
    pub fn from_half_spaces(
        material: Arc<dyn Material>,
        ambient: Arc<dyn Material>,
        spaces: Vec<HalfSpace>,
    ) -> Result<Self> {
        if spaces.len() < 4 {
            return Err(Error::InvalidParameter(format!(
                "a closed solid needs at least four half-spaces, got {}",
                spaces.len()
            )));
        }
        let scale = spaces
            .iter()
            .map(|space| space.offset.abs())
            .fold(0.0_f64, f64::max)
            .max(1.0);
        // Round-off on a plane distance is a few ulps of the solid's own size;
        // a millimetre-scale solid of tens of millimetres is then pinned to
        // about a nanometre, far below any real departure and far above `f64`.
        let tolerance = 1e-9 * scale;
        let vertices = half_space_vertices(&spaces, tolerance);
        if vertices.len() < 4 {
            return Err(Error::InvalidParameter(format!(
                "the half-spaces enclose no solid: only {} vertices",
                vertices.len()
            )));
        }
        let mut builder = Self::new(material, ambient).vertices(vertices);
        for (index, space) in spaces.iter().enumerate() {
            let loop_indices = face_loop(&builder.vertices, space, tolerance).ok_or_else(|| {
                Error::InvalidParameter(format!(
                    "half-space {index} ({:?}) is not a face of the solid: its plane meets it in                      fewer than three vertices",
                    space.label
                ))
            })?;
            builder = builder.face(loop_indices, space.behaviour.clone())?;
            if let Some(label) = &space.label {
                builder = builder.named_face(label.clone())?;
            }
        }
        Ok(builder)
    }

    /// Replaces the shared vertex list.
    ///
    /// A solid's vertices are named once and shared: two faces that meet along an
    /// edge give that edge's two indices in common, which is what makes the
    /// solid watertight.
    #[must_use]
    pub fn vertices(mut self, vertices: Vec<Vec3>) -> Self {
        self.vertices = vertices;
        self
    }

    /// Appends one face: the loop of vertex indices that bounds it, seen
    /// counter-clockwise from outside.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the loop has fewer than three vertices, or
    /// names an index the vertex list does not have.
    pub fn face(mut self, loop_indices: impl IntoIterator<Item = usize>, behaviour: WallBehaviour) -> Result<Self> {
        let loop_indices: Vec<usize> = loop_indices.into_iter().collect();
        self.check_loop(&loop_indices)?;
        self.faces.push(FaceSpec {
            loop_indices,
            behaviour,
            label: None,
        });
        Ok(self)
    }

    /// Names the last face, so a caller can find its surface again by role.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if no face has been added yet.
    pub fn named_face(mut self, label: impl Into<String>) -> Result<Self> {
        let face = self
            .faces
            .last_mut()
            .ok_or_else(|| Error::InvalidParameter("no face has been added to name".into()))?;
        face.label = Some(label.into());
        Ok(self)
    }

    /// Names the surfaces `name.face.N.*`.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// Checks one loop against the vertex list.
    fn check_loop(&self, loop_indices: &[usize]) -> Result<()> {
        if loop_indices.len() < 3 {
            return Err(Error::InvalidParameter(format!(
                "a face needs at least three vertices, got {}",
                loop_indices.len()
            )));
        }
        for &index in loop_indices {
            if index >= self.vertices.len() {
                return Err(Error::InvalidParameter(format!(
                    "a face names vertex {index}, but the solid has {}",
                    self.vertices.len()
                )));
            }
        }
        let mut seen = loop_indices.to_vec();
        seen.sort_unstable();
        seen.dedup();
        if seen.len() != loop_indices.len() {
            return Err(Error::InvalidParameter(
                "a face loop repeats a vertex, so it is not a simple polygon".into(),
            ));
        }
        Ok(())
    }

    /// The face's frame and its aperture polygon in that frame.
    ///
    /// The frame's origin is the loop's first vertex, its `x̂` the first edge's
    /// direction, its `ẑ` the outward normal of the loop (its winding is
    /// counter-clockwise seen from outside, so `(p1 − p0) × (p2 − p0)` points
    /// out), and its `ŷ = ẑ × x̂`. The aperture is the loop projected into it.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the loop is degenerate (two edges
    /// collinear at the first vertex, or all vertices collinear), not planar to
    /// [`PLANAR_TOLERANCE_MM`], or wound clockwise seen from outside.
    fn face_frame(&self, loop_indices: &[usize]) -> Result<FaceFrame> {
        let points: Vec<Vec3> = loop_indices.iter().map(|&index| self.vertices[index]).collect();
        let outward = normal_of(&points).ok_or_else(|| {
            Error::InvalidParameter("a face's first three vertices are collinear, so it has no normal".into())
        })?;
        // The winding is counter-clockwise seen from outside, which is exactly
        // the statement that the normal the first edges give points away from
        // the solid: the solid's own centroid must be *behind* the face.
        let inward = (self.centroid() - points[0]).dot(&outward);
        if inward > -PLANAR_TOLERANCE_MM {
            return Err(Error::InvalidParameter(
                "a face loop is counter-clockwise seen from outside; this one runs the other way, so \
                 its normal points into the solid"
                    .into(),
            ));
        }
        let x_axis = {
            let along = points[1] - points[0];
            let length = along.norm();
            if length <= f64::MIN_POSITIVE {
                return Err(Error::InvalidParameter(
                    "a face's first two vertices coincide, so it has no direction".into(),
                ));
            }
            along / length
        };
        let y_axis = outward.cross(&x_axis);
        // Planarity: every vertex must lie in the plane through the first one.
        for point in &points {
            let height = (*point - points[0]).dot(&outward);
            if height.abs() > PLANAR_TOLERANCE_MM {
                return Err(Error::InvalidParameter(format!(
                    "a face is not planar: a vertex is {height} mm out of its plane"
                )));
            }
        }
        let rotation = Rotation3::from_matrix_unchecked(Matrix3::from_columns(&[x_axis, y_axis, outward]));
        let frame = Frame::from_rotation(points[0], &rotation)?;
        let aperture: Vec<(f64, f64)> = points
            .iter()
            .map(|point| {
                let local = frame.to_local_point(*point);
                (local.x, local.y)
            })
            .collect();
        Ok((frame, aperture, outward))
    }

    /// The mean of every vertex the faces name, which is inside a convex solid.
    fn centroid(&self) -> Vec3 {
        let mut sum = Vec3::zeros();
        let mut count = 0usize;
        for face in &self.faces {
            for &index in &face.loop_indices {
                if let Some(vertex) = self.vertices.get(index) {
                    sum += vertex;
                    count += 1;
                }
            }
        }
        if count == 0 { Vec3::zeros() } else { sum / count as f64 }
    }

    /// One face's surface, with the material inside and the ambient outside.
    ///
    /// # Errors
    /// Propagates frame construction errors and the checks of
    /// [`PolyhedronBuilder::face_frame`].
    fn face_surface(&self, index: usize) -> Result<SceneSurface> {
        let face = &self.faces[index];
        let (frame, aperture, _outward) = self.face_frame(&face.loop_indices)?;
        let surface = Surface::new(Arc::new(Conic::plane()), face.behaviour.interaction(frame.axis()))
            .with_frame(frame)
            .with_aperture(Aperture::polygon(aperture));
        let role = face.behaviour.role();
        let mut labelled = format!("{}.face.{index}.{}", self.name, face.behaviour.label());
        if let Some(label) = &face.label {
            labelled = format!("{labelled}.{label}");
        }
        Ok(SceneSurface::new(surface, self.material.clone(), self.ambient.clone())
            .with_role(role)
            .named(labelled))
    }

    /// Builds the solid's scene.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the solid has fewer than four faces, or a
    /// face's loop is not a plane polygon wound counter-clockwise seen from
    /// outside; propagates frame construction errors.
    pub fn build(self) -> Result<Polyhedron> {
        if self.faces.len() < 4 {
            return Err(Error::InvalidParameter(format!(
                "a closed solid needs at least four faces, got {}",
                self.faces.len()
            )));
        }
        let mut scene = Scene::new();
        let mut faces = Vec::with_capacity(self.faces.len());
        let mut labels = Vec::with_capacity(self.faces.len());
        for index in 0..self.faces.len() {
            faces.push(scene.push(self.face_surface(index)?));
            labels.push(self.faces[index].label.clone());
        }
        let face_loops = self.faces.into_iter().map(|face| face.loop_indices).collect();
        Ok(Polyhedron {
            scene,
            faces,
            vertices: self.vertices,
            face_loops,
            labels,
        })
    }
}

/// Every vertex of the solid the half-spaces enclose: each triple-plane
/// intersection that satisfies all of them, once.
///
/// Cramer's rule on `n_a · x = c_a`, `n_b · x = c_b`, `n_c · x = c_c`: three
/// planes that are not mutually parallel meet in exactly one point, and a point
/// of the solid's boundary is such an intersection for the three faces it lies
/// on. Points outside one of the other half-spaces are not on the boundary of
/// the intersection and are dropped, which is also what discards the
/// intersections of three planes that meet far outside the solid.
fn half_space_vertices(spaces: &[HalfSpace], tolerance: f64) -> Vec<Vec3> {
    let count = spaces.len();
    let mut points: Vec<Vec3> = Vec::new();
    for a in 0..count {
        for b in (a + 1)..count {
            for c in (b + 1)..count {
                let (na, nb, nc) = (spaces[a].normal, spaces[b].normal, spaces[c].normal);
                let (ca, cb, cc) = (spaces[a].offset, spaces[b].offset, spaces[c].offset);
                let determinant = na.dot(&nb.cross(&nc));
                if determinant.abs() <= 1e-12 {
                    continue;
                }
                let point = (nb.cross(&nc) * ca + nc.cross(&na) * cb + na.cross(&nb) * cc) / determinant;
                if !point.iter().all(|coordinate| coordinate.is_finite()) {
                    continue;
                }
                if !spaces
                    .iter()
                    .all(|space| space.normal.dot(&point) <= space.offset + tolerance)
                {
                    continue;
                }
                if points.iter().any(|seen| (seen - point).norm() <= tolerance) {
                    continue;
                }
                points.push(point);
            }
        }
    }
    points
}

/// The vertex loop of `space`'s face, counter-clockwise about its outward normal,
/// or `None` if its plane meets the solid in fewer than three vertices.
fn face_loop(vertices: &[Vec3], space: &HalfSpace, tolerance: f64) -> Option<Vec<usize>> {
    let on_plane: Vec<usize> = (0..vertices.len())
        .filter(|&index| (space.normal.dot(&vertices[index]) - space.offset).abs() <= tolerance)
        .collect();
    if on_plane.len() < 3 {
        return None;
    }
    let normal = space.normal;
    let centre = on_plane.iter().fold(Vec3::zeros(), |sum, &index| sum + vertices[index]) / on_plane.len() as f64;
    // Any unit vector in the plane, then the right-handed pair `(u, v, n)`, so
    // that increasing angle is counter-clockwise seen from outside.
    let seed = if normal.x.abs() < 0.9 { Vec3::x() } else { Vec3::y() };
    let u = {
        let projected = seed - normal * seed.dot(&normal);
        projected / projected.norm()
    };
    let v = normal.cross(&u);
    let mut sorted = on_plane;
    sorted.sort_by(|&left, &right| {
        let angle = |index: usize| {
            let offset = vertices[index] - centre;
            offset.dot(&v).atan2(offset.dot(&u))
        };
        angle(left)
            .partial_cmp(&angle(right))
            .unwrap_or(core::cmp::Ordering::Equal)
    });
    Some(sorted)
}

/// The unit outward normal a loop's winding implies, or `None` if its first
/// three vertices are collinear.
fn normal_of(points: &[Vec3]) -> Option<Vec3> {
    for index in 1..points.len() - 1 {
        let cross = (points[index] - points[0]).cross(&(points[index + 1] - points[0]));
        let norm = cross.norm();
        if norm > f64::MIN_POSITIVE && norm.is_finite() {
            return Some(cross / norm);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use taffeta_core::material::Constant;

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn glass() -> Arc<dyn Material> {
        Arc::new(Constant::real("glass", 1.5))
    }

    /// The eight corners of a cube of `side` mm centred on the origin.
    fn cube_vertices(side: f64) -> Vec<Vec3> {
        let h = side / 2.0;
        vec![
            Vec3::new(-h, -h, -h),
            Vec3::new(h, -h, -h),
            Vec3::new(h, h, -h),
            Vec3::new(-h, h, -h),
            Vec3::new(-h, -h, h),
            Vec3::new(h, -h, h),
            Vec3::new(h, h, h),
            Vec3::new(-h, h, h),
        ]
    }

    fn cube(side: f64, behaviour: WallBehaviour) -> Result<Polyhedron> {
        let mut builder = PolyhedronBuilder::new(glass(), air()).vertices(cube_vertices(side));
        // The four side walls of the −z half first, then the same four of the +z
        // half, then the two caps: a cube of six quads.
        for loop_indices in [
            [0usize, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ] {
            builder = builder.face(loop_indices, behaviour.clone())?;
        }
        builder.build()
    }

    #[test]
    fn a_cube_has_six_quads_a_surface_and_the_volume_it_promises() -> Result<()> {
        let side = 4.0;
        let solid = cube(side, WallBehaviour::Polished)?;
        assert_eq!(solid.len(), 6);
        assert_eq!(solid.scene.len(), 6);
        assert!(
            (solid.volume_mm3() - side.powi(3)).abs() < 1e-12,
            "{}",
            solid.volume_mm3()
        );
        Ok(())
    }

    #[test]
    fn a_clockwise_face_loop_is_rejected() {
        // The same cube with one face's loop reversed: its normal points into
        // the solid, which would invert that face's media.
        let mut builder = PolyhedronBuilder::new(glass(), air()).vertices(cube_vertices(4.0));
        for loop_indices in [
            [0usize, 1, 2, 3],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ] {
            match builder.face(loop_indices, WallBehaviour::Polished) {
                Ok(next) => builder = next,
                Err(error) => panic!("a loop is checked for winding at build, not at face: {error}"),
            }
        }
        assert!(builder.build().is_err(), "a face wound the other way must be refused");
    }

    #[test]
    fn a_face_that_is_not_planar_is_rejected() {
        // One corner of the top face lifted out of it: the loop then has five
        // vertices on the cap's plane and one 3 mm above it.
        let mut vertices = cube_vertices(4.0);
        vertices[7] = Vec3::new(-2.0, 2.0, 5.0);
        let mut builder = PolyhedronBuilder::new(glass(), air()).vertices(vertices);
        for loop_indices in [
            [0usize, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ] {
            match builder.face(loop_indices, WallBehaviour::Polished) {
                Ok(next) => builder = next,
                Err(error) => panic!("a loop is checked for planarity at build: {error}"),
            }
        }
        let error = match builder.build() {
            Ok(_) => panic!("a non-planar face must be refused"),
            Err(error) => error,
        };
        assert!(error.to_string().contains("planar"), "{error}");
    }

    #[test]
    fn a_loop_that_names_a_vertex_the_solid_does_not_have_is_rejected() {
        let builder = PolyhedronBuilder::new(glass(), air()).vertices(cube_vertices(4.0));
        assert!(builder.face([0, 1, 8], WallBehaviour::Polished).is_err());
        // Fewer than three vertices, and a repeated one.
        let builder = PolyhedronBuilder::new(glass(), air()).vertices(cube_vertices(4.0));
        assert!(builder.face([0, 1], WallBehaviour::Polished).is_err());
        let builder = PolyhedronBuilder::new(glass(), air()).vertices(cube_vertices(4.0));
        assert!(builder.face([0, 1, 1, 2], WallBehaviour::Polished).is_err());
    }
}
