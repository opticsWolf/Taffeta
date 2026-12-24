//! A system cut by a plane, as shapes in millimetres with a role each.
//!
//! A layout knows nothing of a file format. [`crate::svg`] and [`crate::dxf`]
//! write it, and a drawing sheet can add its dimensions to the same shapes.
//!
//! # What is exact
//!
//! - A sphere is cut in an arc of a circle. Through the vertex its radius is the
//!   prescription radius; a plane at the distance `h` from the vertex cuts a
//!   circle of radius `√(R² - h²)`, and a note says so.
//! - Any other conic, and a biconic along one of its meridians, is cut in a
//!   rational quadratic curve, which is exact.
//! - All other shapes are sampled. The lines stay within
//!   [`LayoutOptions::curve_tolerance_mm`] of the surface.
//!
//! # What is left out
//!
//! The layout is a true cut and never a projection. A surface that the plane
//! does not cut is not drawn, and neither is a curved surface whose axis is not
//! parallel to the plane, nor a ray that leaves the plane. [`Layout::notes`]
//! names each of them, and the writers print the notes.

use std::collections::BTreeMap;

use taffeta_core::aperture::ApertureShape;
use taffeta_core::geometry::Shape as Form;
use taffeta_core::{Aperture, Conic, Vec2, Vec3};

use crate::curve::{Curve, Ellipse, Section, sampled};
use crate::error::{Error, Result};
use crate::mesh::{UNBOUNDED_RADIUS_MM, aperture_of, on_surface};
use crate::model::Model;
use crate::rays::{RayColor, shown_color};
use crate::scene::{Element, Role, ViewSurface};

/// How far from the plane a ray may run, in mm, and still be drawn.
const RAY_OFF_PLANE_MM: f64 = 1e-6;
/// The most waveguide ray segments that are drawn, strongest first.
pub const MAX_WAVEGUIDE_SEGMENTS: usize = 4000;
/// From this many elements of one role on, they share a label.
const GROUPED: usize = 4;

/// A plane to cut a system with, and the directions of its drawing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane {
    origin: Vec3,
    across: Vec3,
    up: Vec3,
}

impl Plane {
    /// The plane through the axis with `z` to the right and `y` up: the
    /// meridional section.
    #[must_use]
    pub fn yz() -> Self {
        Self {
            origin: Vec3::zeros(),
            across: Vec3::z(),
            up: Vec3::y(),
        }
    }

    /// The plane through the axis with `z` to the right and `x` up.
    #[must_use]
    pub fn xz() -> Self {
        Self {
            up: Vec3::x(),
            ..Self::yz()
        }
    }

    /// A plane through `origin` (mm) with these directions to the right and up.
    ///
    /// # Errors
    /// [`Error::Invalid`] unless the numbers are finite and the directions are
    /// perpendicular to within 1e-9.
    pub fn new(origin: Vec3, across: Vec3, up: Vec3) -> Result<Self> {
        let (a, u) = (across.normalize(), up.normalize());
        if !origin.iter().chain(a.iter()).chain(u.iter()).all(|v| v.is_finite()) || a.dot(&u).abs() > 1e-9 {
            return Err(Error::Invalid(
                "a section plane needs a finite origin and two perpendicular directions".into(),
            ));
        }
        Ok(Self {
            origin,
            across: a,
            up: (u - a * a.dot(&u)).normalize(),
        })
    }

    fn normal(&self) -> Vec3 {
        self.across.cross(&self.up)
    }

    /// A point of the plane in drawing coordinates.
    #[must_use]
    pub fn project(&self, point: Vec3) -> Vec2 {
        let p = point - self.origin;
        Vec2::new(p.dot(&self.across), p.dot(&self.up))
    }

    /// The point in space of a point of the drawing.
    #[must_use]
    pub fn lift(&self, point: Vec2) -> Vec3 {
        self.origin + self.across * point.x + self.up * point.y
    }

    fn turn(&self, direction: Vec3) -> Vec2 {
        Vec2::new(direction.dot(&self.across), direction.dot(&self.up))
    }

    fn distance(&self, point: Vec3) -> f64 {
        (point - self.origin).dot(&self.normal())
    }
}

impl Default for Plane {
    fn default() -> Self {
        Self::yz()
    }
}

/// What a shape stands for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// The optical axis.
    Axis,
    /// The outline of a solid, or the curve of a single surface.
    Element(Role),
    /// A traced ray.
    Ray,
}

/// One curve of a path.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// The curve.
    pub curve: Curve,
    /// The surface it lies on, as an index into the traced system; `None` for
    /// an edge, an axis or a ray.
    pub surface: Option<usize>,
}

/// A path with its role.
#[derive(Debug, Clone, PartialEq)]
pub struct Shape {
    /// What it stands for.
    pub kind: Kind,
    /// Its name.
    pub name: String,
    /// The colour of a ray, gamma-encoded sRGB, dark enough for white paper.
    pub color: Option<[u8; 3]>,
    /// The first point.
    pub start: Vec2,
    /// The curves from there on.
    pub pieces: Vec<Piece>,
    /// Whether the path encloses an area: the cut through a solid.
    pub closed: bool,
}

impl Shape {
    /// Points on the path whose lines are within `tolerance_mm` of its arcs.
    #[must_use]
    pub fn flattened(&self, tolerance_mm: f64) -> Vec<Vec2> {
        let mut points = vec![self.start];
        let mut from = self.start;
        for piece in &self.pieces {
            points.extend(piece.curve.flattened(from, tolerance_mm));
            from = piece.curve.to(from);
        }
        points
    }
}

/// A name beside its element.
#[derive(Debug, Clone, PartialEq)]
pub struct Label {
    /// The text.
    pub text: String,
    /// The middle of its baseline.
    pub at: Vec2,
    /// The point of the element that a line leads to, when the label stands
    /// apart from it.
    pub leader: Option<Vec2>,
}

impl Label {
    /// Where the line to the element starts, for a text of this height.
    #[must_use]
    pub fn leader_start(&self, text_mm: f64) -> Vec2 {
        let below = self.leader.is_some_and(|to| to.y > self.at.y);
        self.at + Vec2::y() * if below { 1.1 } else { -0.3 } * text_mm
    }
}

/// A rectangle in drawing coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bounds {
    /// The lower left corner.
    pub min: Vec2,
    /// The upper right corner.
    pub max: Vec2,
}

impl Bounds {
    fn of(points: impl IntoIterator<Item = Vec2>) -> Option<Self> {
        let mut points = points.into_iter();
        let first = points.next()?;
        Some(points.fold(Self { min: first, max: first }, |b, p| Self {
            min: b.min.inf(&p),
            max: b.max.sup(&p),
        }))
    }

    fn with(self, other: Self) -> Self {
        Self {
            min: self.min.inf(&other.min),
            max: self.max.sup(&other.max),
        }
    }

    fn meets(&self, other: &Self) -> bool {
        self.min.x < other.max.x && other.min.x < self.max.x && self.min.y < other.max.y && other.min.y < self.max.y
    }

    /// Width and height.
    #[must_use]
    pub fn size(&self) -> Vec2 {
        self.max - self.min
    }
}

/// How to cut and what to show.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayoutOptions {
    /// The plane.
    pub plane: Plane,
    /// The largest distance in mm between a sampled curve and its surface.
    pub curve_tolerance_mm: f64,
    /// Whether elements get their names.
    pub labels: bool,
}

impl Default for LayoutOptions {
    fn default() -> Self {
        Self {
            plane: Plane::yz(),
            curve_tolerance_mm: 1e-3,
            labels: true,
        }
    }
}

/// A 2-D drawing of a system in millimetres, first axis to the right and second
/// axis up.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    /// The name of the system.
    pub name: String,
    /// The plane it was cut with.
    pub plane: Plane,
    /// The shapes, from the back to the front.
    pub shapes: Vec<Shape>,
    /// The names of the elements.
    pub labels: Vec<Label>,
    /// What the drawing does not show, or shows in a way that needs a word.
    pub notes: Vec<String>,
    /// The bounds of the shapes, without labels and notes.
    pub bounds: Bounds,
    /// The height of the label text in mm.
    pub text_mm: f64,
}

/// A curve in the drawing.
struct Cut {
    start: Vec2,
    pieces: Vec<Piece>,
}

impl Cut {
    fn end(&self) -> Vec2 {
        self.pieces.iter().fold(self.start, |from, piece| piece.curve.to(from))
    }

    fn reversed(&self) -> Self {
        let mut from = self.start;
        let mut pieces = Vec::with_capacity(self.pieces.len());
        for piece in &self.pieces {
            pieces.push(Piece {
                curve: piece.curve.reversed(from),
                surface: piece.surface,
            });
            from = piece.curve.to(from);
        }
        pieces.reverse();
        Self { start: from, pieces }
    }
}

/// Why a surface is not in the drawing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Note {
    NotCut,
    Parallel,
    Tilted,
    OffVertex,
    Unbounded,
    Open,
    Crossing,
}

impl Note {
    fn text(self) -> &'static str {
        match self {
            Self::NotCut => "Not cut by the section plane, not drawn",
            Self::Parallel => "Parallel to the section plane, not drawn",
            Self::Tilted => "Curved with an axis that leaves the section plane, not drawn",
            Self::OffVertex => "Cut beside the vertex, so the drawn radius is not the prescription radius",
            Self::Unbounded => "No aperture given, drawn 10 mm from the centre",
            Self::Open => "The two faces are cut into different numbers of pieces, drawn without edges",
            Self::Crossing => "The two faces cross before the edge",
        }
    }
}

impl Layout {
    /// Cuts a model with a plane.
    ///
    /// # Errors
    /// [`Error::Invalid`] when the tolerance is not positive or the plane cuts
    /// no element, and an error when a surface cannot be sampled.
    pub fn new(model: &Model, options: &LayoutOptions) -> Result<Self> {
        let plane = options.plane;
        let tolerance = options.curve_tolerance_mm;
        if !(tolerance.is_finite() && tolerance > 0.0) {
            return Err(Error::Invalid(format!(
                "the tolerance of a curve must be above 0 mm, got {tolerance}"
            )));
        }
        let mut notes = BTreeMap::<Note, Vec<String>>::new();
        let mut elements = Vec::new();
        for item in &model.items {
            let mut note = |kind: Note, name: &str| {
                let names = notes.entry(kind).or_default();
                if !names.iter().any(|n| n == name) {
                    names.push(name.to_owned());
                }
            };
            let shapes = element_shapes(&item.element, &plane, tolerance, &mut note)?;
            if !shapes.is_empty() {
                elements.push((item, shapes));
            }
        }
        let Some(bounds) = Bounds::of(
            elements
                .iter()
                .flat_map(|(_, shapes)| shapes.iter().flat_map(|s| s.flattened(0.01))),
        ) else {
            return Err(Error::Invalid(
                "the section plane cuts no element of the system; choose another plane".into(),
            ));
        };

        let mut lines: Vec<String> = notes.iter().map(|(note, names)| listed(note.text(), names)).collect();
        let mut shapes = axis(model, &plane, &mut lines, 0.03 * bounds.size().norm());
        shapes.extend(rays(model, &plane, &mut lines));
        let drawn = Bounds::of(shapes.iter().flat_map(|s| s.flattened(1.0))).map_or(bounds, |rays| rays.with(bounds));
        let text_mm = drawn.size().norm() / 45.0;
        let labels = if options.labels {
            let boxes = elements
                .iter()
                .filter(|(item, _)| !item.joint)
                .filter_map(|(item, shapes)| {
                    let area = Bounds::of(shapes.iter().flat_map(|s| s.flattened(0.01)))?;
                    Some((item.element.role, item.element.name.as_str(), area))
                });
            labels(boxes.collect(), text_mm)
        } else {
            Vec::new()
        };
        // Solids first, so that a surface on a solid stays visible.
        let (solids, faces): (Vec<_>, Vec<_>) = elements
            .into_iter()
            .flat_map(|(_, shapes)| shapes)
            .partition(|shape| shape.closed);
        shapes.splice(0..0, solids);
        shapes.extend(faces);
        Ok(Self {
            name: model.name.clone(),
            plane,
            shapes,
            labels,
            notes: lines,
            bounds: drawn,
            text_mm,
        })
    }

    /// Whether any curve is sampled, and the largest error of those in mm.
    #[must_use]
    pub fn sampled_error_mm(&self) -> Option<f64> {
        let errors = self
            .shapes
            .iter()
            .flat_map(|s| &s.pieces)
            .filter_map(|p| match p.curve {
                Curve::Sampled { error_mm, .. } => Some(error_mm),
                _ => None,
            });
        errors.reduce(f64::max)
    }
}

/// "text: a, b, c", cut short after a few names.
fn listed(text: &str, names: &[String]) -> String {
    const SHOWN: usize = 6;
    let mut line = format!("{text}: {}", names[..names.len().min(SHOWN)].join(", "));
    if names.len() > SHOWN {
        line.push_str(&format!(" and {} more", names.len() - SHOWN));
    }
    line.push('.');
    line
}

fn element_shapes(
    element: &Element,
    plane: &Plane,
    tolerance: f64,
    note: &mut impl FnMut(Note, &str),
) -> Result<Vec<Shape>> {
    let shape = |cut: Cut, closed: bool| Shape {
        kind: Kind::Element(element.role),
        name: element.name.clone(),
        color: None,
        start: cut.start,
        pieces: cut.pieces,
        closed,
    };
    let mut cut = |face: &ViewSurface| -> Result<Vec<Cut>> {
        if face.surface.aperture.is_none() && element.role != Role::Stop {
            note(Note::Unbounded, &element.name);
        }
        Ok(match cut_surface(face, plane, tolerance)? {
            Ok((cuts, off_vertex)) => {
                if off_vertex {
                    note(Note::OffVertex, &element.name);
                }
                cuts
            }
            Err(reason) => {
                note(reason, &element.name);
                Vec::new()
            }
        })
    };
    let (true, [front, back, ..]) = (element.is_solid(), element.surfaces.as_slice()) else {
        let mut shapes = Vec::new();
        for face in element.surfaces.iter().take(1) {
            shapes.extend(cut(face)?.into_iter().map(|c| shape(c, false)));
        }
        return Ok(shapes);
    };
    let (fronts, mut backs) = (cut(front)?, cut(back)?);
    if fronts.is_empty() && backs.is_empty() {
        return Ok(Vec::new());
    }
    if fronts.len() != backs.len() {
        note(Note::Open, &element.name);
        return Ok(fronts.into_iter().chain(backs).map(|c| shape(c, false)).collect());
    }
    // The second face may run the other way, when its frame is turned.
    let way = |cuts: &[Cut]| match cuts {
        [first, .., last] => last.end() - first.start,
        [only] => only.end() - only.start,
        [] => Vec2::zeros(),
    };
    if way(&fronts).dot(&way(&backs)) < 0.0 {
        backs = backs.iter().rev().map(Cut::reversed).collect();
    }
    let through = plane.turn(back.surface.frame.origin() - front.surface.frame.origin());
    let edge = |to: Vec2| Piece {
        curve: Curve::Line { to },
        surface: None,
    };
    let mut shapes = Vec::new();
    for (front, back) in fronts.into_iter().zip(backs) {
        let ends = [back.start - front.start, back.end() - front.end()];
        if ends.iter().any(|edge| edge.dot(&through) < 0.0) {
            note(Note::Crossing, &element.name);
        }
        let back = back.reversed();
        let start = front.start;
        let mut pieces = front.pieces;
        pieces.push(edge(back.start));
        pieces.extend(back.pieces);
        pieces.push(edge(start));
        shapes.push(shape(Cut { start, pieces }, true));
    }
    Ok(shapes)
}

type CutResult = core::result::Result<(Vec<Cut>, bool), Note>;

/// Cuts one surface. The flag says that the plane passes beside the vertex of a
/// sphere, so that the arc has another radius.
fn cut_surface(face: &ViewSurface, plane: &Plane, tolerance: f64) -> Result<CutResult> {
    let surface = &face.surface;
    let frame = &surface.frame;
    let normal = frame.to_local_direction(plane.normal());
    let distance = normal.dot(&frame.to_local_point(plane.origin));
    let in_face = Vec2::new(normal.x, normal.y);
    let form = surface.geometry.shape();
    let flat = matches!(&form, Some(Form::Conic(c)) if c.radius().is_infinite());
    if in_face.norm() < 1e-9 {
        return Ok(Err(if flat { Note::Parallel } else { Note::Tilted }));
    }
    if !flat && normal.z.abs() > 1e-9 {
        return Ok(Err(Note::Tilted));
    }
    // The cut lies over the line foot + s·along of the surface's own xy plane.
    let across = in_face.normalize();
    let offset = distance / in_face.norm();
    let offset = if offset.abs() < 1e-12 { 0.0 } else { offset };
    let foot = across * offset;
    let mut along = Vec2::new(-across.y, across.x);
    if plane.turn(frame.to_global_direction(along.push(0.0))).sum() < 0.0 {
        along = -along;
    }
    let aperture = aperture_of(surface);
    let intervals = intervals(&aperture, foot, along);
    if intervals.is_empty() {
        return Ok(Err(Note::NotCut));
    }
    let section = section(form.as_ref(), along, offset);
    let to_drawing = |p: Vec2| plane.project(frame.to_global_point((foot + along * p.x).push(p.y)));
    let turn = |d: Vec2| plane.turn(frame.to_global_direction((along * d.x).push(d.y)));
    // Whether the drawing shows the plane (s, z) of the surface mirrored.
    let mirrored = turn(Vec2::x()).perp(&turn(Vec2::y())) < 0.0;
    let mut cuts = Vec::new();
    for [s0, s1] in intervals {
        let (start, curves) = if let Some(section) = section {
            (Vec2::new(s0, section.z(s0)), section.curves(s0, s1))
        } else {
            let middle = (s0 + s1) * 0.5;
            let point = |s: f64| {
                on_surface(surface, foot + along * s)
                    .or_else(|_| on_surface(surface, foot + along * (middle + (s - middle) * (1.0 - 1e-15))))
                    .map(|p| Vec2::new(s, p.z))
            };
            let (start, curve) = sampled(point, s0, s1, tolerance)?;
            (start, vec![curve])
        };
        let pieces = curves.into_iter().map(|curve| Piece {
            curve: placed(curve, &to_drawing, &turn, mirrored),
            surface: Some(face.source_index),
        });
        cuts.push(Cut {
            start: to_drawing(start),
            pieces: pieces.collect(),
        });
    }
    let off_vertex = offset != 0.0
        && cuts
            .iter()
            .flat_map(|cut| &cut.pieces)
            .any(|piece| matches!(piece.curve, Curve::Arc { .. }));
    Ok(Ok((cuts, off_vertex)))
}

/// Moves a curve from the plane `(s, z)` of a surface to the drawing.
fn placed(curve: Curve, point: &impl Fn(Vec2) -> Vec2, turn: &impl Fn(Vec2) -> Vec2, mirrored: bool) -> Curve {
    match curve {
        Curve::Line { to } => Curve::Line { to: point(to) },
        Curve::Arc {
            center,
            radius,
            ccw,
            to,
        } => Curve::Arc {
            center: point(center),
            radius,
            ccw: ccw != mirrored,
            to: point(to),
        },
        Curve::Conic {
            control,
            weight,
            to,
            ellipse,
        } => Curve::Conic {
            control: point(control),
            weight,
            to: point(to),
            ellipse: ellipse.map(|e| Ellipse {
                direction: turn(e.direction),
                ccw: e.ccw != mirrored,
                ..e
            }),
        },
        Curve::Sampled { points, error_mm } => Curve::Sampled {
            points: points.into_iter().map(point).collect(),
            error_mm,
        },
    }
}

/// The exact section of a shape along a direction, where there is one.
fn section(form: Option<&Form>, along: Vec2, offset: f64) -> Option<Section> {
    let conic = |curvature: f64, conic_constant: f64| Conic {
        curvature,
        conic_constant,
    };
    let conic = match form? {
        Form::Conic(conic) if conic.radius().is_infinite() => Conic::plane(),
        Form::Conic(conic) => *conic,
        Form::Biconic(b) if offset == 0.0 && along.y.abs() < 1e-12 => conic(b.cx, b.kx),
        Form::Biconic(b) if offset == 0.0 && along.x.abs() < 1e-12 => conic(b.cy, b.ky),
        _ => return None,
    };
    Some(Section { conic, offset })
}

/// The parts of the line `foot + s·along` inside an aperture.
fn intervals(aperture: &Aperture, foot: Vec2, along: Vec2) -> Vec<[f64; 2]> {
    let center = Vec2::new(aperture.decenter_x_mm, aperture.decenter_y_mm);
    let start = foot - center;
    let mut at = Vec::new();
    let circle = |axes: Vec2, at: &mut Vec<f64>| {
        let (p, d) = (start.component_div(&axes), along.component_div(&axes));
        let (a, b, c) = (d.dot(&d), p.dot(&d), p.dot(&p) - 1.0);
        let root = b * b - a * c;
        if root > 0.0 {
            at.extend([(-b - root.sqrt()) / a, (-b + root.sqrt()) / a]);
        }
    };
    let polygon = |corners: &[Vec2], at: &mut Vec<f64>| {
        for (a, b) in corners.iter().zip(corners.iter().cycle().skip(1)) {
            let side = b - a;
            let slope = along.perp(&side);
            if slope.abs() < 1e-12 * side.norm() {
                continue;
            }
            let t = (a - start).perp(&along) / slope;
            if (-1e-12..=1.0 + 1e-12).contains(&t) {
                at.push((a - start).perp(&side) / slope);
            }
        }
    };
    match &aperture.shape {
        ApertureShape::Circular { radius_mm } => circle(Vec2::repeat(*radius_mm), &mut at),
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => circle(Vec2::new(*semi_axis_x_mm, *semi_axis_y_mm), &mut at),
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => {
            if *inner_radius_mm > 0.0 {
                circle(Vec2::repeat(*inner_radius_mm), &mut at);
            }
            circle(Vec2::repeat(*outer_radius_mm), &mut at);
        }
        ApertureShape::Rectangular {
            half_width_mm: w,
            half_height_mm: h,
        } => polygon(
            &[
                Vec2::new(-w, -h),
                Vec2::new(*w, -h),
                Vec2::new(*w, *h),
                Vec2::new(-w, *h),
            ],
            &mut at,
        ),
        ApertureShape::Polygonal { vertices } => {
            let corners: Vec<Vec2> = vertices.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
            polygon(&corners, &mut at);
        }
    }
    // What an obscuration lets through has no outer rim. It is drawn as far as
    // the mesh of the same surface goes.
    let extent = aperture.is_obscuration.then(|| {
        let own = Aperture::new(aperture.shape.clone()).max_radial_extent();
        (own * 1.2).max(UNBOUNDED_RADIUS_MM)
    });
    if let Some(radius) = extent {
        circle(Vec2::repeat(radius), &mut at);
    }
    at.sort_by(f64::total_cmp);
    let mut inside: Vec<[f64; 2]> = Vec::new();
    for pair in at.windows(2) {
        let [s0, s1] = [pair[0], pair[1]];
        let p = foot + along * ((s0 + s1) * 0.5);
        if s1 - s0 < 1e-9 || !aperture.contains(p.x, p.y) || extent.is_some_and(|r| (p - center).norm() > r) {
            continue;
        }
        match inside.last_mut() {
            Some(last) if last[1] == s0 => last[1] = s1,
            _ => inside.push([s0, s1]),
        }
    }
    inside
}

fn axis(model: &Model, plane: &Plane, notes: &mut Vec<String>, beyond: f64) -> Vec<Shape> {
    let mut shapes: Vec<Shape> = Vec::new();
    let last = model.axis.len().saturating_sub(1);
    let mut left_out = false;
    for (i, piece) in model.axis.iter().enumerate() {
        if piece.iter().any(|&p| plane.distance(p).abs() > RAY_OFF_PLANE_MM) {
            left_out = true;
            continue;
        }
        let [mut from, mut to] = piece.map(|p| plane.project(p));
        let step = (to - from).normalize() * beyond;
        if i == 0 {
            from -= step;
        }
        if i == last {
            to += step;
        }
        shapes.push(Shape {
            kind: Kind::Axis,
            name: "Optical axis".into(),
            color: None,
            start: from,
            pieces: vec![Piece {
                curve: Curve::Line { to },
                surface: None,
            }],
            closed: false,
        });
    }
    if left_out {
        notes.push("The optical axis leaves the section plane, not drawn there.".into());
    }
    shapes
}

fn rays(model: &Model, plane: &Plane, notes: &mut Vec<String>) -> Vec<Shape> {
    let rays = &model.rays;
    let mut shapes = Vec::new();
    let (mut skew, mut all) = (0_usize, 0_usize);
    let mut add = |points: &[Vec3], name: String, color: [f32; 3]| {
        all += 1;
        if points.iter().any(|&p| plane.distance(p).abs() > RAY_OFF_PLANE_MM) {
            skew += 1;
            return;
        }
        let mut points = points.iter().map(|&p| plane.project(p));
        let Some(start) = points.next() else { return };
        let pieces: Vec<Piece> = points
            .map(|to| Piece {
                curve: Curve::Line { to },
                surface: None,
            })
            .collect();
        if !pieces.is_empty() {
            shapes.push(Shape {
                kind: Kind::Ray,
                name,
                color: Some(on_paper(color)),
                start,
                pieces,
                closed: false,
            });
        }
    };
    if rays.waveguide {
        let shown = (vec![true; rays.fields.len()], vec![true; rays.wavelengths_nm.len()]);
        let segments = rays.segments(&shown.0, &shown.1, RayColor::Wavelength, 0.0, usize::MAX);
        // The weakest first, so that the strong ones stay on top.
        for segment in segments.iter().take(MAX_WAVEGUIDE_SEGMENTS).rev() {
            add(&segment.points, "Ray".into(), segment.color);
        }
        if segments.len() > MAX_WAVEGUIDE_SEGMENTS {
            notes.push(format!(
                "The {MAX_WAVEGUIDE_SEGMENTS} strongest of {} ray segments are shown.",
                segments.len()
            ));
        }
    } else {
        for group in &rays.groups {
            let nm = rays.wavelengths_nm[group.wavelength];
            let name = format!("Ray, field {}, {nm} nm", rays.fields[group.field]);
            for path in &group.paths {
                add(&path.points, name.clone(), shown_color(nm));
            }
        }
    }
    if skew > 0 {
        notes.push(format!(
            "{skew} of {all} rays leave the section plane and are not drawn."
        ));
    }
    shapes
}

/// Darkens a colour until it stands out on white paper.
fn on_paper(rgb: [f32; 3]) -> [u8; 3] {
    let light = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2];
    let scale = (0.5 / light.max(1e-6)).min(1.0);
    rgb.map(|v| (v * scale * 255.0).round().clamp(0.0, 255.0) as u8)
}

/// The width of a text in units of its height; an upper estimate for a common
/// sans-serif font.
#[must_use]
pub fn text_width(text: &str) -> f64 {
    text.chars().count() as f64 * 0.6
}

/// Places a name above or below each element, clear of the other names and
/// elements.
fn labels(elements: Vec<(Role, &str, Bounds)>, height: f64) -> Vec<Label> {
    let mut count = BTreeMap::<u8, usize>::new();
    for (role, ..) in &elements {
        *count.entry(*role as u8).or_default() += 1;
    }
    let mut wanted: Vec<(String, Bounds)> = Vec::new();
    let mut groups = BTreeMap::<u8, usize>::new();
    for (role, name, area) in &elements {
        let many = count[&(*role as u8)];
        let grouped = many >= GROUPED && !matches!(role, Role::Lens | Role::Plate);
        if grouped {
            if let Some(&index) = groups.get(&(*role as u8)) {
                let group: &mut (String, Bounds) = &mut wanted[index];
                group.1 = group.1.with(*area);
                continue;
            }
            groups.insert(*role as u8, wanted.len());
        }
        let text = match role {
            _ if grouped => {
                let name = crate::model::role_name(*role);
                format!("{}{} ×{many}", name[..1].to_uppercase(), &name[1..])
            }
            Role::Stop => "Stop".into(),
            Role::Image => "Image".into(),
            Role::Mirror if name.starts_with("Surface ") => "Mirror".into(),
            _ => (*name).to_owned(),
        };
        wanted.push((text, *area));
    }
    wanted.sort_by(|(_, a), (_, b)| (a.min.x + a.max.x).total_cmp(&(b.min.x + b.max.x)));
    let mut taken: Vec<Bounds> = Vec::new();
    let mut out = Vec::new();
    for (text, area) in wanted {
        let middle = (area.min.x + area.max.x) * 0.5;
        let half = 0.5 * text_width(&text) * height + 0.3 * height;
        let place = |base: f64| Bounds {
            min: Vec2::new(middle - half, base - 0.3 * height),
            max: Vec2::new(middle + half, base + height),
        };
        let free = |place: Bounds| {
            !taken.iter().any(|other| other.meets(&place))
                && !elements
                    .iter()
                    .any(|(_, _, other)| *other != area && other.meets(&place))
        };
        // The nearest free place: above, or below when that is nearer.
        let (over, under) = (area.max.y + 0.8 * height, area.min.y - 1.5 * height);
        let step = 0.35 * height;
        let mut found = (over, area.max.y);
        for i in 0..200 {
            let away = f64::from(i) * step;
            if free(place(over + away)) {
                found = (over + away, area.max.y);
                break;
            }
            if free(place(under - away)) {
                found = (under - away, area.min.y);
                break;
            }
        }
        let (base, end) = found;
        taken.push(place(base));
        let gap = if base > end { base - end } else { end - base - height };
        out.push(Label {
            text,
            at: Vec2::new(middle, base),
            leader: (gap > 1.5 * height).then_some(Vec2::new(middle, end)),
        });
    }
    out
}
