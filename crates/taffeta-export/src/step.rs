//! STEP (ISO 10303-21, AP214): the lenses and plates as solids, the mirrors as
//! surfaces, in millimetres.
//!
//! Each element is a part of its own under one assembly, so a CAD program shows
//! its name and keeps the lenses of a doublet apart.
//!
//! # What is exact
//!
//! Planes and spheres, round rims on them, the edge cylinder of a lens, and the
//! cone between two rims of different size are written as such. A round face
//! that turns about its own axis, such as an asphere, is a profile swept about
//! that axis. Every other face is a cubic spline over a rectangle, cut at the
//! rim: a biconic, a toroid, XY and Zernike polynomials, and any face with an
//! aperture off its axis. A Powell roof is two of them that meet at the ridge.
//!
//! A spline is refined until it is within [`FIT_MM`] of its surface at every
//! point that is checked: between all samples, two in each direction. A face
//! that does not get there is left out, and [`Step::skipped`] says so. A sharp
//! axicon with its tip beside the centre of the aperture is one.
//!
//! # What is left out
//!
//! The stop, the image, a detector and a grating region are no material
//! surfaces. Cement and the filled gap between two parts are left out as in
//! STL. A mirror has no thickness in the prescription, so it gets none here.

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::fmt::{Display, Write as _};

use taffeta_core::aperture::ApertureShape;
use taffeta_core::geometry::Shape;
use taffeta_core::{Surface, Vec2, Vec3};

use crate::error::{Error, Result};
use crate::mesh::aperture_of;
use crate::model::{Item, Model, role_name};
use crate::scene::Role;
use crate::spline::{self, Curve, Patch};

/// The largest distance in mm between a spline and its surface or rim at the
/// checked points: one nanometre.
pub const FIT_MM: f64 = 1e-6;

/// The distance in mm below which the file declares two points to be one.
const ACCURACY_MM: f64 = 5e-6;

/// The most poles of a spline along one direction, and of a whole face.
const MOST_ALONG: usize = 1025;
const MOST_POLES: usize = 150_000;

/// Rims closer than this in mm touch.
const TOUCH_MM: f64 = 1e-6;

/// Two directions or places that differ by less than this are the same.
const SAME: f64 = 1e-9;

/// A STEP file and what it holds.
#[derive(Debug, Clone)]
pub struct Step {
    /// The file. It is plain ASCII.
    pub text: String,
    /// The solids and surfaces in it, in order.
    pub parts: Vec<String>,
    /// What was left out, with the reason.
    pub skipped: Vec<(String, String)>,
}

/// Why an element is not in the file, in words.
type Refusal = String;

impl Step {
    /// Writes the solids and mirrors of a model. The meshes do not matter.
    ///
    /// With `only`, just the elements of that name are written.
    ///
    /// # Errors
    /// [`Error::Invalid`] when there is nothing to write, or when the faces of a
    /// solid cross.
    pub fn new(model: &Model, only: Option<&str>) -> Result<Self> {
        let mut file = File::default();
        let mut parts = Vec::new();
        let mut skipped = Vec::new();
        for item in &model.items {
            let name = &item.element.name;
            if only.is_some_and(|only| only != name) {
                continue;
            }
            if let Some(reason) = left_out(item) {
                skipped.push((name.clone(), reason));
                continue;
            }
            if item.element.faces_cross() {
                return Err(Error::Invalid(format!(
                    "{name} cannot be written as STEP: its two faces cross"
                )));
            }
            // An element that fails half way leaves nothing behind.
            let mut trial = file.clone();
            match body(&mut trial, item) {
                Ok(body) => {
                    file = trial;
                    parts.push((name.clone(), body));
                }
                Err(reason) => skipped.push((name.clone(), reason)),
            }
        }
        if parts.is_empty() {
            let why: String = skipped
                .iter()
                .map(|(name, reason)| format!("; {name}: {reason}"))
                .collect();
            return Err(Error::Invalid(format!(
                "there is no solid and no mirror to write as STEP{why}"
            )));
        }
        structure(&mut file, &model.name, &parts);
        Ok(Self {
            text: file.finish(&model.name),
            parts: parts.into_iter().map(|(name, _)| name).collect(),
            skipped,
        })
    }
}

fn left_out(item: &Item) -> Option<Refusal> {
    if item.joint {
        return Some("the filled gap between two parts".into());
    }
    if item.cement {
        return Some("a layer of cement between two lenses".into());
    }
    let role = item.element.role;
    match role {
        Role::Lens | Role::Plate | Role::Mirror | Role::Facet | Role::Prism | Role::Interface => None,
        Role::Stop | Role::Image | Role::Detector | Role::InCoupler | Role::Fold | Role::OutCoupler => {
            Some(format!("{}: no surface of a part", role_name(role)))
        }
    }
}

// ------------------------------------------------------------------ the file

/// The instance number of an entity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Id(usize);

impl Display for Id {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "#{}", self.0)
    }
}

/// A list of entities or numbers in brackets.
fn list<T: Display>(items: impl IntoIterator<Item = T>) -> String {
    let items: Vec<String> = items.into_iter().map(|item| item.to_string()).collect();
    format!("({})", items.join(","))
}

/// A number as STEP writes it: always with a point.
fn real(value: f64) -> String {
    // Adding zero turns -0 into 0.
    let text = format!("{:?}", value + 0.0);
    match text.split_once('e') {
        Some((digits, power)) if digits.contains('.') => format!("{digits}E{power}"),
        Some((digits, power)) => format!("{digits}.E{power}"),
        None => text,
    }
}

/// A text as STEP writes it, with everything outside ASCII as UTF-16.
fn string(text: &str) -> String {
    let mut out = String::from("'");
    for c in text.chars() {
        match c {
            '\'' => out.push_str("''"),
            '\\' => out.push_str("\\\\"),
            ' '..='~' => out.push(c),
            _ => {
                out.push_str("\\X2\\");
                for unit in c.encode_utf16(&mut [0; 2]) {
                    let _ = write!(out, "{unit:04X}");
                }
                out.push_str("\\X0\\");
            }
        }
    }
    out.push('\'');
    out
}

fn flag(value: bool) -> &'static str {
    if value { ".T." } else { ".F." }
}

#[derive(Debug, Clone, Default)]
struct File {
    data: String,
    count: usize,
}

impl File {
    fn add(&mut self, entity: impl Display) -> Id {
        self.count += 1;
        let _ = writeln!(self.data, "#{}={entity};", self.count);
        Id(self.count)
    }

    fn point(&mut self, p: Vec3) -> Id {
        self.add(format!("CARTESIAN_POINT('',{})", list([p.x, p.y, p.z].map(real))))
    }

    fn direction(&mut self, d: Vec3) -> Id {
        self.add(format!("DIRECTION('',{})", list([d.x, d.y, d.z].map(real))))
    }

    fn placement(&mut self, origin: Vec3, axis: Vec3, reference: Vec3) -> Id {
        let ids = [self.point(origin), self.direction(axis), self.direction(reference)];
        self.add(format!("AXIS2_PLACEMENT_3D('',{},{},{})", ids[0], ids[1], ids[2]))
    }

    fn vertex(&mut self, p: Vec3) -> Vertex {
        let point = self.point(p);
        Vertex {
            id: self.add(format!("VERTEX_POINT('',{point})")),
            at: p,
        }
    }

    fn edge(&mut self, from: Vertex, to: Vertex, curve: Id) -> Id {
        self.add(format!("EDGE_CURVE('',{},{},{curve},.T.)", from.id, to.id))
    }

    fn line(&mut self, from: Vertex, to: Vertex) -> Id {
        let start = self.point(from.at);
        let direction = self.direction((to.at - from.at).normalize());
        let vector = self.add(format!("VECTOR('',{direction},1.0)"));
        let line = self.add(format!("LINE('',{start},{vector})"));
        self.edge(from, to, line)
    }

    fn circle(&mut self, center: Vec3, axis: Vec3, reference: Vec3, radius: f64) -> Id {
        let place = self.placement(center, axis, reference);
        self.add(format!("CIRCLE('',{place},{})", real(radius)))
    }

    /// A spline curve, with its ends on the given points.
    fn spline(&mut self, curve: &Curve<3>, ends: [Vec3; 2], closed: bool) -> Id {
        let last = curve.poles.len() - 1;
        let poles: Vec<Id> = (0..=last)
            .map(|j| {
                self.point(match j {
                    0 => ends[0],
                    _ if j == last => ends[1],
                    _ => Vec3::from(curve.poles[j]),
                })
            })
            .collect();
        let (times, values) = knot_lists(last + 1, length(curve));
        self.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,{},.UNSPECIFIED.,{},.F.,{times},{values},.UNSPECIFIED.)",
            list(poles),
            flag(closed)
        ))
    }

    fn finish(self, name: &str) -> String {
        // The time is fixed, so that the same system gives the same file.
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Taffeta optical system, millimetres'),'2;1');\n\
             FILE_NAME({},'1970-01-01T00:00:00',(''),(''),'taffeta-export {}','Taffeta','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n{}ENDSEC;\n\
             END-ISO-10303-21;\n",
            string(name),
            env!("CARGO_PKG_VERSION"),
            self.data
        )
    }
}

/// About the length of a curve in mm.
fn length(curve: &Curve<3>) -> f64 {
    let steps = curve.poles.windows(2);
    steps.map(|p| (Vec3::from(p[1]) - Vec3::from(p[0])).norm()).sum()
}

/// How often each knot counts, and the knots from 0 to `length`. A parameter
/// about as long as the curve keeps the tolerances of CAD programs in scale.
fn knot_lists(poles: usize, length: f64) -> (String, String) {
    let mut knots = spline::knots(poles);
    knots.dedup();
    let last = knots.len() - 1;
    let times = (0..=last).map(|j| if j == 0 || j == last { 4 } else { 1 });
    (list(times), list(knots.into_iter().map(|knot| real(knot * length))))
}

#[derive(Debug, Clone, Copy)]
struct Vertex {
    id: Id,
    at: Vec3,
}

// ------------------------------------------------------------- the structure

/// One product for each body, below one product for the system.
fn structure(file: &mut File, name: &str, parts: &[(String, Body)]) {
    let mm = file.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let rad = file.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let sr = file.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
    let accuracy = file.add(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),{mm},'distance_accuracy_value','')",
        real(ACCURACY_MM)
    ));
    let context = file.add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({accuracy}))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT(({mm},{rad},{sr}))REPRESENTATION_CONTEXT('',''))"
    ));
    let application = file.add("APPLICATION_CONTEXT('automotive design')");
    file.add(format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2010,{application})"
    ));
    let mechanical = file.add(format!("PRODUCT_CONTEXT('',{application},'mechanical')"));
    let design = file.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',{application},'design')"
    ));
    let origin = file.placement(Vec3::zeros(), Vec3::z(), Vec3::x());
    let product = |file: &mut File, name: &str, representation: Id| -> Id {
        let label = string(name);
        let product = file.add(format!("PRODUCT({label},{label},'',({mechanical}))"));
        file.add(format!("PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,({product}))"));
        let formation = file.add(format!("PRODUCT_DEFINITION_FORMATION('','',{product})"));
        let definition = file.add(format!("PRODUCT_DEFINITION('design','',{formation},{design})"));
        let shape = file.add(format!("PRODUCT_DEFINITION_SHAPE('','',{definition})"));
        file.add(format!("SHAPE_DEFINITION_REPRESENTATION({shape},{representation})"));
        definition
    };
    let whole = file.add(format!("SHAPE_REPRESENTATION({},({origin}),{context})", string(name)));
    let system = product(file, name, whole);
    let mut used = BTreeMap::<&str, usize>::new();
    for (index, (part, body)) in parts.iter().enumerate() {
        let count = used.entry(part).or_default();
        *count += 1;
        // Some programs merge products of one name.
        let label = if *count == 1 {
            part.clone()
        } else {
            format!("{part} ({count})")
        };
        let (kind, id) = match *body {
            Body::Solid(id) => ("ADVANCED_BREP_SHAPE_REPRESENTATION", id),
            Body::Surface(id) => ("MANIFOLD_SURFACE_SHAPE_REPRESENTATION", id),
        };
        let shape = file.add(format!("{kind}({},({origin},{id}),{context})", string(&label)));
        let definition = product(file, &label, shape);
        let use_of = file.add(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{}',{},'',{system},{definition},$)",
            index + 1,
            string(&label)
        ));
        let placed = file.add(format!("PRODUCT_DEFINITION_SHAPE('','',{use_of})"));
        // Every body is in the coordinates of the system already.
        let still = file.add(format!("ITEM_DEFINED_TRANSFORMATION('','',{origin},{origin})"));
        let relation = file.add(format!(
            "(REPRESENTATION_RELATIONSHIP('','',{shape},{whole})\
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION({still})SHAPE_REPRESENTATION_RELATIONSHIP())"
        ));
        file.add(format!("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION({relation},{placed})"));
    }
}

// ------------------------------------------------------------------ the rims

/// A piece of a rim over the plane of its surface, for `t` from 0 to 1.
#[derive(Debug, Clone, Copy)]
enum Piece {
    /// Part of an ellipse about `center`, or all of it.
    Round {
        center: Vec2,
        axes: Vec2,
        start: f64,
        sweep: f64,
    },
    Straight {
        from: Vec2,
        to: Vec2,
    },
}

impl Piece {
    fn at(&self, t: f64) -> Vec2 {
        match *self {
            Self::Round {
                center,
                axes,
                start,
                sweep,
            } => {
                let (sin, cos) = (start + sweep * t).sin_cos();
                // Round-off stays on the clear side of the rim.
                center + axes.component_mul(&Vec2::new(cos, sin)) * (1.0 - 4.0 * f64::EPSILON)
            }
            Self::Straight { from, to } => from * (1.0 - t) + to * t,
        }
    }

    /// The centre and the radius, if this is a circle or part of one.
    fn circle(&self) -> Option<(Vec2, f64)> {
        match *self {
            Self::Round { center, axes, .. } if axes.x == axes.y => Some((center, axes.x)),
            _ => None,
        }
    }

    fn is_closed(&self) -> bool {
        matches!(self, Self::Round { sweep, .. } if sweep.abs() == TAU)
    }

    /// The part between two parameters. A closed piece may run past its end.
    fn part(&self, from: f64, to: f64) -> Self {
        match *self {
            Self::Round {
                center,
                axes,
                start,
                sweep,
            } => Self::Round {
                center,
                axes,
                start: start + sweep * from,
                sweep: sweep * (to - from),
            },
            Self::Straight { .. } => Self::Straight {
                from: self.at(from),
                to: self.at(to),
            },
        }
    }

    /// Where it crosses the line `y = 0`, its end not counted.
    fn crossings(&self) -> Vec<f64> {
        const STEPS: u32 = 64;
        let y = |t: f64| self.at(t).y;
        let mut found = Vec::new();
        for k in 0..STEPS {
            let (mut low, mut high) = (f64::from(k) / f64::from(STEPS), f64::from(k + 1) / f64::from(STEPS));
            if y(low).abs() < ON_RIDGE {
                found.push(low);
            } else if y(high).abs() >= ON_RIDGE && (y(low) > 0.0) != (y(high) > 0.0) {
                for _ in 0..60 {
                    let middle = 0.5 * (low + high);
                    if (y(middle) > 0.0) == (y(low) > 0.0) {
                        low = middle;
                    } else {
                        high = middle;
                    }
                }
                found.push(0.5 * (low + high));
            }
        }
        found
    }
}

/// The distance in mm from the ridge of a roof below which a point is on it.
const ON_RIDGE: f64 = 1e-11;

/// Cuts matching pieces of rims where those of one side cross a ridge.
fn cut_at_ridge(sides: &mut [Vec<Piece>], side: usize) {
    if let [only] = sides[side].as_slice()
        && only.is_closed()
        && let Some(&first) = only.crossings().first()
    {
        // Begin at the ridge, and not somewhere between.
        for pieces in sides.iter_mut() {
            pieces[0] = pieces[0].part(first, 1.0 + first);
        }
    }
    let cuts: Vec<Vec<f64>> = sides[side].iter().map(Piece::crossings).collect();
    for pieces in sides.iter_mut() {
        let mut out = Vec::new();
        for (piece, cuts) in pieces.iter().zip(&cuts) {
            let mut from = 0.0;
            for &to in cuts.iter().filter(|&&t| t > 1e-9 && t < 1.0 - 1e-9) {
                out.push(piece.part(from, to));
                from = to;
            }
            out.push(if from == 0.0 { *piece } else { piece.part(from, 1.0) });
        }
        *pieces = out;
    }
}

/// Whether the ridge of a roof runs through a rim.
fn has_ridge(surface: &Surface, rim: &Rim) -> core::result::Result<bool, Refusal> {
    match surface.geometry.shape() {
        Some(Shape::AcylindricalRoof(roof)) if roof.slope != 0.0 => {}
        _ => return Ok(false),
    }
    let crossings: usize = rim.pieces().iter().map(|piece| piece.crossings().len()).sum();
    match crossings {
        // A single touch leaves all of the face on one side.
        0 | 1 => Ok(false),
        2 => Ok(true),
        _ => Err("the ridge crosses its rim more than twice".into()),
    }
}

/// A closed rim.
#[derive(Debug, Clone)]
enum Rim {
    Round {
        center: Vec2,
        axes: Vec2,
    },
    /// Corners in counter-clockwise order.
    Corners(Vec<Vec2>),
}

impl Rim {
    /// The rim counter-clockwise in its own frame.
    fn pieces(&self) -> Vec<Piece> {
        match self {
            Self::Round { center, axes } => vec![Piece::Round {
                center: *center,
                axes: *axes,
                start: 0.0,
                sweep: TAU,
            }],
            Self::Corners(corners) => straight(corners),
        }
    }
}

/// The outer rim of an aperture, and the hole in it.
fn rims(surface: &Surface) -> core::result::Result<(Rim, Option<Rim>), Refusal> {
    let aperture = aperture_of(surface);
    if aperture.is_obscuration {
        return Err("its aperture is an obscuration and has no outer edge".into());
    }
    let center = Vec2::new(aperture.decenter_x_mm, aperture.decenter_y_mm);
    let round = |x: f64, y: f64| Rim::Round {
        center,
        axes: Vec2::new(x, y),
    };
    Ok(match &aperture.shape {
        ApertureShape::Circular { radius_mm } => (round(*radius_mm, *radius_mm), None),
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => (round(*semi_axis_x_mm, *semi_axis_y_mm), None),
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => (
            round(*outer_radius_mm, *outer_radius_mm),
            (*inner_radius_mm > 0.0).then(|| round(*inner_radius_mm, *inner_radius_mm)),
        ),
        ApertureShape::Rectangular {
            half_width_mm: x,
            half_height_mm: y,
        } => {
            let corners = [(-x, -y), (*x, -y), (*x, *y), (-x, *y)];
            (
                Rim::Corners(corners.map(|(x, y)| center + Vec2::new(x, y)).to_vec()),
                None,
            )
        }
        ApertureShape::Polygonal { vertices } => {
            let mut corners: Vec<Vec2> = vertices.iter().map(|&(x, y)| center + Vec2::new(x, y)).collect();
            corners.dedup();
            if corners.len() > 1 && corners.first() == corners.last() {
                corners.pop();
            }
            if corners.len() < 3 {
                return Err("its polygon has fewer than three corners".into());
            }
            let area: f64 = (0..corners.len())
                .map(|i| corners[i].perp(&corners[(i + 1) % corners.len()]))
                .sum();
            if area < 0.0 {
                corners.reverse();
            }
            (Rim::Corners(corners), None)
        }
    })
}

/// The angle parameter of an ellipse nearest to a point.
fn angle(center: Vec2, axes: Vec2, point: Vec2) -> f64 {
    let d = (point - center).component_div(&axes);
    d.y.atan2(d.x)
}

/// The corners from `first` on, forwards or backwards.
fn from_corner(corners: &[Vec2], first: usize, sense: f64) -> Vec<Vec2> {
    let n = corners.len();
    (0..n)
        .map(|i| corners[if sense > 0.0 { first + i } else { first + n - i } % n])
        .collect()
}

fn straight(corners: &[Vec2]) -> Vec<Piece> {
    (0..corners.len())
        .map(|i| Piece::Straight {
            from: corners[i],
            to: corners[(i + 1) % corners.len()],
        })
        .collect()
}

/// A round rim cut at the angles of some corners, which follow each other in the
/// direction of `sense`.
fn cut(center: Vec2, axes: Vec2, corners: &[Vec2], sense: f64) -> core::result::Result<Vec<Piece>, Refusal> {
    let angles: Vec<f64> = corners.iter().map(|&corner| angle(center, axes, corner)).collect();
    let pieces: Vec<Piece> = (0..angles.len())
        .map(|i| {
            let step = (sense * (angles[(i + 1) % angles.len()] - angles[i])).rem_euclid(TAU);
            Piece::Round {
                center,
                axes,
                start: angles[i],
                sweep: sense * step,
            }
        })
        .collect();
    let total: f64 = pieces
        .iter()
        .map(|piece| match piece {
            Piece::Round { sweep, .. } => sweep.abs(),
            Piece::Straight { .. } => 0.0,
        })
        .sum();
    if (total - TAU).abs() > 1e-6 {
        return Err("the rims of its two faces do not fit each other".into());
    }
    Ok(pieces)
}

/// Pieces of the rims of two faces that belong together, both counter-clockwise
/// about the way from the front to the back.
fn matched(
    [front, back]: [&Surface; 2],
    [a, b]: [&Rim; 2],
    senses: [f64; 2],
) -> core::result::Result<[Vec<Piece>; 2], Refusal> {
    let over = |from: &Surface, to: &Surface, point: Vec2| -> Vec2 {
        let z = from.geometry.sag(point.x, point.y).unwrap_or(0.0);
        to.frame.to_local_point(from.frame.to_global_point(point.push(z))).xy()
    };
    let full = |center: Vec2, axes: Vec2, start: f64, sense: f64| {
        vec![Piece::Round {
            center,
            axes,
            start,
            sweep: sense * TAU,
        }]
    };
    match (a, b) {
        (
            Rim::Round { center, axes },
            Rim::Round {
                center: other,
                axes: others,
            },
        ) => {
            let start = center + Vec2::new(axes.x * (1.0 - 1e-12), 0.0);
            Ok([
                full(*center, *axes, 0.0, senses[0]),
                full(
                    *other,
                    *others,
                    angle(*other, *others, over(front, back, start)),
                    senses[1],
                ),
            ])
        }
        (Rim::Corners(corners), Rim::Round { center, axes }) => {
            let first = from_corner(corners, 0, senses[0]);
            let seen: Vec<Vec2> = first.iter().map(|&corner| over(front, back, corner)).collect();
            Ok([straight(&first), cut(*center, *axes, &seen, senses[1])?])
        }
        (Rim::Round { center, axes }, Rim::Corners(corners)) => {
            let second = from_corner(corners, 0, senses[1]);
            let seen: Vec<Vec2> = second.iter().map(|&corner| over(back, front, corner)).collect();
            Ok([cut(*center, *axes, &seen, senses[0])?, straight(&second)])
        }
        (Rim::Corners(corners), Rim::Corners(others)) => {
            if corners.len() != others.len() {
                return Err("the rims of its two faces have different numbers of corners".into());
            }
            let first = from_corner(corners, 0, senses[0]);
            // The turn that brings all corners closest to each other.
            let seen: Vec<Vec2> = first.iter().map(|&corner| over(front, back, corner)).collect();
            let second = (0..others.len())
                .map(|start| from_corner(others, start, senses[1]))
                .min_by(|p, q| {
                    let far = |list: &[Vec2]| -> f64 { list.iter().zip(&seen).map(|(c, s)| (c - s).norm()).sum() };
                    far(p).total_cmp(&far(q))
                })
                .unwrap_or_default();
            Ok([straight(&first), straight(&second)])
        }
    }
}

// ----------------------------------------------------------------- the faces

/// The surface that carries a face.
#[derive(Debug, Clone)]
enum Carrier {
    Plane,
    /// A sphere about the axis, with its radius and sign.
    Sphere(f64),
    /// A profile `(r, z)` swept about the axis.
    Turned(Curve<2>),
    Patch(Patch),
    /// The sides `y > 0` and `y < 0` of a roof.
    Roof(Box<[Patch; 2]>),
}

/// The distance from `(x, y, z)` to a surface, to first order.
fn off(surface: &Surface, x: f64, y: f64, z: f64) -> f64 {
    let Some(sag) = surface.geometry.sag(x, y) else {
        return f64::NAN;
    };
    let slope = surface.geometry.sag_gradient(x, y).map_or(0.0, |(zx, zy)| zx.hypot(zy));
    (z - sag).abs() / slope.hypot(1.0)
}

fn carrier(surface: &Surface, outer: &Rim, hole: Option<&Rim>, turned: bool) -> core::result::Result<Carrier, Refusal> {
    let shape = surface.geometry.shape();
    if let Some(Shape::Conic(conic)) = &shape
        && conic.radius().is_infinite()
    {
        return Ok(Carrier::Plane);
    }
    let round = match outer {
        Rim::Round { center, axes } if *center == Vec2::zeros() && axes.x == axes.y => Some(axes.x),
        _ => None,
    };
    if let Some(radius) = round
        && turned
    {
        if let Some(Shape::Conic(conic)) = &shape
            && conic.conic_constant == 0.0
        {
            return Ok(Carrier::Sphere(conic.radius()));
        }
        if surface.geometry.is_rotationally_symmetric() {
            let inner = match hole {
                Some(Rim::Round { axes, .. }) => axes.x,
                _ => 0.0,
            };
            return profile(surface, inner, radius).map(Carrier::Turned);
        }
    }
    if has_ridge(surface, outer)? {
        if hole.is_some() {
            return Err("it has a ridge and a hole".into());
        }
        let sides = [patch(surface, outer, 1.0)?, patch(surface, outer, -1.0)?];
        return Ok(Carrier::Roof(Box::new(sides)));
    }
    patch(surface, outer, 0.0).map(Carrier::Patch)
}

fn no_fit() -> Refusal {
    format!("a smooth surface within {FIT_MM:e} mm of its shape was not found")
}

/// The profile of a turned face from the radius `inner` to `outer`.
fn profile(surface: &Surface, inner: f64, outer: f64) -> core::result::Result<Curve<2>, Refusal> {
    // The samples get denser towards the rim, where a face may be steep.
    let at = |t: f64| {
        let r = inner + (outer - inner) * (FRAC_PI_2 * t).sin() * (1.0 - 4.0 * f64::EPSILON);
        surface.geometry.sag(r, 0.0).filter(|z| z.is_finite()).map(|z| [r, z])
    };
    let mut poles = spline::FEWEST;
    while poles <= MOST_ALONG {
        let Some(curve) = Curve::through(poles, at) else {
            return Err("its shape ends inside its aperture".into());
        };
        let fits = spline::between(poles).enumerate().all(|(k, t)| {
            let [r, z] = curve.at(t);
            // Another direction each time, so that a face that is not round fails.
            let (sin, cos) = (2.4 * k as f64).sin_cos();
            let r = r.min(outer * (1.0 - 1e-15));
            off(surface, r * cos, r * sin, z) <= FIT_MM
        });
        if fits {
            return Ok(curve);
        }
        poles = spline::finer(poles);
    }
    Err(no_fit())
}

/// A height field over the rectangle around the rim. With `side`, it covers only
/// the part where `y` has that sign.
fn patch(surface: &Surface, outer: &Rim, side: f64) -> core::result::Result<Patch, Refusal> {
    let aperture = aperture_of(surface);
    let sag = |x: f64, y: f64| surface.geometry.sag(x, y).filter(|z| z.is_finite());
    let (mut low, mut high) = match outer {
        // A little room keeps the rim off the border of the surface.
        Rim::Round { center, axes } => (center - axes * 1.01, center + axes * 1.01),
        Rim::Corners(corners) => corners
            .iter()
            .fold((corners[0], corners[0]), |(low, high), c| (low.inf(c), high.sup(c))),
    };
    if side > 0.0 {
        low.y = 0.0;
    } else if side < 0.0 {
        high.y = 0.0;
    }
    let error = |x: f64, y: f64, z: f64| {
        if aperture.contains(x, y) {
            off(surface, x, y, z)
        } else {
            0.0
        }
    };
    let corners = [low.into(), high.into()];
    if let Some(patch) = fit(corners, sag, error) {
        return Ok(patch);
    }
    // The shape may end, or turn steep, outside its aperture. Continue it from
    // the rim with its slope and its curvature.
    if let Rim::Round { center, axes } = *outer {
        let continued = |x: f64, y: f64| {
            let out = Vec2::new(x, y) - center;
            let share = out.component_div(&axes).norm();
            if share <= 1.0 - 1e-12 {
                return sag(x, y);
            }
            let rim = out / share * (1.0 - 1e-12);
            let reach = rim.norm();
            let along = rim / reach;
            let slope = |back: f64| {
                let p = center + along * (reach - back);
                surface
                    .geometry
                    .sag_gradient(p.x, p.y)
                    .map(|(zx, zy)| zx * along.x + zy * along.y)
            };
            let step = 1e-4 * reach;
            let (first, second, third) = (slope(0.0)?, slope(step)?, slope(2.0 * step)?);
            let bend = (3.0 * first - 4.0 * second + third) / (2.0 * step);
            let beyond = out.norm() - reach;
            let edge = center + rim;
            Some(sag(edge.x, edge.y)? + first * beyond + 0.5 * bend * beyond * beyond)
        };
        if let Some(patch) = fit(corners, continued, error) {
            return Ok(patch);
        }
    }
    Err(no_fit())
}

/// The coarsest patch whose `error` stays within [`FIT_MM`].
fn fit(
    [from, to]: [[f64; 2]; 2],
    height: impl Fn(f64, f64) -> Option<f64>,
    error: impl Fn(f64, f64, f64) -> f64,
) -> Option<Patch> {
    // The count along each axis comes from single lines across the face.
    let mut poles = [spline::FEWEST; 2];
    for (axis, count) in poles.iter_mut().enumerate() {
        let place = |axis: usize, share: f64| from[axis] * (1.0 - share) + to[axis] * share;
        for line in 0..9 {
            let across = place(1 - axis, (f64::from(line) + 0.5) / 9.0);
            let point = |t: f64| {
                let along = place(axis, t);
                if axis == 0 { (along, across) } else { (across, along) }
            };
            loop {
                let curve = Curve::through(*count, |t| {
                    let (x, y) = point(t);
                    height(x, y).map(|z| [z])
                })?;
                let fits = spline::between(*count).all(|t| {
                    let (x, y) = point(t);
                    error(x, y, curve.at(t)[0]) <= 0.5 * FIT_MM
                });
                if fits {
                    break;
                }
                *count = spline::finer(*count);
                if *count > MOST_ALONG {
                    return None;
                }
            }
        }
    }
    while poles[0] * poles[1] <= MOST_POLES {
        let patch = Patch::through(from, to, poles, &height)?;
        if patch.largest(&error) <= FIT_MM {
            return Some(patch);
        }
        poles = poles.map(spline::finer);
    }
    None
}

/// One face of a body and the way it looks.
struct Cap<'a> {
    surface: &'a Surface,
    carrier: Carrier,
    /// Whether the axis of its frame points along the way of the rims.
    sense: f64,
}

impl Cap<'_> {
    fn point(&self, p: Vec2) -> core::result::Result<Vec3, Refusal> {
        let z = self.surface.geometry.sag(p.x, p.y).filter(|z| z.is_finite());
        z.map(|z| self.surface.frame.to_global_point(p.push(z)))
            .ok_or_else(|| "its shape ends inside its aperture".into())
    }

    /// The way of the rims, along which they run counter-clockwise.
    fn axis(&self) -> Vec3 {
        self.surface.frame.axis() * self.sense
    }

    /// The rim as an exact circle: its centre and radius.
    fn circle(&self, piece: &Piece) -> Option<(Vec3, f64)> {
        let (center, radius) = piece.circle()?;
        if matches!(self.carrier, Carrier::Patch(_) | Carrier::Roof(_)) {
            return None;
        }
        let rim = piece.at(0.0);
        let z = self.surface.geometry.sag(rim.x, rim.y)?;
        Some((self.surface.frame.to_global_point(center.push(z)), radius))
    }

    fn is_line(&self, piece: &Piece) -> bool {
        matches!(self.carrier, Carrier::Plane) && matches!(piece, Piece::Straight { .. })
    }

    /// The spline over a piece of the rim, with a given count of poles.
    fn spline(&self, piece: &Piece, poles: usize) -> core::result::Result<(Curve<3>, bool), Refusal> {
        let at = |t: f64| self.point(piece.at(t)).ok().map(<[f64; 3]>::from);
        let curve = Curve::through(poles, at).ok_or("its shape ends inside its aperture")?;
        let fits = spline::between(poles)
            .all(|t| at(t).is_some_and(|p| (Vec3::from(p) - Vec3::from(curve.at(t))).norm() <= 0.5 * FIT_MM));
        Ok((curve, fits))
    }
}

/// Splines of one count of poles over pieces that belong together.
fn splines(pairs: &[(&Cap<'_>, &Piece)]) -> core::result::Result<Vec<Curve<3>>, Refusal> {
    let mut poles = spline::FEWEST;
    while poles <= MOST_ALONG {
        let made: Vec<(Curve<3>, bool)> = pairs
            .iter()
            .map(|(cap, piece)| cap.spline(piece, poles))
            .collect::<core::result::Result<_, _>>()?;
        if made.iter().all(|(_, fits)| *fits) {
            return Ok(made.into_iter().map(|(curve, _)| curve).collect());
        }
        poles = spline::finer(poles);
    }
    Err(no_fit())
}

/// The edges around one rim, in its own direction.
#[derive(Debug, Clone)]
struct Ring {
    /// Each edge starts at the vertex of the same index.
    vertices: Vec<Vertex>,
    edges: Vec<Id>,
}

/// An edge in a loop, and whether it runs forwards.
type Oriented = (Id, bool);

fn reversed(steps: &[Oriented]) -> Vec<Oriented> {
    steps.iter().rev().map(|&(edge, forwards)| (edge, !forwards)).collect()
}

fn face(file: &mut File, surface: Id, same_sense: bool, loops: &[Vec<Oriented>]) -> Id {
    let bounds: Vec<Id> = loops
        .iter()
        .enumerate()
        .map(|(k, steps)| {
            let edges: Vec<Id> = steps
                .iter()
                .map(|&(edge, forwards)| file.add(format!("ORIENTED_EDGE('',*,*,{edge},{})", flag(forwards))))
                .collect();
            let around = file.add(format!("EDGE_LOOP('',{})", list(edges)));
            let kind = if k == 0 { "FACE_OUTER_BOUND" } else { "FACE_BOUND" };
            file.add(format!("{kind}('',{around},.T.)"))
        })
        .collect();
    file.add(format!(
        "ADVANCED_FACE('',{},{surface},{})",
        list(bounds),
        flag(same_sense)
    ))
}

/// Writes a rim edge as a circle or a line where it is one, else as a spline.
fn rim_edge(
    file: &mut File,
    cap: &Cap<'_>,
    piece: &Piece,
    [from, to]: [Vertex; 2],
    spline: Option<&Curve<3>>,
) -> core::result::Result<Id, Refusal> {
    if let Some(curve) = spline {
        let id = file.spline(curve, [from.at, to.at], from.id == to.id);
        return Ok(file.edge(from, to, id));
    }
    if let Some((center, radius)) = cap.circle(piece) {
        let id = file.circle(center, cap.axis(), (from.at - center) / radius, radius);
        return Ok(file.edge(from, to, id));
    }
    if cap.is_line(piece) {
        return Ok(file.line(from, to));
    }
    let made = splines(&[(cap, piece)])?;
    rim_edge(file, cap, piece, [from, to], made.first())
}

/// Writes the two faces of a roof, or else the one face of a cap.
fn cap_faces(
    file: &mut File,
    cap: &Cap<'_>,
    along: bool,
    pieces: &[Piece],
    outer: &Ring,
    hole: Option<&Ring>,
) -> core::result::Result<Vec<Id>, Refusal> {
    let Carrier::Roof(sides) = &cap.carrier else {
        return Ok(vec![cap_face(file, cap, along, &pieces[0], outer, hole)?]);
    };
    let ends: Vec<usize> = (0..pieces.len())
        .filter(|&i| pieces[i].at(0.0).y.abs() < 10.0 * ON_RIDGE)
        .collect();
    let [first, second] = ends[..] else {
        return Err("its ridge does not cross its rim twice".into());
    };
    let ridge = Piece::Straight {
        from: pieces[first].at(0.0),
        to: pieces[second].at(0.0),
    };
    let ridge = rim_edge(file, cap, &ridge, [outer.vertices[first], outer.vertices[second]], None)?;
    let mut faces = Vec::new();
    for (from, to, forwards) in [(first, second, false), (second, first + pieces.len(), true)] {
        // Around the rim on one side, and back along the ridge.
        let around = (from..to).map(|i| (outer.edges[i % pieces.len()], true));
        let mut steps: Vec<Oriented> = around.chain([(ridge, forwards)]).collect();
        if !along {
            steps = reversed(&steps);
        }
        let middle = pieces[from % pieces.len()].at(0.5);
        let side = &sides[usize::from(middle.y < 0.0)];
        let surface = patch_surface(file, cap, side);
        faces.push(face(file, surface, (cap.sense > 0.0) == along, &[steps]));
    }
    Ok(faces)
}

fn patch_surface(file: &mut File, cap: &Cap<'_>, patch: &Patch) -> Id {
    let rows: Vec<String> = (0..patch.heights.nrows())
        .map(|i| {
            list(
                (0..patch.heights.ncols())
                    .map(|j| file.point(cap.surface.frame.to_global_point(patch.pole(i, j).into()))),
            )
        })
        .collect();
    let (u_times, u) = knot_lists(patch.heights.nrows(), patch.to[0] - patch.from[0]);
    let (v_times, v) = knot_lists(patch.heights.ncols(), patch.to[1] - patch.from[1]);
    file.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,{},.UNSPECIFIED.,.F.,.F.,.F.,{u_times},{v_times},{u},{v},.UNSPECIFIED.)",
        list(rows)
    ))
}

/// Writes a cap that looks along the way of the rims, or against it.
fn cap_face(
    file: &mut File,
    cap: &Cap<'_>,
    along: bool,
    first: &Piece,
    outer: &Ring,
    hole: Option<&Ring>,
) -> core::result::Result<Id, Refusal> {
    let frame = &cap.surface.frame;
    let global = |x: f64, y: f64, z: f64| frame.to_global_point(Vec3::new(x, y, z));
    let forwards = |ring: &Ring| -> Vec<Oriented> { ring.edges.iter().map(|&edge| (edge, true)).collect() };
    let start = first.at(0.0);
    // The direction from the axis to the first point of the rim. A seam runs
    // along it.
    let seam = start.try_normalize(0.0).unwrap_or_else(Vec2::x);
    let across = frame.to_global_direction(seam.push(0.0));
    let mut meridian = None;
    let (surface, natural) = match &cap.carrier {
        Carrier::Plane => {
            let place = file.placement(frame.origin(), frame.axis(), across);
            (file.add(format!("PLANE('',{place})")), 1.0)
        }
        Carrier::Sphere(radius) => {
            let center = global(0.0, 0.0, *radius);
            if let Some(hole) = hole {
                let pole = (frame.origin() - center) / radius.abs();
                let arc = file.circle(center, pole.cross(&across), pole, radius.abs());
                meridian = Some(file.edge(hole.vertices[0], outer.vertices[0], arc));
            }
            let place = file.placement(center, frame.axis(), across);
            let id = file.add(format!("SPHERICAL_SURFACE('',{place},{})", real(radius.abs())));
            (id, -radius.signum())
        }
        Carrier::Turned(curve) => {
            let inner = match hole {
                Some(hole) => hole.vertices[0],
                None => {
                    let [r, z] = curve.poles[0];
                    file.vertex(global(seam.x * r, seam.y * r, z))
                }
            };
            let poles = curve
                .poles
                .iter()
                .map(|&[r, z]| global(seam.x * r, seam.y * r, z).into());
            let profile = Curve { poles: poles.collect() };
            let profile = file.spline(&profile, [inner.at, outer.vertices[0].at], false);
            meridian = Some(file.edge(inner, outer.vertices[0], profile));
            let (origin, axis) = (file.point(frame.origin()), file.direction(frame.axis()));
            let axis = file.add(format!("AXIS1_PLACEMENT('',{origin},{axis})"));
            (file.add(format!("SURFACE_OF_REVOLUTION('',{profile},{axis})")), -1.0)
        }
        Carrier::Patch(patch) => (patch_surface(file, cap, patch), 1.0),
        Carrier::Roof(_) => return Err("a roof is two faces".into()),
    };
    let mut loops = vec![forwards(outer)];
    if let Some(edge) = meridian {
        // One loop: around, in along the seam, back around the hole, and out.
        loops[0].push((edge, false));
        loops[0].extend(hole.map(|hole| reversed(&forwards(hole))).unwrap_or_default());
        loops[0].push((edge, true));
    } else if let Some(hole) = hole {
        loops.push(reversed(&forwards(hole)));
    }
    if !along {
        for steps in &mut loops {
            *steps = reversed(steps);
        }
    }
    let same_sense = (natural * cap.sense > 0.0) == along;
    Ok(face(file, surface, same_sense, &loops))
}

/// The surface between two rims, and how it is written.
enum Wall {
    /// A cylinder about the axis of the rims.
    Cylinder,
    /// A cone or a flat ring between two circles about one axis.
    Cone,
    /// A plane through two lines.
    Flat,
    /// Straight lines between two splines of one kind.
    Ruled,
}

fn wall_between(caps: [&Cap<'_>; 2], pieces: [&Piece; 2]) -> Wall {
    let [front, back] = caps;
    if let (Some((p, r)), Some((q, s))) = (pieces[0].circle(), pieces[1].circle()) {
        let axis = front.axis();
        let step = back.surface.frame.to_global_point(q.push(0.0)) - front.surface.frame.to_global_point(p.push(0.0));
        if axis.cross(&back.axis()).norm() < SAME && axis.cross(&step).norm() < SAME {
            if (r - s).abs() < SAME {
                return Wall::Cylinder;
            }
            let exact = front.circle(pieces[0]).is_some() && back.circle(pieces[1]).is_some();
            if exact && pieces[0].is_closed() {
                return Wall::Cone;
            }
        }
    }
    if front.is_line(pieces[0])
        && back.is_line(pieces[1])
        && let (Ok(a), Ok(b), Ok(c), Ok(d)) = (
            front.point(pieces[0].at(0.0)),
            front.point(pieces[0].at(1.0)),
            back.point(pieces[1].at(0.0)),
            back.point(pieces[1].at(1.0)),
        )
    {
        let normal = (b - a).cross(&(c - a));
        if normal.norm() > 0.0 && normal.normalize().dot(&(d - a)).abs() < SAME {
            return Wall::Flat;
        }
    }
    Wall::Ruled
}

/// A body of the file.
#[derive(Debug, Clone, Copy)]
enum Body {
    Solid(Id),
    Surface(Id),
}

fn body(file: &mut File, item: &Item) -> core::result::Result<Body, Refusal> {
    let element = &item.element;
    let name = string(&element.name);
    match element.surfaces.as_slice() {
        [front, back, ..] if element.is_solid() => {
            let shell = solid(file, [&front.surface, &back.surface])?;
            Ok(Body::Solid(file.add(format!("MANIFOLD_SOLID_BREP({name},{shell})"))))
        }
        [only, ..] => {
            let shell = sheet(file, &only.surface)?;
            Ok(Body::Surface(
                file.add(format!("SHELL_BASED_SURFACE_MODEL({name},({shell}))")),
            ))
        }
        [] => Err("it has no surface".into()),
    }
}

/// A single face, as an open shell.
fn sheet(file: &mut File, surface: &Surface) -> core::result::Result<Id, Refusal> {
    let (outer, hole) = rims(surface)?;
    let cap = Cap {
        surface,
        carrier: carrier(surface, &outer, hole.as_ref(), true)?,
        sense: 1.0,
    };
    let mut first = None;
    let mut rings = Vec::new();
    for rim in std::iter::once(&outer).chain(&hole) {
        let mut pieces = [rim.pieces()];
        if matches!(cap.carrier, Carrier::Roof(_)) {
            cut_at_ridge(&mut pieces, 0);
        }
        let [pieces] = pieces;
        let vertices = pieces
            .iter()
            .map(|piece| Ok(file.vertex(cap.point(piece.at(0.0))?)))
            .collect::<core::result::Result<Vec<_>, Refusal>>()?;
        let mut edges = Vec::new();
        for (i, piece) in pieces.iter().enumerate() {
            let ends = [vertices[i], vertices[(i + 1) % vertices.len()]];
            edges.push(rim_edge(file, &cap, piece, ends, None)?);
        }
        first.get_or_insert(pieces);
        rings.push(Ring { vertices, edges });
    }
    let first = first.ok_or("it has no rim")?;
    let faces = cap_faces(file, &cap, true, &first, &rings[0], rings.get(1))?;
    Ok(file.add(format!("OPEN_SHELL('',{})", list(faces))))
}

/// Two faces and the walls between their rims, as a closed shell.
fn solid(file: &mut File, surfaces: [&Surface; 2]) -> core::result::Result<Id, Refusal> {
    let [front, back] = surfaces;
    let way = back.frame.origin() - front.frame.origin();
    if way.norm() < 1e-12 {
        return Err("it has no thickness".into());
    }
    let senses = surfaces.map(|surface| {
        if way.dot(&surface.frame.axis()) >= 0.0 {
            1.0
        } else {
            -1.0
        }
    });
    let (outer_front, hole_front) = rims(front)?;
    let (outer_back, hole_back) = rims(back)?;
    let mut pairs = vec![[outer_front.clone(), outer_back.clone()]];
    match (&hole_front, &hole_back) {
        (Some(a), Some(b)) => pairs.push([a.clone(), b.clone()]),
        (None, None) => {}
        _ => return Err("only one of its faces has a hole".into()),
    }
    // A seam needs a rim in one piece.
    let turned = matches!((&outer_front, &outer_back), (Rim::Round { .. }, Rim::Round { .. }))
        && !has_ridge(front, &outer_front)?
        && !has_ridge(back, &outer_back)?;
    let caps = [
        Cap {
            surface: front,
            carrier: carrier(front, &outer_front, hole_front.as_ref(), turned)?,
            sense: senses[0],
        },
        Cap {
            surface: back,
            carrier: carrier(back, &outer_back, hole_back.as_ref(), turned)?,
            sense: senses[1],
        },
    ];
    let mut walls = Vec::new();
    let mut rings: [Vec<Ring>; 2] = [Vec::new(), Vec::new()];
    let mut starts = Vec::new();
    for (level, [a, b]) in pairs.iter().enumerate() {
        let mut pieces = matched(surfaces, [a, b], senses)?;
        for (side, cap) in caps.iter().enumerate() {
            if matches!(cap.carrier, Carrier::Roof(_)) {
                cut_at_ridge(&mut pieces, side);
            }
        }
        if level == 0 {
            starts = pieces.to_vec();
        }
        let made = join(file, &caps, &pieces, level == 0, &mut walls)?;
        for (side, ring) in made.into_iter().enumerate() {
            rings[side].push(ring);
        }
    }
    let mut faces = Vec::new();
    for (side, cap) in caps.iter().enumerate() {
        let along = side == 1;
        faces.extend(cap_faces(
            file,
            cap,
            along,
            &starts[side],
            &rings[side][0],
            rings[side].get(1),
        )?);
    }
    faces.extend(walls);
    Ok(file.add(format!("CLOSED_SHELL('',{})", list(faces))))
}

/// Writes the edges of two rims and the walls between them. The walls of a hole
/// look inwards.
fn join(
    file: &mut File,
    caps: &[Cap<'_>; 2],
    pieces: &[Vec<Piece>; 2],
    outer: bool,
    walls: &mut Vec<Id>,
) -> core::result::Result<[Ring; 2], Refusal> {
    let count = pieces[0].len();
    let corner = |side: usize| -> core::result::Result<Vec<Vec3>, Refusal> {
        pieces[side]
            .iter()
            .map(|piece| caps[side].point(piece.at(0.0)))
            .collect()
    };
    let corners = [corner(0)?, corner(1)?];
    // The gap between the rims along each piece.
    let mut gaps = Vec::new();
    for (a, b) in pieces[0].iter().zip(&pieces[1]) {
        for k in 0..8 {
            let t = f64::from(k) / 8.0;
            gaps.push((caps[0].point(a.at(t))? - caps[1].point(b.at(t))?).norm());
        }
    }
    let first: Vec<Vertex> = corners[0].iter().map(|&p| file.vertex(p)).collect();
    if gaps.iter().all(|&gap| gap < TOUCH_MM) {
        // A sharp edge: both faces end on the same rim.
        let mut edges = Vec::new();
        for (i, piece) in pieces[0].iter().enumerate() {
            let ends = [first[i], first[(i + 1) % count]];
            edges.push(rim_edge(file, &caps[0], piece, ends, None)?);
        }
        let ring = Ring { vertices: first, edges };
        return Ok([ring.clone(), ring]);
    }
    if gaps.iter().any(|&gap| gap < TOUCH_MM) {
        return Err("its edge has no thickness at one place".into());
    }
    let second: Vec<Vertex> = corners[1].iter().map(|&p| file.vertex(p)).collect();
    let links: Vec<Id> = (0..count).map(|i| file.line(first[i], second[i])).collect();
    let mut rings = [
        Ring {
            vertices: first,
            edges: Vec::new(),
        },
        Ring {
            vertices: second,
            edges: Vec::new(),
        },
    ];
    for i in 0..count {
        let pair = [&pieces[0][i], &pieces[1][i]];
        let kind = wall_between([&caps[0], &caps[1]], pair);
        let common = match kind {
            Wall::Ruled => Some(splines(&[(&caps[0], pair[0]), (&caps[1], pair[1])])?),
            _ => None,
        };
        let next = (i + 1) % count;
        for side in 0..2 {
            let ends = [rings[side].vertices[i], rings[side].vertices[next]];
            let curve = common.as_ref().map(|curves| &curves[side]);
            let edge = rim_edge(file, &caps[side], pair[side], ends, curve)?;
            rings[side].edges.push(edge);
        }
        let [a, b] = [rings[0].edges[i], rings[1].edges[i]];
        let mut loops = vec![vec![(a, true), (links[next], true), (b, false), (links[i], false)]];
        let axis = caps[0].axis();
        let from = rings[0].vertices[i].at;
        let to = rings[1].vertices[i].at;
        // The wall looks along the cross product of the rim and the way over.
        let (surface, mut same_sense) = match kind {
            Wall::Cylinder => {
                let (center, radius) = pair[0].circle().ok_or("its rim is not round")?;
                let center = caps[0].surface.frame.to_global_point(center.push(0.0));
                let across = from - center;
                let across = (across - axis * across.dot(&axis)).normalize();
                let place = file.placement(center, axis, across);
                let id = file.add(format!("CYLINDRICAL_SURFACE('',{place},{})", real(radius)));
                (id, (to - from).dot(&axis) > 0.0)
            }
            Wall::Cone => {
                let circle = |side: usize| caps[side].circle(pair[side]).ok_or("its rim is not round");
                let ((p, r), (q, s)) = (circle(0)?, circle(1)?);
                let height = (q - p).dot(&axis);
                if height.abs() < TOUCH_MM {
                    // A flat ring. The larger rim is the outer bound.
                    loops = vec![vec![(a, true)], vec![(b, false)]];
                    if s > r {
                        loops.swap(0, 1);
                    }
                    let place = file.placement(p, axis, (from - p) / r);
                    (file.add(format!("PLANE('',{place})")), r > s)
                } else {
                    let (small, large, base, tip) = if r < s { (r, s, p, q) } else { (s, r, q, p) };
                    let opening = (tip - base).normalize();
                    let place = file.placement(base, opening, (from - p) / r);
                    let half = ((large - small) / height.abs()).atan();
                    let id = file.add(format!("CONICAL_SURFACE('',{place},{},{})", real(small), real(half)));
                    (id, height > 0.0)
                }
            }
            Wall::Flat => {
                let along = rings[0].vertices[next].at - from;
                let normal = along.cross(&(to - from)).normalize();
                let place = file.placement(from, normal, along.normalize());
                (file.add(format!("PLANE('',{place})")), true)
            }
            Wall::Ruled => {
                let curves = common.ok_or_else(no_fit)?;
                let poles = curves[0].poles.len();
                let rows: Vec<String> = (0..poles)
                    .map(|j| {
                        let end = |side: usize| match j {
                            0 => rings[side].vertices[i].at,
                            _ if j == poles - 1 => rings[side].vertices[next].at,
                            _ => Vec3::from(curves[side].poles[j]),
                        };
                        let row = [end(0), end(1)].map(|p| file.point(p));
                        list(row)
                    })
                    .collect();
                let (times, knots) = knot_lists(poles, length(&curves[0]).max(length(&curves[1])));
                let id = file.add(format!(
                    "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,{},.UNSPECIFIED.,{},.F.,.F.,{times},(2,2),{knots},(0.0,{}),.UNSPECIFIED.)",
                    list(rows),
                    flag(count == 1),
                    real((to - from).norm())
                ));
                (id, true)
            }
        };
        if !outer {
            for steps in &mut loops {
                *steps = reversed(steps);
            }
            same_sense = !same_sense;
        }
        walls.push(face(file, surface, same_sense, &loops));
    }
    Ok(rings)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_and_texts_follow_the_standard() {
        for (value, text) in [
            (1.0, "1.0"),
            (-0.0, "0.0"),
            (0.1, "0.1"),
            (1e-7, "1.E-7"),
            (-2.5e-9, "-2.5E-9"),
            (1e22, "1.E22"),
        ] {
            assert_eq!(real(value), text);
        }
        assert_eq!(string("it's a \\"), "'it''s a \\\\'");
        assert_eq!(string("α 😀"), "'\\X2\\03B1\\X0\\ \\X2\\D83DDE00\\X0\\'");
    }
}
