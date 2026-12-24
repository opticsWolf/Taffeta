//! Meshes that stay within a stated distance of their surface.
//!
//! A mesh starts coarse and is split where it is too far from the surface. The
//! tolerance covers both parts of the error:
//!
//! - **the sag:** how far a flat triangle is from the curved surface over it;
//! - **the rim:** how far a straight rim edge is from the round rim.
//!
//! Each is measured at sample points: twelve on every triangle and three on
//! every rim edge. A sample's error is the distance to a point that really is on
//! the surface, so it is never too small. Between the samples nothing is proven.
//! Each part may therefore use only [`SHARE`] of the tolerance, and shapes other
//! than planes and conics start from a grid that is fine enough to see their
//! ripples: 8 rings, which puts 32 samples across the radius.
//!
//! Triangles are split at their longest edge (Rivara), so they do not get
//! thinner, and an edge is always split for both triangles that share it. The
//! mesh has no gaps at any step.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use taffeta_core::aperture::ApertureShape;
use taffeta_core::{Aperture, Error, Result, Surface, Vec2, Vec3};

use crate::mesh::{self, Layout, Mesh};

/// The share of the tolerance that the sag error may use at a sample, and the
/// share that the rim error may use.
pub const SHARE: f64 = 0.4;

/// The most triangles one surface may take. A tolerance that needs more is
/// refused.
pub const MAX_TRIANGLES: usize = 2_000_000;

/// Sectors around a round aperture before any split.
const SECTORS: usize = 24;

type Edge = (u32, u32);

fn edge(a: u32, b: u32) -> Edge {
    (a.min(b), a.max(b))
}

/// Samples a surface over its aperture with a mesh no further than
/// `tolerance_mm` from it. A surface without an aperture is drawn over the
/// finite radius [`mesh::UNBOUNDED_RADIUS_MM`].
///
/// # Errors
/// [`Error::InvalidSurface`] when the tolerance is not positive and finite, or
/// so small that the mesh would pass [`MAX_TRIANGLES`].
/// [`Error::GeometryOutsideAperture`] when the shape does not reach the rim.
pub fn tessellate_within(surface: &Surface, tolerance_mm: f64) -> Result<Mesh> {
    let mut patch = Patch::new(surface, tolerance_mm, None)?;
    loop {
        let mut marks = patch.marks()?;
        if marks.is_empty() {
            break;
        }
        patch.close_marks(&mut marks);
        patch.split(&marks)?;
    }
    patch.finish()
}

/// Joins two caps by their rims into a closed solid, wound outwards, with each
/// face no further than `tolerance_mm` from its surface.
///
/// The wall runs straight from one rim to the other. Two rims of different size
/// therefore give a conical wall, not a step.
///
/// # Errors
/// As [`tessellate_within`], and [`Error::InvalidSurface`] when the two rims do
/// not match, such as a ring and a disc.
pub fn lens_solid_within(front: &Surface, back: &Surface, tolerance_mm: f64) -> Result<Mesh> {
    let steps = steps(front).max(steps(back));
    let mut first = Patch::new(front, tolerance_mm, Some(steps))?;
    let mut second = Patch::new(back, tolerance_mm, Some(steps))?;
    let Some(mut rims) = paired_rims(&first, &second) else {
        // Rims of a different kind are refined on their own.
        let mut solid = tessellate_within(front, tolerance_mm)?;
        let mut rear = tessellate_within(back, tolerance_mm)?;
        mesh::face_outwards(front, back, &mut solid.triangles, &mut rear.triangles);
        return mesh::join(solid, rear);
    };
    loop {
        let mut marks = [first.marks()?, second.marks()?];
        if marks.iter().all(BTreeSet::is_empty) {
            break;
        }
        // A rim edge is split on both sides or on neither, so that the wall is a
        // strip of matching edges.
        loop {
            first.close_marks(&mut marks[0]);
            second.close_marks(&mut marks[1]);
            let mut changed = false;
            for (a, b) in rims.iter().flat_map(|rim| rim_edges(rim)) {
                let edges = [edge(a[0], b[0]), edge(a[1], b[1])];
                let marked = [marks[0].contains(&edges[0]), marks[1].contains(&edges[1])];
                if marked[0] != marked[1] {
                    marks[0].insert(edges[0]);
                    marks[1].insert(edges[1]);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let halves = [first.split(&marks[0])?, second.split(&marks[1])?];
        for rim in &mut rims {
            let mut longer = Vec::with_capacity(rim.len() * 2);
            for (a, b) in rim_edges(rim) {
                longer.push(a);
                if let (Some(&m), Some(&n)) = (halves[0].get(&edge(a[0], b[0])), halves[1].get(&edge(a[1], b[1]))) {
                    longer.push([m, n]);
                }
            }
            *rim = longer;
        }
    }
    let (mut solid, mut rear) = (first.finish()?, second.finish()?);
    mesh::face_outwards(front, back, &mut solid.triangles, &mut rear.triangles);
    let directed: BTreeSet<Edge> = solid
        .triangles
        .iter()
        .flat_map(|&[a, b, c]| [(a, b), (b, c), (c, a)])
        .collect();
    let offset = solid.vertices.len() as u32;
    solid.vertices.extend(rear.vertices);
    solid
        .triangles
        .extend(rear.triangles.into_iter().map(|t| t.map(|i| i + offset)));
    solid.wall_start = Some(solid.triangles.len());
    solid.back_start = Some(offset as usize);
    for (mut a, mut b) in rims.iter().flat_map(|rim| rim_edges(rim)) {
        // The wall runs along the rim against the front cap.
        if directed.contains(&(a[0], b[0])) {
            std::mem::swap(&mut a, &mut b);
        }
        let [a, b] = [[a[0], a[1] + offset], [b[0], b[1] + offset]];
        solid.triangles.extend([[a[0], b[0], b[1]], [a[0], b[1], a[1]]]);
    }
    Ok(solid)
}

/// The edges of a closed rim.
fn rim_edges(rim: &[[u32; 2]]) -> impl Iterator<Item = ([u32; 2], [u32; 2])> + '_ {
    rim.iter().copied().zip(rim.iter().copied().cycle().skip(1))
}

/// The rims of two patches as pairs of vertices, when both start from the same
/// triangulation and lie the same way round.
fn paired_rims(first: &Patch<'_>, second: &Patch<'_>) -> Option<Vec<Vec<[u32; 2]>>> {
    let (a, b) = (&first.surface.frame, &second.surface.frame);
    let turned = |v: Vec3| a.to_global_direction(v).dot(&b.to_global_direction(v)) < 0.99;
    if first.layout.triangles != second.layout.triangles
        || turned(Vec3::x())
        || turned(Vec3::z())
        || std::mem::discriminant(&first.aperture.shape) != std::mem::discriminant(&second.aperture.shape)
    {
        return None;
    }
    let mut next: BTreeMap<u32, u32> = first.rim_edges().into_iter().collect();
    let mut rims = Vec::new();
    while let Some((start, mut vertex)) = next.pop_first() {
        let mut rim = vec![[start; 2]];
        while let Some(after) = next.remove(&vertex) {
            rim.push([vertex; 2]);
            vertex = after;
        }
        if vertex != start {
            return None;
        }
        rims.push(rim);
    }
    Some(rims)
}

/// Rings, or steps along a side, before any split.
fn steps(surface: &Surface) -> usize {
    if surface.geometry.radial_profile().is_none() {
        return 8;
    }
    match surface.geometry.base_conic() {
        Some(_) if surface.geometry.radial_coefficients() != (&[][..], &[][..]) => 8,
        Some(conic) if conic.curvature == 0.0 => 1,
        _ => 2,
    }
}

/// One surface being refined.
struct Patch<'a> {
    surface: &'a Surface,
    aperture: Aperture,
    center: Vec2,
    /// The error each part may have at a sample, in mm.
    allowed_mm: f64,
    layout: Layout,
    /// The points of `layout` on the surface, in its own frame.
    points: Vec<Vec3>,
    /// The semi-axes of the round rims.
    rounds: Vec<Vec2>,
    /// The round rim that a rim edge follows.
    round_edges: BTreeMap<Edge, usize>,
    /// Whether each triangle has been measured and is close enough.
    good: Vec<bool>,
    /// The one or two triangles at each edge, looked up only, never listed.
    beside: HashMap<Edge, [Option<u32>; 2]>,
}

impl<'a> Patch<'a> {
    fn new(surface: &'a Surface, tolerance_mm: f64, steps_hint: Option<usize>) -> Result<Self> {
        if !(tolerance_mm.is_finite() && tolerance_mm > 0.0) {
            return Err(Error::InvalidSurface(format!(
                "the mesh tolerance must be positive and finite, got {tolerance_mm} mm"
            )));
        }
        let aperture = mesh::aperture_of(surface);
        let steps = steps_hint.unwrap_or_else(|| steps(surface));
        let mut sectors = SECTORS;
        let mut rounds = Vec::new();
        match aperture.shape {
            ApertureShape::Circular { radius_mm } => rounds.push(Vec2::repeat(radius_mm)),
            ApertureShape::Elliptical {
                semi_axis_x_mm,
                semi_axis_y_mm,
            } => rounds.push(Vec2::new(semi_axis_x_mm, semi_axis_y_mm)),
            ApertureShape::Annular {
                inner_radius_mm,
                outer_radius_mm,
            } => {
                rounds.extend([Vec2::repeat(outer_radius_mm), Vec2::repeat(inner_radius_mm)]);
                // The edges of one ring must not reach into the next.
                let rings = if aperture.is_obscuration { 1 } else { steps };
                let width = (1.0 - inner_radius_mm / outer_radius_mm) / rings as f64;
                if width > 0.0 && width < 1.0 {
                    let needed = std::f64::consts::PI / (1.0 - 0.25 * width).acos();
                    sectors = sectors.max(needed.ceil() as usize);
                }
            }
            ApertureShape::Rectangular { .. } | ApertureShape::Polygonal { .. } => {}
        }
        if sectors.saturating_mul(steps) > MAX_TRIANGLES {
            return Err(too_fine(tolerance_mm));
        }
        let layout = mesh::lay_out(&aperture, steps, sectors, 0)?;
        if aperture.is_obscuration {
            // The outer edge of the drawn part is a circle too.
            let radius = layout.points.iter().map(Vec2::norm).fold(0.0, f64::max);
            rounds.push(Vec2::repeat(radius));
        }
        let mut patch = Self {
            surface,
            center: Vec2::new(aperture.decenter_x_mm, aperture.decenter_y_mm),
            aperture,
            allowed_mm: SHARE * tolerance_mm,
            good: vec![false; layout.triangles.len()],
            layout,
            points: Vec::new(),
            rounds,
            round_edges: BTreeMap::new(),
            beside: HashMap::new(),
        };
        patch.find_neighbours();
        patch.lift_new_points()?;
        for (a, b) in patch.rim_edges() {
            let on = |axes: &Vec2, i: u32| {
                let point = patch.layout.points[i as usize].component_div(axes);
                (point.norm() - 1.0).abs() < 1e-9
            };
            if let Some(round) = patch.rounds.iter().position(|axes| on(axes, a) && on(axes, b)) {
                patch.round_edges.insert(edge(a, b), round);
            }
        }
        if patch.aperture.is_obscuration || matches!(patch.aperture.shape, ApertureShape::Polygonal { .. }) {
            // These start from triangles as large as the aperture.
            let extent = patch.layout.points.iter().map(Vec2::norm).fold(0.0, f64::max);
            let longest = 2.0 * extent / steps as f64;
            loop {
                let ends = |i: u32| patch.layout.points[i as usize];
                let long = |&(a, b): &Edge| steps > 1 && (ends(a) - ends(b)).norm() > longest;
                let mut marks: BTreeSet<Edge> = patch.beside.keys().copied().filter(long).collect();
                if marks.is_empty() {
                    break;
                }
                patch.close_marks(&mut marks);
                patch.split(&marks)?;
            }
        }
        Ok(patch)
    }

    /// The edges with a triangle on one side only, along that triangle.
    fn rim_edges(&self) -> Vec<Edge> {
        let mut open = BTreeSet::new();
        for &[a, b, c] in &self.layout.triangles {
            for (u, v) in [(a, b), (b, c), (c, a)] {
                if !open.remove(&(v, u)) {
                    open.insert((u, v));
                }
            }
        }
        open.into_iter().collect()
    }

    fn at(&self, point: Vec2) -> Result<Vec3> {
        mesh::on_surface(self.surface, point + self.center)
    }

    fn lift_new_points(&mut self) -> Result<()> {
        for i in self.points.len()..self.layout.points.len() {
            let point = self.at(self.layout.points[i])?;
            self.points.push(point);
        }
        Ok(())
    }

    /// An upper bound on the distance from `point` to the surface: the distance
    /// to a point of it, straight above or near the foot of the perpendicular.
    fn distance(&self, point: Vec3) -> Result<f64> {
        let mut near = mesh::on_surface(self.surface, point.xy())?;
        let mut best = (near - point).norm();
        for _ in 0..4 {
            if best <= self.allowed_mm {
                break;
            }
            let Some(normal) = self.surface.geometry.normal(&near) else {
                break;
            };
            let above = (point - near).dot(&normal);
            if above.abs() > 2.0 * self.allowed_mm {
                // Clearly too far: the walk could not make it acceptable.
                break;
            }
            let step = point.xy() - normal.xy() * above - near.xy();
            // At the edge of the shape the full step may leave it.
            let mut shares = [1.0, 0.5, 0.25, 0.125].into_iter();
            let Some(next) = shares.find_map(|share| mesh::on_surface(self.surface, near.xy() + step * share).ok())
            else {
                break;
            };
            near = next;
            best = best.min((near - point).norm());
        }
        Ok(best)
    }

    /// The point on a round rim between two of its points.
    fn on_round(&self, round: usize, a: Vec2, b: Vec2, share: f64) -> Vec2 {
        let axes = self.rounds[round];
        let middle = (a * (1.0 - share) + b * share).component_div(&axes);
        // Keep round-off on the clear side of the rim.
        let inner = round == 1 && matches!(self.aperture.shape, ApertureShape::Annular { .. });
        let clear = if inner != self.aperture.is_obscuration {
            1.0 + 4.0 * f64::EPSILON
        } else {
            1.0 - 4.0 * f64::EPSILON
        };
        (middle * (clear / middle.norm())).component_mul(&axes)
    }

    /// The edges to split: those of triangles too far from the surface and those
    /// too far from a round rim.
    fn marks(&mut self) -> Result<BTreeSet<Edge>> {
        const SAMPLES: usize = 4;
        let mut marks = BTreeSet::new();
        // The error falls with the area, so this is about how many triangles the
        // tolerance needs.
        let mut needed = 0.0_f64;
        for t in 0..self.layout.triangles.len() {
            if self.good[t] {
                needed += 1.0;
                continue;
            }
            let triangle = self.layout.triangles[t];
            let [a, b, c] = triangle.map(|i| self.points[i as usize]);
            let mut worst_inside = 0.0_f64;
            let mut worst_edge = [0.0_f64; 3];
            for i in 0..=SAMPLES {
                for j in 0..=SAMPLES - i {
                    let k = SAMPLES - i - j;
                    if [i, j, k].contains(&SAMPLES) {
                        continue;
                    }
                    let [u, v, w] = [i, j, k].map(|n| n as f64 / SAMPLES as f64);
                    let error = self.distance(a * u + b * v + c * w)?;
                    // The edge opposite the corner whose weight is zero.
                    match [i, j, k].iter().position(|&n| n == 0) {
                        Some(corner) => worst_edge[corner] = worst_edge[corner].max(error),
                        None => worst_inside = worst_inside.max(error),
                    }
                }
            }
            let sides = [
                edge(triangle[1], triangle[2]),
                edge(triangle[2], triangle[0]),
                edge(triangle[0], triangle[1]),
            ];
            let worst = worst_edge.iter().copied().fold(worst_inside, f64::max);
            needed += (worst / self.allowed_mm).max(1.0);
            let mut far = false;
            for (side, error) in sides.into_iter().zip(worst_edge) {
                if error > self.allowed_mm {
                    marks.insert(side);
                    far = true;
                }
            }
            if !far && worst_inside > self.allowed_mm {
                marks.insert(self.longest(triangle));
                far = true;
            }
            self.good[t] = !far;
        }
        if needed > 4.0 * MAX_TRIANGLES as f64 {
            return Err(too_fine(self.allowed_mm / SHARE));
        }
        for (&(a, b), &round) in &self.round_edges {
            let [p, q] = [a, b].map(|i| self.layout.points[i as usize]);
            let [from, to] = [a, b].map(|i| self.points[i as usize]);
            for share in [0.25, 0.5, 0.75] {
                let rim = self.at(self.on_round(round, p, q, share))?;
                let along = ((rim - from).dot(&(to - from)) / (to - from).norm_squared()).clamp(0.0, 1.0);
                if (rim - from - (to - from) * along).norm() > self.allowed_mm {
                    marks.insert((a, b));
                    break;
                }
            }
        }
        Ok(marks)
    }

    /// The longest edge in the aperture plane, with ties broken the same way for
    /// both triangles that share it.
    fn longest(&self, [a, b, c]: [u32; 3]) -> Edge {
        let length = |(a, b): Edge| (self.layout.points[a as usize] - self.layout.points[b as usize]).norm_squared();
        [edge(b, c), edge(c, a)].into_iter().fold(edge(a, b), |best, side| {
            if length(side).total_cmp(&length(best)).then(side.cmp(&best)).is_gt() {
                side
            } else {
                best
            }
        })
    }

    /// Adds the longest edge of every triangle that has a marked edge.
    fn close_marks(&self, marks: &mut BTreeSet<Edge>) {
        let mut open: Vec<Edge> = marks.iter().copied().collect();
        while let Some(side) = open.pop() {
            for t in self.beside.get(&side).into_iter().flatten().flatten() {
                let longest = self.longest(self.layout.triangles[*t as usize]);
                if marks.insert(longest) {
                    open.push(longest);
                }
            }
        }
    }

    fn find_neighbours(&mut self) {
        self.beside.clear();
        for (t, &[a, b, c]) in self.layout.triangles.iter().enumerate() {
            for side in [edge(a, b), edge(b, c), edge(c, a)] {
                let [first, second] = self.beside.entry(side).or_default();
                *(if first.is_none() { first } else { second }) = Some(t as u32);
            }
        }
    }

    /// Splits the marked edges, which must be closed under
    /// [`Patch::close_marks`], and returns the new point of each.
    fn split(&mut self, marks: &BTreeSet<Edge>) -> Result<BTreeMap<Edge, u32>> {
        let mut halves = BTreeMap::new();
        for &(a, b) in marks {
            let [p, q] = [a, b].map(|i| self.layout.points[i as usize]);
            let new = self.layout.points.len() as u32;
            let round = self.round_edges.remove(&(a, b));
            self.layout.points.push(match round {
                Some(round) => {
                    self.round_edges.insert(edge(a, new), round);
                    self.round_edges.insert(edge(new, b), round);
                    self.on_round(round, p, q, 0.5)
                }
                None => (p + q) * 0.5,
            });
            halves.insert((a, b), new);
        }
        let old = std::mem::take(&mut self.layout.triangles);
        let good = std::mem::take(&mut self.good);
        for (triangle, good) in old.into_iter().zip(good) {
            let longest = self.longest(triangle);
            let Some(&middle) = halves.get(&longest) else {
                self.layout.triangles.push(triangle);
                self.good.push(good);
                continue;
            };
            // Turn the triangle so that its longest edge runs from `a` to `b`.
            let [a, b, c] = match triangle {
                [a, b, c] if edge(a, b) == longest => [a, b, c],
                [a, b, c] if edge(b, c) == longest => [b, c, a],
                [a, b, c] => [c, a, b],
            };
            let mut push = |triangle| {
                self.layout.triangles.push(triangle);
                self.good.push(false);
            };
            match halves.get(&edge(b, c)) {
                Some(&n) => {
                    push([middle, b, n]);
                    push([middle, n, c]);
                }
                None => push([middle, b, c]),
            }
            match halves.get(&edge(c, a)) {
                Some(&n) => {
                    push([middle, c, n]);
                    push([middle, n, a]);
                }
                None => push([middle, c, a]),
            }
        }
        if self.layout.triangles.len() > MAX_TRIANGLES {
            return Err(too_fine(self.allowed_mm / SHARE));
        }
        self.lift_new_points()?;
        self.find_neighbours();
        Ok(halves)
    }

    fn finish(self) -> Result<Mesh> {
        mesh::lift(self.surface, &self.aperture, self.layout)
    }
}

fn too_fine(tolerance_mm: f64) -> Error {
    Error::InvalidSurface(format!(
        "a mesh within {tolerance_mm} mm needs more than {MAX_TRIANGLES} triangles; use a larger tolerance"
    ))
}
