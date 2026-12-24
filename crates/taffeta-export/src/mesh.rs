//! Triangle meshes of analytic surfaces at the fixed resolution of a display.
//!
//! The meshes with a stated error are in [`crate::refine`].

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use taffeta_core::aperture::ApertureShape;
use taffeta_core::{Aperture, Error, Result, Surface, Vec2, Vec3};

/// One double-precision world-space sample of an analytic surface.
#[derive(Clone, Copy, Debug)]
pub struct Vertex {
    /// Sample position in millimetres.
    pub position: Vec3,
    /// World-space unit normal returned by the sampled geometry.
    pub normal: Vec3,
}

/// Indexed triangle geometry in world millimetres.
#[derive(Clone, Debug, Default)]
pub struct Mesh {
    /// Shared vertex array.
    pub vertices: Vec<Vertex>,
    /// Three indices per triangle.
    pub triangles: Vec<[u32; 3]>,
    /// First wall triangle, if the mesh closes a pair of surfaces.
    pub wall_start: Option<usize>,
    /// First vertex of the second cap, if the mesh closes a pair of surfaces.
    pub back_start: Option<usize>,
}

impl Mesh {
    /// Whether every edge is shared by two triangles that run along it in
    /// opposite directions: closed, without a gap, and wound one way.
    #[must_use]
    pub fn is_closed(&self) -> bool {
        let mut edges = BTreeMap::<(u32, u32), (u32, i32)>::new();
        for &[a, b, c] in &self.triangles {
            for (u, v) in [(a, b), (b, c), (c, a)] {
                let (count, turn) = edges.entry((u.min(v), u.max(v))).or_default();
                *count += 1;
                *turn += if u < v { 1 } else { -1 };
            }
        }
        !edges.is_empty() && edges.values().all(|&state| state == (2, 0))
    }

    /// The enclosed volume in mm³, positive when the triangles of a closed mesh
    /// are wound outwards.
    #[must_use]
    pub fn signed_volume_mm3(&self) -> f64 {
        let Some(origin) = self.vertices.first().map(|vertex| vertex.position) else {
            return 0.0;
        };
        let point = |i: u32| self.vertices[i as usize].position - origin;
        let six = |&[a, b, c]: &[u32; 3]| point(a).dot(&point(b).cross(&point(c)));
        self.triangles.iter().map(six).sum::<f64>() / 6.0
    }
}

/// Visible radius in mm for a surface with no prescribed aperture.
pub const UNBOUNDED_RADIUS_MM: f64 = 10.0;

/// Sample a surface over its aperture, using a finite display extent for an
/// unbounded surface or obscuration.
pub fn tessellate(surface: &Surface) -> Result<Mesh> {
    sample(surface, resolution(surface))
}

pub(crate) fn quad(surface: &Surface) -> Result<Mesh> {
    sample(surface, 1)
}

/// Join two analytic caps by their rims. Rim vertices are shared with the
/// caps, so the closed boundary is also watertight in index space.
pub fn lens_solid(front: &Surface, back: &Surface) -> Result<Mesh> {
    let segments = resolution(front).max(resolution(back));
    let mut solid = sample(front, segments)?;
    let mut rear = sample(back, segments)?;
    face_outwards(front, back, &mut solid.triangles, &mut rear.triangles);
    join(solid, rear)
}

/// Winds two caps, both counter-clockwise about their own `+z`, outwards.
pub(crate) fn face_outwards(front: &Surface, back: &Surface, first: &mut [[u32; 3]], second: &mut [[u32; 3]]) {
    let axis = back.frame.origin() - front.frame.origin();
    if axis.dot(&front.frame.axis()) >= 0.0 {
        reverse(first);
    }
    if axis.dot(&back.frame.axis()) < 0.0 {
        reverse(second);
    }
}

/// Closes two outward caps with a wall between their rims.
pub(crate) fn join(mut solid: Mesh, rear: Mesh) -> Result<Mesh> {
    let front_rims = boundaries(&solid);
    let back_rims = boundaries(&rear);
    if front_rims.len() != back_rims.len() || front_rims.is_empty() {
        return Err(Error::InvalidSurface("lens caps have incompatible rims".into()));
    }
    let offset = solid.vertices.len() as u32;
    solid.vertices.extend(rear.vertices);
    solid
        .triangles
        .extend(rear.triangles.into_iter().map(|t| t.map(|i| i + offset)));
    solid.wall_start = Some(solid.triangles.len());
    solid.back_start = Some(offset as usize);
    for (a, mut b) in front_rims.iter().zip(back_rims) {
        b.reverse();
        for index in &mut b {
            *index += offset;
        }
        let start = solid.vertices[a[0] as usize].position;
        let nearest = b.iter().enumerate().min_by(|(_, i), (_, j)| {
            let distance = |index: u32| (solid.vertices[index as usize].position - start).norm_squared();
            distance(**i).total_cmp(&distance(**j))
        });
        if let Some((index, _)) = nearest {
            b.rotate_left(index);
        }
        join_rims(&mut solid, a, &b);
    }
    Ok(solid)
}

fn reverse(triangles: &mut [[u32; 3]]) {
    for t in triangles {
        t.swap(1, 2);
    }
}

fn boundaries(mesh: &Mesh) -> Vec<Vec<u32>> {
    let mut edges = BTreeMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (start, end) in [(a, b), (b, c), (c, a)] {
            if edges.remove(&(end, start)).is_none() {
                edges.insert((start, end), ());
            }
        }
    }
    let mut next: BTreeMap<_, _> = edges.into_keys().collect();
    let mut rims = Vec::new();
    while let Some((first, mut vertex)) = next.pop_first() {
        let mut rim = vec![first];
        while let Some(after) = next.remove(&vertex) {
            rim.push(vertex);
            vertex = after;
        }
        if vertex == first {
            rims.push(rim);
        }
    }
    // Outer rim first, then holes by perimeter.
    let perimeter = |rim: &[u32]| {
        rim.iter()
            .zip(rim.iter().cycle().skip(1))
            .map(|(&a, &b)| (mesh.vertices[a as usize].position - mesh.vertices[b as usize].position).norm())
            .sum::<f64>()
    };
    rims.sort_by(|a, b| perimeter(b).total_cmp(&perimeter(a)));
    rims
}

/// Closes the strip between two rims that start next to each other and run the
/// same way. It joins points at like angles about the axis of the rims, so it
/// does not twist where one rim has its points closer together.
fn join_rims(mesh: &mut Mesh, a: &[u32], b: &[u32]) {
    let ([center, axis], [other, _]) = (middle(mesh, a), middle(mesh, b));
    let start = angle(at(mesh, a, 0) - center, at(mesh, b, 0) - other, axis);
    let turns = [turned(mesh, a, 0.0), turned(mesh, b, start)];
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let front = a[i % a.len()];
        let back = b[j % b.len()];
        if j == b.len() || (i < a.len() && turns[0][i + 1] - turns[1][j] <= turns[1][j + 1] - turns[0][i]) {
            i += 1;
            mesh.triangles.push([front, back, a[i % a.len()]]);
        } else {
            j += 1;
            mesh.triangles.push([front, back, b[j % b.len()]]);
        }
    }
}

fn at(mesh: &Mesh, rim: &[u32], i: usize) -> Vec3 {
    mesh.vertices[rim[i % rim.len()] as usize].position
}

/// The mean point of a rim, and the axis it runs about counter-clockwise.
fn middle(mesh: &Mesh, rim: &[u32]) -> [Vec3; 2] {
    let center = (0..rim.len()).map(|i| at(mesh, rim, i)).sum::<Vec3>() / rim.len() as f64;
    let area: Vec3 = (0..rim.len())
        .map(|i| (at(mesh, rim, i) - center).cross(&(at(mesh, rim, i + 1) - center)))
        .sum();
    [center, area.try_normalize(0.0).unwrap_or_else(Vec3::z)]
}

/// The angle from `u` to `v` about an axis.
fn angle(u: Vec3, v: Vec3, axis: Vec3) -> f64 {
    let along = u.dot(&axis) * v.dot(&axis);
    u.cross(&v).dot(&axis).atan2(u.dot(&v) - along)
}

/// The angle of each point of a rim about its middle, counted on from `start`
/// at the first point to a full turn more at its return.
fn turned(mesh: &Mesh, rim: &[u32], start: f64) -> Vec<f64> {
    let [center, axis] = middle(mesh, rim);
    let mut total = start;
    let mut turns = vec![start];
    for i in 0..rim.len() {
        total += angle(at(mesh, rim, i) - center, at(mesh, rim, i + 1) - center, axis);
        turns.push(total);
    }
    turns
}

fn resolution(surface: &Surface) -> usize {
    let aperture = surface.aperture.as_ref();
    let radius = aperture.map_or(UNBOUNDED_RADIUS_MM, Aperture::max_radial_extent);
    let center = aperture.map_or(Vec2::zeros(), |a| Vec2::new(a.decenter_x_mm, a.decenter_y_mm));
    let mut curvature = surface.geometry.paraxial_curvature().abs();
    let base = surface.geometry.sag_gradient(center.x, center.y);
    if let Some((dx, dy)) = base {
        for direction in [Vec2::x(), -Vec2::x(), Vec2::y(), -Vec2::y()] {
            let step = radius * 0.75;
            let point = center + direction * step;
            if let Some((x, y)) = surface.geometry.sag_gradient(point.x, point.y) {
                curvature = curvature.max((x - dx).hypot(y - dy) / step);
            }
        }
    }
    let spacing = (8.0 * 0.015 / curvature).sqrt().min(8.0);
    (radius / spacing).ceil().clamp(1.0, 32.0) as usize
}

/// A triangulated aperture in the plane, about the aperture's own centre.
#[derive(Default)]
pub(crate) struct Layout {
    pub(crate) points: Vec<Vec2>,
    pub(crate) triangles: Vec<[u32; 3]>,
}

fn sample(surface: &Surface, segments: usize) -> Result<Mesh> {
    let aperture = aperture_of(surface);
    let subdivisions = if aperture.is_obscuration {
        2
    } else {
        segments.ilog2().min(3)
    };
    let layout = lay_out(&aperture, segments, (segments * 8).clamp(24, 128), subdivisions)?;
    lift(surface, &aperture, layout)
}

/// The aperture to draw: the surface's own, or a finite one where it has none.
pub(crate) fn aperture_of(surface: &Surface) -> Aperture {
    surface
        .aperture
        .clone()
        .unwrap_or_else(|| Aperture::circular(UNBOUNDED_RADIUS_MM))
}

/// Triangulates an aperture: `segments` rings or steps, `sectors` around a
/// round one, and `subdivisions` halvings of a polygon or an obscuration.
pub(crate) fn lay_out(aperture: &Aperture, segments: usize, sectors: usize, subdivisions: u32) -> Result<Layout> {
    if aperture.is_obscuration {
        return obscuration(&aperture.shape, sectors, subdivisions);
    }
    Ok(match &aperture.shape {
        ApertureShape::Circular { radius_mm } => polar(Vec2::repeat(*radius_mm), 0.0, segments, sectors),
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => polar(Vec2::new(*semi_axis_x_mm, *semi_axis_y_mm), 0.0, segments, sectors),
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => polar(
            Vec2::repeat(*outer_radius_mm),
            inner_radius_mm / outer_radius_mm,
            segments,
            sectors,
        ),
        ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        } => rectangle(Vec2::new(*half_width_mm, *half_height_mm), segments),
        ApertureShape::Polygonal { vertices } => {
            let points = vertices.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
            polygon(points, &[], subdivisions)?
        }
    })
}

/// The point of the surface over `(x, y)`, in its own frame.
pub(crate) fn on_surface(surface: &Surface, point: Vec2) -> Result<Vec3> {
    let z = surface
        .geometry
        .sag(point.x, point.y)
        .filter(|z| z.is_finite())
        .ok_or(Error::GeometryOutsideAperture)?;
    Ok(point.push(z))
}

/// Puts a triangulated aperture on its surface, in world coordinates.
pub(crate) fn lift(surface: &Surface, aperture: &Aperture, layout: Layout) -> Result<Mesh> {
    let center = Vec2::new(aperture.decenter_x_mm, aperture.decenter_y_mm);
    let vertices = layout
        .points
        .into_iter()
        .map(|point| {
            let local = on_surface(surface, point + center)?;
            let normal = surface
                .geometry
                .normal(&local)
                .filter(|n| n.iter().all(|v| v.is_finite()))
                .ok_or(Error::GeometryOutsideAperture)?;
            Ok(Vertex {
                position: surface.frame.to_global_point(local),
                normal: surface.frame.to_global_direction(normal),
            })
        })
        .collect::<Result<_>>()?;
    Ok(Mesh {
        vertices,
        triangles: layout.triangles,
        wall_start: None,
        back_start: None,
    })
}

fn rectangle(half: Vec2, n: usize) -> Layout {
    let mut layout = Layout::default();
    for y in 0..=n {
        for x in 0..=n {
            let uv = Vec2::new(x as f64, y as f64) * (2.0 / n as f64) - Vec2::repeat(1.0);
            layout.points.push(uv.component_mul(&half));
        }
    }
    let stride = (n + 1) as u32;
    for y in 0..n as u32 {
        for x in 0..n as u32 {
            let a = y * stride + x;
            let b = a + 1;
            let c = b + stride;
            let d = a + stride;
            layout.triangles.extend([[a, b, c], [a, c, d]]);
        }
    }
    layout
}

fn circle(axes: Vec2, sectors: usize) -> impl Iterator<Item = Vec2> {
    (0..sectors).map(move |i| {
        let (sine, cosine) = (TAU * i as f64 / sectors as f64).sin_cos();
        // Keep round-off on the clear side of a circular or elliptical rim.
        Vec2::new(cosine, sine).component_mul(&axes) * (1.0 - 4.0 * f64::EPSILON)
    })
}

fn polar(axes: Vec2, inner: f64, rings: usize, sectors: usize) -> Layout {
    let mut layout = Layout::default();
    let disk = inner == 0.0;
    if disk {
        layout.points.push(Vec2::zeros());
    }
    for ring in usize::from(disk)..=rings {
        let fraction = ring as f64 / rings as f64;
        let radius = if ring == 0 {
            inner * (1.0 + 8.0 * f64::EPSILON)
        } else {
            inner + (1.0 - inner) * fraction
        };
        let start = layout.points.len() as u32;
        layout.points.extend(circle(axes * radius, sectors));
        for i in 0..sectors as u32 {
            let a = start + i;
            let b = start + (i + 1) % sectors as u32;
            if disk && ring == 1 {
                layout.triangles.push([0, a, b]);
            } else if ring > 0 {
                let c = b - sectors as u32;
                let d = a - sectors as u32;
                layout.triangles.extend([[d, a, b], [d, b, c]]);
            }
        }
    }
    layout
}

fn obscuration(shape: &ApertureShape, sectors: usize, subdivisions: u32) -> Result<Layout> {
    let (rim, inner_disk): (Vec<Vec2>, Option<f64>) = match shape {
        ApertureShape::Circular { radius_mm } => (circle(Vec2::repeat(*radius_mm), sectors).collect(), None),
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => (
            circle(Vec2::new(*semi_axis_x_mm, *semi_axis_y_mm), sectors).collect(),
            None,
        ),
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => (
            circle(Vec2::repeat(*outer_radius_mm), sectors).collect(),
            Some(*inner_radius_mm),
        ),
        ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        } => (
            vec![
                Vec2::new(-half_width_mm, -half_height_mm),
                Vec2::new(*half_width_mm, -half_height_mm),
                Vec2::new(*half_width_mm, *half_height_mm),
                Vec2::new(-half_width_mm, *half_height_mm),
            ],
            None,
        ),
        ApertureShape::Polygonal { vertices } => (vertices.iter().map(|&(x, y)| Vec2::new(x, y)).collect(), None),
    };
    let radius = (rim.iter().map(Vec2::norm).fold(0.0, f64::max) * 1.2).max(UNBOUNDED_RADIUS_MM);
    let mut points: Vec<_> = circle(Vec2::repeat(radius), sectors).collect();
    points.extend(rim);
    let mut layout = polygon(points, &[sectors], subdivisions)?;
    if let Some(radius) = inner_disk {
        let disk = polar(Vec2::repeat(radius), 0.0, 4, sectors);
        let offset = layout.points.len() as u32;
        layout.points.extend(disk.points);
        layout
            .triangles
            .extend(disk.triangles.into_iter().map(|t| t.map(|i| i + offset)));
    }
    Ok(layout)
}

fn polygon(mut points: Vec<Vec2>, holes: &[usize], subdivisions: u32) -> Result<Layout> {
    let coords: Vec<_> = points.iter().flat_map(|point| [point.x, point.y]).collect();
    let indices = earcutr::earcut(&coords, holes, 2)
        .map_err(|error| Error::InvalidSurface(format!("polygon triangulation: {error}")))?;
    let mut triangles: Vec<_> = indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|&[a, b, c]| {
            let ccw = (points[b] - points[a]).perp(&(points[c] - points[a])) > 0.0;
            if ccw {
                [a as u32, b as u32, c as u32]
            } else {
                [a as u32, c as u32, b as u32]
            }
        })
        .collect();
    if triangles.is_empty() {
        return Err(Error::InvalidSurface("polygon has no area".into()));
    }
    for _ in 0..subdivisions {
        let mut midpoints = BTreeMap::new();
        let mut midpoint = |a: u32, b: u32| {
            *midpoints.entry((a.min(b), a.max(b))).or_insert_with(|| {
                let index = points.len() as u32;
                points.push((points[a as usize] + points[b as usize]) * 0.5);
                index
            })
        };
        triangles = triangles
            .into_iter()
            .flat_map(|[a, b, c]| {
                let (ab, bc, ca) = (midpoint(a, b), midpoint(b, c), midpoint(c, a));
                [[a, ab, ca], [ab, b, bc], [bc, c, ca], [ab, bc, ca]]
            })
            .collect();
    }
    Ok(Layout { points, triangles })
}
