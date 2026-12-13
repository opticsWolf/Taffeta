//! Ray-tube source-plane topology ([`TubeMesh`]) and mitred boundary margin
//! geometry.
//!
//! # Why tubes come from source topology
//!
//! Triangulating detector hits directly bridges holes, bores, and vignetted
//! gaps, smearing light into dark regions and depressing irradiance next to
//! cuts. Instead, [`TubeMesh`] records which rays are neighbours **at the
//! source** before tracing. At any detector surface, a triangle (ray tube) is
//! drawn only if all three of its corners arrive on the same sheet; any cut
//! tears the tubes crossing it so shadowed regions stay dark.
//!
//! # Source cell area (`A_src`) rule
//!
//! [`TubeMesh::source_areas`] assigns each vertex `v` the area it represents on
//! the source plane:
//!
//! - `1/3` of the source area of every incident triangle in the mesh, plus
//! - `1/2` of the source area of every incident boundary margin strip (half the
//!   triangle height over each boundary edge, mitred at corners).
//!
//! Because every triangle's area is split `1/3` to each of its three vertices
//! and every boundary margin strip's area is split `1/2` to each of its two
//! endpoints, `Σ A_src[v]` equals the exact total area of the source mesh plus
//! its mitred half-tube boundary margin. On an undistorted uniform source,
//! ray-tube energy plus margin energy therefore reproduces `hit_energy`
//! exactly up to floating-point rounding.

use std::f64::consts::{PI, TAU};

use rayon::prelude::*;
use spade::{DelaunayTriangulation, HasPosition, Point2, Triangulation};

use crate::error::{Error, Result};
use crate::types::Vec2;

/// Maximum ratio of a mitred corner offset to the larger adjacent margin width.
///
/// A 90° square corner needs `√2 ≈ 1.414`, and a 60° corner needs `2.0`. Beyond
/// `4.0` (corners sharper than ~29°), the mitre falls back to un-mitred
/// perpendicular offsets so sharp spikes cannot shoot out to infinity.
const MITRE_LIMIT: f64 = 4.0;

/// Minimum edge length (mm) below which a boundary edge is treated as
/// degenerate and skipped.
const EDGE_LEN_EPS: f64 = 1e-15;

/// Minimum determinant `|n1 × n2|` for intersecting two adjacent margin lines.
const MITRE_DET_EPS: f64 = 1e-6;

/// Signed area of 2-D triangle `(a, b, c)`: positive when counter-clockwise.
#[must_use]
#[inline]
pub(crate) fn signed_area(a: Vec2, b: Vec2, c: Vec2) -> f64 {
    0.5 * ((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x))
}

/// A mitred margin strip extending outward from boundary edge `(u, v)`.
///
/// The quad vertices in boundary order are `p_u -> p_v -> q_v -> q_u`, where
/// `p_u, p_v` lie on the boundary edge and `q_u, q_v` are the mitred outer
/// corners. If two adjacent concave mitres cross, `q_u == q_v` at the crossing
/// apex (a triangle).
#[derive(Debug, Clone, Copy)]
pub(crate) struct MarginStrip {
    pub u: u32,
    pub v: u32,
    pub p_u: Vec2,
    pub p_v: Vec2,
    pub q_v: Vec2,
    pub q_u: Vec2,
}

impl MarginStrip {
    /// Exact area of this margin strip, in mm².
    #[must_use]
    #[inline]
    pub(crate) fn area(&self) -> f64 {
        signed_area(self.p_u, self.p_v, self.q_v).abs() + signed_area(self.p_u, self.q_v, self.q_u).abs()
    }
}

/// Point with its original sample index for `spade` Delaunay triangulation.
#[derive(Debug, Clone, Copy)]
struct IndexedPoint {
    pos: Point2<f64>,
    index: u32,
}

impl HasPosition for IndexedPoint {
    type Scalar = f64;

    #[inline]
    fn position(&self) -> Point2<f64> {
        self.pos
    }
}

/// Ray-tube triangulation built from source-plane topology.
///
/// Each entry `[a, b, c]` in [`Self::triangles`] indexes into the matching
/// `&[RaySample]` slice (and source-coordinate slice).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TubeMesh {
    n_vertices: usize,
    triangles: Vec<[u32; 3]>,
    /// Precomputed undirected boundary edges `(u, v, opposite_w)` with `u < v`,
    /// sorted by `(u, v)`.
    boundary_edges: Vec<(u32, u32, u32)>,
    /// Grid dimensions `(nx, ny)` when built by [`Self::rectangular`] and not
    /// clipped by [`Self::retain`], so uniform rectangular grids use their exact
    /// Voronoi cell area `|u × v|` at every vertex (including the four corners).
    rect_dims: Option<(usize, usize)>,
}

impl TubeMesh {
    /// Triangulates a row-major `nx × ny` rectangular grid (`j` outer, `i`
    /// inner), matching `PupilPattern::Rectangular { x: nx, y: ny }.points()`.
    ///
    /// Each quad `(i, j)` is split into two counter-clockwise triangles
    /// `[v00, v10, v11]` and `[v00, v11, v01]`. If `nx < 2` or `ny < 2`, no
    /// triangles are formed.
    #[must_use]
    pub fn rectangular(nx: usize, ny: usize) -> Self {
        let n_vertices = nx.saturating_mul(ny);
        if nx < 2 || ny < 2 {
            return Self {
                n_vertices,
                triangles: Vec::new(),
                boundary_edges: Vec::new(),
                rect_dims: None,
            };
        }
        let mut triangles = Vec::with_capacity(2 * (nx - 1) * (ny - 1));
        let mut boundary_edges = Vec::with_capacity(2 * (nx - 1) + 2 * (ny - 1));
        for j in 0..(ny - 1) {
            for i in 0..(nx - 1) {
                #[allow(clippy::cast_possible_truncation)]
                let v00 = (j * nx + i) as u32;
                #[allow(clippy::cast_possible_truncation)]
                let v10 = (j * nx + i + 1) as u32;
                #[allow(clippy::cast_possible_truncation)]
                let v11 = ((j + 1) * nx + i + 1) as u32;
                #[allow(clippy::cast_possible_truncation)]
                let v01 = ((j + 1) * nx + i) as u32;
                triangles.push([v00, v10, v11]);
                triangles.push([v00, v11, v01]);
                if j == 0 {
                    boundary_edges.push((v00, v10, v11));
                }
                if j + 2 == ny {
                    boundary_edges.push((v01, v11, v00));
                }
                if i == 0 {
                    boundary_edges.push((v00, v01, v11));
                }
                if i + 2 == nx {
                    boundary_edges.push((v10, v11, v00));
                }
            }
        }
        boundary_edges.sort_unstable_by_key(|&(u, v, _)| (u, v));
        Self {
            n_vertices,
            triangles,
            boundary_edges,
            rect_dims: Some((nx, ny)),
        }
    }

    /// Triangulates a hexapolar grid with `rings` concentric rings around the
    /// centre, matching `PupilPattern::Hexapolar { rings }.points()`.
    ///
    /// Vertex `0` is the centre; ring `r` (`1..=rings`) has `6r` vertices with
    /// even rings offset by half an angular step (`π / (6r)`). Ring `1` fans
    /// from the centre, and each annulus from ring `r` to ring `r + 1` is
    /// connected by a monotone angular zipper producing `6r + 6(r + 1)`
    /// counter-clockwise triangles.
    #[must_use]
    pub fn hexapolar(rings: usize) -> Self {
        let n_vertices = 1 + 3 * rings * (rings + 1);
        if rings == 0 {
            return Self {
                n_vertices,
                triangles: Vec::new(),
                boundary_edges: Vec::new(),
                rect_dims: None,
            };
        }
        // Centre fan: 6 triangles; ring r -> r+1: 6r + 6(r+1) = 12r + 6 triangles.
        // Total = 6 * rings^2.
        let mut triangles = Vec::with_capacity(6 * rings * rings);
        let mut boundary_edges = Vec::with_capacity(6 * rings);

        // Centre (vertex 0) to ring 1 (vertices 1..=6).
        for k in 0..6_u32 {
            let v1 = 1 + k;
            let v2 = 1 + (k + 1) % 6;
            triangles.push([0, v1, v2]);
            if rings == 1 {
                let (u, v) = if v1 < v2 { (v1, v2) } else { (v2, v1) };
                boundary_edges.push((u, v, 0));
            }
        }

        // Annulus r -> r + 1.
        for r in 1..rings {
            let is_outermost = r + 1 == rings;
            let n_in = 6 * r;
            let n_out = 6 * (r + 1);
            let start_in = 1 + 3 * (r - 1) * r;
            let start_out = 1 + 3 * r * (r + 1);
            #[allow(clippy::cast_precision_loss)]
            let offset_in = if r % 2 == 0 { PI / n_in as f64 } else { 0.0 };
            #[allow(clippy::cast_precision_loss)]
            let offset_out = if (r + 1) % 2 == 0 { PI / n_out as f64 } else { 0.0 };

            let angle_in = |i: usize| -> f64 {
                #[allow(clippy::cast_precision_loss)]
                {
                    offset_in + TAU * i as f64 / n_in as f64
                }
            };
            let angle_out = |j: usize| -> f64 {
                #[allow(clippy::cast_precision_loss)]
                {
                    offset_out + TAU * j as f64 / n_out as f64
                }
            };

            let mut i = 0_usize;
            let mut j = 0_usize;
            while i < n_in || j < n_out {
                #[allow(clippy::cast_possible_truncation)]
                let vi = (start_in + i % n_in) as u32;
                #[allow(clippy::cast_possible_truncation)]
                let vj = (start_out + j % n_out) as u32;

                let advance_out = if i == n_in {
                    true
                } else if j == n_out {
                    false
                } else {
                    angle_out(j + 1) <= angle_in(i + 1)
                };

                if advance_out {
                    #[allow(clippy::cast_possible_truncation)]
                    let vj_next = (start_out + (j + 1) % n_out) as u32;
                    triangles.push([vi, vj, vj_next]);
                    if is_outermost {
                        let (u, v) = if vj < vj_next { (vj, vj_next) } else { (vj_next, vj) };
                        boundary_edges.push((u, v, vi));
                    }
                    j += 1;
                } else {
                    #[allow(clippy::cast_possible_truncation)]
                    let vi_next = (start_in + (i + 1) % n_in) as u32;
                    triangles.push([vi, vj, vi_next]);
                    i += 1;
                }
            }
        }

        boundary_edges.sort_unstable_by_key(|&(u, v, _)| (u, v));
        Self {
            n_vertices,
            triangles,
            boundary_edges,
            rect_dims: None,
        }
    }

    /// Builds a tube mesh from an explicit triangle list, validating that every
    /// vertex index is strictly less than `n_vertices`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any triangle references a vertex index
    /// `>= n_vertices`.
    pub fn from_triangles(n_vertices: usize, triangles: Vec<[u32; 3]>) -> Result<Self> {
        for (ti, &[a, b, c]) in triangles.iter().enumerate() {
            if a as usize >= n_vertices || b as usize >= n_vertices || c as usize >= n_vertices {
                return Err(Error::InvalidParameter(format!(
                    "triangle {ti} [{a}, {b}, {c}] exceeds vertex count {n_vertices}"
                )));
            }
        }
        let mut boundary_edges = find_boundary_edges(&triangles, n_vertices);
        boundary_edges.sort_unstable_by_key(|&(u, v, _)| (u, v));
        Ok(Self {
            n_vertices,
            triangles,
            boundary_edges,
            rect_dims: None,
        })
    }

    /// Builds a Delaunay triangulation of arbitrary 2-D source points (such as
    /// Sobol or quasi-random pupil samples).
    ///
    /// If fewer than 3 points are supplied, returns an empty mesh with
    /// `n_vertices == points.len()`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any point has a non-finite coordinate or
    /// if `points.len()` exceeds `u32::MAX`.
    pub fn delaunay(points: &[Vec2]) -> Result<Self> {
        Self::delaunay_filtered(points, None)
    }

    /// Builds a Delaunay triangulation of 2-D source points clipped to a disc
    /// of `radius` centred at `center`, dropping any triangle whose
    /// circumcentre lies outside the disc.
    ///
    /// Dropping triangles whose circumcentre falls outside the pupil disc
    /// prevents thin, long sliver triangles from bridging across concave rim
    /// gaps on quasi-random (e.g. Sobol) pupil patterns.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `center` or any point is non-finite,
    /// `radius` is not finite and positive, or `points.len()` exceeds
    /// `u32::MAX`.
    pub fn delaunay_in_disc(points: &[Vec2], center: Vec2, radius: f64) -> Result<Self> {
        if !(center.x.is_finite() && center.y.is_finite()) {
            return Err(Error::InvalidParameter("disc centre must be finite".into()));
        }
        if !(radius.is_finite() && radius > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "disc radius must be finite and positive, got {radius}"
            )));
        }
        Self::delaunay_filtered(points, Some((center, radius)))
    }

    /// Shared Delaunay triangulation helper with optional circumcentre disc
    /// filter.
    fn delaunay_filtered(points: &[Vec2], disc: Option<(Vec2, f64)>) -> Result<Self> {
        let n_vertices = points.len();
        if u32::try_from(n_vertices).is_err() {
            return Err(Error::InvalidParameter(format!(
                "vertex count {n_vertices} exceeds u32::MAX"
            )));
        }
        for (i, p) in points.iter().enumerate() {
            if !(p.x.is_finite() && p.y.is_finite()) {
                return Err(Error::InvalidParameter(format!(
                    "source point {i} has non-finite coordinates ({}, {})",
                    p.x, p.y
                )));
            }
        }
        if n_vertices < 3 {
            return Ok(Self {
                n_vertices,
                triangles: Vec::new(),
                boundary_edges: Vec::new(),
                rect_dims: None,
            });
        }

        let indexed: Vec<IndexedPoint> = points
            .iter()
            .enumerate()
            .map(|(i, p)| {
                #[allow(clippy::cast_possible_truncation)]
                IndexedPoint {
                    pos: Point2::new(p.x, p.y),
                    index: i as u32,
                }
            })
            .collect();

        let tri = DelaunayTriangulation::<IndexedPoint>::bulk_load(indexed)
            .map_err(|e| Error::InvalidParameter(format!("Delaunay triangulation failed: {e}")))?;

        let mut triangles = Vec::with_capacity(tri.num_inner_faces());
        for face in tri.inner_faces() {
            if let Some((center, radius)) = disc {
                let cc = face.circumcenter();
                let dx = cc.x - center.x;
                let dy = cc.y - center.y;
                if dx * dx + dy * dy > radius * radius {
                    continue;
                }
            }
            let [v0, v1, v2] = face.vertices();
            let a = v0.data().index;
            let b = v1.data().index;
            let c = v2.data().index;
            if signed_area(points[a as usize], points[b as usize], points[c as usize]) < 0.0 {
                triangles.push([a, c, b]);
            } else {
                triangles.push([a, b, c]);
            }
        }

        let mut boundary_edges = find_boundary_edges(&triangles, n_vertices);
        boundary_edges.sort_unstable_by_key(|&(u, v, _)| (u, v));
        Ok(Self {
            n_vertices,
            triangles,
            boundary_edges,
            rect_dims: None,
        })
    }

    /// Number of vertices the mesh indexes into.
    #[must_use]
    #[inline]
    pub fn n_vertices(&self) -> usize {
        self.n_vertices
    }

    /// The source-plane triangles `[a, b, c]`.
    #[must_use]
    #[inline]
    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }

    /// Precomputed undirected boundary edges `(u, v, opposite_w)` with `u < v`.
    #[must_use]
    #[inline]
    pub(crate) fn boundary_edges(&self) -> &[(u32, u32, u32)] {
        &self.boundary_edges
    }

    /// Drops every triangle that touches an excluded vertex (`mask[v] == false`
    /// or `v >= mask.len()`).
    ///
    /// Vertex indices are preserved so the mesh remains aligned with its
    /// original sample slice. Use this to clip a [`TubeMesh::rectangular`] grid
    /// to a circular pupil disc.
    pub fn retain(&mut self, mask: &[bool]) {
        self.triangles.retain(|&[a, b, c]| {
            mask.get(a as usize).copied().unwrap_or(false)
                && mask.get(b as usize).copied().unwrap_or(false)
                && mask.get(c as usize).copied().unwrap_or(false)
        });
        self.boundary_edges = find_boundary_edges(&self.triangles, self.n_vertices);
        self.boundary_edges.sort_unstable_by_key(|&(u, v, _)| (u, v));
        self.rect_dims = None;
    }

    /// Consuming form of [`Self::retain`].
    #[must_use]
    pub fn retained(mut self, mask: &[bool]) -> Self {
        self.retain(mask);
        self
    }

    /// Exact Voronoi cell area `|u × v|` if this mesh is an unclipped
    /// [`Self::rectangular`] grid and `source_points` form a uniform
    /// parallelogram lattice, or `None` otherwise.
    #[must_use]
    pub(crate) fn uniform_rect_cell_area(&self, source_points: &[Vec2]) -> Option<f64> {
        let (nx, ny) = self.rect_dims?;
        if nx < 2 || ny < 2 || source_points.len() < nx * ny {
            return None;
        }
        let p00 = source_points[0];
        let u = source_points[1] - p00;
        let v = source_points[nx] - p00;
        let area = (u.x * v.y - u.y * v.x).abs();
        if !(area.is_finite() && area > 0.0) {
            return None;
        }
        let scale = u.norm().max(v.norm()).max(1.0);
        let tol = 1e-11 * scale;
        for j in 0..ny {
            #[allow(clippy::cast_precision_loss)]
            let jf = j as f64;
            let row_base = p00 + v * jf;
            for i in 0..nx {
                #[allow(clippy::cast_precision_loss)]
                let expected = row_base + u * i as f64;
                let actual = source_points[j * nx + i];
                if (actual.x - expected.x).abs() > tol || (actual.y - expected.y).abs() > tol {
                    return None;
                }
            }
        }
        Some(area)
    }

    /// Computes each vertex's source cell area `A_src` in mm².
    ///
    /// For an unclipped uniform [`Self::rectangular`] grid, every vertex gets
    /// its exact Voronoi cell area `|u × v|`. For general meshes, each triangle
    /// contributes `1/3` of its source area to each of its three corners, and
    /// each boundary edge's mitred half-tube margin strip contributes `1/2` of
    /// its source area to each of its two endpoints. Vertices with no incident
    /// triangles receive `0.0`.
    ///
    /// # Panics
    /// Does not panic: if `source_points.len() < self.n_vertices()`, triangles
    /// referencing out-of-range vertices are ignored.
    #[must_use]
    pub fn source_areas(&self, source_points: &[Vec2]) -> Vec<f64> {
        if let Some(cell_area) = self.uniform_rect_cell_area(source_points) {
            return vec![cell_area; self.n_vertices];
        }
        let mut areas = vec![0.0_f64; self.n_vertices];
        if source_points.len() < self.n_vertices || self.triangles.is_empty() {
            return areas;
        }

        let mut all_valid = true;
        for &[a, b, c] in &self.triangles {
            let area = signed_area(
                source_points[a as usize],
                source_points[b as usize],
                source_points[c as usize],
            )
            .abs();
            if area <= 0.0 {
                all_valid = false;
                continue;
            }
            let third = area / 3.0;
            areas[a as usize] += third;
            areas[b as usize] += third;
            areas[c as usize] += third;
        }

        let strips = if all_valid {
            margin_strips_from_edges(&self.boundary_edges, source_points)
        } else {
            let valid_tris: Vec<[u32; 3]> = self
                .triangles
                .iter()
                .copied()
                .filter(|&[a, b, c]| {
                    signed_area(
                        source_points[a as usize],
                        source_points[b as usize],
                        source_points[c as usize],
                    )
                    .abs()
                        > 0.0
                })
                .collect();
            boundary_margin_strips(&valid_tris, source_points)
        };
        for strip in &strips {
            let half = 0.5 * strip.area();
            areas[strip.u as usize] += half;
            areas[strip.v as usize] += half;
        }

        areas
    }
}

/// An undirected boundary edge `(u, v)` with its margin width `d` (half the
/// incident triangle's height over `(u, v)`) and outward unit normal `n_out`.
#[derive(Debug, Clone, Copy)]
struct BoundaryEdge {
    u: u32,
    v: u32,
    d: f64,
    n_out: Vec2,
}

/// Finds every undirected boundary edge `(u, v, opposite_w)` belonging to
/// exactly one triangle in `triangles`, using an O(V + T) vertex-bucketed pass.
pub(crate) fn find_boundary_edges(triangles: &[[u32; 3]], n_verts: usize) -> Vec<(u32, u32, u32)> {
    find_boundary_edges_iter(triangles.len(), triangles.iter().copied(), n_verts)
}

/// Finds every undirected boundary edge `(u, v, opposite_w)` from an exact-size
/// cloneable iterator of triangles `[a, b, c]`, using compact `u32` offsets.
///
/// For large meshes (`n_tris >= 4096`), partitions the vertex range `0..n_verts`
/// into 4 fixed bands and processes them in parallel so each band's scatter
/// table fits in L2 cache and the output order is bit-identical regardless of
/// thread count.
pub(crate) fn find_boundary_edges_iter<I>(n_tris: usize, triangles: I, n_verts: usize) -> Vec<(u32, u32, u32)>
where
    I: Iterator<Item = [u32; 3]> + Clone + Sync,
{
    if n_tris == 0 || n_verts == 0 {
        return Vec::new();
    }

    const PARALLEL_BANDS: usize = 8;
    if n_tris >= 4096 && n_verts >= PARALLEL_BANDS * 16 {
        let band_size = n_verts.div_ceil(PARALLEL_BANDS);
        let band_results: Vec<Vec<(u32, u32, u32)>> = (0..PARALLEL_BANDS)
            .into_par_iter()
            .map(|band| {
                let u_lo = band * band_size;
                let u_hi = (u_lo + band_size).min(n_verts);
                if u_lo >= u_hi {
                    return Vec::new();
                }
                find_boundary_edges_band(triangles.clone(), u_lo, u_hi)
            })
            .collect();
        let total_edges: usize = band_results.iter().map(Vec::len).sum();
        let mut edges = Vec::with_capacity(total_edges);
        for part in band_results {
            edges.extend(part);
        }
        return edges;
    }

    find_boundary_edges_band(triangles, 0, n_verts)
}

/// Extracts boundary edges whose smaller endpoint `u = min(a, b)` lies in
/// `[u_lo, u_hi)`.
fn find_boundary_edges_band<I>(triangles: I, u_lo: usize, u_hi: usize) -> Vec<(u32, u32, u32)>
where
    I: Iterator<Item = [u32; 3]> + Clone,
{
    let band_len = u_hi - u_lo;
    #[allow(clippy::cast_possible_truncation)]
    let lo_u32 = u_lo as u32;
    #[allow(clippy::cast_possible_truncation)]
    let hi_u32 = u_hi as u32;

    // Pass 1: count half-edges bucketed by `u = min(a, b)` in `[u_lo, u_hi)`.
    let mut offsets = vec![0_u32; band_len + 1];
    for [a, b, c] in triangles.clone() {
        let u0 = a.min(b);
        if u0 >= lo_u32 && u0 < hi_u32 {
            offsets[(u0 - lo_u32) as usize + 1] += 1;
        }
        let u1 = b.min(c);
        if u1 >= lo_u32 && u1 < hi_u32 {
            offsets[(u1 - lo_u32) as usize + 1] += 1;
        }
        let u2 = c.min(a);
        if u2 >= lo_u32 && u2 < hi_u32 {
            offsets[(u2 - lo_u32) as usize + 1] += 1;
        }
    }

    // In-place exclusive prefix sum into `offsets`.
    let mut running = 0_u32;
    for slot in &mut offsets[1..] {
        running += *slot;
        *slot = running;
    }
    let total = running as usize;
    if total == 0 {
        return Vec::new();
    }

    // Pass 2: scatter `(v = max(a, b), opposite_w)` into per-vertex buckets.
    let mut cursor = offsets[..band_len].to_vec();
    let mut entries = vec![(0_u32, 0_u32); total];
    let mut push_edge = |a: u32, b: u32, w: u32| {
        let (u, v) = if a < b { (a, b) } else { (b, a) };
        if u >= lo_u32 && u < hi_u32 {
            let slot = &mut cursor[(u - lo_u32) as usize];
            entries[*slot as usize] = (v, w);
            *slot += 1;
        }
    };
    for [a, b, c] in triangles {
        push_edge(a, b, c);
        push_edge(b, c, a);
        push_edge(c, a, b);
    }

    // Pass 3: within each tiny bucket (~3 entries), find `v` appearing once.
    let mut edges = Vec::new();
    for local_u in 0..band_len {
        let start = offsets[local_u] as usize;
        let end = offsets[local_u + 1] as usize;
        if start == end {
            continue;
        }
        let bucket = &entries[start..end];
        for (i, &(v, w)) in bucket.iter().enumerate() {
            let mut dup = false;
            for (j, &(v2, _)) in bucket.iter().enumerate() {
                if i != j && v == v2 {
                    dup = true;
                    break;
                }
            }
            if !dup {
                #[allow(clippy::cast_possible_truncation)]
                edges.push(((u_lo + local_u) as u32, v, w));
            }
        }
    }
    edges
}

/// Constructs mitred half-tube margin strips from pre-extracted boundary edges
/// `(u, v, opposite_w)` evaluated at `points`.
pub(crate) fn margin_strips_from_edges(edges: &[(u32, u32, u32)], points: &[Vec2]) -> Vec<MarginStrip> {
    if edges.is_empty() {
        return Vec::new();
    }

    let mut boundary_edges = Vec::with_capacity(edges.len());
    for &(u, v, w) in edges {
        let p_u = points[u as usize];
        let p_v = points[v as usize];
        let p_w = points[w as usize];
        let e = p_v - p_u;
        let len = e.norm();
        if len > EDGE_LEN_EPS {
            let area = signed_area(p_u, p_v, p_w).abs();
            let d = area / len; // = 0.5 * height
            if d > 0.0 {
                let mut n_out = Vec2::new(e.y, -e.x) / len;
                if (p_w - p_u).dot(&n_out) > 0.0 {
                    n_out = -n_out;
                }
                boundary_edges.push(BoundaryEdge { u, v, d, n_out });
            }
        }
    }

    if boundary_edges.is_empty() {
        return Vec::new();
    }

    // Group incident boundary edges by vertex to compute mitred corner offsets.
    let mut incidence = Vec::with_capacity(boundary_edges.len() * 2);
    for (ei, edge) in boundary_edges.iter().enumerate() {
        incidence.push((edge.u, ei));
        incidence.push((edge.v, ei));
    }
    incidence.sort_unstable_by_key(|&(v, _)| v);

    // Default outer endpoints are un-mitred offsets `p + d * n_out`.
    let mut outer_u: Vec<Vec2> = boundary_edges
        .iter()
        .map(|e| points[e.u as usize] + e.n_out * e.d)
        .collect();
    let mut outer_v: Vec<Vec2> = boundary_edges
        .iter()
        .map(|e| points[e.v as usize] + e.n_out * e.d)
        .collect();

    let mut pos = 0;
    while pos < incidence.len() {
        let vert = incidence[pos].0;
        let mut end = pos + 1;
        while end < incidence.len() && incidence[end].0 == vert {
            end += 1;
        }
        if end - pos == 2 {
            let e1_idx = incidence[pos].1;
            let e2_idx = incidence[pos + 1].1;
            let e1 = boundary_edges[e1_idx];
            let e2 = boundary_edges[e2_idx];
            if let Some(delta) = mitre_offset(e1.n_out, e1.d, e2.n_out, e2.d) {
                let q = points[vert as usize] + delta;
                if e1.u == vert {
                    outer_u[e1_idx] = q;
                } else {
                    outer_v[e1_idx] = q;
                }
                if e2.u == vert {
                    outer_u[e2_idx] = q;
                } else {
                    outer_v[e2_idx] = q;
                }
            }
        }
        pos = end;
    }

    // Build final strips, guarding against concave bowtie inversions.
    let mut strips = Vec::with_capacity(boundary_edges.len());
    for (ei, edge) in boundary_edges.iter().enumerate() {
        let p_u = points[edge.u as usize];
        let p_v = points[edge.v as usize];
        let mut q_u = outer_u[ei];
        let mut q_v = outer_v[ei];

        // If two adjacent concave mitres crossed past each other, collapse the
        // outer edge to their intersection apex (or fall back to un-mitred).
        if (q_v - q_u).dot(&(p_v - p_u)) < 0.0 {
            if let Some(apex) = intersect_segments(p_u, q_u, p_v, q_v) {
                q_u = apex;
                q_v = apex;
            } else {
                q_u = p_u + edge.n_out * edge.d;
                q_v = p_v + edge.n_out * edge.d;
            }
        }

        strips.push(MarginStrip {
            u: edge.u,
            v: edge.v,
            p_u,
            p_v,
            q_v,
            q_u,
        });
    }

    strips
}

/// Extracts every boundary edge (an undirected edge belonging to exactly one
/// triangle in `triangles`) and constructs its mitred half-tube margin strip.
///
/// Both [`TubeMesh::source_areas`] and the ray-tube estimator call this helper
/// so source-plane and detector-plane margins obey the exact same geometry.
pub(crate) fn boundary_margin_strips(triangles: &[[u32; 3]], points: &[Vec2]) -> Vec<MarginStrip> {
    let edges = find_boundary_edges(triangles, points.len());
    margin_strips_from_edges(&edges, points)
}

/// Solves `Δ · n1 = d1`, `Δ · n2 = d2` for the mitre corner offset `Δ`.
///
/// Returns `None` if the corner is too sharp (`|Δ| > MITRE_LIMIT * max(d1, d2)`)
/// or nearly antiparallel, signalling the caller to keep un-mitred offsets.
fn mitre_offset(n1: Vec2, d1: f64, n2: Vec2, d2: f64) -> Option<Vec2> {
    let det = n1.x * n2.y - n1.y * n2.x;
    if det.abs() > MITRE_DET_EPS {
        let delta = Vec2::new((d1 * n2.y - d2 * n1.y) / det, (n1.x * d2 - n2.x * d1) / det);
        let limit = MITRE_LIMIT * d1.max(d2);
        if delta.norm() <= limit {
            return Some(delta);
        }
        return None;
    }
    if n1.dot(&n2) > 0.0 {
        // Nearly collinear boundary edges: average the two parallel offsets.
        return Some((n1 * d1 + n2 * d2) * 0.5);
    }
    None
}

/// Intersects segments `a0 -> a1` and `b0 -> b1`, returning the point if both
/// parameters lie in `(0, 1)`.
fn intersect_segments(a0: Vec2, a1: Vec2, b0: Vec2, b1: Vec2) -> Option<Vec2> {
    let da = a1 - a0;
    let db = b1 - b0;
    let denom = da.x * db.y - da.y * db.x;
    if denom.abs() <= 1e-15 {
        return None;
    }
    let diff = b0 - a0;
    let t = (diff.x * db.y - diff.y * db.x) / denom;
    let s = (diff.x * da.y - diff.y * da.x) / denom;
    if t > 0.0 && t < 1.0 && s > 0.0 && s < 1.0 {
        Some(a0 + da * t)
    } else {
        None
    }
}
