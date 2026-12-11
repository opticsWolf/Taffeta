//! A bounding-volume hierarchy over a scene's surfaces.
//!
//! [`Scene::nearest`](crate::Scene::nearest) has to answer "which surface does
//! this ray meet first" for every ray of every branch, and the linear scan
//! behind [`LinearScan`](crate::scene::LinearScan) answers it by intersecting
//! every surface. That is the whole cost of a scene with more than a handful of
//! surfaces: the four edge walls of a slab ([`EdgeWalls`](crate::EdgeWalls))
//! cost about 12 % on the expansion fixture, and a 40-mirror
//! [`CascadeBuilder`](crate::CascadeBuilder) cascade pays 40 intersections per
//! hit.
//!
//! This module fills the [`BroadPhase`] seam with a binary bounding-volume
//! hierarchy of axis-aligned boxes: one leaf per surface, inner nodes that are
//! the union of their children, and a query that walks the tree front to back
//! and stops as soon as the next box begins beyond the best hit in hand.
//!
//! # Why a BVH rather than a grid or a BSP
//!
//! A waveguide scene is the awkward case for a uniform grid: the surfaces are
//! *large* and overlap almost everywhere. The two faces of a slab each span the
//! whole plate, so every cell would hold both of them plus every mirror between
//! them — the grid would degenerate into the linear scan with extra
//! bookkeeping. A BVH adapts to that: it splits where the centroids are dense,
//! and a slab full of mirrors becomes a shallow chain of nodes. A BSP would
//! work but needs a clipping pass per surface; boxes need one interval test per
//! axis. A surface-area-heuristic split would build a slightly better tree than
//! the median split used here, but scenes are small (tens of surfaces, built
//! once) and the tree is not the hot path — the intersections are.
//!
//! # The bounds
//!
//! [`surface_bounds`] builds each surface's world box from its geometry, frame
//! and aperture:
//!
//! - a plane bounded by its aperture is a thin box: the aperture's footprint in
//!   local (x, y) plus the sag of the shape over it;
//! - a curved surface gets the hull of the sag sampled over that footprint,
//!   widened by `1.5 × max|∇z| × sample spacing`, so the box covers the sag
//!   *between* samples and not only at them;
//! - a surface without an aperture — or one whose shape is undefined somewhere
//!   inside it — has no bound worth the name and goes on the "always test" list,
//!   which every ray sees.
//!
//! The sampled hull is the one place where a box is not derived in closed form:
//! no [`Geometry`] promises a curvature bound, so the
//! margin is a first-order estimate from the sampled
//! [`sag_gradient`](taffeta_core::Geometry::sag_gradient). It is exact for a
//! plane and comfortable for a conic or an asphere over the apertures the
//! builders make; `tests/broad_phase.rs` checks every box against a far denser
//! sample of the surface it bounds. A freeform with structure finer than the
//! 33 × 33 sample grid would need a margin the sample grid cannot see, so it
//! wants the linear scan — which is why that stays selectable. A loose box only
//! makes the search less selective; only a box smaller than its surface could
//! make it wrong.
//!
//! # Choosing the search
//!
//! The hierarchy is the default. A [`Scene`](crate::Scene) builds one at its
//! first query once it has [`DEFAULT_MIN_SURFACES`] surfaces, and
//! [`Scene::push`](crate::Scene::push) empties it, so the next query rebuilds
//! over the grown scene rather than answering for a surface the tree never saw.
//! A `Plate` or `Cascade` with a detector pushed on afterwards is therefore
//! indexed correctly with no extra call.
//! [`Scene::build_bvh`](crate::Scene::build_bvh) builds it eagerly, and
//! [`Scene::use_linear_scan`](crate::Scene::use_linear_scan) pins the reference
//! scan.
//!
//! A leaf is entered as the union of its surfaces' boxes, and then tests each
//! surface's own box: a large box beside a small one is then one slab test rather
//! than an intersection the ray could never have made. `tests/broad_phase.rs`
//! keeps the tree and the reference scan in agreement on the ledger, bit for bit.
//!
//! A box that spans the scene is not indexed at all. The four edge walls of a
//! 170 mm cascade each enclose every mirror, so every node above them is as large
//! as the cascade, nothing below them can be pruned, and every query walks that
//! whole arm; a box more than twice the scene's typical box is
//! therefore kept in an edge list and tested on its own after the tree, one slab
//! across the surface. That is what the walls of a big cascade cost:
//! measured in `docs/milestone-2-report.md` §10.1, nothing outside the run-to-run
//! spread of the trace, against 24 to 41 % while they were indexed.
//!
//! The hierarchy falls back to the linear scan below [`DEFAULT_MIN_SURFACES`]
//! surfaces, because a tree costs more than it saves there: the crossover was
//! re-measured after the leaf box test and is seven surfaces, level to 0.95× below
//! it, 1.13× at seven and 9.1× at sixty-three
//! (`docs/milestone-2-report.md` §10.2). The linear scan is always available, and
//! always the definition of the right answer.

use taffeta_core::aperture::ApertureShape;
use taffeta_core::{Aperture, Geometry, Ray, SurfaceHit, Vec3};

use crate::error::Result;
use crate::scene::{BroadPhase, SceneSurface, consider, nearest_in};

/// Samples per axis used to hull the sag of a curved surface.
const SAMPLES: usize = 33;
/// Slack on every local face of a box, relative to the footprint, mm.
const PAD_REL: f64 = 1e-9;
/// Factor on the slope margin, so a surface steeper between two samples than at
/// them is still covered.
const MARGIN_FACTOR: f64 = 1.5;
/// Surfaces per leaf.
///
/// Two, not four: a leaf of two prunes between two surfaces rather than four,
/// and on the 40-mirror cascade that is worth about 10 % (measured in
/// `docs/milestone-2-report.md` §7). A leaf of one is the same cost plus another
/// node test, so this is the small end of the useful range.
const LEAF_SIZE: usize = 2;
/// Deepest a node may be split. A median split gives `⌈log₂ n⌉` levels, so this
/// only bounds the query stack for a scene of absurd size.
const MAX_DEPTH: u32 = 32;
/// How much longer than the scene's typical box a box may be and still be
/// indexed.
///
/// A box that spans the scene — the four edge walls of a 170 mm cascade each
/// enclose every mirror — makes every node above it as large as the scene, so
/// nothing below it can be pruned and every query walks that whole arm. Past
/// this ratio the box is not indexed at all and is tested on its own after the
/// tree ([`Bvh::wide`]), which is one slab test per query and leaves the tree as
/// tight as if the surface were not there.
const SPAN_RATIO: f64 = 2.0;
/// One stack slot per level, plus the two children a pop pushes and slack.
const MAX_STACK: usize = MAX_DEPTH as usize + 4;

/// Surfaces below which the linear scan beats the hierarchy.
///
/// Every surface is one box test in the tree and one intersection in the scan, and
/// a walk also costs a node test, so a tree only pays for itself above a size
/// worth measuring. Re-measured on 2026-12-11 after the leaf box test, interleaved
/// runs of scan against tree on the same rays (`docs/milestone-2-report.md` §10.2)
/// — the crate traces in parallel, so that is where the crossover is read: three
/// surfaces 0.94–0.99× (the expansion fixture is 6 % slower on the tree), four
/// 0.95–0.97×, five 1.00–1.03×, six 1.02–1.04×, seven 1.13× (the rimmed plate) to
/// 1.20×, eleven 1.66×, and 9.1× at sixty-three. The knee is at seven, so seven
/// is the threshold: the smallest scene on which every run has the tree clearly
/// ahead instead of level with the scan.
///
/// Under one thread the crossover is lower — three surfaces level, four ahead by
/// 1.20× — because a single core has the whole cache to itself. It is recorded in
/// that section; the default follows the parallel numbers, which is how the crate
/// is traced.
pub const DEFAULT_MIN_SURFACES: usize = 7;

/// An axis-aligned bounding box in world millimetres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Aabb {
    /// Corner with the smallest coordinate on each axis, mm.
    pub min: Vec3,
    /// Corner with the largest coordinate on each axis, mm.
    pub max: Vec3,
}

impl Aabb {
    /// A box that contains nothing, ready for [`Aabb::union`].
    #[must_use]
    fn empty() -> Self {
        Self { min: Vec3::repeat(f64::INFINITY), max: Vec3::repeat(f64::NEG_INFINITY) }
    }

    /// The smallest box containing every point, or `None` if there is none or
    /// one of them is not finite.
    #[must_use]
    pub fn from_points(points: impl IntoIterator<Item = Vec3>) -> Option<Self> {
        let mut hull = Self::empty();
        let mut any = false;
        for point in points {
            if !point.iter().all(|coordinate| coordinate.is_finite()) {
                return None;
            }
            hull = hull.union(Self { min: point, max: point });
            any = true;
        }
        any.then_some(hull)
    }

    /// The smallest box containing both.
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self { min: self.min.inf(&other.min), max: self.max.sup(&other.max) }
    }

    /// Whether the box holds no point at all: one `min` above its `max` is
    /// enough.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        (0..3).any(|axis| self.min[axis] > self.max[axis])
    }

    /// The box's centre.
    #[must_use]
    pub fn center(&self) -> Vec3 {
        (self.min + self.max) * 0.5
    }

    /// Edge lengths along x, y and z, mm.
    #[must_use]
    pub fn extent(&self) -> Vec3 {
        self.max - self.min
    }

    /// Whether `point` lies in the box, edges included.
    #[must_use]
    pub fn contains(&self, point: Vec3) -> bool {
        (0..3).all(|axis| point[axis] >= self.min[axis] && point[axis] <= self.max[axis])
    }

    /// Where the ray enters the box, if it meets it at a parameter of at least
    /// `t_min`.
    ///
    /// This is the slab test, made exact at the edges: an axis whose direction
    /// component is zero constrains nothing when the origin lies inside that
    /// slab and rejects the box when it does not, so a ray running exactly
    /// along a face of the box — the grazing ray that the thin box of a plane
    /// makes common — is never falsely rejected. The return value is the
    /// parameter at which the ray is inside every slab, floored at `t_min`,
    /// which is what makes it usable both as a front-to-back ordering key and
    /// as the prune test against a hit already in hand.
    #[must_use]
    pub fn ray_entry(&self, ray: &Ray, t_min: f64) -> Option<f64> {
        self.entry(ray, &Reciprocal::new(ray), t_min)
    }

    /// [`Aabb::ray_entry`] with the ray's reciprocals already in hand, which is
    /// how a query walks a whole tree without a division per node.
    #[must_use]
    fn entry(&self, ray: &Ray, reciprocal: &Reciprocal, t_min: f64) -> Option<f64> {
        let mut near = f64::NEG_INFINITY;
        let mut far = f64::INFINITY;
        for axis in 0..3 {
            let origin = ray.origin[axis];
            if reciprocal.parallel[axis] {
                if origin < self.min[axis] || origin > self.max[axis] {
                    return None;
                }
                continue;
            }
            let inverse = reciprocal.inverse[axis];
            let mut first = (self.min[axis] - origin) * inverse;
            let mut second = (self.max[axis] - origin) * inverse;
            if first > second {
                core::mem::swap(&mut first, &mut second);
            }
            near = near.max(first);
            far = far.min(second);
        }
        if near > far || far < t_min {
            return None;
        }
        Some(near.max(t_min))
    }
}

/// The reciprocal of a ray's direction, and which axes it runs along.
///
/// One division per axis per *query* instead of per node: a tree walks five to
/// forty boxes to answer one ray, and a division is the expensive operation in
/// the slab test. An axis whose direction component is exactly zero is flagged
/// rather than inverted, so the slab test never sees `0 × ∞`.
struct Reciprocal {
    /// `1 / direction`, meaningless on a parallel axis.
    inverse: Vec3,
    /// Whether the direction component of that axis is zero.
    parallel: [bool; 3],
}

impl Reciprocal {
    /// The reciprocals of one ray.
    fn new(ray: &Ray) -> Self {
        let mut inverse = Vec3::zeros();
        let mut parallel = [false; 3];
        for axis in 0..3 {
            let direction = ray.direction[axis];
            if direction == 0.0 {
                parallel[axis] = true;
            } else {
                inverse[axis] = 1.0 / direction;
            }
        }
        Self { inverse, parallel }
    }
}

/// How much of the surface a box really bounds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoundKind {
    /// The shape is flat over the whole footprint, so the box is exact.
    Flat,
    /// A curved shape: a sampled hull of the sag, widened by a slope margin.
    Sampled,
    /// No usable box; the surface is tested for every ray.
    Unbounded,
}

/// One surface's world-space box, or the reason it has none.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceBound {
    /// The box, `None` when [`SurfaceBound::kind`] is [`BoundKind::Unbounded`].
    pub aabb: Option<Aabb>,
    /// How the box was obtained.
    pub kind: BoundKind,
}

/// The world-space box of one surface, built from its geometry, frame and
/// aperture.
///
/// The footprint comes from the aperture, the sag from the geometry sampled over
/// that footprint, and the box is the hull of the eight corners of the local box
/// after the frame's rotation — exact for an affine image of a box, and a
/// superset of the surface either way.
#[must_use]
pub fn surface_bounds(scene_surface: &SceneSurface) -> SurfaceBound {
    let surface = &scene_surface.surface;
    let unbounded = SurfaceBound { aabb: None, kind: BoundKind::Unbounded };
    let Some(aperture) = surface.aperture.as_ref() else {
        return unbounded;
    };
    let Some([x0, x1, y0, y1]) = footprint(aperture) else {
        return unbounded;
    };
    let geometry: &dyn Geometry = surface.geometry.as_ref();

    let span_x = x1 - x0;
    let span_y = y1 - y0;
    let step = (SAMPLES - 1) as f64;
    let mut lowest = f64::INFINITY;
    let mut highest = f64::NEG_INFINITY;
    let mut slope = 0.0_f64;
    let mut gradients = 0_usize;
    let mut kinked = false;
    for iy in 0..SAMPLES {
        let y = y0 + span_y * iy as f64 / step;
        for ix in 0..SAMPLES {
            let x = x0 + span_x * ix as f64 / step;
            // Outside the aperture nothing of the surface is asked for, and the
            // footprint is the aperture's own bounding rectangle, so the samples
            // kept here span the whole shape.
            if !aperture.contains(x, y) {
                continue;
            }
            let Some(sag) = geometry.sag(x, y) else {
                return unbounded;
            };
            if !sag.is_finite() {
                return unbounded;
            }
            lowest = lowest.min(sag);
            highest = highest.max(sag);
            if let Some((dz_dx, dz_dy)) = geometry.sag_gradient(x, y) {
                let gradient = dz_dx.hypot(dz_dy);
                if !gradient.is_finite() {
                    return unbounded;
                }
                slope = slope.max(gradient);
                gradients += 1;
            } else {
                // A cone's vertex, where the slope has no limit: the samples
                // around it do, so the margin below still covers the jump, but
                // it is asked to cover twice as much.
                kinked = true;
            }
        }
    }
    if gradients == 0 {
        return unbounded;
    }

    // Between two samples the sag moves by at most the slope times the distance
    // to the nearer one, so one cell is the step to pay for.
    let mut margin = MARGIN_FACTOR * slope * span_x.max(span_y) / step;
    if kinked {
        margin *= 2.0;
    }
    let scale = span_x.abs().max(span_y.abs()).max(highest.abs()).max(lowest.abs());
    let pad = PAD_REL * (1.0 + scale);
    let flat = slope == 0.0 && lowest == 0.0 && highest == 0.0 && !kinked;
    let (low, high) = (lowest - margin - pad, highest + margin + pad);
    let corners = [
        (x0 - pad, y0 - pad, low),
        (x1 + pad, y0 - pad, low),
        (x0 - pad, y1 + pad, low),
        (x1 + pad, y1 + pad, low),
        (x0 - pad, y0 - pad, high),
        (x1 + pad, y0 - pad, high),
        (x0 - pad, y1 + pad, high),
        (x1 + pad, y1 + pad, high),
    ];
    let Some(aabb) = Aabb::from_points(
        corners.into_iter().map(|(x, y, z)| surface.frame.to_global_point(Vec3::new(x, y, z))),
    ) else {
        return unbounded;
    };
    SurfaceBound { aabb: Some(aabb), kind: if flat { BoundKind::Flat } else { BoundKind::Sampled } }
}

/// The aperture's local (x, y) footprint as `[x0, x1, y0, y1]`.
///
/// The rectangle the shape fits in, decentre included: an over-large footprint
/// only makes a box looser, never wrong. `None` for an aperture whose extent is
/// not a finite number.
fn footprint(aperture: &Aperture) -> Option<[f64; 4]> {
    let (half_x, half_y) = match &aperture.shape {
        ApertureShape::Circular { radius_mm } => (*radius_mm, *radius_mm),
        ApertureShape::Rectangular { half_width_mm, half_height_mm } => (*half_width_mm, *half_height_mm),
        ApertureShape::Elliptical { semi_axis_x_mm, semi_axis_y_mm } => (*semi_axis_x_mm, *semi_axis_y_mm),
        ApertureShape::Annular { outer_radius_mm, .. } => (*outer_radius_mm, *outer_radius_mm),
        ApertureShape::Polygonal { vertices } => {
            let half_x = vertices.iter().map(|(x, _)| x.abs()).fold(0.0, f64::max);
            let half_y = vertices.iter().map(|(_, y)| y.abs()).fold(0.0, f64::max);
            (half_x, half_y)
        }
    };
    let rect = [
        aperture.decenter_x_mm - half_x,
        aperture.decenter_x_mm + half_x,
        aperture.decenter_y_mm - half_y,
        aperture.decenter_y_mm + half_y,
    ];
    rect.iter().all(|value| value.is_finite()).then_some(rect)
}

/// The axis of the largest component of `extent`.
fn widest_axis(extent: Vec3) -> usize {
    (0..3).max_by(|a, b| extent[*a].total_cmp(&extent[*b])).unwrap_or(0)
}

/// Whether a surface's box spans the scene, rather than sitting in it.
///
/// A box that spans the scene is the one thing that ruins a hierarchy: the four
/// edge walls of a 170 mm cascade each enclose every mirror, so every node above
/// them is as large as the scene, nothing below them can be pruned, and every
/// query walks that whole arm — measured at 24 to 41 % of the trace in
/// `docs/milestone-2-report.md` §10. Past [`SPAN_RATIO`] times the typical box
/// the surface is therefore kept out of the tree and tested on its own after it,
/// where one slab test per query answers whether it can be hit at all.
///
/// The reference length is the median of the boxes' longest extents, which is
/// the size of the typical surface in this scene and needs no units of its own.
fn spans_the_scene(bounds: &Aabb, typical: f64) -> bool {
    let length = bounds.extent().max();
    length.is_finite() && typical > 0.0 && length > SPAN_RATIO * typical
}

/// The median of the boxes' longest extents, which is how big a typical surface
/// of this scene is.
fn typical_length(whole: &[(usize, Aabb)]) -> f64 {
    let mut lengths: Vec<f64> = whole.iter().map(|(_, bounds)| bounds.extent().max()).collect();
    lengths.sort_by(f64::total_cmp);
    lengths.get(lengths.len() / 2).copied().unwrap_or(0.0)
}

/// One node of the tree: a union of boxes, and what it splits into.
#[derive(Debug)]
struct Node {
    /// The union of the boxes below it.
    bounds: Aabb,
    /// How the node is resolved.
    kind: NodeKind,
}

/// The two shapes a node takes.
#[derive(Debug, Clone, Copy)]
enum NodeKind {
    /// A contiguous run of [`Bvh::order`].
    Leaf {
        /// First entry of the run.
        start: usize,
        /// Entries in the run.
        count: usize,
    },
    /// Two children, by node index.
    Inner {
        /// First child.
        left: usize,
        /// Second child.
        right: usize,
    },
}

/// A surface whose box spans the scene, and the one axis of that box worth
/// testing.
///
/// A rim is a plane: its box is a sliver on the axis across the surface and
/// enormous on the other two, because the aperture is the whole side of the
/// plate. The sliver is what decides the hit, and the surface's own aperture test
/// answers the other two axes anyway, so one slab test replaces three.
#[derive(Debug, Clone, Copy)]
struct Wide {
    /// Surface id.
    id: usize,
    /// The axis across the surface: the thinnest of the box's three.
    axis: usize,
    /// The box's extent on that axis, mm.
    along: (f64, f64),
}

impl Wide {
    /// The wide surface `id`, with its box `bounds`.
    fn of(id: usize, bounds: &Aabb) -> Self {
        let extent = bounds.extent();
        let axis = (0..3).min_by(|a, b| extent[*a].total_cmp(&extent[*b])).unwrap_or(0);
        Self { id, axis, along: (bounds.min[axis], bounds.max[axis]) }
    }

    /// Whether the ray can reach the surface at a parameter in `[t_min, limit]`.
    ///
    /// A hit on the surface is a point of its own box, so it lies inside this
    /// slab and the slab's entry is a lower bound for the hit's parameter: a
    /// slab that begins after `limit` cannot hold a hit that would win. What a
    /// full three-axis test would add is the aperture question, which the
    /// intersection asks anyway — so this is a superset, never a miss.
    fn reaches(&self, ray: &Ray, reciprocal: &Reciprocal, t_min: f64, limit: f64) -> bool {
        let axis = self.axis;
        let origin = ray.origin[axis];
        let (low, high) = self.along;
        if reciprocal.parallel[axis] {
            // The ray runs along the surface: it stays at its own coordinate, so
            // only the slab it started in can be reached.
            return origin >= low && origin <= high;
        }
        let inverse = reciprocal.inverse[axis];
        let (mut near, mut far) = ((low - origin) * inverse, (high - origin) * inverse);
        if near > far {
            core::mem::swap(&mut near, &mut far);
        }
        far >= t_min && near <= limit
    }
}

/// A binary bounding-volume hierarchy over a scene's surfaces.
///
/// Built once from the scene with [`Bvh::new`] and handed to
/// [`Scene::with_broad_phase`](crate::Scene::with_broad_phase), or installed by
/// [`Scene::build_bvh`](crate::Scene::build_bvh). It never changes after the
/// build, so a scene that grows afterwards needs a new one: the hierarchy
/// indexes the surfaces by the id they had when it was built.
#[derive(Debug)]
pub struct Bvh {
    /// Nodes, the root first.
    nodes: Vec<Node>,
    /// Surface ids, run by run for the leaves.
    order: Vec<usize>,
    /// Surfaces with no usable box, which every ray tests.
    always: Vec<usize>,
    /// Surfaces whose box spans the scene, so they are not in the tree at all.
    ///
    /// A rim is longer than everything it borders by an order of magnitude, and
    /// a tree that holds its box can prune nothing above it. Each of these is one
    /// [`Wide::reaches`] per query, taken after the tree has a hit in hand.
    wide: Vec<Wide>,
    /// Each surface's own box, by the id it had at the build.
    ///
    /// A leaf holds up to [`LEAF_SIZE`] surfaces and is entered as a union, so
    /// a large box beside a small one — the case a rim makes — would otherwise
    /// drag its neighbour into every query that meets the leaf at all. Testing
    /// the surface's own box is one slab test, and it stops there instead of
    /// paying for an intersection.
    boxes: Vec<Option<Aabb>>,
}

impl Bvh {
    /// Indexes the surfaces with the default crossover.
    #[must_use]
    pub fn new(surfaces: &[SceneSurface]) -> Self {
        Self::with_min_surfaces(surfaces, DEFAULT_MIN_SURFACES)
    }

    /// Indexes the surfaces, keeping the linear scan below `min_surfaces`.
    ///
    /// Nothing is built below the crossover, so a small scene pays nothing for
    /// the choice.
    #[must_use]
    pub fn with_min_surfaces(surfaces: &[SceneSurface], min_surfaces: usize) -> Self {
        let mut always = Vec::new();
        let mut boxes: Vec<Option<Aabb>> = Vec::with_capacity(surfaces.len());
        let mut whole: Vec<(usize, Aabb)> = Vec::with_capacity(surfaces.len());
        for (id, scene_surface) in surfaces.iter().enumerate() {
            let bounds = surface_bounds(scene_surface).aabb;
            boxes.push(bounds);
            match bounds {
                Some(bounds) => whole.push((id, bounds)),
                None => always.push(id),
            }
        }
        let typical = typical_length(&whole);
        let mut wide = Vec::new();
        let mut items: Vec<(usize, Aabb)> = Vec::with_capacity(whole.len());
        for (id, bounds) in whole {
            if spans_the_scene(&bounds, typical) {
                wide.push(Wide::of(id, &bounds));
            } else {
                items.push((id, bounds));
            }
        }
        let mut order = Vec::with_capacity(items.len());
        let mut nodes = Vec::with_capacity(2 * items.len().max(1));
        if surfaces.len() >= min_surfaces && items.len() > 1 {
            build(&mut items, &mut order, &mut nodes, 0);
        } else {
            nodes.clear();
        }
        Self { nodes, order, always, wide, boxes }
    }

    /// Surface ids that every ray tests, because their shape is not bounded.
    #[must_use]
    pub fn always_tested(&self) -> &[usize] {
        &self.always
    }

    /// Surface ids the tree does not hold, because their box spans the scene.
    ///
    /// They are tested after the tree, one slab test each, against the hit in
    /// hand: a rim is the usual case, and the tree is left as tight as if it were
    /// not there.
    #[must_use]
    pub fn wide_tested(&self) -> Vec<usize> {
        self.wide.iter().map(|wide| wide.id).collect()
    }

    /// Number of nodes, or zero when the scene was too small to be indexed.
    #[must_use]
    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }

    /// Whether the hierarchy is in use, rather than the linear-scan fallback.
    #[must_use]
    pub fn is_built(&self) -> bool {
        !self.nodes.is_empty()
    }

    /// Whether the ray reaches the surface inside its own box.
    ///
    /// This is the leaf-level prune: a surface with no box is reachable (it is
    /// on the always-test list anyway), and a surface whose box the ray misses
    /// cannot be hit inside its aperture, so `consider` would have thrown the
    /// hit away.
    fn reaches(&self, id: usize, ray: &Ray, reciprocal: &Reciprocal, t_min: f64) -> bool {
        match self.boxes.get(id) {
            Some(Some(bounds)) => bounds.entry(ray, reciprocal, t_min).is_some(),
            _ => true,
        }
    }
}

/// Builds the tree below `items`, returning the index of the node it made.
///
/// The split is the median of the centroids along the widest axis, which is
/// balanced by construction whatever the geometry does.
fn build(items: &mut [(usize, Aabb)], order: &mut Vec<usize>, nodes: &mut Vec<Node>, depth: u32) -> usize {
    let bounds = items.iter().fold(Aabb::empty(), |hull, (_, bounds)| hull.union(*bounds));
    let id = nodes.len();
    nodes.push(Node { bounds, kind: NodeKind::Leaf { start: 0, count: 0 } });
    if items.len() <= LEAF_SIZE || depth >= MAX_DEPTH {
        let start = order.len();
        order.extend(items.iter().map(|(surface, _)| *surface));
        nodes[id] = Node { bounds, kind: NodeKind::Leaf { start, count: items.len() } };
        return id;
    }
    let centroids = items.iter().map(|(_, bounds)| bounds.center());
    let mut low = Vec3::repeat(f64::INFINITY);
    let mut high = Vec3::repeat(f64::NEG_INFINITY);
    for centre in centroids {
        low = low.inf(&centre);
        high = high.sup(&centre);
    }
    let axis = widest_axis(high - low);
    items.sort_by(|(_, a), (_, b)| a.center()[axis].total_cmp(&b.center()[axis]));
    // `len / 2` lands in `1..len` for `len >= 2`, so both halves are non-empty
    // and the recursion terminates whatever the centroids do.
    let (near, far) = items.split_at_mut(items.len() / 2);
    let left = build(near, order, nodes, depth + 1);
    let right = build(far, order, nodes, depth + 1);
    nodes[id] = Node { bounds, kind: NodeKind::Inner { left, right } };
    id
}

/// Whether the ray can be tested at all. A non-finite component would make
/// every box test lie, so such a ray goes to the reference scan instead.
fn testable(ray: &Ray) -> bool {
    ray.origin.iter().chain(ray.direction.iter()).all(|value| value.is_finite())
}

impl BroadPhase for Bvh {
    fn name(&self) -> &'static str {
        if self.nodes.is_empty() { "linear scan" } else { "bvh" }
    }

    fn candidates(&self, surface_count: usize, ray: &Ray, out: &mut Vec<usize>) {
        out.clear();
        if self.nodes.is_empty() || !testable(ray) {
            out.extend(0..surface_count);
            return;
        }
        out.extend(self.always.iter().copied());
        // Depth-first, nearer child first, so the list already follows the
        // order the hits will be found in.
        let reciprocal = Reciprocal::new(ray);
        let mut stack: [(usize, f64); MAX_STACK] = [(0, 0.0); MAX_STACK];
        let mut top = 0_usize;
        if let Some(entry) = self.nodes[0].bounds.entry(ray, &reciprocal, f64::NEG_INFINITY) {
            stack[0] = (0, entry);
            top = 1;
        }
        while top > 0 {
            top -= 1;
            let (node, _) = stack[top];
            match self.nodes[node].kind {
                NodeKind::Leaf { start, count } => {
                    for &id in &self.order[start..start + count] {
                        if self.reaches(id, ray, &reciprocal, f64::NEG_INFINITY) {
                            out.push(id);
                        }
                    }
                }
                NodeKind::Inner { left, right } => {
                    let mut children = [
                        (left, self.nodes[left].bounds.entry(ray, &reciprocal, f64::NEG_INFINITY)),
                        (right, self.nodes[right].bounds.entry(ray, &reciprocal, f64::NEG_INFINITY)),
                    ];
                    // Descending by entry, so the pushes below leave the
                    // nearest child on top of the stack.
                    children.sort_by(|a, b| {
                        b.1.unwrap_or(f64::INFINITY).total_cmp(&a.1.unwrap_or(f64::INFINITY))
                    });
                    for (child, entry) in children {
                        if let Some(entry) = entry {
                            debug_assert!(top < MAX_STACK);
                            stack[top] = (child, entry);
                            top += 1;
                        }
                    }
                }
            }
        }
        // The surfaces whose box spans the scene, which the tree does not hold.
        for wide in &self.wide {
            if wide.reaches(ray, &reciprocal, f64::NEG_INFINITY, f64::INFINITY) {
                out.push(wide.id);
            }
        }
    }

    fn nearest(
        &self,
        surfaces: &[SceneSurface],
        ray: &Ray,
        t_min: f64,
        _scratch: &mut Vec<usize>,
    ) -> Result<Option<(usize, SurfaceHit)>> {
        // Below the crossover, and for a ray the box test cannot be trusted
        // with, the reference scan answers: same loop, no tree.
        if self.nodes.is_empty() || !testable(ray) {
            return nearest_in(surfaces, 0..surfaces.len(), ray, t_min);
        }
        let mut best: Option<(usize, SurfaceHit)> = None;
        for &id in &self.always {
            consider(surfaces, id, ray, t_min, &mut best)?;
        }
        let reciprocal = Reciprocal::new(ray);
        let mut stack: [(usize, f64); MAX_STACK] = [(0, 0.0); MAX_STACK];
        let mut top = 0_usize;
        if let Some(entry) = self.nodes[0].bounds.entry(ray, &reciprocal, t_min) {
            stack[0] = (0, entry);
            top = 1;
        }
        while top > 0 {
            top -= 1;
            let (node, entry) = stack[top];
            // Every surface below this node begins at or beyond `entry`, so
            // nothing there beats the best hit already in hand. Strictly
            // greater: a tie goes to the lower surface id, which a later test
            // can still supply.
            if best.as_ref().is_some_and(|(_, hit)| entry > hit.global.t) {
                continue;
            }
            match self.nodes[node].kind {
                NodeKind::Leaf { start, count } => {
                    for &id in &self.order[start..start + count] {
                        if self.reaches(id, ray, &reciprocal, t_min) {
                            consider(surfaces, id, ray, t_min, &mut best)?;
                        }
                    }
                }
                NodeKind::Inner { left, right } => {
                    let first = self.nodes[left].bounds.entry(ray, &reciprocal, t_min);
                    let second = self.nodes[right].bounds.entry(ray, &reciprocal, t_min);
                    let children: [_; 2] = match (first, second) {
                        (Some(a), Some(b)) if a <= b => [(right, second), (left, first)],
                        (Some(_), Some(_)) => [(left, first), (right, second)],
                        (Some(_), None) => [(right, None), (left, first)],
                        (None, Some(_)) => [(left, None), (right, second)],
                        (None, None) => continue,
                    };
                    // The far child is pushed first, so the near one — the last
                    // entry — is popped first and fills `best` early.
                    for (child, entry) in children {
                        if let Some(entry) = entry {
                            debug_assert!(top < MAX_STACK);
                            stack[top] = (child, entry);
                            top += 1;
                        }
                    }
                }
            }
        }
        // The surfaces whose box spans the scene: one slab each, across the
        // surface, taken last so the hit the tree found can prune them.
        let limit = best.as_ref().map_or(f64::INFINITY, |(_, hit)| hit.global.t);
        for wide in &self.wide {
            if wide.reaches(ray, &reciprocal, t_min, limit) {
                consider(surfaces, wide.id, ray, t_min, &mut best)?;
            }
        }
        Ok(best)
    }
}
