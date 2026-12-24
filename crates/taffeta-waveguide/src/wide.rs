//! A wide bounding-volume hierarchy walked in the order of entry distance.
//!
//! [`Bvh`](crate::Bvh) tests two boxes at a node and always takes the nearer one
//! first. The `obvhs` tree tests eight at once but takes them by octant, which
//! costs it a factor of three on a shallow scene such as the 40-mirror cascade
//! (`docs/obvhs-broadphase-report.md` §7). [`WideBvh`] is the experiment between
//! the two: `N` boxes at a node, tested together, and walked strictly by the
//! distance at which the ray enters them.
//!
//! # Why the answers are the reference scan's
//!
//! The tree holds the [`surface_bounds`] boxes in `f64`, unrounded, and tests
//! them with the same slab arithmetic as [`Aabb::ray_entry`]. A child is dropped
//! only when the ray misses its box or enters it strictly beyond the hit in hand,
//! so a tie always survives, and the hits themselves come from the same
//! `consider` as everywhere else. `tests/broad_phase.rs` compares it with the
//! linear scan bit for bit.
//!
//! # Layout
//!
//! A node keeps its children's boxes by coordinate rather than by child, so the
//! compiler can test several children in one instruction without any
//! architecture-specific code. A child is another node or one surface: the box in
//! the node is then the surface's own, and no second box test is needed at the
//! leaf. The tree is built with a full surface-area sweep, and every node takes in
//! its largest grandchildren until it has `N` children.

use taffeta_core::{Ray, SurfaceHit};

use crate::bvh::{
    Aabb, DEFAULT_MIN_SURFACES, Reciprocal, Wide, spans_the_scene, surface_bounds, testable, typical_length,
};
use crate::error::Result;
use crate::scene::{BroadPhase, SceneSurface, consider, nearest_in};

/// Marks a child that is a surface rather than a node.
const SURFACE: u32 = 1 << 31;
/// Entries of the walk's stack kept on the call stack. A deeper tree, which no
/// real scene builds, takes its stack from the heap.
const STACK: usize = 40;
/// Depth past which the build stops looking for the cheapest split and halves.
const MAX_SWEEP_DEPTH: usize = 48;

/// The boxes of up to `N` children, by coordinate, and what each child is.
#[derive(Debug, Clone)]
struct Node<const N: usize> {
    /// Lower faces, by axis and then child.
    low: [[f64; N]; 3],
    /// Upper faces, by axis and then child.
    high: [[f64; N]; 3],
    /// Node index, or a surface id with [`SURFACE`] set.
    child: [u32; N],
}

impl<const N: usize> Node<N> {
    /// A node without children. The inside-out boxes are missed by every ray.
    fn empty() -> Self {
        Self {
            low: [[f64::INFINITY; N]; 3],
            high: [[f64::NEG_INFINITY; N]; 3],
            child: [SURFACE; N],
        }
    }

    /// Where the ray enters each child's box, and where it leaves: a child is met
    /// when it enters no later than it leaves.
    #[inline]
    fn entries(&self, ray: &Ray, reciprocal: &Reciprocal, t_min: f64) -> ([f64; N], [f64; N]) {
        let mut near = [t_min; N];
        let mut far = [f64::INFINITY; N];
        for axis in 0..3 {
            let origin = ray.origin[axis];
            let (low, high) = (&self.low[axis], &self.high[axis]);
            if reciprocal.parallel[axis] {
                for lane in 0..N {
                    if origin < low[lane] || origin > high[lane] {
                        far[lane] = f64::NEG_INFINITY;
                        near[lane] = f64::INFINITY;
                    }
                }
                continue;
            }
            let inverse = reciprocal.inverse[axis];
            let (first, second) = if inverse < 0.0 { (high, low) } else { (low, high) };
            for lane in 0..N {
                let enter = (first[lane] - origin) * inverse;
                let leave = (second[lane] - origin) * inverse;
                // Written as comparisons, not `f64::max`: one instruction for all
                // lanes, and a NaN leaves the running bound as it was.
                near[lane] = if enter > near[lane] { enter } else { near[lane] };
                far[lane] = if leave < far[lane] { leave } else { far[lane] };
            }
        }
        (near, far)
    }
}

/// A [`BroadPhase`] with `N` boxes at a node, walked nearest box first.
///
/// With four boxes it is the default search of a [`Scene`](crate::Scene) with
/// [`DEFAULT_MIN_SURFACES`] surfaces or more. Another width is built from the
/// scene's surfaces and handed to
/// [`Scene::with_broad_phase`](crate::Scene::with_broad_phase). It answers with
/// the surface the reference scan answers with, ties included. The measurements
/// against [`Bvh`](crate::Bvh) are in `docs/wide-bvh-report.md`.
#[derive(Debug)]
pub struct WideBvh<const N: usize = 4> {
    /// Nodes, the root first; empty when the scan answers.
    nodes: Vec<Node<N>>,
    /// Stack entries the deepest walk can need.
    depth: usize,
    /// Surfaces with no usable box, which every ray tests.
    always: Vec<usize>,
    /// Surfaces whose box spans the scene, tested one slab each after the tree,
    /// as in [`Bvh`](crate::Bvh).
    wide: Vec<Wide>,
}

impl<const N: usize> WideBvh<N> {
    /// Indexes the surfaces with the crossover of [`Bvh`](crate::Bvh).
    #[must_use]
    pub fn new(surfaces: &[SceneSurface]) -> Self {
        Self::with_min_surfaces(surfaces, DEFAULT_MIN_SURFACES)
    }

    /// Indexes the surfaces, keeping the linear scan below `min_surfaces`.
    #[must_use]
    pub fn with_min_surfaces(surfaces: &[SceneSurface], min_surfaces: usize) -> Self {
        const { assert!(N >= 2, "a node needs at least two children") };
        let mut always = Vec::new();
        let mut whole = Vec::with_capacity(surfaces.len());
        for (id, surface) in surfaces.iter().enumerate() {
            match surface_bounds(surface).aabb {
                Some(bounds) => whole.push((id, bounds)),
                None => always.push(id),
            }
        }
        let typical = typical_length(&whole);
        let (spanning, mut items): (Vec<_>, Vec<_>) = whole
            .into_iter()
            .partition(|(_, bounds)| spans_the_scene(bounds, typical));
        let wide = spanning.iter().map(|(id, bounds)| Wide::of(*id, bounds)).collect();

        let mut nodes = Vec::new();
        let mut depth = 0;
        // An id has to leave the marking bit free, which any scene that fits in
        // memory does.
        let numbered = u32::try_from(surfaces.len()).is_ok_and(|count| count < SURFACE);
        if surfaces.len() >= min_surfaces && items.len() > 1 && numbered {
            let mut tree = Vec::with_capacity(2 * items.len());
            split(&mut items, &mut tree, 0);
            depth = collapse(&tree, 0, &mut nodes);
        }
        Self {
            nodes,
            depth,
            always,
            wide,
        }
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

    /// Roughly how much memory the search holds, in bytes.
    #[must_use]
    pub fn bytes(&self) -> usize {
        self.nodes.len() * size_of::<Node<N>>()
            + self.always.len() * size_of::<usize>()
            + self.wide.len() * size_of::<Wide>()
    }

    /// Hands `visit` every surface whose box the ray meets, nearest box first,
    /// leaving out what begins beyond the limit `visit` last returned.
    #[inline]
    fn walk(
        &self,
        ray: &Ray,
        reciprocal: &Reciprocal,
        t_min: f64,
        mut limit: f64,
        mut visit: impl FnMut(usize) -> Result<f64>,
    ) -> Result<()> {
        let mut near_stack = [(0_u32, 0.0_f64); STACK];
        let mut far_stack;
        let stack: &mut [(u32, f64)] = if self.depth <= STACK {
            &mut near_stack
        } else {
            far_stack = vec![(0, 0.0); self.depth];
            &mut far_stack
        };
        stack[0] = (0, t_min);
        let mut top = 1;
        while top > 0 {
            top -= 1;
            let (child, entry) = stack[top];
            // Strictly greater: a tie goes to the lower surface id, which a later
            // test can still supply.
            if entry > limit {
                continue;
            }
            if child & SURFACE != 0 {
                limit = visit((child & !SURFACE) as usize)?;
                continue;
            }
            let node = &self.nodes[child as usize];
            let (near, far) = node.entries(ray, reciprocal, t_min);
            let base = top;
            for lane in 0..N {
                let entry = near[lane];
                if entry <= far[lane] && entry <= limit {
                    // Kept in descending order, so the nearest is popped first.
                    let mut slot = top;
                    while slot > base && stack[slot - 1].1 < entry {
                        stack[slot] = stack[slot - 1];
                        slot -= 1;
                    }
                    stack[slot] = (node.child[lane], entry);
                    top += 1;
                }
            }
        }
        Ok(())
    }
}

/// One node of the binary tree the wide one is made from.
struct Binary {
    /// The union of the boxes below it.
    bounds: Aabb,
    /// The two children, or the surface.
    kind: BinaryKind,
}

/// What a [`Binary`] node stands for.
#[derive(Clone, Copy)]
enum BinaryKind {
    /// One surface, by id.
    Surface(usize),
    /// Two children, by index.
    Inner(usize, usize),
}

/// Half the surface area of a box, the weight of the split rule.
fn half_area(bounds: &Aabb) -> f64 {
    let extent = bounds.extent();
    extent.x * extent.y + extent.y * extent.z + extent.z * extent.x
}

/// Builds the binary tree over `items` and returns its root's index.
///
/// Every split of the centroid order on every axis is weighed by the area of the
/// two halves times their number of surfaces. Equal weights take the more even
/// split, so a pile of identical boxes still gives a balanced tree.
fn split(items: &mut [(usize, Aabb)], tree: &mut Vec<Binary>, depth: usize) -> usize {
    let index = tree.len();
    let mut bounds = items[0].1;
    for (_, other) in items.iter() {
        bounds = bounds.union(*other);
    }
    tree.push(Binary {
        bounds,
        kind: BinaryKind::Surface(items[0].0),
    });
    let count = items.len();
    if count == 1 {
        return index;
    }
    let sort = |items: &mut [(usize, Aabb)], axis: usize| {
        items.sort_by(|(i, a), (j, b)| a.center()[axis].total_cmp(&b.center()[axis]).then(i.cmp(j)));
    };
    let mut best = (f64::INFINITY, usize::MAX, 0, count / 2);
    if depth < MAX_SWEEP_DEPTH {
        let mut below = vec![0.0; count];
        for axis in 0..3 {
            sort(items, axis);
            let mut hull = items[0].1;
            for at in 1..count {
                below[at] = half_area(&hull);
                hull = hull.union(items[at].1);
            }
            let mut hull = items[count - 1].1;
            for at in (1..count).rev() {
                hull = hull.union(items[at].1);
                #[allow(clippy::cast_precision_loss)]
                let cost = below[at] * at as f64 + half_area(&hull) * (count - at) as f64;
                let uneven = at.abs_diff(count - at);
                if cost < best.0 || (cost == best.0 && uneven < best.1) {
                    best = (cost, uneven, axis, at);
                }
            }
        }
    }
    let (_, _, axis, at) = best;
    sort(items, axis);
    let (first, second) = items.split_at_mut(at);
    let left = split(first, tree, depth + 1);
    let right = split(second, tree, depth + 1);
    tree[index].kind = BinaryKind::Inner(left, right);
    index
}

/// Turns the binary tree below `root` into wide nodes.
///
/// Returns the number of stack entries a walk from here can need.
fn collapse<const N: usize>(tree: &[Binary], root: usize, nodes: &mut Vec<Node<N>>) -> usize {
    let index = nodes.len();
    nodes.push(Node::empty());
    let mut children = vec![root];
    while children.len() < N {
        // Opening the child with the largest box saves the most visits.
        let largest = children
            .iter()
            .enumerate()
            .filter(|(_, child)| matches!(tree[**child].kind, BinaryKind::Inner(..)))
            .max_by(|(_, a), (_, b)| half_area(&tree[**a].bounds).total_cmp(&half_area(&tree[**b].bounds)))
            .map(|(slot, _)| slot);
        let Some(slot) = largest else { break };
        if let BinaryKind::Inner(left, right) = tree[children[slot]].kind {
            children[slot] = left;
            children.push(right);
        }
    }
    let mut deepest = 0;
    for (lane, child) in children.iter().enumerate() {
        let Binary { bounds, kind } = &tree[*child];
        for axis in 0..3 {
            nodes[index].low[axis][lane] = bounds.min[axis];
            nodes[index].high[axis][lane] = bounds.max[axis];
        }
        // Both numbers fit: `with_min_surfaces` checked the count, and a tree has
        // fewer nodes than surfaces.
        #[allow(clippy::cast_possible_truncation)]
        let link = match kind {
            BinaryKind::Surface(id) => *id as u32 | SURFACE,
            BinaryKind::Inner(..) => {
                let next = nodes.len() as u32;
                deepest = deepest.max(collapse(tree, *child, nodes));
                next
            }
        };
        nodes[index].child[lane] = link;
    }
    // Everything here can be on the stack while the deepest child is walked.
    deepest + children.len()
}

impl<const N: usize> BroadPhase for WideBvh<N> {
    fn name(&self) -> &'static str {
        if self.nodes.is_empty() {
            "linear scan"
        } else {
            "wide bvh"
        }
    }

    fn candidates(&self, surface_count: usize, ray: &Ray, out: &mut Vec<usize>) {
        out.clear();
        if self.nodes.is_empty() || !testable(ray) {
            out.extend(0..surface_count);
            return;
        }
        out.extend(self.always.iter().copied());
        let reciprocal = Reciprocal::new(ray);
        // The visitor never fails, so neither does the walk.
        let _ = self.walk(ray, &reciprocal, f64::NEG_INFINITY, f64::INFINITY, |id| {
            out.push(id);
            Ok(f64::INFINITY)
        });
        for wide in &self.wide {
            if wide.reaches(ray, &reciprocal, f64::NEG_INFINITY, f64::INFINITY) {
                out.push(wide.id);
            }
        }
    }

    fn nearest_avoiding(
        &self,
        surfaces: &[SceneSurface],
        ray: &Ray,
        t_min: f64,
        skip: Option<usize>,
        _scratch: &mut Vec<usize>,
    ) -> Result<Option<(usize, SurfaceHit)>> {
        if self.nodes.is_empty() || !testable(ray) {
            return nearest_in(surfaces, 0..surfaces.len(), ray, t_min, skip);
        }
        let mut best: Option<(usize, SurfaceHit)> = None;
        for &id in &self.always {
            consider(surfaces, id, ray, t_min, skip, &mut best)?;
        }
        let reciprocal = Reciprocal::new(ray);
        let reach = |best: &Option<(usize, SurfaceHit)>| best.as_ref().map_or(f64::INFINITY, |(_, hit)| hit.global.t);
        self.walk(ray, &reciprocal, t_min, reach(&best), |id| {
            consider(surfaces, id, ray, t_min, skip, &mut best)?;
            Ok(reach(&best))
        })?;
        for wide in &self.wide {
            if wide.reaches(ray, &reciprocal, t_min, reach(&best)) {
                consider(surfaces, wide.id, ray, t_min, skip, &mut best)?;
            }
        }
        Ok(best)
    }
}
