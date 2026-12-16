//! The `obvhs` wide BVH behind [`BroadPhase`]: a measuring stick for [`Bvh`](crate::Bvh).
//!
//! [`Bvh`](crate::Bvh) is a binary tree built by a median split of the leaf
//! centroids, walked in `f64` one box at a time. The [`obvhs`] crate builds an
//! eight-wide *compressed* BVH (CWBVH, the layout of Wald et al. 2018 and the
//! compression of Ylitie et al. 2017) with a PLOC/SAH builder and reinsertion
//! optimisation, and walks it four children at a time with `f32` SSE. This
//! module puts that tree behind the same [`BroadPhase`] seam, over exactly the
//! same [`surface_bounds`] boxes, so the two can be measured against each other
//! and against [`LinearScan`](crate::LinearScan) on the same scene and the same
//! rays (`docs/obvhs-broadphase-report.md` has the numbers).
//!
//! # Why the answers are still bit-identical
//!
//! The tree only ever *prunes*: it decides which surfaces are worth asking, and
//! the answers come from the same `consider` and
//! `nearest_in` the reference scan uses, on the same
//! `f64` ray. So a tree can be wrong only by leaving out a surface the ray does
//! meet, and this module is built around never doing that:
//!
//! - every box handed to `obvhs` is grown by `PAD_REL` of the scene's largest
//!   coordinate, which is some fifty times the `f32` resolution at that
//!   coordinate, so the round trip through the wide tree cannot move a face
//!   inward past the surface it bounds;
//! - `obvhs` clamps every node entry at its own `1e-4` floor, so the ray is
//!   handed over shifted *back* along itself by `T_FLOOR` — and further when
//!   the caller asks for hits behind its origin — which puts that floor behind
//!   every parameter the caller cares about;
//! - the walk is cut short against the best hit in hand, with the parameter it is
//!   compared at loosened by `PRUNE_SLACK_REL` and `PRUNE_SLACK_ABS`, so a
//!   tie is never pruned by a rounding error. A tie that survives is resolved by
//!   `consider`, which is where the tie rule lives: lower surface id wins, not
//!   the order the tree happened to hand the surface over in;
//! - a ray the `f32` tree cannot be trusted with — a non-finite one, or one whose
//!   direction has a component in the band where `obvhs`'s reciprocal of a
//!   near-parallel axis stops being the reciprocal (`MIN_DIRECTION`) — and a
//!   search that reaches absurdly far behind the origin (`MAX_BACK`) go to the
//!   reference scan, which is the definition of the right answer.
//!
//! `tests/broad_phase.rs` runs every fixture of the crate at four values of
//! `t_min` against the scan and against [`Bvh`](crate::Bvh), bit for bit, and
//! `tests/obvhs.rs` does the same on a generated slab with a thousand surfaces.
//!
//! # What it costs
//!
//! A CWBVH node is 80 bytes for up to eight children, and the compression is
//! lossy in the boxes only — never outward — so the tree is built once and is
//! about a fifth of the memory of a binary tree with two leaves per node. The
//! build is the expensive part and is not in the same league as the median
//! split: it sorts, tests split candidates and reinserts, which is worth a
//! millisecond rather than a microsecond on a thousand surfaces inside a trace
//! that takes a second. Since a scene is built once and traced many times, the
//! build is measured separately from the trace in the report.
//!
//! [`obvhs`]: https://crates.io/crates/obvhs

use core::mem::size_of;
use std::time::Duration;

use obvhs::Boundable;
use obvhs::BvhBuildParams;
use obvhs::aabb::Aabb as WideAabb;
use obvhs::cwbvh::CwBvh;
use obvhs::cwbvh::builder::build_cwbvh;
use obvhs::cwbvh::node::CwBvhNode;
use obvhs::ray::{Ray as WideRay, RayHit};
use taffeta_core::Ray;

use crate::bvh::{Aabb, DEFAULT_MIN_SURFACES, Reciprocal, Wide, spans_the_scene, surface_bounds, typical_length};
use crate::error::Result;
use crate::scene::{BroadPhase, SceneSurface, consider, nearest_in};

/// Slack on every box handed to the wide tree, relative to the largest
/// coordinate of any box in the scene.
///
/// The wide tree carries its boxes as `f32`, tests its nodes in `f32`, and
/// compresses the child extents of a node to eight bits (rounded outward, so the
/// compression itself is safe). A `f32` resolves `1.2e-7` of the coordinate it
/// holds, so this many — sixteen times the resolution, or about 0.6 µm at the
/// corner of a 300 mm slab — dwarfs every rounding the round trip can make. A
/// box larger than its surface only makes the walk less selective.
const PAD_REL: f64 = 2e-6;

/// Floor under [`PAD_REL`], in mm, for a scene whose coordinates are all small.
const PAD_ABS: f64 = 1e-6;

/// The smallest ray parameter `obvhs` can be asked about, in mm.
///
/// Its slab test clamps every node entry at `1e-4` (`obvhs::cwbvh::node::EPSILON`):
/// a box that ends before that is never visited. The ray is therefore handed
/// over shifted back along itself by at least this much, so that the clamp falls
/// behind every parameter the caller asked about.
const T_FLOOR: f64 = 1e-4;

/// How much longer than a hit's own parameter the cut-short threshold may be,
/// relative to that parameter.
///
/// The threshold is compared against node entries computed in `f32`, so a tie at
/// the hit's parameter must not be lost to a rounding error of the entry. A few
/// hundred times `f32`'s own resolution covers a transform that is two
/// multiplies and an add on either side of the comparison.
const PRUNE_SLACK_REL: f64 = 1e-5;

/// Floor under [`PRUNE_SLACK_REL`], in mm.
const PRUNE_SLACK_ABS: f64 = 1e-4;

/// Band of direction components, in mm per mm of travel, that the wide tree is
/// not asked about.
///
/// `obvhs` inverts a direction component with `safe_inverse`, which substitutes
/// `1e7` for the reciprocal of anything under `f32::EPSILON` (1.19e-7) — a
/// reciprocal that is then too *small*, which narrows the slab the axis tests
/// instead of widening it, and a narrowed slab is the one way a broad phase can
/// lose a hit. A component of exactly zero is fine and common (an axial ray): the
/// substitute is enormous, so the axis constrains nothing, and the padded box
/// answers correctly. Anything in the open band below this one is therefore
/// answered by the reference scan. A real trace never produces one — 1e-6 of a
/// unit direction is 0.00006° — and an axial ray is not in the band.
const MIN_DIRECTION: f64 = 1e-6;

/// How far behind its origin a search may reach and still be handed to the wide
/// tree, in mm.
///
/// The ray is shifted back by the distance the caller's `t_min` needs (see
/// [`T_FLOOR`]), and a caller asking for hits ten metres behind the origin is
/// asking about a scene the tree was not built for. Such a search, and one whose
/// shift would not be a finite number, go to the reference scan.
const MAX_BACK: f64 = 1e4;

/// One surface's box, as the wide tree sees it.
///
/// `obvhs` builds from anything that can answer with an [`WideAabb`] and hands
/// back a primitive index into the slice it was given, so a leaf slot is a
/// position in the list built below and the surface it stands for is the entry at
/// that position in `surface_of_leaf`.
#[derive(Debug, Clone, Copy)]
struct Leaf {
    /// The padded world box of one surface.
    aabb: WideAabb,
}

impl Boundable for Leaf {
    fn aabb(&self) -> WideAabb {
        self.aabb
    }
}

/// A [`BroadPhase`] over `obvhs`'s eight-wide compressed BVH.
///
/// Built once from the scene with [`ObvhsBroadPhase::new`] and handed to
/// [`Scene::with_broad_phase`](crate::Scene::with_broad_phase). It answers with
/// the surface the reference scan answers with, ties included, because it only
/// ever decides which surfaces are worth asking; see the module docs for why it
/// cannot leave one out.
///
/// This is the measuring stick of `docs/obvhs-broadphase-report.md`, not the
/// default: it is behind the `obvhs` cargo feature so the default build and the
/// default search are unchanged.
#[derive(Debug)]
pub struct ObvhsBroadPhase {
    /// The wide tree, or `None` when the scene was too small to be worth one.
    tree: Option<CwBvh>,
    /// The surface each of the tree's leaf slots stands for, by slot.
    surface_of_leaf: Vec<usize>,
    /// Each surface's own box, by surface id, for the leaf-level prune.
    boxes: Vec<Option<Aabb>>,
    /// Surfaces with no usable box, which every ray tests.
    always: Vec<usize>,
    /// Surfaces whose box spans the scene, so they are not in the tree at all.
    ///
    /// The same list, kept for the same reason, as [`Bvh`](crate::Bvh) — and with
    /// [`ObvhsBroadPhase::with_span_split`] the same rule that fills it. Empty
    /// when the split was not asked for, so the two recipes can be measured
    /// against each other on one scene.
    wide: Vec<Wide>,
}

impl ObvhsBroadPhase {
    /// Indexes the surfaces with the default crossover, in `obvhs`'s own
    /// "medium build" — the preset it recommends as the balance of build time
    /// against traversal speed.
    #[must_use]
    pub fn new(surfaces: &[SceneSurface]) -> Self {
        Self::with_min_surfaces(surfaces, DEFAULT_MIN_SURFACES)
    }

    /// Indexes the surfaces, keeping the linear scan below `min_surfaces`.
    ///
    /// Nothing is built below the crossover, which is what lets the equivalence
    /// tests index a three-surface fixture instead of being answered by the scan
    /// on both sides.
    #[must_use]
    pub fn with_min_surfaces(surfaces: &[SceneSurface], min_surfaces: usize) -> Self {
        Self::build(surfaces, min_surfaces, false)
    }

    /// [`ObvhsBroadPhase::with_min_surfaces`], with the crate's own rule for the
    /// boxes that ruin a hierarchy: a box more than twice the scene's typical box
    /// is kept out of the tree and tested one slab at a time afterwards.
    ///
    /// [`Bvh`](crate::Bvh) has done this since the rims of a cascade were
    /// measured at 24 to 41 % of a trace (`docs/milestone-2-report.md` §10.1), and
    /// a wide tree is no better at pruning above a box that encloses the scene
    /// than a binary one. Handing the wide tree the same split is what separates
    /// "the wide tree is worse" from "the wide tree was handed a tree-eating box",
    /// which is the whole question of `docs/obvhs-broadphase-report.md`.
    #[must_use]
    pub fn with_span_split(surfaces: &[SceneSurface], min_surfaces: usize) -> Self {
        Self::build(surfaces, min_surfaces, true)
    }

    /// The one build, with the span split on or off.
    fn build(surfaces: &[SceneSurface], min_surfaces: usize, span_split: bool) -> Self {
        let mut always = Vec::new();
        let mut boxes: Vec<Option<Aabb>> = Vec::with_capacity(surfaces.len());
        let mut largest = 0.0_f64;
        for scene_surface in surfaces {
            let bounds = surface_bounds(scene_surface).aabb;
            if let Some(bounds) = bounds {
                let reach = bounds
                    .min
                    .iter()
                    .chain(bounds.max.iter())
                    .fold(0.0_f64, |reach, coordinate| reach.max(coordinate.abs()));
                largest = largest.max(reach);
            }
            boxes.push(bounds);
        }
        let pad = PAD_ABS + PAD_REL * largest;
        let whole: Vec<(usize, Aabb)> = boxes
            .iter()
            .enumerate()
            .filter_map(|(id, bounds)| bounds.map(|bounds| (id, bounds)))
            .collect();
        let typical = typical_length(&whole);
        let mut surface_of_leaf = Vec::with_capacity(surfaces.len());
        let mut leaves: Vec<Leaf> = Vec::with_capacity(surfaces.len());
        let mut wide = Vec::new();
        for (id, bounds) in &whole {
            if span_split && spans_the_scene(bounds, typical) {
                wide.push(Wide::of(*id, bounds));
            } else {
                surface_of_leaf.push(*id);
                leaves.push(Leaf {
                    aabb: wide_box(bounds, pad),
                });
            }
        }
        always.extend(
            boxes
                .iter()
                .enumerate()
                .filter_map(|(id, bounds)| bounds.is_none().then_some(id)),
        );
        let mut tree = None;
        if surfaces.len() >= min_surfaces && leaves.len() > 1 {
            // The build measures itself; the caller measures the whole thing.
            let mut elapsed = Duration::default();
            let built = build_cwbvh(&leaves, BvhBuildParams::medium_build(), &mut elapsed);
            tree = (!built.nodes.is_empty()).then_some(built);
        }
        Self {
            tree,
            surface_of_leaf,
            boxes,
            always,
            wide,
        }
    }

    /// Surface ids that every ray tests, because their shape is not bounded.
    #[must_use]
    pub fn always_tested(&self) -> &[usize] {
        &self.always
    }

    /// Number of eight-wide nodes, or zero when the scene was too small to be
    /// indexed.
    #[must_use]
    pub fn node_count(&self) -> usize {
        self.tree.as_ref().map_or(0, |tree| tree.nodes.len())
    }

    /// Whether the wide tree is in use, rather than the linear-scan fallback.
    #[must_use]
    pub fn is_built(&self) -> bool {
        self.tree.is_some()
    }

    /// Roughly how much memory the search holds, in bytes: the nodes, the
    /// primitive table and the per-surface boxes it keeps for the leaf prune.
    #[must_use]
    pub fn bytes(&self) -> usize {
        let nodes = self.tree.as_ref().map_or(0, |tree| {
            tree.nodes.len() * size_of::<CwBvhNode>() + tree.primitive_indices.len() * size_of::<u32>()
        });
        nodes
            + self.surface_of_leaf.len() * size_of::<usize>()
            + self.boxes.len() * size_of::<Option<Aabb>>()
            + self.always.len() * size_of::<usize>()
            + self.wide.len() * size_of::<Wide>()
    }

    /// The tree to walk, or `None` when this ray has to be answered by the
    /// reference scan: no tree, a ray whose coordinates are not finite, or a
    /// direction the wide tree cannot invert honestly ([`MIN_DIRECTION`]).
    fn index(&self, ray: &Ray) -> Option<&CwBvh> {
        let tree = self.tree.as_ref()?;
        let finite = ray
            .origin
            .iter()
            .chain(ray.direction.iter())
            .all(|value| value.is_finite());
        if !finite {
            return None;
        }
        let honest = ray
            .direction
            .iter()
            .all(|component| *component == 0.0 || component.abs() >= MIN_DIRECTION);
        (honest && !tree.nodes.is_empty()).then_some(tree)
    }

    /// How far back along itself the ray must be shifted so that no parameter the
    /// caller asked about falls under [`T_FLOOR`], or `None` when that shift is
    /// not one the tree should be asked to make.
    fn back(&self, t_min: f64) -> Option<f64> {
        let back = T_FLOOR + (T_FLOOR - t_min).max(0.0);
        (back.is_finite() && back <= MAX_BACK).then_some(back)
    }

    /// The surface the tree's primitive `primitive` stands for.
    fn surface_of(&self, primitive: usize) -> Option<usize> {
        let tree = self.tree.as_ref()?;
        let leaf = *tree.primitive_indices.get(primitive)?;
        self.surface_of_leaf.get(leaf as usize).copied()
    }

    /// Whether the ray reaches the surface inside its own box.
    ///
    /// The leaf-level prune, the same one [`Bvh`](crate::Bvh) makes: a surface
    /// with no box is reachable (it is on the always-test list anyway), and a
    /// surface whose box the ray misses cannot be hit inside its aperture, so
    /// `consider` would have thrown the hit away. The ray's reciprocals are in
    /// hand, as they are for [`Bvh`](crate::Bvh) — a division per leaf test
    /// would cost more than the test saves.
    fn reaches(&self, id: usize, ray: &Ray, reciprocal: &Reciprocal, t_min: f64) -> bool {
        match self.boxes.get(id) {
            Some(Some(bounds)) => bounds.entry(ray, reciprocal, t_min).is_some(),
            _ => true,
        }
    }
}

/// The wide tree's own box for a world box, grown by `pad` on every face.
///
/// The conversion is written through `Into` so this crate needs no `glam`
/// dependency of its own — `obvhs` carries its boxes as `glam`'s `f32` vectors,
/// and a `[f32; 3]` is one.
fn wide_box(bounds: &Aabb, pad: f64) -> WideAabb {
    let mut low = [0.0_f32; 3];
    let mut high = [0.0_f32; 3];
    for axis in 0..3 {
        // A cast that overflows gives an infinity, which is a box nothing can
        // prune — larger than the surface, never smaller.
        #[allow(clippy::cast_possible_truncation)]
        {
            low[axis] = (bounds.min[axis] - pad) as f32;
            high[axis] = (bounds.max[axis] + pad) as f32;
        }
    }
    WideAabb::new(low.into(), high.into())
}

/// The ray in the wide tree's own terms: shifted back by `back`, and in `f32`.
///
/// The direction is never altered other than by the `f32` rounding, so the
/// parameters the tree reasons about are the caller's parameters plus `back`.
fn wide_ray(ray: &Ray, back: f64) -> WideRay {
    let origin = ray.origin - ray.direction * back;
    let mut from = [0.0_f32; 3];
    let mut along = [0.0_f32; 3];
    for axis in 0..3 {
        #[allow(clippy::cast_possible_truncation)]
        {
            from[axis] = origin[axis] as f32;
            along[axis] = ray.direction[axis] as f32;
        }
    }
    WideRay::new(from.into(), along.into(), 0.0, f32::INFINITY)
}

/// The cutoff the walk is cut short at: the best hit in hand, loosened so that a
/// tie at its parameter survives the `f32` comparison, in the shifted parameter
/// the tree works in.
fn cutoff(best: &Option<(usize, taffeta_core::SurfaceHit)>, back: f64) -> f32 {
    let Some((_, hit)) = best else {
        return f32::INFINITY;
    };
    let t = hit.global.t;
    let loose = t + back + t.abs() * PRUNE_SLACK_REL + PRUNE_SLACK_ABS;
    // A hit the caller asked for is finite; a NaN would silence the walk, so it
    // is not allowed to leave this function.
    #[allow(clippy::cast_possible_truncation)]
    let loose = loose as f32;
    if loose.is_finite() { loose } else { f32::INFINITY }
}

/// How far back a ray is shifted when there is no `t_min` to shift it for, in mm.
///
/// Enough to put the tree's own parameter floor (`T_FLOOR`) behind the origin,
/// which is all a candidate list needs: a ray is a half-line, so a box the ray
/// meets strictly behind its origin is not a box the ray meets.
const CANDIDATE_BACK: f64 = 2.0 * T_FLOOR;

impl BroadPhase for ObvhsBroadPhase {
    fn name(&self) -> &'static str {
        if self.tree.is_some() { "obvhs" } else { "linear scan" }
    }

    /// Every surface whose box the ray meets from just behind its origin onwards,
    /// in no particular order.
    ///
    /// This method has no `t_min` to be given, so the half-line is what it
    /// enumerates: the list holds the surfaces met at any parameter from
    /// `T_FLOOR` behind the origin onwards, which is every parameter the ray
    /// really has. A surface met strictly *behind* the origin is not offered —
    /// [`BroadPhase::nearest_avoiding`] does offer one, because it is handed the
    /// caller's `t_min` and shifts the ray to cover it.
    fn candidates(&self, surface_count: usize, ray: &Ray, out: &mut Vec<usize>) {
        out.clear();
        let Some(tree) = self.index(ray) else {
            out.extend(0..surface_count);
            return;
        };
        out.extend(self.always.iter().copied());
        let reciprocal = Reciprocal::new(ray);
        tree.ray_traverse_anyhit(wide_ray(ray, CANDIDATE_BACK), |_wide, primitive| {
            if let Some(id) = self.surface_of(primitive)
                && self.reaches(id, ray, &reciprocal, f64::NEG_INFINITY)
            {
                out.push(id);
            }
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
    ) -> Result<Option<(usize, taffeta_core::SurfaceHit)>> {
        // No tree, a ray the `f32` tree cannot be trusted with, or a search that
        // reaches further behind its origin than the tree is asked to: the
        // reference scan answers, which is the definition of the right answer.
        let Some(tree) = self.index(ray) else {
            return nearest_in(surfaces, 0..surfaces.len(), ray, t_min, skip);
        };
        let Some(back) = self.back(t_min) else {
            return nearest_in(surfaces, 0..surfaces.len(), ray, t_min, skip);
        };
        let mut best: Option<(usize, taffeta_core::SurfaceHit)> = None;
        for &id in &self.always {
            consider(surfaces, id, ray, t_min, skip, &mut best)?;
        }
        // The walk is cut short once nothing left can beat the hit in hand, so
        // the callback closes over it; an intersection error is carried out of
        // the closure rather than lost in it.
        let mut failure = None;
        let reciprocal = Reciprocal::new(ray);
        let mut hit = RayHit::none();
        tree.ray_traverse(wide_ray(ray, back), &mut hit, |_wide, primitive| {
            let Some(id) = self.surface_of(primitive) else {
                return f32::INFINITY;
            };
            if self.reaches(id, ray, &reciprocal, t_min)
                && let Err(error) = consider(surfaces, id, ray, t_min, skip, &mut best)
            {
                failure = Some(error);
                return f32::INFINITY;
            }
            cutoff(&best, back)
        });
        if let Some(error) = failure {
            return Err(error);
        }
        // The surfaces whose box spans the scene: one slab each, across the
        // surface, taken last so the hit the walk found can prune them.
        let limit = best.as_ref().map_or(f64::INFINITY, |(_, hit)| hit.global.t);
        for wide in &self.wide {
            if wide.reaches(ray, &reciprocal, t_min, limit) {
                consider(surfaces, wide.id, ray, t_min, skip, &mut best)?;
            }
        }
        Ok(best)
    }
}
