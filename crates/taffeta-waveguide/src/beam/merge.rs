//! Discrete merge keys, polygon arrangements, and incoherent Stokes transport
//! for M1b beam merging.
//!
//! Beams that leave the same planar surface on the same side with the same
//! discrete [`DirectionClass`] (and, under [`MergePolicy::Signature`], the same
//! [`PathSignature`] exponent vector) travel along identical directions and add
//! incoherently. They are overlaid onto a single 2-D [`Arrangement`] in the
//! surface's local `(x, y)` coordinates using `i_overlay`, keeping the number
//! of active pieces bounded by the scene geometry rather than the path tree.

use core::hash::Hash;
use std::collections::HashMap;
use std::rc::Rc;

use taffeta_core::Vec3;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::BranchKind;
use taffeta_core::polarization::Stokes;
use taffeta_core::snell::Side;

use crate::beam::SignatureEvent;
use crate::beam::decay::measure_from_origin;
use crate::beam::poly::{MIN_AREA, Poly2, bbox_overlaps, difference_shapes, intersect_shapes, union_shapes};
use crate::beam::visibility::{PlanarSurface, shapes_bbox};

/// Equivalence classes of surface plane normals in a planar [`Scene`](crate::Scene),
/// precomputed once in [`BeamTracer::new`](crate::BeamTracer::new).
///
/// Surfaces whose planes are parallel (identical unit normal up to sign) share
/// the same `u16` class id. All subsequent direction-class transitions during
/// tracing use only these integer ids, never floating-point direction comparisons.
#[derive(Debug, Clone)]
pub(crate) struct NormalClasses {
    /// Normal class id for each surface in the scene.
    surface_class: Vec<u16>,
    /// Pairwise orthogonality table `orthogonal[c1 * n + c2]`.
    orthogonal: Vec<bool>,
    /// Number of distinct normal classes.
    num_classes: usize,
}

impl NormalClasses {
    /// Classifies all planar surfaces in `planes` by their canonical unit normal.
    pub(crate) fn of(planes: &[PlanarSurface]) -> Self {
        let mut class_normals: Vec<Vec3> = Vec::new();
        let mut surface_class = Vec::with_capacity(planes.len());

        for pl in planes {
            let n = canonical_normal(pl.normal);
            let found = class_normals.iter().position(|existing| (*existing - n).norm() < 1e-12);
            let cid = match found {
                Some(idx) => idx,
                None => {
                    let idx = class_normals.len();
                    class_normals.push(n);
                    idx
                }
            };
            #[allow(clippy::cast_possible_truncation)]
            surface_class.push(cid as u16);
        }

        let num_classes = class_normals.len();
        let mut orthogonal = vec![false; num_classes * num_classes];
        for i in 0..num_classes {
            for j in 0..num_classes {
                orthogonal[i * num_classes + j] = class_normals[i].dot(&class_normals[j]).abs() < 1e-12;
            }
        }

        Self {
            surface_class,
            orthogonal,
            num_classes,
        }
    }

    /// Normal class id of `surface_id`.
    #[inline]
    pub(crate) fn class_of(&self, surface_id: usize) -> u16 {
        self.surface_class[surface_id]
    }

    /// Whether two normal classes have mutually perpendicular plane normals.
    #[inline]
    pub(crate) fn are_orthogonal(&self, a: u16, b: u16) -> bool {
        let ia = usize::from(a);
        let ib = usize::from(b);
        ia < self.num_classes && ib < self.num_classes && self.orthogonal[ia * self.num_classes + ib]
    }
}

/// Canonicalizes a unit normal up to sign so parallel planes with opposite
/// orientations map to the same vector.
fn canonical_normal(n: Vec3) -> Vec3 {
    let u = n.normalize();
    if u.x.abs() > 1e-12 {
        if u.x < 0.0 { -u } else { u }
    } else if u.y.abs() > 1e-12 {
        if u.y < 0.0 { -u } else { u }
    } else if u.z < 0.0 {
        -u
    } else {
        u
    }
}

/// Discrete integer ids for distinct complex refractive indices at a single
/// trace wavelength.
#[derive(Debug, Default)]
pub(crate) struct MediumTable {
    entries: Vec<(u64, u64)>,
}

impl MediumTable {
    /// Interns `index` (normalizing `-0.0` to `+0.0`) and returns its integer id.
    pub(crate) fn intern(&mut self, index: Index) -> u32 {
        let re = if index.re == 0.0 {
            0.0_f64.to_bits()
        } else {
            index.re.to_bits()
        };
        let im = if index.im == 0.0 {
            0.0_f64.to_bits()
        } else {
            index.im.to_bits()
        };
        let key = (re, im);
        if let Some(pos) = self.entries.iter().position(|&e| e == key) {
            #[allow(clippy::cast_possible_truncation)]
            return pos as u32;
        }
        let id = self.entries.len();
        self.entries.push(key);
        #[allow(clippy::cast_possible_truncation)]
        {
            id as u32
        }
    }
}

/// One reduced run of planar operations on surfaces sharing a single normal class.
///
/// For any sequence of reflections, refractions, and linear-grating diffractions
/// on parallel planes with normal class `normal_class`, the outgoing direction is
/// uniquely determined by:
/// - the accumulated integer grating order vector `orders`,
/// - the net reflection parity `reflected` (mod 2), and
/// - the net medium transition `in_medium -> out_medium`.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct PlaneOp {
    normal_class: u16,
    reflected: bool,
    in_medium: u32,
    out_medium: u32,
    /// Sorted sparse `((surface_id, region_index), net_order)` with zero-order
    /// entries removed.
    orders: Vec<((usize, Option<usize>), i32)>,
}

impl PlaneOp {
    #[inline]
    fn is_identity(&self) -> bool {
        !self.reflected && self.in_medium == self.out_medium && self.orders.is_empty()
    }

    #[inline]
    fn is_pure_reflection(&self) -> bool {
        self.reflected && self.in_medium == self.out_medium && self.orders.is_empty()
    }

    fn add_order(&mut self, gid: (usize, Option<usize>), order: i32) {
        if order == 0 {
            return;
        }
        match self.orders.binary_search_by_key(&gid, |&(k, _)| k) {
            Ok(idx) => {
                let next = self.orders[idx].1 + order;
                if next == 0 {
                    self.orders.remove(idx);
                } else {
                    self.orders[idx].1 = next;
                }
            }
            Err(idx) => {
                self.orders.insert(idx, (gid, order));
            }
        }
    }
}

/// Purely discrete algebraic direction class relative to the launch direction.
///
/// Never compares floating-point direction vectors: equality and hashing are
/// defined entirely over integer normal-class ids, medium ids, reflection
/// parities, and accumulated grating orders.
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
pub(crate) struct DirectionClass {
    ops: Vec<PlaneOp>,
}

impl DirectionClass {
    /// Returns the launch direction class (empty operation word).
    #[must_use]
    pub(crate) fn launch() -> Self {
        Self { ops: Vec::new() }
    }

    /// Computes the child direction class after taking `kind` at
    /// `(surface_id, region_index)` from `in_medium` into `out_medium`.
    #[must_use]
    pub(crate) fn after_branch(
        &self,
        normals: &NormalClasses,
        surface_id: usize,
        region_index: Option<usize>,
        kind: BranchKind,
        in_medium: u32,
        out_medium: u32,
    ) -> Self {
        let mut next = self.clone();
        let n_class = normals.class_of(surface_id);
        match kind {
            BranchKind::Transmitted => {
                // Pass-through: direction unchanged.
            }
            BranchKind::Refracted => {
                if in_medium != out_medium {
                    next.apply_op(normals, n_class, false, in_medium, out_medium, None);
                }
            }
            BranchKind::Reflected | BranchKind::TotalInternalReflection => {
                next.apply_op(normals, n_class, true, in_medium, in_medium, None);
            }
            BranchKind::Diffracted { order, side } => {
                let reflected = side == Side::Reflect;
                let effective_out = if reflected { in_medium } else { out_medium };
                let ord = (order != 0).then_some(((surface_id, region_index), order));
                if ord.is_some() || reflected || in_medium != effective_out {
                    next.apply_op(normals, n_class, reflected, in_medium, effective_out, ord);
                }
            }
        }
        next
    }

    fn apply_op(
        &mut self,
        normals: &NormalClasses,
        normal_class: u16,
        reflected: bool,
        in_medium: u32,
        out_medium: u32,
        order: Option<((usize, Option<usize>), i32)>,
    ) {
        if let Some(last) = self.ops.last_mut()
            && last.normal_class == normal_class
        {
            last.reflected ^= reflected;
            last.out_medium = out_medium;
            if let Some((gid, ord)) = order {
                last.add_order(gid, ord);
            }
            if last.is_identity() {
                self.ops.pop();
            }
            return;
        }

        let mut orders = Vec::new();
        if let Some((gid, ord)) = order {
            orders.push((gid, ord));
        }
        self.ops.push(PlaneOp {
            normal_class,
            reflected,
            in_medium,
            out_medium,
            orders,
        });

        // Canonicalize adjacent orthogonal pure reflections so R_x R_y R_x reduces to R_y.
        self.reduce_orthogonal_reflections(normals);
    }

    fn reduce_orthogonal_reflections(&mut self, normals: &NormalClasses) {
        let mut idx = self.ops.len();
        while idx >= 2 {
            let a_idx = idx - 2;
            let b_idx = idx - 1;
            if self.ops[a_idx].is_pure_reflection() && self.ops[b_idx].is_pure_reflection() {
                let ca = self.ops[a_idx].normal_class;
                let cb = self.ops[b_idx].normal_class;
                if ca == cb {
                    // Two identical pure reflections cancel completely.
                    self.ops.remove(b_idx);
                    self.ops.remove(a_idx);
                    idx = self.ops.len().min(a_idx + 1);
                    continue;
                }
                if normals.are_orthogonal(ca, cb) && ca > cb {
                    self.ops.swap(a_idx, b_idx);
                    idx = a_idx + 1;
                    continue;
                }
            }
            break;
        }
    }
}

/// Discrete key identifying one mergeable beam arrangement.
///
/// Within a single [`BeamTracer::trace_field`](crate::BeamTracer::trace_field)
/// call, the launch field angle and wavelength are fixed, so two beams can merge
/// whenever they share `(surface, outgoing_side, direction_class)` (and, under
/// [`MergePolicy::Signature`](crate::MergePolicy::Signature), the same sorted
/// `PathSignature` exponent vector).
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(crate) struct MergeKey {
    /// Surface id the beams are leaving.
    pub(crate) surface: usize,
    /// Side of the surface the beams travel towards (`local_dir.z > 0.0`).
    pub(crate) outgoing_side: bool,
    /// Discrete algebraic direction class.
    pub(crate) direction_class: DirectionClass,
    /// Sorted `PathSignature` exponent vector when `MergePolicy::Signature` is
    /// active, or `None` under `MergePolicy::Geometry`.
    pub(super) signature_exponents: Option<Rc<Vec<(SignatureEvent, u32)>>>,
    /// Slope of the density on the surface after absorption, binned: zero for
    /// a uniform beam. Beams of different slopes cannot be added to one.
    pub(crate) slope: [i64; 2],
}

/// One disjoint polygon piece inside a pending [`Arrangement`], stored in the
/// leaving surface's local `(x, y)` coordinates.
#[derive(Debug, Clone)]
pub(crate) struct ArrPiece {
    /// Polygon footprint in the leaving surface's local `(x, y)` mm.
    pub(crate) poly: Poly2,
    /// Cached axis-aligned bounding box `[min_x, max_x, min_y, max_y]`.
    pub(crate) bbox: [f64; 4],
    /// Cached polygon area in mm².
    pub(crate) area: f64,
    /// Slope of all densities on the surface: they fall as `exp(−slope·r)`,
    /// with `r` from the surface's origin, where their values are taken.
    pub(crate) slope: [f64; 2],
    /// Integral of that exponential over the polygon; the area without a slope.
    pub(crate) measure: f64,
    /// Optical power per unit local surface area (W/mm²).
    pub(crate) power_density: f64,
    /// Optional Stokes density (Stokes/mm²) in the canonical `(u_d, v_d)`
    /// transverse basis of the arrangement's propagation direction.
    pub(crate) stokes_density: Option<Stokes>,
    /// Geometric `area_factor` per unit local surface area (1/mm²), used under
    /// [`MergePolicy::Signature`](crate::MergePolicy::Signature) to preserve
    /// exact monomial re-weighting.
    pub(crate) area_factor_density: f64,
}

/// Minimum sliver thickness in mm (`1e-11 mm = 0.01 pm`).
///
/// Repeated `i_overlay` float-to-`i64` round-trips and 3-D plane lifts can
/// shift coincident edges by `~1e-14 mm`, producing zero-measure slivers whose
/// area (`~1e-13 mm²`) still exceeds [`MIN_AREA`] (`1e-18 mm²`). Dropping such
/// sub-picometre slivers prevents exponential fragmentation while conserving
/// power to machine precision via the per-overlay energy rescaling.
const SLIVER_DIM_MM: f64 = 1e-11;

/// Returns `true` if `poly` is a sub-picometre numerical sliver (bbox thinner
/// than [`SLIVER_DIM_MM`] or area `< 1e-12 * ref_area`).
#[inline]
fn is_sliver(poly: &Poly2, area: f64, ref_area: f64) -> bool {
    if area <= MIN_AREA || area <= 1e-12 * ref_area {
        return true;
    }
    let b = poly.bbox();
    let dx = b[1] - b[0];
    let dy = b[3] - b[2];
    if dx <= SLIVER_DIM_MM || dy <= SLIVER_DIM_MM {
        return true;
    }
    // Check average thickness `area / max_extent` for diagonal slivers.
    let max_dim = dx.max(dy);
    area <= SLIVER_DIM_MM * max_dim
}

impl ArrPiece {
    /// Builds a new piece, returning `None` if the polygon area is below
    /// [`MIN_AREA`].
    pub(crate) fn new(
        poly: Poly2,
        slope: [f64; 2],
        power_density: f64,
        stokes_density: Option<Stokes>,
        area_factor_density: f64,
    ) -> Option<Self> {
        let area = poly.area();
        let measure = measure_from_origin(&poly, slope);
        if area <= MIN_AREA || !measure.is_normal() {
            return None;
        }
        let bbox = poly.bbox();
        Some(Self {
            poly,
            bbox,
            area,
            slope,
            measure,
            power_density,
            stokes_density,
            area_factor_density,
        })
    }

    /// Like [`Self::new`], but also drops sub-picometre numerical slivers
    /// relative to `ref_area`.
    fn new_non_sliver(
        poly: Poly2,
        slope: [f64; 2],
        ref_area: f64,
        power_density: f64,
        stokes_density: Option<Stokes>,
        area_factor_density: f64,
    ) -> Option<Self> {
        let area = poly.area();
        let measure = measure_from_origin(&poly, slope);
        if is_sliver(&poly, area, ref_area) || !measure.is_normal() {
            return None;
        }
        let bbox = poly.bbox();
        Some(Self {
            poly,
            bbox,
            area,
            slope,
            measure,
            power_density,
            stokes_density,
            area_factor_density,
        })
    }

    /// Whether this piece is only a rounding artefact, thinner than
    /// [`SLIVER_DIM_MM`].
    pub(crate) fn is_rounding_sliver(&self) -> bool {
        is_sliver(&self.poly, self.area, 0.0)
    }

    /// Total power carried by this piece.
    #[inline]
    pub(crate) fn power(&self) -> f64 {
        self.power_density * self.measure
    }

    /// Scales all carried densities by `factor` (used for machine-precision
    /// power conservation across polygon overlays).
    #[inline]
    fn scale_density(&mut self, factor: f64) {
        self.power_density *= factor;
        self.area_factor_density *= factor;
        if let Some(s) = &mut self.stokes_density {
            s.s0 *= factor;
            s.s1 *= factor;
            s.s2 *= factor;
            s.s3 *= factor;
        }
    }
}

/// A set of disjoint 2-D polygons on one surface plane, each carrying a
/// piecewise-constant power density (and optional Stokes / area-factor density).
#[derive(Debug, Clone, Default)]
pub(crate) struct Arrangement {
    pub(crate) pieces: Vec<ArrPiece>,
    /// Parallel contiguous bounding boxes for cache-friendly overlap scans.
    bboxes: Vec<[f64; 4]>,
    pub(crate) total_power: f64,
}

/// Per-pop statistics produced by [`Arrangement::auto_merge`].
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct AutoMergeStats {
    pub(crate) exact_coincidence_merges: usize,
    pub(crate) overlays_accepted: usize,
    pub(crate) overlays_rejected: usize,
    pub(crate) union_pieces_saved: usize,
    pub(crate) dropped_power: f64,
}

/// Minimum bounding-box intersection fraction (relative to the smaller piece's
/// area) required before `MergePolicy::Auto` attempts a partial-overlap
/// polygon overlay.
const AUTO_OVERLAP_MIN_FRAC: f64 = 0.25;

/// Quantization scale (`1e9` => `1e-9` mm grid) for hashing canonical polygon
/// vertices during exact-coincidence detection; candidate bucket matches are
/// verified against `1e-12` mm vertex tolerance.
const COINCIDE_HASH_SCALE: f64 = 1e9;
const COINCIDE_TOL_MM: f64 = 1e-12;

impl Arrangement {
    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.pieces.is_empty()
    }

    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.pieces.len()
    }

    /// Appends `inc` without running polygon overlay (used by
    /// [`MergePolicy::Auto`](crate::MergePolicy::Auto), which coalesces exact
    /// coincidences and decides whether to overlay at pop time).
    pub(crate) fn deposit_raw(&mut self, inc: ArrPiece) -> f64 {
        let inc_power = inc.power();
        if inc_power <= 0.0 || inc.area <= MIN_AREA {
            return inc_power.max(0.0);
        }
        self.total_power += inc_power;
        self.bboxes.push(inc.bbox);
        self.pieces.push(inc);
        0.0
    }

    /// Removes any piece whose total power is below `abs_cutoff`, returning
    /// `(culled_power, culled_count)`.
    pub(crate) fn cull_small_pieces(&mut self, abs_cutoff: f64) -> (f64, usize) {
        if abs_cutoff <= 0.0 || self.pieces.is_empty() {
            return (0.0, 0);
        }
        let mut culled_power = 0.0;
        let mut culled_count = 0_usize;
        let mut i = 0;
        while i < self.pieces.len() {
            let p = self.pieces[i].power();
            if p < abs_cutoff {
                culled_power += p;
                culled_count += 1;
                self.pieces.swap_remove(i);
                self.bboxes.swap_remove(i);
            } else {
                i += 1;
            }
        }
        if culled_count > 0 {
            self.total_power = self.pieces.iter().map(ArrPiece::power).sum();
        }
        (culled_power, culled_count)
    }

    /// Adaptive merge pass for [`MergePolicy::Auto`](crate::MergePolicy::Auto):
    ///
    /// 1. **Exact coincidence**: pieces with identical footprints (same vertex
    ///    set to `1e-12` mm after canonical rotation, indexed by quantized
    ///    vertex hash) add their densities in O(1) without calling `i_overlay`.
    /// 2. **Partial overlaps**: remaining pieces that pass a cheap bounding-box
    ///    overlap pre-test (or touch with equal density) are grouped into
    ///    clusters and trial-overlaid. If the trial overlay produces no more
    ///    pieces than the inputs it consumed (`<= k`), it is accepted;
    ///    otherwise it is discarded and the inputs are kept unmerged.
    pub(crate) fn auto_merge(&mut self, track_sig: bool, enable_union: bool) -> AutoMergeStats {
        let mut stats = AutoMergeStats::default();
        if self.pieces.len() <= 1 {
            return stats;
        }

        // Step 1: Exact-coincidence coalescing via quantized canonical vertex hash.
        let mut buckets: HashMap<Vec<(i64, i64)>, Vec<usize>> = HashMap::with_capacity(self.pieces.len());
        let mut exact_pieces: Vec<ArrPiece> = Vec::with_capacity(self.pieces.len());

        for inc in self.pieces.drain(..) {
            let key = canonical_poly_hash_key(&inc.poly);
            let entry = buckets.entry(key).or_default();
            let mut merged_into = None;
            for &idx in entry.iter() {
                if polys_coincide(&exact_pieces[idx].poly, &inc.poly, COINCIDE_TOL_MM) {
                    merged_into = Some(idx);
                    break;
                }
            }
            if let Some(idx) = merged_into {
                let dst = &mut exact_pieces[idx];
                let inv_measure = 1.0 / dst.measure;
                dst.power_density = (dst.power() + inc.power()) * inv_measure;
                dst.area_factor_density =
                    (dst.area_factor_density * dst.measure + inc.area_factor_density * inc.measure) * inv_measure;
                if let (Some(ds), Some(is)) = (&mut dst.stokes_density, inc.stokes_density) {
                    let s_dst = scale_stokes(*ds, dst.measure);
                    let s_inc = scale_stokes(is, inc.measure);
                    let mut sum = s_dst;
                    sum.add(&s_inc);
                    *ds = scale_stokes(sum, inv_measure);
                }
                stats.exact_coincidence_merges += 1;
            } else {
                let idx = exact_pieces.len();
                exact_pieces.push(inc);
                entry.push(idx);
            }
        }
        self.bboxes.clear();

        if exact_pieces.len() <= 1 {
            for p in exact_pieces {
                self.bboxes.push(p.bbox);
                self.pieces.push(p);
            }
            return stats;
        }

        // Step 2: Cheap bounding-box pre-test + per-cluster trial overlay.
        const TOUCH_EPS: f64 = 1e-9;
        exact_pieces.sort_by(|a, b| a.bbox[0].total_cmp(&b.bbox[0]));
        let n = exact_pieces.len();
        let mut visited = vec![false; n];
        let mut queue: Vec<usize> = Vec::new();
        let mut comp: Vec<usize> = Vec::new();
        let mut final_pieces: Vec<ArrPiece> = Vec::with_capacity(n);

        for start in 0..n {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            queue.clear();
            comp.clear();
            queue.push(start);
            comp.push(start);

            while let Some(u) = queue.pop() {
                let pu = &exact_pieces[u];
                let x_limit = pu.bbox[1] + TOUCH_EPS;
                let mut v = u + 1;
                while v < n && exact_pieces[v].bbox[0] <= x_limit {
                    if !visited[v] && should_try_overlay(pu, &exact_pieces[v], track_sig, enable_union, TOUCH_EPS) {
                        visited[v] = true;
                        queue.push(v);
                        comp.push(v);
                    }
                    v += 1;
                }
                let mut b = u;
                while b > 0 {
                    b -= 1;
                    if !visited[b]
                        && exact_pieces[b].bbox[1] + TOUCH_EPS >= pu.bbox[0]
                        && should_try_overlay(pu, &exact_pieces[b], track_sig, enable_union, TOUCH_EPS)
                    {
                        visited[b] = true;
                        queue.push(b);
                        comp.push(b);
                    }
                }
            }

            if comp.len() == 1 {
                final_pieces.push(exact_pieces[comp[0]].clone());
                continue;
            }

            let k = comp.len();
            let mut trial = Arrangement::default();
            let mut aborted = false;
            let mut trial_dropped = 0.0;
            // Allow modest intermediate growth when unioning may collapse pieces
            // back down, but abort early if fragmentation exceeds 2*k.
            let max_intermediate = if enable_union { 2 * k } else { k };
            for &idx in &comp {
                trial_dropped += trial.deposit(exact_pieces[idx].clone());
                if trial.len() > max_intermediate {
                    aborted = true;
                    break;
                }
            }
            let mut union_saved = 0_usize;
            if !aborted && enable_union {
                union_saved = trial.union_equal_density(track_sig);
            }
            if !aborted && trial.len() <= k {
                stats.overlays_accepted += 1;
                stats.union_pieces_saved += union_saved;
                stats.dropped_power += trial_dropped;
                final_pieces.extend(trial.pieces);
            } else {
                stats.overlays_rejected += 1;
                for &idx in &comp {
                    final_pieces.push(exact_pieces[idx].clone());
                }
            }
        }

        self.total_power = final_pieces.iter().map(ArrPiece::power).sum();
        for p in final_pieces {
            self.bboxes.push(p.bbox);
            self.pieces.push(p);
        }
        stats
    }

    /// Overlays `inc` onto this arrangement, adding densities on overlapping
    /// regions and preserving exact total power.
    ///
    /// Returns any negligible sliver power that could not be represented if
    /// all resulting fragments fell below [`MIN_AREA`] (0.0 in normal operation).
    pub(crate) fn deposit(&mut self, inc: ArrPiece) -> f64 {
        let inc_power = inc.power();
        if inc_power <= 0.0 || inc.area <= MIN_AREA {
            return inc_power.max(0.0);
        }
        if self.pieces.is_empty() {
            self.total_power += inc_power;
            self.bboxes.push(inc.bbox);
            self.pieces.push(inc);
            return 0.0;
        }

        // Fast contiguous bbox scan to collect only overlapping indices.
        let mut hit_indices: Vec<usize> = Vec::new();
        for (i, &bb) in self.bboxes.iter().enumerate() {
            if bbox_overlaps(bb, inc.bbox) {
                hit_indices.push(i);
            }
        }
        if hit_indices.is_empty() {
            self.total_power += inc_power;
            self.bboxes.push(inc.bbox);
            self.pieces.push(inc);
            return 0.0;
        }

        let mut touched_new: Vec<ArrPiece> = Vec::new();
        let mut touched_before_power = 0.0;
        let mut remaining: Vec<Poly2> = vec![inc.poly];
        let mut rem_bbox = inc.bbox;

        // Process overlapping candidates in reverse index order so `swap_remove`
        // never invalidates earlier indices.
        for &idx in hit_indices.iter().rev() {
            if remaining.is_empty() || !bbox_overlaps(self.bboxes[idx], rem_bbox) {
                continue;
            }
            let inter = intersect_shapes(std::slice::from_ref(&self.pieces[idx].poly), &remaining);
            if inter.is_empty() {
                continue;
            }
            let p = self.pieces.swap_remove(idx);
            self.bboxes.swap_remove(idx);
            touched_before_power += p.power();
            let p_only = difference_shapes(std::slice::from_ref(&p.poly), &remaining);
            let next_rem = difference_shapes(&remaining, std::slice::from_ref(&p.poly));

            let ref_area = p.area.max(inc.area);
            for poly in p_only {
                if let Some(ap) = ArrPiece::new_non_sliver(
                    poly,
                    p.slope,
                    ref_area,
                    p.power_density,
                    p.stokes_density,
                    p.area_factor_density,
                ) {
                    touched_new.push(ap);
                }
            }
            let sum_density = p.power_density + inc.power_density;
            let sum_stokes = add_opt_stokes(p.stokes_density, inc.stokes_density);
            let sum_af = p.area_factor_density + inc.area_factor_density;
            for poly in inter {
                if let Some(ap) = ArrPiece::new_non_sliver(poly, p.slope, ref_area, sum_density, sum_stokes, sum_af) {
                    touched_new.push(ap);
                }
            }
            remaining = next_rem
                .into_iter()
                .filter(|poly| !is_sliver(poly, poly.area(), inc.area))
                .collect();
            if !remaining.is_empty() {
                rem_bbox = shapes_bbox(&remaining);
            }
        }

        for poly in remaining {
            if let Some(ap) = ArrPiece::new_non_sliver(
                poly,
                inc.slope,
                inc.area,
                inc.power_density,
                inc.stokes_density,
                inc.area_factor_density,
            ) {
                touched_new.push(ap);
            }
        }

        let expected_touched = touched_before_power + inc_power;
        let actual_touched: f64 = touched_new.iter().map(ArrPiece::power).sum();
        let dropped = if actual_touched > 0.0 {
            let scale = expected_touched / actual_touched;
            if (scale - 1.0).abs() > 0.0 {
                for ap in &mut touched_new {
                    ap.scale_density(scale);
                }
            }
            0.0
        } else {
            expected_touched
        };

        for ap in touched_new {
            self.bboxes.push(ap.bbox);
            self.pieces.push(ap);
        }
        self.total_power = self.total_power - touched_before_power + (expected_touched - dropped);
        dropped
    }

    /// Unions adjacent pieces whose densities agree to `1e-12` relative,
    /// returning the number of pieces eliminated.
    pub(crate) fn union_equal_density(&mut self, check_area_factor: bool) -> usize {
        let n = self.pieces.len();
        if n <= 1 {
            return 0;
        }
        const TOUCH_EPS: f64 = 1e-9;

        // Sort by min_x so touching neighbors are found via bounded sweep.
        self.pieces.sort_by(|a, b| a.bbox[0].total_cmp(&b.bbox[0]));

        // Connected components over touching equal-density pieces.
        let mut visited = vec![false; n];
        let mut next_pieces: Vec<ArrPiece> = Vec::with_capacity(n);
        let mut queue: Vec<usize> = Vec::new();
        let mut comp: Vec<usize> = Vec::new();
        let mut saved = 0_usize;

        for start in 0..n {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            queue.clear();
            comp.clear();
            queue.push(start);
            comp.push(start);

            while let Some(u) = queue.pop() {
                let pu = &self.pieces[u];
                let x_limit = pu.bbox[1] + TOUCH_EPS;
                // Sweep forward while min_x <= x_limit.
                let mut v = u + 1;
                while v < n && self.pieces[v].bbox[0] <= x_limit {
                    if !visited[v] {
                        let pv = &self.pieces[v];
                        if bboxes_touch(pu.bbox, pv.bbox, TOUCH_EPS) && densities_match(pu, pv, check_area_factor) {
                            visited[v] = true;
                            queue.push(v);
                            comp.push(v);
                        }
                    }
                    v += 1;
                }
                // Also sweep backward for pieces that started earlier and span across u.
                let mut b = u;
                while b > 0 {
                    b -= 1;
                    if !visited[b] {
                        let pv = &self.pieces[b];
                        if pv.bbox[1] + TOUCH_EPS >= pu.bbox[0]
                            && bboxes_touch(pu.bbox, pv.bbox, TOUCH_EPS)
                            && densities_match(pu, pv, check_area_factor)
                        {
                            visited[b] = true;
                            queue.push(b);
                            comp.push(b);
                        }
                    }
                }
            }

            if comp.len() == 1 {
                next_pieces.push(self.pieces[comp[0]].clone());
                continue;
            }

            let polys: Vec<Poly2> = comp.iter().map(|&i| self.pieces[i].poly.clone()).collect();
            let unioned = union_shapes(&polys);
            if unioned.len() < comp.len() {
                let mut total_p = 0.0;
                let mut total_af = 0.0;
                let mut total_stokes: Option<Stokes> = None;
                for &i in &comp {
                    let p = &self.pieces[i];
                    total_p += p.power_density * p.measure;
                    total_af += p.area_factor_density * p.measure;
                    if let Some(s) = p.stokes_density {
                        let scaled = scale_stokes(s, p.measure);
                        total_stokes = add_opt_stokes(total_stokes, Some(scaled));
                    }
                }
                let slope = self.pieces[comp[0]].slope;
                let union_area: f64 = unioned.iter().map(Poly2::area).sum();
                let union_measure: f64 = unioned.iter().map(|poly| measure_from_origin(poly, slope)).sum();
                if union_area > MIN_AREA && union_measure.is_normal() {
                    let avg_rho = total_p / union_measure;
                    let avg_af = total_af / union_measure;
                    let avg_stokes = total_stokes.map(|s| scale_stokes(s, 1.0 / union_measure));
                    let mut created = Vec::with_capacity(unioned.len());
                    for poly in unioned {
                        if let Some(ap) = ArrPiece::new(poly, slope, avg_rho, avg_stokes, avg_af) {
                            created.push(ap);
                        }
                    }
                    if !created.is_empty() && created.len() < comp.len() {
                        saved += comp.len() - created.len();
                        next_pieces.extend(created);
                        continue;
                    }
                }
            }

            // Fall back to keeping the original pieces if union did not reduce count.
            for &i in &comp {
                next_pieces.push(self.pieces[i].clone());
            }
        }

        if saved > 0 {
            self.pieces = next_pieces;
            self.bboxes = self.pieces.iter().map(|p| p.bbox).collect();
        } else {
            // `self.pieces` was sorted by min_x above; keep `self.bboxes` in sync.
            self.bboxes = self.pieces.iter().map(|p| p.bbox).collect();
        }
        saved
    }

    /// Drains all pieces and resets `total_power` to zero.
    pub(crate) fn take(&mut self) -> (Vec<ArrPiece>, f64) {
        let p = self.total_power;
        self.total_power = 0.0;
        self.bboxes.clear();
        (core::mem::take(&mut self.pieces), p)
    }
}

#[inline]
fn bboxes_touch(a: [f64; 4], b: [f64; 4], eps: f64) -> bool {
    a[0] <= b[1] + eps && b[0] <= a[1] + eps && a[2] <= b[3] + eps && b[2] <= a[3] + eps
}

#[inline]
fn bbox_inter_area(a: [f64; 4], b: [f64; 4]) -> f64 {
    let dx = (a[1].min(b[1]) - a[0].max(b[0])).max(0.0);
    let dy = (a[3].min(b[3]) - a[2].max(b[2])).max(0.0);
    dx * dy
}

#[inline]
fn should_try_overlay(a: &ArrPiece, b: &ArrPiece, track_sig: bool, enable_union: bool, touch_eps: f64) -> bool {
    if enable_union && bboxes_touch(a.bbox, b.bbox, touch_eps) && densities_match(a, b, track_sig) {
        return true;
    }
    let inter = bbox_inter_area(a.bbox, b.bbox);
    inter >= AUTO_OVERLAP_MIN_FRAC * a.area.min(b.area)
}

/// Index of the lexicographically smallest `(x, y)` vertex of `contour`
/// (treating coordinates within `1e-12` as tied on `x`).
fn canonical_start_index(contour: &[[f64; 2]]) -> usize {
    let mut best = 0_usize;
    for i in 1..contour.len() {
        let a = contour[i];
        let b = contour[best];
        let dx = a[0] - b[0];
        if dx < -COINCIDE_TOL_MM || (dx.abs() <= COINCIDE_TOL_MM && a[1] < b[1] - COINCIDE_TOL_MM) {
            best = i;
        }
    }
    best
}

#[inline]
fn quantize_coord(v: f64) -> i64 {
    #[allow(clippy::cast_possible_truncation)]
    let q = (v * COINCIDE_HASH_SCALE).round() as i64;
    q
}

/// Builds a quantized canonical vertex-sequence hash key for `poly` (outer
/// ring rotated to its canonical start vertex, followed by sorted hole rings).
fn canonical_poly_hash_key(poly: &Poly2) -> Vec<(i64, i64)> {
    let n = poly.outer.len();
    let start = canonical_start_index(&poly.outer);
    let total_verts = n + poly.holes.iter().map(Vec::len).sum::<usize>() + poly.holes.len();
    let mut out = Vec::with_capacity(total_verts);
    for k in 0..n {
        let p = poly.outer[(start + k) % n];
        out.push((quantize_coord(p[0]), quantize_coord(p[1])));
    }
    if !poly.holes.is_empty() {
        let mut hole_keys: Vec<Vec<(i64, i64)>> = poly
            .holes
            .iter()
            .map(|h| {
                let hn = h.len();
                let hs = canonical_start_index(h);
                (0..hn)
                    .map(|k| {
                        let p = h[(hs + k) % hn];
                        (quantize_coord(p[0]), quantize_coord(p[1]))
                    })
                    .collect()
            })
            .collect();
        hole_keys.sort();
        for hk in hole_keys {
            out.push((i64::MIN, i64::MIN));
            out.extend(hk);
        }
    }
    out
}

/// Returns `true` if `a` and `b` have identical outer contour (and holes) up
/// to cyclic vertex rotation within `tol` mm.
fn contours_coincide(a: &[[f64; 2]], b: &[[f64; 2]], tol: f64) -> bool {
    let n = a.len();
    if n != b.len() {
        return false;
    }
    let sa = canonical_start_index(a);
    let sb = canonical_start_index(b);
    for k in 0..n {
        let pa = a[(sa + k) % n];
        let pb = b[(sb + k) % n];
        if (pa[0] - pb[0]).abs() > tol || (pa[1] - pb[1]).abs() > tol {
            return false;
        }
    }
    true
}

/// Returns `true` if two [`Poly2`] footprints have identical vertex sets to
/// `tol` mm after canonical rotation.
pub(crate) fn polys_coincide(a: &Poly2, b: &Poly2, tol: f64) -> bool {
    if a.outer.len() != b.outer.len() || a.holes.len() != b.holes.len() {
        return false;
    }
    if !contours_coincide(&a.outer, &b.outer, tol) {
        return false;
    }
    if a.holes.is_empty() {
        return true;
    }
    let mut matched = vec![false; b.holes.len()];
    for ha in &a.holes {
        let mut found = false;
        for (j, hb) in b.holes.iter().enumerate() {
            if !matched[j] && contours_coincide(ha, hb, tol) {
                matched[j] = true;
                found = true;
                break;
            }
        }
        if !found {
            return false;
        }
    }
    true
}

#[inline]
fn rel_close(a: f64, b: f64) -> bool {
    let scale = a.abs().max(b.abs()).max(1e-30);
    (a - b).abs() <= 1e-12 * scale
}

#[inline]
fn densities_match(a: &ArrPiece, b: &ArrPiece, check_af: bool) -> bool {
    if !rel_close(a.power_density, b.power_density) {
        return false;
    }
    if check_af && !rel_close(a.area_factor_density, b.area_factor_density) {
        return false;
    }
    match (a.stokes_density, b.stokes_density) {
        (Some(sa), Some(sb)) => {
            let scale = sa.s0.abs().max(sb.s0.abs()).max(1e-30);
            let tol = 1e-12 * scale;
            (sa.s0 - sb.s0).abs() <= tol
                && (sa.s1 - sb.s1).abs() <= tol
                && (sa.s2 - sb.s2).abs() <= tol
                && (sa.s3 - sb.s3).abs() <= tol
        }
        (None, None) => true,
        _ => false,
    }
}

#[inline]
pub(crate) fn scale_stokes(s: Stokes, factor: f64) -> Stokes {
    Stokes {
        s0: s.s0 * factor,
        s1: s.s1 * factor,
        s2: s.s2 * factor,
        s3: s.s3 * factor,
    }
}

#[inline]
fn add_opt_stokes(a: Option<Stokes>, b: Option<Stokes>) -> Option<Stokes> {
    match (a, b) {
        (Some(mut x), Some(y)) => {
            x.add(&y);
            Some(x)
        }
        (Some(x), None) | (None, Some(x)) => Some(x),
        (None, None) => None,
    }
}

/// 2×2 real orthogonal basis-change matrix mapping transverse basis
/// `(from_u, from_v)` to `(to_s, to_p)`.
#[inline]
pub(crate) fn basis_rotation_2x2(from: (Vec3, Vec3), to: (Vec3, Vec3)) -> [[Index; 2]; 2] {
    [
        [Index::new(to.0.dot(&from.0), 0.0), Index::new(to.0.dot(&from.1), 0.0)],
        [Index::new(to.1.dot(&from.0), 0.0), Index::new(to.1.dot(&from.1), 0.0)],
    ]
}

/// 2×2 complex Jones matrix mapping a beam's canonical incoming transverse
/// basis `in_canon = (u_in, v_in)` through a branch with diagonal amplitudes
/// `(amp_s, amp_p)` in `pair_in -> (pair_in.0, p_leave)` directly into the
/// outgoing canonical transverse basis `out_canon = (u_out, v_out)`.
#[inline]
pub(crate) fn branch_jones_2x2(
    in_canon: (Vec3, Vec3),
    pair_in: (Vec3, Vec3),
    p_leave: Vec3,
    amp_s: Index,
    amp_p: Index,
    out_canon: (Vec3, Vec3),
) -> [[Index; 2]; 2] {
    let r_in_00 = pair_in.0.dot(&in_canon.0);
    let r_in_01 = pair_in.0.dot(&in_canon.1);
    let r_in_10 = pair_in.1.dot(&in_canon.0);
    let r_in_11 = pair_in.1.dot(&in_canon.1);

    let m00 = amp_s * r_in_00;
    let m01 = amp_s * r_in_01;
    let m10 = amp_p * r_in_10;
    let m11 = amp_p * r_in_11;

    let r_out_00 = out_canon.0.dot(&pair_in.0);
    let r_out_01 = out_canon.0.dot(&p_leave);
    let r_out_10 = out_canon.1.dot(&pair_in.0);
    let r_out_11 = out_canon.1.dot(&p_leave);

    [
        [m00 * r_out_00 + m10 * r_out_01, m01 * r_out_00 + m11 * r_out_01],
        [m00 * r_out_10 + m10 * r_out_11, m01 * r_out_10 + m11 * r_out_11],
    ]
}

/// Transforms a [`Stokes`] vector by a 2×2 complex Jones matrix
/// `J = [[j00, j01], [j10, j11]]` via the coherency matrix `C' = J C J†`.
///
/// Exact for both pure and incoherent (merged) polarization states.
#[inline]
pub(crate) fn transform_stokes(j: [[Index; 2]; 2], s: Stokes) -> Stokes {
    let c00 = Index::new(0.5 * (s.s0 + s.s1), 0.0);
    let c11 = Index::new(0.5 * (s.s0 - s.s1), 0.0);
    let c01 = Index::new(0.5 * s.s2, -0.5 * s.s3);
    let c10 = c01.conj();

    let t00 = j[0][0] * c00 + j[0][1] * c10;
    let t01 = j[0][0] * c01 + j[0][1] * c11;
    let t10 = j[1][0] * c00 + j[1][1] * c10;
    let t11 = j[1][0] * c01 + j[1][1] * c11;

    let p00 = (t00 * j[0][0].conj() + t01 * j[0][1].conj()).re;
    let p11 = (t10 * j[1][0].conj() + t11 * j[1][1].conj()).re;
    let p01 = t00 * j[1][0].conj() + t01 * j[1][1].conj();

    Stokes {
        s0: (p00 + p11).max(0.0),
        s1: p00 - p11,
        s2: 2.0 * p01.re,
        s3: -2.0 * p01.im,
    }
}
