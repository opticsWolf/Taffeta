//! 2-D polygon geometry, half-plane clipping, and boolean operations.
//!
//! Convex polygons are clipped in-house with Sutherland–Hodgman; non-convex
//! polygons and difference/union booleans delegate to `i_overlay` using its
//! 64-bit integer engine (`i64`) so energy conservation closes well below
//! `1e-12` relative.

use i_overlay::core::fill_rule::FillRule;
use i_overlay::core::overlay_rule::OverlayRule;
use i_overlay::float::single::SingleFloatOverlay;

/// Minimum non-degenerate polygon area in mm².
///
/// Pieces smaller than this are numerically zero-measure slivers produced at
/// grazing intersections and are dropped.
pub(crate) const MIN_AREA: f64 = 1e-18;

/// A 2-D planar region with a counter-clockwise outer ring and optional
/// clockwise holes.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Poly2 {
    /// Counter-clockwise outer contour (positive signed area).
    pub(crate) outer: Vec<[f64; 2]>,
    /// Clockwise hole contours (each negative signed area).
    pub(crate) holes: Vec<Vec<[f64; 2]>>,
}

impl Poly2 {
    /// Constructs a hole-free polygon, normalizing winding to CCW.
    /// Returns `None` if fewer than 3 vertices or area is below [`MIN_AREA`].
    pub(crate) fn from_outer(mut outer: Vec<[f64; 2]>) -> Option<Self> {
        clean_contour(&mut outer);
        if outer.len() < 3 {
            return None;
        }
        let area = signed_area(&outer);
        if area.abs() <= MIN_AREA {
            return None;
        }
        if area < 0.0 {
            outer.reverse();
        }
        Some(Self {
            outer,
            holes: Vec::new(),
        })
    }

    /// Constructs a polygon with holes, normalizing outer to CCW and holes to CW.
    pub(crate) fn with_holes(mut outer: Vec<[f64; 2]>, raw_holes: Vec<Vec<[f64; 2]>>) -> Option<Self> {
        clean_contour(&mut outer);
        if outer.len() < 3 {
            return None;
        }
        let outer_area = signed_area(&outer);
        if outer_area.abs() <= MIN_AREA {
            return None;
        }
        if outer_area < 0.0 {
            outer.reverse();
        }
        let mut holes = Vec::with_capacity(raw_holes.len());
        for mut hole in raw_holes {
            clean_contour(&mut hole);
            if hole.len() < 3 {
                continue;
            }
            let a = signed_area(&hole);
            if a.abs() <= MIN_AREA {
                continue;
            }
            if a > 0.0 {
                hole.reverse();
            }
            holes.push(hole);
        }
        let poly = Self { outer, holes };
        (poly.area() > MIN_AREA).then_some(poly)
    }

    /// Axis-aligned rectangle `[x0, x1] × [y0, y1]`, CCW.
    pub(crate) fn rect(x0: f64, x1: f64, y0: f64, y1: f64) -> Option<Self> {
        if !(x1 > x0 && y1 > y0) {
            return None;
        }
        Self::from_outer(vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
    }

    /// Returns `Some([x0, x1, y0, y1])` if this polygon is a hole-free
    /// axis-aligned rectangle (within `1e-13` mm), or `None` otherwise.
    #[must_use]
    pub(crate) fn as_rect(&self) -> Option<[f64; 4]> {
        if !self.holes.is_empty() || self.outer.len() != 4 {
            return None;
        }
        let b = self.bbox();
        let [x0, x1, y0, y1] = b;
        if !(x1 > x0 && y1 > y0) {
            return None;
        }
        let tol = 1e-13 * (x1 - x0).max(y1 - y0).max(1.0);
        for &[x, y] in &self.outer {
            let on_x = (x - x0).abs() <= tol || (x - x1).abs() <= tol;
            let on_y = (y - y0).abs() <= tol || (y - y1).abs() <= tol;
            if !(on_x && on_y) {
                return None;
            }
        }
        let rect_area = (x1 - x0) * (y1 - y0);
        if (self.area() - rect_area).abs() <= 1e-12 * rect_area.max(1e-30) {
            Some(b)
        } else {
            None
        }
    }

    /// Exact area of the polygon (outer minus holes).
    #[must_use]
    pub(crate) fn area(&self) -> f64 {
        let mut total = signed_area(&self.outer);
        for hole in &self.holes {
            total += signed_area(hole);
        }
        total.max(0.0)
    }

    /// Axis-aligned bounding box `[min_x, max_x, min_y, max_y]`.
    #[must_use]
    pub(crate) fn bbox(&self) -> [f64; 4] {
        contour_bbox(&self.outer)
    }

    /// Whether the polygon is simple (no holes) and convex.
    #[must_use]
    pub(crate) fn is_convex(&self) -> bool {
        self.holes.is_empty() && is_convex_ccw(&self.outer)
    }

    /// Converts to `i_overlay`'s `Shape<[f64; 2]>` (outer CCW, holes CW).
    pub(crate) fn to_shape(&self) -> Vec<Vec<[f64; 2]>> {
        let mut shape = Vec::with_capacity(1 + self.holes.len());
        shape.push(self.outer.clone());
        for hole in &self.holes {
            shape.push(hole.clone());
        }
        shape
    }

    /// Converts `i_overlay`'s `Shapes<[f64; 2]>` into `Vec<Poly2>`.
    pub(crate) fn from_shapes(shapes: Vec<Vec<Vec<[f64; 2]>>>) -> Vec<Self> {
        let mut out = Vec::with_capacity(shapes.len());
        for mut shape in shapes {
            if shape.is_empty() {
                continue;
            }
            let outer = shape.remove(0);
            if let Some(poly) = Self::with_holes(outer, shape) {
                out.push(poly);
            }
        }
        out
    }

    /// Clips this polygon to the half-plane `a * x + b * y + c >= 0`.
    ///
    /// Uses hand-rolled Sutherland–Hodgman when the polygon is convex and
    /// hole-free, and falls back to `i_overlay` (`i64`) for non-convex or
    /// holed polygons.
    pub(crate) fn clip_half_plane(&self, a: f64, b: f64, c: f64) -> Vec<Self> {
        let norm = a.hypot(b);
        if norm <= 1e-30 {
            return if c >= 0.0 { vec![self.clone()] } else { Vec::new() };
        }
        let scale = 1e-13 * norm;
        let mut all_in = true;
        let mut all_out = true;
        for &[x, y] in &self.outer {
            let v = a * x + b * y + c;
            if v < -scale {
                all_in = false;
            }
            if v > scale {
                all_out = false;
            }
        }
        if all_in {
            return vec![self.clone()];
        }
        if all_out {
            return Vec::new();
        }
        if self.is_convex() {
            let clipped = clip_contour_half_plane(&self.outer, a, b, c);
            return Self::from_outer(clipped).into_iter().collect();
        }
        // Build an oversized bounding box clipped by the half-plane, then
        // intersect via i_overlay.
        let [x0, x1, y0, y1] = self.bbox();
        let pad = ((x1 - x0).max(y1 - y0)).max(1.0);
        let big = vec![
            [x0 - pad, y0 - pad],
            [x1 + pad, y0 - pad],
            [x1 + pad, y1 + pad],
            [x0 - pad, y1 + pad],
        ];
        let half_box = clip_contour_half_plane(&big, a, b, c);
        let Some(clip_poly) = Self::from_outer(half_box) else {
            return Vec::new();
        };
        intersect_shapes(std::slice::from_ref(self), &[clip_poly])
    }

    /// Returns a point strictly inside the polygon (and outside all holes),
    /// suitable for probing a surface's interaction.
    #[must_use]
    pub(crate) fn interior_point(&self) -> Option<[f64; 2]> {
        if self.outer.len() < 3 {
            return None;
        }
        if self.is_convex() {
            #[allow(clippy::cast_precision_loss)]
            let inv = 1.0 / self.outer.len() as f64;
            let (sx, sy) = self.outer.iter().fold((0.0, 0.0), |(ax, ay), &[x, y]| (ax + x, ay + y));
            return Some([sx * inv, sy * inv]);
        }
        // Horizontal scanline through midpoints of consecutive distinct vertex
        // y-coordinates: guaranteed not to pass through any vertex, so the
        // even-odd crossing intervals are strictly interior.
        let mut ys: Vec<f64> = self
            .outer
            .iter()
            .chain(self.holes.iter().flatten())
            .map(|p| p[1])
            .collect();
        ys.sort_by(f64::total_cmp);
        ys.dedup_by(|a, b| (*a - *b).abs() <= 1e-13);

        let mut best: Option<(f64, [f64; 2])> = None;
        let mut xs = Vec::new();
        for w in ys.windows(2) {
            let y_mid = 0.5 * (w[0] + w[1]);
            if w[1] - w[0] <= 1e-13 {
                continue;
            }
            xs.clear();
            collect_scanline_crossings(&self.outer, y_mid, &mut xs);
            for hole in &self.holes {
                collect_scanline_crossings(hole, y_mid, &mut xs);
            }
            xs.sort_by(f64::total_cmp);
            for pair in xs.as_chunks::<2>().0 {
                let width = pair[1] - pair[0];
                if width > 0.0 && best.is_none_or(|(bw, _)| width > bw) {
                    best = Some((width, [0.5 * (pair[0] + pair[1]), y_mid]));
                }
            }
        }
        best.map(|(_, pt)| pt)
    }

    /// Exact intersection area with an axis-aligned rectangle
    /// `[x0, x1] × [y0, y1]`.
    #[must_use]
    pub(crate) fn rect_overlap_area(&self, x0: f64, x1: f64, y0: f64, y1: f64) -> f64 {
        if !(x1 > x0 && y1 > y0) {
            return 0.0;
        }
        let [bx0, bx1, by0, by1] = self.bbox();
        if bx1 <= x0 || bx0 >= x1 || by1 <= y0 || by0 >= y1 {
            return 0.0;
        }
        if bx0 >= x0 && bx1 <= x1 && by0 >= y0 && by1 <= y1 {
            return self.area();
        }
        let mut total = clip_contour_rect_area(&self.outer, x0, x1, y0, y1);
        for hole in &self.holes {
            total += clip_contour_rect_area(hole, x0, x1, y0, y1);
        }
        total.max(0.0)
    }

    /// Exact closed-form intersection area with a disc of radius `radius`
    /// centred at `(cx, cy)`.
    #[must_use]
    pub(crate) fn circle_overlap_area(&self, cx: f64, cy: f64, radius: f64) -> f64 {
        if !(radius > 0.0 && radius.is_finite()) {
            return 0.0;
        }
        let [bx0, bx1, by0, by1] = self.bbox();
        if bx1 <= cx - radius || bx0 >= cx + radius || by1 <= cy - radius || by0 >= cy + radius {
            return 0.0;
        }
        let mut total = circle_contour_signed_area(&self.outer, cx, cy, radius);
        for hole in &self.holes {
            total += circle_contour_signed_area(hole, cx, cy, radius);
        }
        total.max(0.0)
    }
}

/// Signed area of a 2-D contour (positive for CCW, negative for CW).
#[must_use]
pub(crate) fn signed_area(contour: &[[f64; 2]]) -> f64 {
    let n = contour.len();
    if n < 3 {
        return 0.0;
    }
    let mut sum = 0.0;
    let mut prev = contour[n - 1];
    for &curr in contour {
        sum += prev[0] * curr[1] - curr[0] * prev[1];
        prev = curr;
    }
    0.5 * sum
}

/// Bounding box `[min_x, max_x, min_y, max_y]` of a contour.
#[must_use]
pub(crate) fn contour_bbox(contour: &[[f64; 2]]) -> [f64; 4] {
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for &[x, y] in contour {
        min_x = min_x.min(x);
        max_x = max_x.max(x);
        min_y = min_y.min(y);
        max_y = max_y.max(y);
    }
    [min_x, max_x, min_y, max_y]
}

/// Whether two 2-D bounding boxes overlap (with non-empty interior or touching).
#[must_use]
#[inline]
pub(crate) fn bbox_overlaps(a: [f64; 4], b: [f64; 4]) -> bool {
    a[0] <= b[1] && b[0] <= a[1] && a[2] <= b[3] && b[2] <= a[3]
}

/// Whether a CCW contour is convex.
#[must_use]
pub(crate) fn is_convex_ccw(contour: &[[f64; 2]]) -> bool {
    let n = contour.len();
    if n < 3 {
        return false;
    }
    for i in 0..n {
        let a = contour[i];
        let b = contour[(i + 1) % n];
        let c = contour[(i + 2) % n];
        let abx = b[0] - a[0];
        let aby = b[1] - a[1];
        let bcx = c[0] - b[0];
        let bcy = c[1] - b[1];
        let cross = abx * bcy - aby * bcx;
        let scale = (abx.hypot(aby) * bcx.hypot(bcy)).max(1.0);
        if cross < -1e-12 * scale {
            return false;
        }
    }
    true
}

/// Removes consecutive duplicate vertices from a contour.
fn clean_contour(contour: &mut Vec<[f64; 2]>) {
    if contour.len() < 2 {
        return;
    }
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(contour.len());
    for &p in contour.iter() {
        if out
            .last()
            .is_none_or(|&q| (p[0] - q[0]).abs() > 1e-14 || (p[1] - q[1]).abs() > 1e-14)
        {
            out.push(p);
        }
    }
    while out.len() > 1 {
        let first = out[0];
        let last = out[out.len() - 1];
        if (first[0] - last[0]).abs() <= 1e-14 && (first[1] - last[1]).abs() <= 1e-14 {
            out.pop();
        } else {
            break;
        }
    }
    *contour = out;
}

/// Sutherland–Hodgman half-plane clip of a contour to `a * x + b * y + c >= 0`.
#[must_use]
pub(crate) fn clip_contour_half_plane(contour: &[[f64; 2]], a: f64, b: f64, c: f64) -> Vec<[f64; 2]> {
    let n = contour.len();
    if n < 3 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(n + 1);
    let mut prev = contour[n - 1];
    let mut prev_d = a * prev[0] + b * prev[1] + c;
    for &curr in contour {
        let curr_d = a * curr[0] + b * curr[1] + c;
        let prev_in = prev_d >= 0.0;
        let curr_in = curr_d >= 0.0;
        if prev_in != curr_in {
            let denom = prev_d - curr_d;
            if denom.abs() > 0.0 {
                let t = (prev_d / denom).clamp(0.0, 1.0);
                out.push([prev[0] + t * (curr[0] - prev[0]), prev[1] + t * (curr[1] - prev[1])]);
            }
        }
        if curr_in {
            out.push(curr);
        }
        prev = curr;
        prev_d = curr_d;
    }
    out
}

/// Signed area of `contour` clipped to `[x0, x1] × [y0, y1]` using
/// Sutherland–Hodgman. Exact for both convex and non-convex simple contours
/// (collinear boundary bridges cancel in the shoelace sum).
fn clip_contour_rect_area(contour: &[[f64; 2]], x0: f64, x1: f64, y0: f64, y1: f64) -> f64 {
    let c1 = clip_contour_half_plane(contour, 1.0, 0.0, -x0);
    if c1.len() < 3 {
        return 0.0;
    }
    let c2 = clip_contour_half_plane(&c1, -1.0, 0.0, x1);
    if c2.len() < 3 {
        return 0.0;
    }
    let c3 = clip_contour_half_plane(&c2, 0.0, 1.0, -y0);
    if c3.len() < 3 {
        return 0.0;
    }
    let c4 = clip_contour_half_plane(&c3, 0.0, -1.0, y1);
    if c4.len() < 3 {
        return 0.0;
    }
    signed_area(&c4)
}

/// Exact intersection of two polygon sets.
///
/// Uses hand-rolled Sutherland–Hodgman when both sets are single convex
/// hole-free polygons, and `i_overlay` (`i64`) otherwise.
#[must_use]
pub(crate) fn intersect_shapes(a: &[Poly2], b: &[Poly2]) -> Vec<Poly2> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len() == 1
        && let Some(ra) = a[0].as_rect()
        && b.iter().all(|p| p.as_rect().is_some())
    {
        let mut out = Vec::with_capacity(b.len());
        for p in b {
            if let Some(rb) = p.as_rect() {
                let x0 = ra[0].max(rb[0]);
                let x1 = ra[1].min(rb[1]);
                let y0 = ra[2].max(rb[2]);
                let y1 = ra[3].min(rb[3]);
                if x1 > x0
                    && y1 > y0
                    && (x1 - x0) * (y1 - y0) > MIN_AREA
                    && let Some(r) = Poly2::rect(x0, x1, y0, y1)
                {
                    out.push(r);
                }
            }
        }
        return out;
    }
    if a.len() == 1 && b.len() == 1 {
        if let (Some(ra), Some(rb)) = (a[0].as_rect(), b[0].as_rect()) {
            let x0 = ra[0].max(rb[0]);
            let x1 = ra[1].min(rb[1]);
            let y0 = ra[2].max(rb[2]);
            let y1 = ra[3].min(rb[3]);
            return if x1 > x0 && y1 > y0 && (x1 - x0) * (y1 - y0) > MIN_AREA {
                Poly2::rect(x0, x1, y0, y1).into_iter().collect()
            } else {
                Vec::new()
            };
        }
        if a[0].is_convex() && b[0].is_convex() {
            if !bbox_overlaps(a[0].bbox(), b[0].bbox()) {
                return Vec::new();
            }
            let mut poly = a[0].outer.clone();
            let clip = &b[0].outer;
            let m = clip.len();
            for i in 0..m {
                let p = clip[i];
                let q = clip[(i + 1) % m];
                // For a CCW clip polygon, interior is to the left of edge p -> q:
                // (q - p) × (x - p) >= 0  <=>  -(qy - py) * x + (qx - px) * y + (qy - py)*px - (qx - px)*py >= 0
                let dx = q[0] - p[0];
                let dy = q[1] - p[1];
                let ca = -dy;
                let cb = dx;
                let cc = dy * p[0] - dx * p[1];
                poly = clip_contour_half_plane(&poly, ca, cb, cc);
                if poly.len() < 3 {
                    return Vec::new();
                }
            }
            return Poly2::from_outer(poly).into_iter().collect();
        }
    }
    let subj: Vec<Vec<Vec<[f64; 2]>>> = a.iter().map(Poly2::to_shape).collect();
    let clip: Vec<Vec<Vec<[f64; 2]>>> = b.iter().map(Poly2::to_shape).collect();
    let res = subj.overlay_as::<i64>(&clip, OverlayRule::Intersect, FillRule::NonZero);
    Poly2::from_shapes(res)
}

/// Exact boolean difference `subj \ clip` via fast rectangle subtraction when
/// both are single axis-aligned rectangles, or `i_overlay` (`i64`) otherwise.
#[must_use]
pub(crate) fn difference_shapes(subj: &[Poly2], clip: &[Poly2]) -> Vec<Poly2> {
    if subj.is_empty() {
        return Vec::new();
    }
    if clip.is_empty() {
        return subj.to_vec();
    }
    if clip.len() == 1
        && let Some(b) = clip[0].as_rect()
        && subj.iter().all(|p| p.as_rect().is_some())
    {
        let mut out = Vec::with_capacity(subj.len() * 2);
        for p in subj {
            if let Some(a) = p.as_rect() {
                out.extend(difference_rect(a, b));
            }
        }
        return out;
    }
    let s: Vec<Vec<Vec<[f64; 2]>>> = subj.iter().map(Poly2::to_shape).collect();
    let c: Vec<Vec<Vec<[f64; 2]>>> = clip.iter().map(Poly2::to_shape).collect();
    let res = s.overlay_as::<i64>(&c, OverlayRule::Difference, FillRule::NonZero);
    Poly2::from_shapes(res)
}

/// Exact difference `a \ b` of two axis-aligned rectangles `[x0, x1, y0, y1]`,
/// producing at most 4 disjoint rectangles (and at most 2 when `y` extents match).
fn difference_rect(a: [f64; 4], b: [f64; 4]) -> Vec<Poly2> {
    let ix0 = a[0].max(b[0]);
    let ix1 = a[1].min(b[1]);
    let iy0 = a[2].max(b[2]);
    let iy1 = a[3].min(b[3]);
    if !(ix1 > ix0 && iy1 > iy0) {
        return Poly2::rect(a[0], a[1], a[2], a[3]).into_iter().collect();
    }
    let mut out = Vec::with_capacity(4);
    // Left strip [a.x0, ix0] × [a.y0, a.y1]
    if ix0 > a[0]
        && let Some(p) = Poly2::rect(a[0], ix0, a[2], a[3])
    {
        out.push(p);
    }
    // Right strip [ix1, a.x1] × [a.y0, a.y1]
    if a[1] > ix1
        && let Some(p) = Poly2::rect(ix1, a[1], a[2], a[3])
    {
        out.push(p);
    }
    // Bottom strip [ix0, ix1] × [a.y0, iy0]
    if iy0 > a[2]
        && let Some(p) = Poly2::rect(ix0, ix1, a[2], iy0)
    {
        out.push(p);
    }
    // Top strip [ix0, ix1] × [iy1, a.y1]
    if a[3] > iy1
        && let Some(p) = Poly2::rect(ix0, ix1, iy1, a[3])
    {
        out.push(p);
    }
    out
}

/// Exact boolean union of a set of polygons via `i_overlay` (`i64`).
#[must_use]
pub(crate) fn union_shapes(polys: &[Poly2]) -> Vec<Poly2> {
    if polys.len() <= 1 {
        return polys.to_vec();
    }
    let subj: Vec<Vec<Vec<[f64; 2]>>> = polys.iter().map(Poly2::to_shape).collect();
    let empty: Vec<Vec<Vec<[f64; 2]>>> = Vec::new();
    let res = subj.overlay_as::<i64>(&empty, OverlayRule::Union, FillRule::NonZero);
    Poly2::from_shapes(res)
}

/// Horizontal scanline crossings of `contour` at `y = y_mid`.
fn collect_scanline_crossings(contour: &[[f64; 2]], y_mid: f64, xs: &mut Vec<f64>) {
    let n = contour.len();
    if n < 3 {
        return;
    }
    let mut prev = contour[n - 1];
    for &curr in contour {
        if (prev[1] < y_mid) != (curr[1] < y_mid) {
            let t = (y_mid - prev[1]) / (curr[1] - prev[1]);
            xs.push(prev[0] + t * (curr[0] - prev[0]));
        }
        prev = curr;
    }
}

/// Exact signed area of the intersection of a contour with the disc centred at
/// `(cx, cy)` of radius `r`.
///
/// Each directed edge `A -> B` (in disc-centred coordinates) is split at its
/// intersections with the circle `|P(t)| = r`. Every resulting sub-segment is
/// either completely inside the disc (contributing the signed triangle area
/// `½ (P × Q)`) or completely outside (contributing the signed circular sector
/// area `½ r² atan2(P × Q, P · Q)`). Summing over a CCW outer ring and CW
/// holes gives the exact intersection area.
fn circle_contour_signed_area(contour: &[[f64; 2]], cx: f64, cy: f64, r: f64) -> f64 {
    let n = contour.len();
    if n < 3 {
        return 0.0;
    }
    let r2 = r * r;
    let mut sum = 0.0;
    let mut a = [contour[n - 1][0] - cx, contour[n - 1][1] - cy];
    for &pt in contour {
        let b = [pt[0] - cx, pt[1] - cy];
        sum += circle_segment_signed_area(a, b, r2);
        a = b;
    }
    sum
}

/// Signed area of `triangle(O, a, b) ∩ disc(O, sqrt(r2))`.
fn circle_segment_signed_area(a: [f64; 2], b: [f64; 2], r2: f64) -> f64 {
    let cross = a[0] * b[1] - a[1] * b[0];
    if cross.abs() <= 1e-30 {
        return 0.0;
    }
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let dd = dx * dx + dy * dy;
    if dd <= 1e-30 {
        return 0.0;
    }
    let ad = a[0] * dx + a[1] * dy;
    let aa = a[0] * a[0] + a[1] * a[1];
    let disc = ad * ad - dd * (aa - r2);

    let mut ts = [0.0_f64; 4];
    let mut count = 1;
    ts[0] = 0.0;
    if disc > 0.0 {
        let s = disc.sqrt();
        let t1 = (-ad - s) / dd;
        let t2 = (-ad + s) / dd;
        if t1 > 0.0 && t1 < 1.0 {
            ts[count] = t1;
            count += 1;
        }
        if t2 > 0.0 && t2 < 1.0 && (t2 - t1).abs() > 1e-15 {
            ts[count] = t2;
            count += 1;
        }
    }
    ts[count] = 1.0;
    count += 1;

    let mut area = 0.0;
    for i in 0..count - 1 {
        let t0 = ts[i];
        let t1 = ts[i + 1];
        let p = [a[0] + t0 * dx, a[1] + t0 * dy];
        let q = [a[0] + t1 * dx, a[1] + t1 * dy];
        let tm = 0.5 * (t0 + t1);
        let mx = a[0] + tm * dx;
        let my = a[1] + tm * dy;
        let seg_cross = p[0] * q[1] - p[1] * q[0];
        if mx * mx + my * my <= r2 {
            area += 0.5 * seg_cross;
        } else {
            let dot = p[0] * q[0] + p[1] * q[1];
            area += 0.5 * r2 * seg_cross.atan2(dot);
        }
    }
    area
}
