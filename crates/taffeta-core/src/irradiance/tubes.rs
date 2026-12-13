//! Ray-tube irradiance estimator ([`RayTubes`]).
//!
//! # Physics and estimator rules
//!
//! - **Corner irradiance:** At each corner `v` of a live ray tube, the
//!   irradiance (energy per mm²) is
//!   `F_v = (E_v / A_src[v]) · (D_src[v] / D_det[v])`,
//!   where `E_v` is the ray's energy at the detector, `A_src[v]` is its source
//!   cell area ([`TubeMesh::source_areas`]), and `D_src[v]`, `D_det[v]` are the
//!   summed source and detector areas of `v`'s **live** tubes on its sheet.
//!   Torn tubes are excluded from both `D_src` and `D_det`, so a corner next to
//!   a cut or bore reports the irradiance of the light that arrived rather than
//!   diluting it into the shadow.
//! - **Linear interpolation and additive overlap:** Inside each live tube,
//!   irradiance is interpolated barycentrically from its three corners and
//!   sampled at cell centres. Overlapping tubes (from crossing beams, folds, or
//!   multiple sheets) add.
//! - **Boundary margins:** Every live-tube edge not shared by another live tube
//!   on the same sheet gets an outward margin strip of width `h / 2` (half the
//!   tube's height over that edge), mitred at corners so neighbouring strips
//!   neither overlap nor leave gaps. Along the strip, the edge's linear
//!   interpolation is held constant across the strip width. If the margin share
//!   of the reconstructed energy exceeds [`MARGIN_WARNING_THRESHOLD`] (10 %), a
//!   warning is emitted.
//! - **Folds and caustics:** For each sheet, the majority orientation of its
//!   live tubes (sign of detector signed area relative to source signed area,
//!   weighted by source area) defines the unflipped sheet orientation. A sheet
//!   that flips as a whole (behind a mirror or a focus) has zero minority tubes
//!   and does not warn. Any live tube whose relative orientation opposes its
//!   sheet's majority is a **fold tube**: it is still drawn with its absolute
//!   detector area (so both layers of the caustic add), counted in
//!   [`FoldReport`], and triggers [`FoldReport::warn`].
//! - **Degenerate tubes:** A tube whose detector area is zero
//!   (`|A_det| <= 1e-15 * |A_src|` or `|A_det| <= 1e-30`) is not drawn and is
//!   excluded from `D_src`/`D_det`. Any hit ray left with no non-degenerate
//!   live tube is reported in [`EnergyReport::unmeshed_rays`] and
//!   [`EnergyReport::unmeshed_energy`].

use std::collections::BTreeMap;

use crate::error::{Error, Result};
use crate::types::Vec2;

use super::mesh::{boundary_margin_strips, signed_area};
use super::{EnergyReport, Estimator, FoldReport, IrradianceMap, MapGrid, RaySample, TubeMesh};

/// Default threshold for the edge-margin energy warning: 10 % of reconstructed
/// (tube + margin) energy.
///
/// A large margin share indicates that the ray spacing is coarse relative to
/// the beam's boundary or aperture cuts.
pub const MARGIN_WARNING_THRESHOLD: f64 = 0.10;

/// Relative detector-to-source area floor below which a tube is treated as
/// degenerate (squashed flat, e.g. at an exact line focus) and not drawn.
const DEGENERATE_AREA_REL_EPS: f64 = 1e-15;

/// Absolute area floor (mm²) below which a triangle is treated as degenerate.
const DEGENERATE_AREA_ABS_EPS: f64 = 1e-30;

/// Ray-tube irradiance estimator.
///
/// Reconstructs irradiance at detector cell centres from a source-plane
/// [`TubeMesh`] and per-ray [`RaySample`]s.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RayTubes {
    /// Fraction of reconstructed energy in boundary margins above which a
    /// warning is emitted (default [`MARGIN_WARNING_THRESHOLD`] = `0.10`).
    pub margin_warning_threshold: f64,
}

impl Default for RayTubes {
    fn default() -> Self {
        Self {
            margin_warning_threshold: MARGIN_WARNING_THRESHOLD,
        }
    }
}

impl RayTubes {
    /// Creates a ray-tube estimator with default settings.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            margin_warning_threshold: MARGIN_WARNING_THRESHOLD,
        }
    }

    /// Overrides the margin-share warning threshold (in `[0, 1]`).
    #[must_use]
    pub const fn with_margin_warning_threshold(mut self, threshold: f64) -> Self {
        self.margin_warning_threshold = threshold;
        self
    }
}

/// A non-degenerate live tube belonging to one sheet.
#[derive(Debug, Clone, Copy)]
struct LiveTube {
    tri: [u32; 3],
    a_src: f64,
    a_det: f64,
    rel_positive: bool,
}

impl Estimator for RayTubes {
    fn estimate(&self, grid: &MapGrid, samples: &[RaySample], mesh: Option<&TubeMesh>) -> Result<IrradianceMap> {
        grid.validate()?;
        let mesh = mesh.ok_or_else(|| Error::InvalidParameter("RayTubes estimator requires a TubeMesh".into()))?;
        if samples.len() != mesh.n_vertices() {
            return Err(Error::InvalidParameter(format!(
                "RayTubes sample count ({}) does not match TubeMesh vertex count ({})",
                samples.len(),
                mesh.n_vertices()
            )));
        }

        let n = samples.len();
        let mut source_points = Vec::with_capacity(n);
        let mut det_points = Vec::with_capacity(n);
        let mut hit_energy = 0.0_f64;

        for s in samples {
            source_points.push(s.source);
            if let Some(hit) = s.hit {
                det_points.push(hit);
                hit_energy += s.energy;
            } else {
                det_points.push(Vec2::zeros());
            }
        }

        let a_src = mesh.source_areas(&source_points);

        // Group non-degenerate live tubes by sheet key.
        // Fast path: keep the first sheet's tubes in a flat Vec without
        // touching BTreeMap on every triangle.
        let mut first_sheet: Option<u64> = None;
        let mut first_tubes: Vec<LiveTube> = Vec::with_capacity(mesh.triangles().len());
        let mut extra_sheets: BTreeMap<u64, Vec<LiveTube>> = BTreeMap::new();

        for &[a, b, c] in mesh.triangles() {
            let sa = &samples[a as usize];
            let sb = &samples[b as usize];
            let sc = &samples[c as usize];
            if sa.hit.is_none() || sb.hit.is_none() || sc.hit.is_none() {
                continue;
            }
            if sa.sheet != sb.sheet || sb.sheet != sc.sheet {
                continue;
            }
            let s_src = signed_area(
                source_points[a as usize],
                source_points[b as usize],
                source_points[c as usize],
            );
            let abs_src = s_src.abs();
            if abs_src <= DEGENERATE_AREA_ABS_EPS {
                continue;
            }
            let s_det = signed_area(det_points[a as usize], det_points[b as usize], det_points[c as usize]);
            let abs_det = s_det.abs();
            if abs_det <= DEGENERATE_AREA_ABS_EPS || abs_det <= DEGENERATE_AREA_REL_EPS * abs_src {
                continue;
            }
            let tube = LiveTube {
                tri: [a, b, c],
                a_src: abs_src,
                a_det: abs_det,
                rel_positive: (s_src * s_det) > 0.0,
            };
            match first_sheet {
                None => {
                    first_sheet = Some(sa.sheet);
                    first_tubes.push(tube);
                }
                Some(k) if k == sa.sheet => first_tubes.push(tube),
                Some(_) => extra_sheets.entry(sa.sheet).or_default().push(tube),
            }
        }

        let mut values = vec![0.0_f64; grid.len()];
        let mut d_src = vec![0.0_f64; n];
        let mut d_det = vec![0.0_f64; n];
        let mut corner_f = vec![0.0_f64; n];
        let mut has_live_tube = vec![false; n];

        let mut tube_energy = 0.0_f64;
        let mut margin_energy = 0.0_f64;
        let mut outside_energy = 0.0_f64;
        let mut total_tube_all = 0.0_f64;
        let mut total_margin_all = 0.0_f64;
        let mut flipped_tubes = 0_usize;
        let mut flipped_energy = 0.0_f64;

        let all_sheet_slices = std::iter::once(first_tubes.as_slice())
            .filter(|s| !s.is_empty())
            .chain(extra_sheets.values().map(Vec::as_slice));

        for live_tubes in all_sheet_slices {
            // Sheet majority orientation, weighted by source area.
            let mut area_pos = 0.0_f64;
            let mut area_neg = 0.0_f64;
            for t in live_tubes {
                if t.rel_positive {
                    area_pos += t.a_src;
                } else {
                    area_neg += t.a_src;
                }
                for &v in &t.tri {
                    let vi = v as usize;
                    d_src[vi] += t.a_src;
                    d_det[vi] += t.a_det;
                    has_live_tube[vi] = true;
                }
            }
            let majority_pos = area_pos >= area_neg;

            // Corner irradiance F_v = (E_v / A_src[v]) * (D_src[v] / D_det[v]).
            for t in live_tubes {
                for &v in &t.tri {
                    let vi = v as usize;
                    if a_src[vi] > 0.0 && d_det[vi] > 0.0 {
                        corner_f[vi] = (samples[vi].energy / a_src[vi]) * (d_src[vi] / d_det[vi]);
                    }
                }
            }

            // Integrate and rasterize live tubes.
            let mut sheet_tris = Vec::with_capacity(live_tubes.len());
            for t in live_tubes {
                let [a, b, c] = t.tri;
                sheet_tris.push(t.tri);
                let p0 = det_points[a as usize];
                let p1 = det_points[b as usize];
                let p2 = det_points[c as usize];
                let f0 = corner_f[a as usize];
                let f1 = corner_f[b as usize];
                let f2 = corner_f[c as usize];

                let (in_e, out_e) = integrate_triangle_on_grid(grid, p0, f0, p1, f1, p2, f2);
                tube_energy += in_e;
                outside_energy += out_e;
                total_tube_all += in_e + out_e;

                if t.rel_positive != majority_pos {
                    flipped_tubes += 1;
                    flipped_energy += in_e + out_e;
                }

                rasterize_triangle(grid, &mut values, p0, f0, p1, f1, p2, f2);
            }

            // Build, integrate, and rasterize mitred boundary margin strips.
            let strips = boundary_margin_strips(&sheet_tris, &det_points);
            for strip in &strips {
                let fu = corner_f[strip.u as usize];
                let fv = corner_f[strip.v as usize];

                // Triangle 1: (p_u, p_v, q_v) with values (fu, fv, fv).
                let (in1, out1) = integrate_triangle_on_grid(grid, strip.p_u, fu, strip.p_v, fv, strip.q_v, fv);
                margin_energy += in1;
                outside_energy += out1;
                total_margin_all += in1 + out1;
                rasterize_triangle(grid, &mut values, strip.p_u, fu, strip.p_v, fv, strip.q_v, fv);

                // Triangle 2: (p_u, q_v, q_u) with values (fu, fv, fu).
                if signed_area(strip.p_u, strip.q_v, strip.q_u).abs() > DEGENERATE_AREA_ABS_EPS {
                    let (in2, out2) = integrate_triangle_on_grid(grid, strip.p_u, fu, strip.q_v, fv, strip.q_u, fu);
                    margin_energy += in2;
                    outside_energy += out2;
                    total_margin_all += in2 + out2;
                    rasterize_triangle(grid, &mut values, strip.p_u, fu, strip.q_v, fv, strip.q_u, fu);
                }
            }
        }

        // Report hit rays that have no non-degenerate live tube.
        let mut unmeshed_rays = 0_usize;
        let mut unmeshed_energy = 0.0_f64;
        for (i, s) in samples.iter().enumerate() {
            if s.hit.is_some() && !has_live_tube[i] {
                unmeshed_rays += 1;
                unmeshed_energy += s.energy;
            }
        }

        let fold_warn = flipped_tubes > 0;
        let mut warnings = Vec::new();
        if fold_warn {
            warnings.push(format!(
                "light folds over itself (caustic): {flipped_tubes} flipped tube(s); irradiance near the fold is unreliable"
            ));
        }
        let total_reconstructed = total_tube_all + total_margin_all;
        if total_reconstructed > 0.0 {
            let margin_share = total_margin_all / total_reconstructed;
            if margin_share > self.margin_warning_threshold {
                warnings.push(format!(
                    "edge margin energy is {:.1}% of total reconstructed energy (threshold {:.1}%): ray density may be too coarse for beam edges",
                    margin_share * 100.0,
                    self.margin_warning_threshold * 100.0,
                ));
            }
        }

        Ok(IrradianceMap {
            grid: *grid,
            values,
            energy_report: EnergyReport {
                hit_energy,
                tube_energy,
                margin_energy,
                unmeshed_energy,
                unmeshed_rays,
                outside_energy,
            },
            folds: FoldReport {
                flipped_tubes,
                flipped_energy,
                warn: fold_warn,
            },
            warnings,
            integrated_energy: tube_energy + margin_energy,
        })
    }
}

/// Vertex `(p, f)` used for stack-allocated Sutherland–Hodgman clipping.
#[derive(Debug, Clone, Copy, Default)]
struct ClipVert {
    p: Vec2,
    f: f64,
}

/// Exact integral of a linear triangle over `grid` and outside `grid`,
/// returning `(in_grid_energy, outside_energy)`.
fn integrate_triangle_on_grid(grid: &MapGrid, p0: Vec2, f0: f64, p1: Vec2, f1: f64, p2: Vec2, f2: f64) -> (f64, f64) {
    let area = signed_area(p0, p1, p2).abs();
    if area <= DEGENERATE_AREA_ABS_EPS {
        return (0.0, 0.0);
    }
    let total = area * (f0 + f1 + f2) / 3.0;

    let min_x = p0.x.min(p1.x).min(p2.x);
    let max_x = p0.x.max(p1.x).max(p2.x);
    let min_y = p0.y.min(p1.y).min(p2.y);
    let max_y = p0.y.max(p1.y).max(p2.y);

    // Fast path 1: completely inside the grid.
    if min_x >= grid.x_mm.0 && max_x <= grid.x_mm.1 && min_y >= grid.y_mm.0 && max_y <= grid.y_mm.1 {
        return (total, 0.0);
    }
    // Fast path 2: completely outside the grid.
    if max_x <= grid.x_mm.0 || min_x >= grid.x_mm.1 || max_y <= grid.y_mm.0 || min_y >= grid.y_mm.1 {
        return (0.0, total);
    }

    // Slow path: clip the triangle against the 4 grid half-planes on the stack.
    let mut buf_a = [ClipVert::default(); 8];
    let mut buf_b = [ClipVert::default(); 8];
    buf_a[0] = ClipVert { p: p0, f: f0 };
    buf_a[1] = ClipVert { p: p1, f: f1 };
    buf_a[2] = ClipVert { p: p2, f: f2 };
    let mut len = 3;

    len = clip_half_plane(&buf_a[..len], &mut buf_b, |v| v.p.x - grid.x_mm.0);
    if len < 3 {
        return (0.0, total);
    }
    len = clip_half_plane(&buf_b[..len], &mut buf_a, |v| grid.x_mm.1 - v.p.x);
    if len < 3 {
        return (0.0, total);
    }
    len = clip_half_plane(&buf_a[..len], &mut buf_b, |v| v.p.y - grid.y_mm.0);
    if len < 3 {
        return (0.0, total);
    }
    len = clip_half_plane(&buf_b[..len], &mut buf_a, |v| grid.y_mm.1 - v.p.y);
    if len < 3 {
        return (0.0, total);
    }

    let mut in_energy = 0.0_f64;
    let v0 = buf_a[0];
    for i in 1..(len - 1) {
        let v1 = buf_a[i];
        let v2 = buf_a[i + 1];
        let tri_area = signed_area(v0.p, v1.p, v2.p).abs();
        in_energy += tri_area * (v0.f + v1.f + v2.f) / 3.0;
    }
    // Guard against tiny floating-point overshoot beyond `total`.
    let clamped_in = in_energy.min(total);
    (clamped_in, (total - clamped_in).max(0.0))
}

/// Sutherland–Hodgman clip of a convex polygon against `signed_dist(v) >= 0`.
fn clip_half_plane(input: &[ClipVert], output: &mut [ClipVert; 8], signed_dist: impl Fn(ClipVert) -> f64) -> usize {
    let n = input.len();
    if n == 0 {
        return 0;
    }
    let mut out_len = 0;
    let mut prev = input[n - 1];
    let mut prev_d = signed_dist(prev);

    for &curr in input {
        let curr_d = signed_dist(curr);
        let prev_in = prev_d >= 0.0;
        let curr_in = curr_d >= 0.0;

        if prev_in != curr_in {
            let denom = prev_d - curr_d;
            if denom.abs() > 0.0 {
                let t = (prev_d / denom).clamp(0.0, 1.0);
                if out_len < output.len() {
                    output[out_len] = ClipVert {
                        p: prev.p + (curr.p - prev.p) * t,
                        f: prev.f + (curr.f - prev.f) * t,
                    };
                    out_len += 1;
                }
            }
        }
        if curr_in && out_len < output.len() {
            output[out_len] = curr;
            out_len += 1;
        }
        prev = curr;
        prev_d = curr_d;
    }
    out_len
}

/// Evaluates the signed edge function `(b - a) × (p - a)` using a canonical
/// endpoint ordering so that `canonical_edge(b, a, p) == -canonical_edge(a, b, p)`
/// bit-for-bit in IEEE-754 arithmetic.
#[inline]
fn canonical_edge(a: Vec2, b: Vec2, p: Vec2) -> f64 {
    let swap = b.x < a.x || (b.x == a.x && b.y < a.y);
    let (lo, hi) = if swap { (b, a) } else { (a, b) };
    let val = (hi.x - lo.x) * (p.y - lo.y) - (hi.y - lo.y) * (p.x - lo.x);
    if swap { -val } else { val }
}

/// Top-left edge tie-breaker for a CCW triangle edge `a -> b` (with `+y` up):
/// left edges go down (`b.y < a.y`) and top edges go left (`b.y == a.y && b.x < a.x`).
#[inline]
fn is_top_left(a: Vec2, b: Vec2) -> bool {
    b.y < a.y || (b.y == a.y && b.x < a.x)
}

/// Rasterizes a linear triangle additively onto `values` at cell centres using
/// the exact top-left fill rule (no cracks or double-hits on shared edges).
#[allow(clippy::too_many_arguments)]
fn rasterize_triangle(
    grid: &MapGrid,
    values: &mut [f64],
    v0: Vec2,
    f0: f64,
    mut v1: Vec2,
    mut f1: f64,
    mut v2: Vec2,
    mut f2: f64,
) {
    let mut area2 = (v1.x - v0.x) * (v2.y - v0.y) - (v1.y - v0.y) * (v2.x - v0.x);
    if area2.abs() <= 2.0 * DEGENERATE_AREA_ABS_EPS {
        return;
    }
    // Orient CCW so all three interior edge functions are non-negative.
    if area2 < 0.0 {
        std::mem::swap(&mut v1, &mut v2);
        std::mem::swap(&mut f1, &mut f2);
        area2 = -area2;
    }

    let dx = grid.dx();
    let dy = grid.dy();
    let min_x = v0.x.min(v1.x).min(v2.x);
    let max_x = v0.x.max(v1.x).max(v2.x);
    let min_y = v0.y.min(v1.y).min(v2.y);
    let max_y = v0.y.max(v1.y).max(v2.y);

    // Cell centres are at x0 + (ix + 0.5) * dx.
    let ix_lo_f = ((min_x - grid.x_mm.0) / dx - 0.5).ceil();
    let ix_hi_f = ((max_x - grid.x_mm.0) / dx - 0.5).floor();
    let iy_lo_f = ((min_y - grid.y_mm.0) / dy - 0.5).ceil();
    let iy_hi_f = ((max_y - grid.y_mm.0) / dy - 0.5).floor();

    #[allow(clippy::cast_precision_loss)]
    let max_ix = (grid.nx - 1) as f64;
    #[allow(clippy::cast_precision_loss)]
    let max_iy = (grid.ny - 1) as f64;

    if ix_hi_f < 0.0 || iy_hi_f < 0.0 || ix_lo_f > max_ix || iy_lo_f > max_iy {
        return;
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_start = ix_lo_f.max(0.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_end = ix_hi_f.min(max_ix) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_start = iy_lo_f.max(0.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_end = iy_hi_f.min(max_iy) as usize;

    if ix_start > ix_end || iy_start > iy_end {
        return;
    }

    let tl0 = is_top_left(v1, v2);
    let tl1 = is_top_left(v2, v0);
    let tl2 = is_top_left(v0, v1);
    let inv_area2 = 1.0 / area2;

    for iy in iy_start..=iy_end {
        let py = grid.center_y(iy);
        let row_offset = iy * grid.nx;
        for ix in ix_start..=ix_end {
            let p = Vec2::new(grid.center_x(ix), py);
            let e0 = canonical_edge(v1, v2, p);
            if e0 < 0.0 || (e0 == 0.0 && !tl0) {
                continue;
            }
            let e1 = canonical_edge(v2, v0, p);
            if e1 < 0.0 || (e1 == 0.0 && !tl1) {
                continue;
            }
            let e2 = canonical_edge(v0, v1, p);
            if e2 < 0.0 || (e2 == 0.0 && !tl2) {
                continue;
            }
            let w0 = e0 * inv_area2;
            let w1 = e1 * inv_area2;
            let w2 = e2 * inv_area2;
            values[row_offset + ix] += w0 * f0 + w1 * f1 + w2 * f2;
        }
    }
}
