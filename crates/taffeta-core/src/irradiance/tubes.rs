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
//! - **Curvature uncertainty estimate (opt-in):** When
//!   [`RayTubes::with_uncertainty`] is enabled, each vertex belonging to a
//!   non-fold live tube fits a weighted quadratic
//!   `f(p₀ + Δp) ≈ c + gᵀ Δp + ½ Δpᵀ H Δp` in detector coordinates through its
//!   same-sheet live-tube neighbours (the one-ring, widened to the two-ring
//!   when the one-ring has fewer than 6 distinct neighbours). Rank-deficient
//!   fits are marked unfit (no Hessian). Inside each non-fold live tube whose
//!   three corners are fit, the signed linear-interpolation error at
//!   barycentric coordinates `λ` is estimated as
//!   `e(x) ≈ L(x) − f(x) = +½ Σ_{i<j} λᵢ λⱼ eᵢⱼᵀ H(λ) eᵢⱼ`, where `eᵢⱼ` are
//!   the tube's detector edge vectors and `H(λ)` is the barycentric blend of
//!   the three corner Hessians. Boundary margins and fold tubes receive zero
//!   uncertainty.
//! - **Degenerate tubes:** A tube whose detector area is zero
//!   (`|A_det| <= 1e-15 * |A_src|` or `|A_det| <= 1e-30`) is not drawn and is
//!   excluded from `D_src`/`D_det`. Any hit ray left with no non-degenerate
//!   live tube is reported in [`EnergyReport::unmeshed_rays`] and
//!   [`EnergyReport::unmeshed_energy`].

use std::collections::BTreeMap;

use rayon::prelude::*;

use crate::error::{Error, Result};
use crate::types::Vec2;

use super::mesh::{boundary_margin_strips, find_boundary_edges_iter, margin_strips_from_edges, signed_area};
use super::{EnergyReport, Estimator, FoldReport, IrradianceMap, MapGrid, RaySample, SheetHit, SheetReport, TubeMesh};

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

/// Minimum ratio `λ_min / λ_max` of eigenvalues of the dimensionless 6×6
/// weighted normal matrix `Aᵀ W A` for a vertex quadratic fit to be accepted.
///
/// Corresponds to a singular-value condition-number limit of `1e5`. Any vertex
/// below this threshold (e.g. collinear neighbours or fewer than 5 distinct
/// neighbours) is reported as unfit (`None`).
const HESSIAN_RANK_TOL: f64 = 1e-10;

/// Minimum characteristic neighbour radius (mm) for a well-conditioned fit.
const HESSIAN_SCALE_EPS: f64 = 1e-15;

/// Minimum number of distinct one-ring neighbours before widening to the
/// two-ring.
const MIN_ONE_RING_NEIGHBOURS: usize = 6;

/// Fixed number of chunks for parallel live-tube integration and rasterization
/// so floating-point reduction order is bit-identical regardless of thread count.
const FIXED_RASTER_CHUNKS: usize = 4;

/// Fixed maximum number of sheet chunks for parallel multi-sheet estimation so
/// floating-point reduction order is bit-identical regardless of thread count.
const FIXED_SHEET_CHUNKS: usize = 8;

/// Triangle-count threshold above which parallel stages run on rayon.
const PARALLEL_TRI_THRESHOLD: usize = 1024;

/// Vertex-count threshold above which per-vertex Hessian fitting runs on rayon.
const PARALLEL_FIT_THRESHOLD: usize = 256;

/// Grid cell-count ceiling below which fixed-chunk private buffers are used
/// (up to 256×256 = 512 KB per chunk). Larger grids use row bands to bound RAM.
const CHUNK_BUFFER_MAX_CELLS: usize = 65_536;

/// Target number of fixed row bands for very large grids (`grid.len() > CHUNK_BUFFER_MAX_CELLS`).
const TARGET_ROW_BANDS: usize = 16;

/// Ray-tube irradiance estimator.
///
/// Reconstructs irradiance at detector cell centres from a source-plane
/// [`TubeMesh`] and per-ray [`RaySample`]s.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RayTubes {
    /// Fraction of reconstructed energy in boundary margins above which a
    /// warning is emitted (default [`MARGIN_WARNING_THRESHOLD`] = `0.10`).
    pub margin_warning_threshold: f64,
    /// Whether to compute the per-cell curvature uncertainty estimate
    /// ([`IrradianceMap::uncertainty`] and [`IrradianceMap::peak_uncertainty`]).
    ///
    /// Defaults to `false` so callers that only need the linear map pay zero
    /// fitting overhead.
    pub compute_uncertainty: bool,
}

impl Default for RayTubes {
    fn default() -> Self {
        Self {
            margin_warning_threshold: MARGIN_WARNING_THRESHOLD,
            compute_uncertainty: false,
        }
    }
}

impl RayTubes {
    /// Creates a ray-tube estimator with default settings (uncertainty off).
    #[must_use]
    pub const fn new() -> Self {
        Self {
            margin_warning_threshold: MARGIN_WARNING_THRESHOLD,
            compute_uncertainty: false,
        }
    }

    /// Overrides the margin-share warning threshold (in `[0, 1]`).
    #[must_use]
    pub const fn with_margin_warning_threshold(mut self, threshold: f64) -> Self {
        self.margin_warning_threshold = threshold;
        self
    }

    /// Enables or disables the curvature-based per-cell uncertainty estimate.
    ///
    /// When enabled, [`IrradianceMap::uncertainty`],
    /// [`IrradianceMap::peak_uncertainty`], and
    /// [`IrradianceMap::corrected_values`] are populated for non-fold live
    /// tubes whose corners admit a well-conditioned quadratic fit. Boundary
    /// margin strips and fold tubes receive `0.0` uncertainty.
    #[must_use]
    pub const fn with_uncertainty(mut self, enabled: bool) -> Self {
        self.compute_uncertainty = enabled;
        self
    }
}

/// Symmetric 2×2 Hessian matrix in detector coordinates (`[[xx, xy], [xy, yy]]`).
#[derive(Debug, Clone, Copy)]
struct Hessian2 {
    xx: f64,
    xy: f64,
    yy: f64,
}

impl Hessian2 {
    /// Evaluates the quadratic form `eᵀ H e`.
    #[inline]
    fn quad_form(self, e: Vec2) -> f64 {
        self.xx * e.x * e.x + 2.0 * self.xy * e.x * e.y + self.yy * e.y * e.y
    }
}

/// A non-degenerate live tube belonging to one sheet (16 bytes).
#[derive(Debug, Clone, Copy)]
struct LiveTube {
    tri: [u32; 3],
    rel_positive: bool,
}

/// Live tubes and orientation area tallies for one sheet.
#[derive(Debug, Default)]
struct SheetTubes {
    tubes: Vec<LiveTube>,
    area_pos: f64,
    area_neg: f64,
}

/// Per-chunk energy and fold tallies reduced in fixed chunk order.
#[derive(Debug, Clone, Copy, Default)]
struct ChunkTallies {
    tube_energy: f64,
    outside_energy: f64,
    total_tube_all: f64,
    flipped_tubes: usize,
    flipped_energy: f64,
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
        let sheet0 = samples.first().map_or(0, |s| s.sheet);
        let mut uniform_sheet = true;

        for s in samples {
            source_points.push(s.source);
            if s.sheet != sheet0 {
                uniform_sheet = false;
            }
            if let Some(hit) = s.hit {
                det_points.push(hit);
                hit_energy += s.energy;
            } else {
                det_points.push(Vec2::new(f64::NAN, f64::NAN));
            }
        }

        // Single fused pass over mesh triangles: compute `[a_src, d_src, d_det]`
        // packed per vertex (one cache line per vertex), sheet orientation
        // tallies, and live tubes grouped by sheet key.
        let mut vert_areas = vec![[0.0_f64; 3]; n];
        let mut all_src_valid = true;

        let mut first_sheet: Option<u64> = if uniform_sheet { Some(sheet0) } else { None };
        let mut first_data = SheetTubes {
            tubes: Vec::with_capacity(mesh.triangles().len()),
            area_pos: 0.0,
            area_neg: 0.0,
        };
        let mut extra_sheets: BTreeMap<u64, SheetTubes> = BTreeMap::new();

        // Track vertices touched by any non-live triangle (when there is a
        // single sheet) so boundary edges can be updated incrementally in
        // O(T + |dead_edges| log |dead_edges|) instead of rebuilding the full
        // 60k-edge CSR table.
        let mut dead_verts = vec![false; n];
        let mut dead_tri_count = 0_usize;
        let mut torn_tubes = 0_usize;

        for &[a, b, c] in mesh.triangles() {
            let ai = a as usize;
            let bi = b as usize;
            let ci = c as usize;
            let s_src = signed_area(source_points[ai], source_points[bi], source_points[ci]);
            let abs_src = s_src.abs();
            if abs_src <= 0.0 {
                all_src_valid = false;
                dead_verts[ai] = true;
                dead_verts[bi] = true;
                dead_verts[ci] = true;
                dead_tri_count += 1;
                continue;
            }
            let third = abs_src / 3.0;
            vert_areas[ai][0] += third;
            vert_areas[bi][0] += third;
            vert_areas[ci][0] += third;

            let mut is_live = false;
            if abs_src > DEGENERATE_AREA_ABS_EPS {
                let da = det_points[ai];
                let db = det_points[bi];
                let dc = det_points[ci];
                if !(da.x.is_nan() || db.x.is_nan() || dc.x.is_nan()) {
                    let sheet_ok = if uniform_sheet {
                        Some(sheet0)
                    } else {
                        let sa = samples[ai].sheet;
                        if sa == samples[bi].sheet && sa == samples[ci].sheet {
                            Some(sa)
                        } else {
                            None
                        }
                    };
                    if let Some(sheet_a) = sheet_ok {
                        let s_det = signed_area(da, db, dc);
                        let abs_det = s_det.abs();
                        if abs_det > DEGENERATE_AREA_ABS_EPS && abs_det > DEGENERATE_AREA_REL_EPS * abs_src {
                            is_live = true;
                            vert_areas[ai][1] += abs_src;
                            vert_areas[ai][2] += abs_det;
                            vert_areas[bi][1] += abs_src;
                            vert_areas[bi][2] += abs_det;
                            vert_areas[ci][1] += abs_src;
                            vert_areas[ci][2] += abs_det;

                            let rel_positive = (s_src * s_det) > 0.0;
                            let tube = LiveTube {
                                tri: [a, b, c],
                                rel_positive,
                            };
                            let target = if uniform_sheet {
                                &mut first_data
                            } else {
                                match first_sheet {
                                    None => {
                                        first_sheet = Some(sheet_a);
                                        &mut first_data
                                    }
                                    Some(k) if k == sheet_a => &mut first_data,
                                    Some(_) => extra_sheets.entry(sheet_a).or_default(),
                                }
                            };
                            if rel_positive {
                                target.area_pos += abs_src;
                            } else {
                                target.area_neg += abs_src;
                            }
                            target.tubes.push(tube);
                        }
                    }
                }
            }
            if !is_live {
                dead_verts[ai] = true;
                dead_verts[bi] = true;
                dead_verts[ci] = true;
                dead_tri_count += 1;
                if !(det_points[ai].x.is_nan() && det_points[bi].x.is_nan() && det_points[ci].x.is_nan()) {
                    torn_tubes += 1;
                }
            }
        }

        // Add source boundary margin shares to `a_src` (or use exact Voronoi
        // cell area on a uniform rectangular grid).
        if let Some(cell_area) = mesh.uniform_rect_cell_area(&source_points) {
            for va in &mut vert_areas {
                va[0] = cell_area;
            }
        } else {
            let src_strips = if all_src_valid {
                margin_strips_from_edges(mesh.boundary_edges(), &source_points)
            } else {
                let valid_tris: Vec<[u32; 3]> = mesh
                    .triangles()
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
                boundary_margin_strips(&valid_tris, &source_points)
            };
            for strip in &src_strips {
                let half = 0.5 * strip.area();
                vert_areas[strip.u as usize][0] += half;
                vert_areas[strip.v as usize][0] += half;
            }
        }

        let single_full_sheet =
            all_src_valid && extra_sheets.is_empty() && first_data.tubes.len() == mesh.triangles().len();

        // Corner irradiance F_v = (E_v / A_src[v]) * (D_src[v] / D_det[v]).
        let mut corner_f = vec![0.0_f64; n];
        for vi in 0..n {
            let [a_s, d_s, d_d] = vert_areas[vi];
            if a_s > 0.0 && d_d > 0.0 {
                corner_f[vi] = (samples[vi].energy / a_s) * (d_s / d_d);
            }
        }

        let mut values = vec![0.0_f64; grid.len()];
        let mut uncertainty = if self.compute_uncertainty {
            Some(vec![0.0_f64; grid.len()])
        } else {
            None
        };

        let mut tube_energy = 0.0_f64;
        let mut margin_energy = 0.0_f64;
        let mut outside_energy = 0.0_f64;
        let mut total_tube_all = 0.0_f64;
        let mut total_margin_all = 0.0_f64;
        let mut flipped_tubes = 0_usize;
        let mut flipped_energy = 0.0_f64;
        let mut sheet_count = 0_usize;
        let mut live_tube_count = 0_usize;

        let all_sheets = std::iter::once(&first_data)
            .filter(|s| !s.tubes.is_empty())
            .chain(extra_sheets.values());

        for sheet in all_sheets {
            sheet_count += 1;
            let live_tubes = sheet.tubes.as_slice();
            live_tube_count += live_tubes.len();
            let majority_pos = sheet.area_pos >= sheet.area_neg;

            // Optional per-vertex quadratic Hessian fits (non-fold live tubes only).
            let hessians = if self.compute_uncertainty {
                Some(fit_sheet_hessians(live_tubes, majority_pos, &det_points, &corner_f))
            } else {
                None
            };

            let use_incremental_edges =
                extra_sheets.is_empty() && dead_tri_count > 0 && dead_tri_count * 4 <= mesh.triangles().len();

            // Integrate & rasterize live tubes in parallel with building the
            // detector boundary margin strips (disjoint read/write sets,
            // bit-identical regardless of thread count).
            let build_strips = || {
                if single_full_sheet {
                    margin_strips_from_edges(mesh.boundary_edges(), &det_points)
                } else if use_incremental_edges {
                    let edges = incremental_boundary_edges(mesh.boundary_edges(), live_tubes, &dead_verts);
                    margin_strips_from_edges(&edges, &det_points)
                } else {
                    let edges = find_boundary_edges_iter(live_tubes.len(), live_tubes.iter().map(|t| t.tri), n);
                    margin_strips_from_edges(&edges, &det_points)
                }
            };

            let (live_tallies, strips) = if live_tubes.len() >= PARALLEL_TRI_THRESHOLD {
                rayon::join(
                    || {
                        integrate_and_rasterize_live_tubes(
                            grid,
                            live_tubes,
                            majority_pos,
                            &det_points,
                            &corner_f,
                            hessians.as_deref(),
                            &mut values,
                            uncertainty.as_deref_mut(),
                        )
                    },
                    build_strips,
                )
            } else {
                let tallies = integrate_and_rasterize_live_tubes(
                    grid,
                    live_tubes,
                    majority_pos,
                    &det_points,
                    &corner_f,
                    hessians.as_deref(),
                    &mut values,
                    uncertainty.as_deref_mut(),
                );
                (tallies, build_strips())
            };

            tube_energy += live_tallies.tube_energy;
            outside_energy += live_tallies.outside_energy;
            total_tube_all += live_tallies.total_tube_all;
            flipped_tubes += live_tallies.flipped_tubes;
            flipped_energy += live_tallies.flipped_energy;

            // Integrate and rasterize mitred boundary margin strips.
            // Margins get no uncertainty estimate.
            for strip in &strips {
                let fu = corner_f[strip.u as usize];
                let fv = corner_f[strip.v as usize];

                // Triangle 1: (p_u, p_v, q_v) with values (fu, fv, fv).
                let (in1, out1) = integrate_triangle_on_grid(grid, strip.p_u, fu, strip.p_v, fv, strip.q_v, fv);
                margin_energy += in1;
                outside_energy += out1;
                total_margin_all += in1 + out1;
                rasterize_triangle_direct(
                    grid,
                    &mut values,
                    None,
                    strip.p_u,
                    fu,
                    strip.p_v,
                    fv,
                    strip.q_v,
                    fv,
                    None,
                );

                // Triangle 2: (p_u, q_v, q_u) with values (fu, fv, fu).
                if signed_area(strip.p_u, strip.q_v, strip.q_u).abs() > DEGENERATE_AREA_ABS_EPS {
                    let (in2, out2) = integrate_triangle_on_grid(grid, strip.p_u, fu, strip.q_v, fv, strip.q_u, fu);
                    margin_energy += in2;
                    outside_energy += out2;
                    total_margin_all += in2 + out2;
                    rasterize_triangle_direct(
                        grid,
                        &mut values,
                        None,
                        strip.p_u,
                        fu,
                        strip.q_v,
                        fv,
                        strip.q_u,
                        fu,
                        None,
                    );
                }
            }
        }

        // Report hit rays that have no non-degenerate live tube.
        let mut unmeshed_rays = 0_usize;
        let mut unmeshed_energy = 0.0_f64;
        for (i, s) in samples.iter().enumerate() {
            if s.hit.is_some() && vert_areas[i][2] == 0.0 {
                unmeshed_rays += 1;
                unmeshed_energy += s.energy;
            }
        }

        let peak_uncertainty = uncertainty.as_ref().map(|u| {
            let mut best_idx = 0_usize;
            let mut best_val = f64::NEG_INFINITY;
            for (i, &v) in values.iter().enumerate() {
                if v > best_val {
                    best_val = v;
                    best_idx = i;
                }
            }
            if values.is_empty() { 0.0 } else { u[best_idx] }
        });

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
            uncertainty,
            peak_uncertainty,
            energy_report: EnergyReport {
                hit_energy,
                tube_energy,
                margin_energy,
                unmeshed_energy,
                unmeshed_rays,
                outside_energy,
                invalid_rays: 0,
                invalid_energy: 0.0,
            },
            folds: FoldReport {
                flipped_tubes,
                flipped_energy,
                warn: fold_warn,
            },
            sheets: SheetReport {
                sheet_count,
                live_tubes: live_tube_count,
                torn_tubes,
            },
            warnings,
            peak_is_lower_bound: false,
            integrated_energy: tube_energy + margin_energy,
        })
    }

    fn estimate_sheets(
        &self,
        grid: &MapGrid,
        source_points: &[Vec2],
        sheets: &[(u64, &[SheetHit])],
        mesh: Option<&TubeMesh>,
    ) -> Result<IrradianceMap> {
        grid.validate()?;
        let mesh = mesh.ok_or_else(|| Error::InvalidParameter("RayTubes estimator requires a TubeMesh".into()))?;
        let n = source_points.len();
        if n != mesh.n_vertices() {
            return Err(Error::InvalidParameter(format!(
                "RayTubes source point count ({n}) does not match TubeMesh vertex count ({})",
                mesh.n_vertices()
            )));
        }

        let mut non_empty_sheets = 0_usize;
        for &(_, hits) in sheets {
            if !hits.is_empty() {
                non_empty_sheets += 1;
            }
            for h in hits {
                if h.vertex as usize >= n {
                    return Err(Error::InvalidParameter(format!(
                        "sheet hit vertex {} out of range ({n})",
                        h.vertex
                    )));
                }
            }
        }

        if non_empty_sheets == 0 {
            return Ok(IrradianceMap {
                grid: *grid,
                values: vec![0.0_f64; grid.len()],
                uncertainty: self.compute_uncertainty.then(|| vec![0.0_f64; grid.len()]),
                peak_uncertainty: self.compute_uncertainty.then_some(0.0),
                energy_report: EnergyReport::default(),
                folds: FoldReport::default(),
                sheets: SheetReport::default(),
                warnings: Vec::new(),
                peak_is_lower_bound: false,
                integrated_energy: 0.0,
            });
        }

        // Single-sheet fast path: delegate to `estimate` so large single sheets
        // reuse the per-tube parallel rasteriser directly.
        if non_empty_sheets == 1
            && let Some(&(sheet_key, hits)) = sheets.iter().find(|(_, h)| !h.is_empty())
        {
            let mut samples: Vec<RaySample> = source_points
                .iter()
                .map(|&source| RaySample {
                    source,
                    hit: None,
                    energy: 0.0,
                    sheet: sheet_key,
                })
                .collect();
            for h in hits {
                let slot = &mut samples[h.vertex as usize];
                slot.hit = Some(h.hit);
                slot.energy += h.energy;
            }
            let mut map = self.estimate(grid, &samples, Some(mesh))?;
            if map.sheets.sheet_count == 0 {
                map.sheets.sheet_count = 1;
            }
            return Ok(map);
        }

        // Precompute source-plane geometry once across all sheets.
        let tris = mesh.triangles();
        let a_src = mesh.source_areas(source_points);
        let mut tri_s_src = Vec::with_capacity(tris.len());
        let mut all_src_valid = true;
        for &[a, b, c] in tris {
            let s = signed_area(
                source_points[a as usize],
                source_points[b as usize],
                source_points[c as usize],
            );
            if s.abs() <= DEGENERATE_AREA_ABS_EPS {
                all_src_valid = false;
            }
            tri_s_src.push(s);
        }

        // Build vertex -> triangle CSR only if at least one sheet is sparse
        // enough to use it (`hits.len() * 4 < n`).
        let has_sparse = sheets.iter().any(|&(_, h)| !h.is_empty() && h.len() * 4 < n);
        let (v2t_offsets, v2t_tris) = if has_sparse {
            let mut offsets = vec![0_u32; n + 1];
            for &[a, b, c] in tris {
                offsets[a as usize + 1] += 1;
                offsets[b as usize + 1] += 1;
                offsets[c as usize + 1] += 1;
            }
            let mut running = 0_u32;
            for slot in &mut offsets[1..] {
                running += *slot;
                *slot = running;
            }
            let mut cursor = offsets[..n].to_vec();
            let mut vtris = vec![0_u32; running as usize];
            for (ti, &[a, b, c]) in tris.iter().enumerate() {
                #[allow(clippy::cast_possible_truncation)]
                let t_u32 = ti as u32;
                for v in [a, b, c] {
                    let slot = &mut cursor[v as usize];
                    vtris[*slot as usize] = t_u32;
                    *slot += 1;
                }
            }
            (offsets, vtris)
        } else {
            (Vec::new(), Vec::new())
        };

        let shared = SharedMeshData {
            grid,
            mesh,
            n,
            a_src: &a_src,
            tri_s_src: &tri_s_src,
            all_src_valid,
            v2t_offsets: &v2t_offsets,
            v2t_tris: &v2t_tris,
            compute_uncertainty: self.compute_uncertainty,
        };

        let n_chunks = sheets.len().min(FIXED_SHEET_CHUNKS);
        let chunk_results: Vec<SheetChunkResult> = (0..n_chunks)
            .into_par_iter()
            .map(|chunk_idx| rasterize_sheet_chunk(&shared, sheets, chunk_idx, n_chunks))
            .collect();

        // Deterministic fixed-order reduction across chunks.
        let mut values = vec![0.0_f64; grid.len()];
        let mut uncertainty = self.compute_uncertainty.then(|| vec![0.0_f64; grid.len()]);
        let mut hit_energy = 0.0_f64;
        let mut tube_energy = 0.0_f64;
        let mut margin_energy = 0.0_f64;
        let mut unmeshed_energy = 0.0_f64;
        let mut unmeshed_rays = 0_usize;
        let mut outside_energy = 0.0_f64;
        let mut total_tube_all = 0.0_f64;
        let mut total_margin_all = 0.0_f64;
        let mut flipped_tubes = 0_usize;
        let mut flipped_energy = 0.0_f64;
        let mut sheet_count = 0_usize;
        let mut live_tubes = 0_usize;
        let mut torn_tubes = 0_usize;

        for chunk in chunk_results {
            for (dst, src) in values.iter_mut().zip(&chunk.values) {
                *dst += *src;
            }
            if let (Some(dst_u), Some(src_u)) = (uncertainty.as_mut(), chunk.uncertainty.as_ref()) {
                for (d, s) in dst_u.iter_mut().zip(src_u) {
                    *d += *s;
                }
            }
            hit_energy += chunk.hit_energy;
            tube_energy += chunk.tube_energy;
            margin_energy += chunk.margin_energy;
            unmeshed_energy += chunk.unmeshed_energy;
            unmeshed_rays += chunk.unmeshed_rays;
            outside_energy += chunk.outside_energy;
            total_tube_all += chunk.total_tube_all;
            total_margin_all += chunk.total_margin_all;
            flipped_tubes += chunk.flipped_tubes;
            flipped_energy += chunk.flipped_energy;
            sheet_count += chunk.sheet_count;
            live_tubes += chunk.live_tubes;
            torn_tubes += chunk.torn_tubes;
        }

        let peak_uncertainty = uncertainty.as_ref().map(|u| {
            let mut best_idx = 0_usize;
            let mut best_val = f64::NEG_INFINITY;
            for (i, &v) in values.iter().enumerate() {
                if v > best_val {
                    best_val = v;
                    best_idx = i;
                }
            }
            if values.is_empty() { 0.0 } else { u[best_idx] }
        });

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
            uncertainty,
            peak_uncertainty,
            energy_report: EnergyReport {
                hit_energy,
                tube_energy,
                margin_energy,
                unmeshed_energy,
                unmeshed_rays,
                outside_energy,
                invalid_rays: 0,
                invalid_energy: 0.0,
            },
            folds: FoldReport {
                flipped_tubes,
                flipped_energy,
                warn: fold_warn,
            },
            sheets: SheetReport {
                sheet_count,
                live_tubes,
                torn_tubes,
            },
            warnings,
            peak_is_lower_bound: false,
            integrated_energy: tube_energy + margin_energy,
        })
    }
}

/// Read-only source-mesh precomputation shared across all sheet worker chunks.
struct SharedMeshData<'a> {
    grid: &'a MapGrid,
    mesh: &'a TubeMesh,
    n: usize,
    a_src: &'a [f64],
    tri_s_src: &'a [f64],
    all_src_valid: bool,
    v2t_offsets: &'a [u32],
    v2t_tris: &'a [u32],
    compute_uncertainty: bool,
}

/// Accumulated map and bookkeeping for one fixed parallel sheet chunk.
struct SheetChunkResult {
    values: Vec<f64>,
    uncertainty: Option<Vec<f64>>,
    hit_energy: f64,
    tube_energy: f64,
    margin_energy: f64,
    unmeshed_energy: f64,
    unmeshed_rays: usize,
    outside_energy: f64,
    total_tube_all: f64,
    total_margin_all: f64,
    flipped_tubes: usize,
    flipped_energy: f64,
    sheet_count: usize,
    live_tubes: usize,
    torn_tubes: usize,
}

/// Processes every sheet `chunk_idx, chunk_idx + stride, ...` into one private
/// buffer, reusing all per-sheet scratch arrays across sheets.
fn rasterize_sheet_chunk(
    shared: &SharedMeshData<'_>,
    sheets: &[(u64, &[SheetHit])],
    chunk_idx: usize,
    stride: usize,
) -> SheetChunkResult {
    let n = shared.n;
    let tris = shared.mesh.triangles();
    let grid = shared.grid;
    let rg = RasterGrid::from_map_grid(grid);

    let mut out = SheetChunkResult {
        values: vec![0.0_f64; grid.len()],
        uncertainty: shared.compute_uncertainty.then(|| vec![0.0_f64; grid.len()]),
        hit_energy: 0.0,
        tube_energy: 0.0,
        margin_energy: 0.0,
        unmeshed_energy: 0.0,
        unmeshed_rays: 0,
        outside_energy: 0.0,
        total_tube_all: 0.0,
        total_margin_all: 0.0,
        flipped_tubes: 0,
        flipped_energy: 0.0,
        sheet_count: 0,
        live_tubes: 0,
        torn_tubes: 0,
    };

    // Reusable per-chunk scratch buffers (zero per-sheet O(n) allocations).
    let mut stamp = vec![0_u32; n];
    let mut tri_stamp = vec![0_u32; tris.len()];
    let mut epoch = 0_u32;
    let mut det_points = vec![Vec2::zeros(); n];
    let mut hit_energy_v = vec![0.0_f64; n];
    let mut d_src = vec![0.0_f64; n];
    let mut d_det = vec![0.0_f64; n];
    let mut corner_f = vec![0.0_f64; n];
    let mut active_verts: Vec<u32> = Vec::new();
    let mut live_tubes: Vec<LiveTube> = Vec::new();
    let mut half_edges: Vec<(u32, u32, u32)> = Vec::new();
    let mut boundary_edges: Vec<(u32, u32, u32)> = Vec::new();

    for sheet_idx in (chunk_idx..sheets.len()).step_by(stride) {
        let (_, hits) = sheets[sheet_idx];
        if hits.is_empty() {
            continue;
        }
        out.sheet_count += 1;

        epoch = epoch.wrapping_add(1);
        if epoch == 0 {
            stamp.fill(0);
            tri_stamp.fill(0);
            epoch = 1;
        }

        active_verts.clear();
        for h in hits {
            let vi = h.vertex as usize;
            out.hit_energy += h.energy;
            if stamp[vi] != epoch {
                stamp[vi] = epoch;
                det_points[vi] = h.hit;
                hit_energy_v[vi] = h.energy;
                d_src[vi] = 0.0;
                d_det[vi] = 0.0;
                active_verts.push(h.vertex);
            } else {
                hit_energy_v[vi] += h.energy;
            }
        }

        live_tubes.clear();
        let mut area_pos = 0.0_f64;
        let mut area_neg = 0.0_f64;

        let mut eval_tri = |ti: usize| {
            let [a, b, c] = tris[ti];
            let ai = a as usize;
            let bi = b as usize;
            let ci = c as usize;
            let ha = stamp[ai] == epoch;
            let hb = stamp[bi] == epoch;
            let hc = stamp[ci] == epoch;
            if !(ha && hb && hc) {
                if ha || hb || hc {
                    out.torn_tubes += 1;
                }
                return;
            }
            let s_src = shared.tri_s_src[ti];
            let abs_src = s_src.abs();
            if abs_src <= DEGENERATE_AREA_ABS_EPS {
                out.torn_tubes += 1;
                return;
            }
            let s_det = signed_area(det_points[ai], det_points[bi], det_points[ci]);
            let abs_det = s_det.abs();
            if abs_det <= DEGENERATE_AREA_ABS_EPS || abs_det <= DEGENERATE_AREA_REL_EPS * abs_src {
                out.torn_tubes += 1;
                return;
            }
            d_src[ai] += abs_src;
            d_det[ai] += abs_det;
            d_src[bi] += abs_src;
            d_det[bi] += abs_det;
            d_src[ci] += abs_src;
            d_det[ci] += abs_det;

            let rel_positive = (s_src * s_det) > 0.0;
            if rel_positive {
                area_pos += abs_src;
            } else {
                area_neg += abs_src;
            }
            live_tubes.push(LiveTube {
                tri: [a, b, c],
                rel_positive,
            });
        };

        if !shared.v2t_offsets.is_empty() && active_verts.len() * 4 < n {
            for &v in &active_verts {
                let start = shared.v2t_offsets[v as usize] as usize;
                let end = shared.v2t_offsets[v as usize + 1] as usize;
                for &ti in &shared.v2t_tris[start..end] {
                    let ti_usize = ti as usize;
                    if tri_stamp[ti_usize] == epoch {
                        continue;
                    }
                    tri_stamp[ti_usize] = epoch;
                    eval_tri(ti_usize);
                }
            }
        } else {
            for ti in 0..tris.len() {
                eval_tri(ti);
            }
        }

        for &v in &active_verts {
            let vi = v as usize;
            let a_s = shared.a_src[vi];
            let d_d = d_det[vi];
            if a_s > 0.0 && d_d > 0.0 {
                corner_f[vi] = (hit_energy_v[vi] / a_s) * (d_src[vi] / d_d);
            } else {
                corner_f[vi] = 0.0;
                out.unmeshed_rays += 1;
                out.unmeshed_energy += hit_energy_v[vi];
            }
        }

        if live_tubes.is_empty() {
            continue;
        }
        out.live_tubes += live_tubes.len();

        let majority_pos = area_pos >= area_neg;
        let hessians = if shared.compute_uncertainty {
            Some(fit_sheet_hessians(&live_tubes, majority_pos, &det_points, &corner_f))
        } else {
            None
        };

        let mut tallies = ChunkTallies::default();
        for tube in &live_tubes {
            let [a, b, c] = tube.tri;
            let ai = a as usize;
            let bi = b as usize;
            let ci = c as usize;
            let is_fold = tube.rel_positive != majority_pos;
            let tri_h = if !is_fold
                && let Some(hs) = hessians.as_deref()
                && let (Some(ha), Some(hb), Some(hc)) = (hs[ai], hs[bi], hs[ci])
            {
                Some([ha, hb, hc])
            } else {
                None
            };
            let (in_e, out_e) = integrate_and_rasterize_triangle(
                grid,
                &rg,
                &mut out.values,
                out.uncertainty.as_deref_mut(),
                det_points[ai],
                corner_f[ai],
                det_points[bi],
                corner_f[bi],
                det_points[ci],
                corner_f[ci],
                tri_h,
            );
            tallies.tube_energy += in_e;
            tallies.outside_energy += out_e;
            tallies.total_tube_all += in_e + out_e;
            if is_fold {
                tallies.flipped_tubes += 1;
                tallies.flipped_energy += in_e + out_e;
            }
        }
        out.tube_energy += tallies.tube_energy;
        out.outside_energy += tallies.outside_energy;
        out.total_tube_all += tallies.total_tube_all;
        out.flipped_tubes += tallies.flipped_tubes;
        out.flipped_energy += tallies.flipped_energy;

        // Extract boundary edges of `live_tubes` without per-sheet O(n) allocation.
        let edges_slice: &[(u32, u32, u32)] = if shared.all_src_valid && live_tubes.len() == tris.len() {
            shared.mesh.boundary_edges()
        } else {
            half_edges.clear();
            half_edges.reserve(live_tubes.len() * 3);
            for t in &live_tubes {
                let [a, b, c] = t.tri;
                let (u0, v0) = if a < b { (a, b) } else { (b, a) };
                half_edges.push((u0, v0, c));
                let (u1, v1) = if b < c { (b, c) } else { (c, b) };
                half_edges.push((u1, v1, a));
                let (u2, v2) = if c < a { (c, a) } else { (a, c) };
                half_edges.push((u2, v2, b));
            }
            half_edges.sort_unstable_by_key(|&(u, v, _)| (u, v));
            boundary_edges.clear();
            let mut i = 0_usize;
            while i < half_edges.len() {
                let mut j = i + 1;
                while j < half_edges.len() && half_edges[j].0 == half_edges[i].0 && half_edges[j].1 == half_edges[i].1 {
                    j += 1;
                }
                if j - i == 1 {
                    boundary_edges.push(half_edges[i]);
                }
                i = j;
            }
            &boundary_edges
        };

        let strips = margin_strips_from_edges(edges_slice, &det_points);
        for strip in &strips {
            let fu = corner_f[strip.u as usize];
            let fv = corner_f[strip.v as usize];

            let (in1, out1) = integrate_triangle_on_grid(grid, strip.p_u, fu, strip.p_v, fv, strip.q_v, fv);
            out.margin_energy += in1;
            out.outside_energy += out1;
            out.total_margin_all += in1 + out1;
            rasterize_triangle_direct(
                grid,
                &mut out.values,
                None,
                strip.p_u,
                fu,
                strip.p_v,
                fv,
                strip.q_v,
                fv,
                None,
            );

            if signed_area(strip.p_u, strip.q_v, strip.q_u).abs() > DEGENERATE_AREA_ABS_EPS {
                let (in2, out2) = integrate_triangle_on_grid(grid, strip.p_u, fu, strip.q_v, fv, strip.q_u, fu);
                out.margin_energy += in2;
                out.outside_energy += out2;
                out.total_margin_all += in2 + out2;
                rasterize_triangle_direct(
                    grid,
                    &mut out.values,
                    None,
                    strip.p_u,
                    fu,
                    strip.q_v,
                    fv,
                    strip.q_u,
                    fu,
                    None,
                );
            }
        }
    }

    out
}

/// Computes the exact boundary edges of `live_tubes` (a subset of `mesh`)
/// incrementally when only a small fraction of triangles are dead/torn.
///
/// Any edge `(u, v)` where `!(dead_verts[u] && dead_verts[v])` touches zero
/// dead triangles, so its multiplicity in `live_tubes` equals its multiplicity
/// in `mesh` (hence it is a boundary edge iff it is in `mesh_boundary_edges`).
/// Edges with `dead_verts[u] && dead_verts[v]` are counted directly by sorting
/// only those incident live half-edges.
fn incremental_boundary_edges(
    mesh_boundary_edges: &[(u32, u32, u32)],
    live_tubes: &[LiveTube],
    dead_verts: &[bool],
) -> Vec<(u32, u32, u32)> {
    let mut edges = Vec::with_capacity(mesh_boundary_edges.len());
    for &(u, v, w) in mesh_boundary_edges {
        if !(dead_verts[u as usize] && dead_verts[v as usize]) {
            edges.push((u, v, w));
        }
    }

    let mut suspect = Vec::new();
    let mut push_if_suspect = |a: u32, b: u32, w: u32| {
        if dead_verts[a as usize] && dead_verts[b as usize] {
            let (u, v) = if a < b { (a, b) } else { (b, a) };
            suspect.push((u, v, w));
        }
    };
    for t in live_tubes {
        let [a, b, c] = t.tri;
        if dead_verts[a as usize] || dead_verts[b as usize] || dead_verts[c as usize] {
            push_if_suspect(a, b, c);
            push_if_suspect(b, c, a);
            push_if_suspect(c, a, b);
        }
    }

    suspect.sort_unstable_by_key(|&(u, v, _)| (u, v));
    let mut i = 0_usize;
    while i < suspect.len() {
        let mut j = i + 1;
        while j < suspect.len() && suspect[j].0 == suspect[i].0 && suspect[j].1 == suspect[i].1 {
            j += 1;
        }
        if j - i == 1 {
            edges.push(suspect[i]);
        }
        i = j;
    }
    edges
}

/// Fits a per-vertex 2×2 detector-plane Hessian for every vertex belonging to
/// a non-fold live tube on the current sheet.
///
/// Uses weighted least squares centred on the vertex over its same-sheet
/// non-fold live-tube neighbours (one-ring, widened to two-ring when the
/// one-ring has fewer than [`MIN_ONE_RING_NEIGHBOURS`] distinct neighbours).
/// Vertices whose scaled normal matrix is rank-deficient receive `None`.
fn fit_sheet_hessians(
    live_tubes: &[LiveTube],
    majority_pos: bool,
    det_points: &[Vec2],
    corner_f: &[f64],
) -> Vec<Option<Hessian2>> {
    let n_verts = det_points.len();
    let mut active_flag = vec![false; n_verts];

    // Pass 1: count undirected neighbour half-edges from non-fold live tubes.
    let mut counts = vec![0_u32; n_verts];
    for t in live_tubes {
        if t.rel_positive != majority_pos {
            continue;
        }
        let [a, b, c] = t.tri;
        counts[a as usize] += 2;
        counts[b as usize] += 2;
        counts[c as usize] += 2;
        active_flag[a as usize] = true;
        active_flag[b as usize] = true;
        active_flag[c as usize] = true;
    }

    let mut offsets = vec![0_usize; n_verts + 1];
    let mut total = 0_usize;
    for i in 0..n_verts {
        offsets[i] = total;
        total += counts[i] as usize;
    }
    offsets[n_verts] = total;

    // Pass 2: scatter neighbour indices into CSR buckets.
    let mut cursor = offsets[..n_verts].to_vec();
    let mut raw_adj = vec![0_u32; total];
    let mut push_adj = |u: u32, v: u32| {
        let slot = &mut cursor[u as usize];
        raw_adj[*slot] = v;
        *slot += 1;
    };
    for t in live_tubes {
        if t.rel_positive != majority_pos {
            continue;
        }
        let [a, b, c] = t.tri;
        push_adj(a, b);
        push_adj(a, c);
        push_adj(b, a);
        push_adj(b, c);
        push_adj(c, a);
        push_adj(c, b);
    }

    // Deduplicate each vertex's one-ring adjacency slice in place and record
    // compacted end indices.
    let mut adj_end = vec![0_usize; n_verts];
    let mut active_verts = Vec::new();
    for v in 0..n_verts {
        let start = offsets[v];
        let end = offsets[v + 1];
        if !active_flag[v] {
            adj_end[v] = start;
            continue;
        }
        let slice = &mut raw_adj[start..end];
        slice.sort_unstable();
        let mut write = 0_usize;
        for read in 0..slice.len() {
            let nbr = slice[read];
            if nbr as usize == v {
                continue;
            }
            if write == 0 || slice[write - 1] != nbr {
                slice[write] = nbr;
                write += 1;
            }
        }
        adj_end[v] = start + write;
        active_verts.push(v);
    }

    let fit_one = |v: usize| -> Option<Hessian2> {
        let ring1 = &raw_adj[offsets[v]..adj_end[v]];
        if ring1.len() >= MIN_ONE_RING_NEIGHBOURS {
            return fit_quadratic_hessian(v, ring1, det_points, corner_f);
        }
        // Widen to two-ring: union of ring1 and neighbours of ring1, excluding v.
        let mut nbrs: Vec<u32> = Vec::with_capacity(ring1.len() * 4);
        nbrs.extend_from_slice(ring1);
        for &u in ring1 {
            let ui = u as usize;
            nbrs.extend_from_slice(&raw_adj[offsets[ui]..adj_end[ui]]);
        }
        nbrs.sort_unstable();
        nbrs.dedup();
        #[allow(clippy::cast_possible_truncation)]
        let v_u32 = v as u32;
        if let Ok(pos) = nbrs.binary_search(&v_u32) {
            nbrs.remove(pos);
        }
        fit_quadratic_hessian(v, &nbrs, det_points, corner_f)
    };

    let mut hessians = vec![None; n_verts];
    if active_verts.len() >= PARALLEL_FIT_THRESHOLD {
        let results: Vec<(usize, Option<Hessian2>)> = active_verts.par_iter().map(|&v| (v, fit_one(v))).collect();
        for (v, h) in results {
            hessians[v] = h;
        }
    } else {
        for v in active_verts {
            hessians[v] = fit_one(v);
        }
    }
    hessians
}

/// Fits `f(p₀ + Δp) ≈ c + gᵀ Δp + ½ Δpᵀ H Δp` by weighted least squares
/// centred on `v`, returning `Some(H)` or `None` if rank-deficient.
fn fit_quadratic_hessian(v: usize, neighbours: &[u32], det_points: &[Vec2], corner_f: &[f64]) -> Option<Hessian2> {
    // Including vertex `v` itself gives `neighbours.len() + 1` points for 6
    // parameters, so we need at least 5 distinct neighbours.
    if neighbours.len() < 5 {
        return None;
    }
    let p0 = det_points[v];
    let f0 = corner_f[v];

    // Characteristic scale s = RMS neighbour distance from p0.
    let mut sum_r2 = 0.0_f64;
    for &k in neighbours {
        let d = det_points[k as usize] - p0;
        sum_r2 += d.x * d.x + d.y * d.y;
    }
    #[allow(clippy::cast_precision_loss)]
    let scale = (sum_r2 / neighbours.len() as f64).sqrt();
    if !scale.is_finite() || scale <= HESSIAN_SCALE_EPS {
        return None;
    }
    let inv_scale = 1.0 / scale;

    // Build dimensionless 6×6 symmetric weighted normal equations N θ = b for
    // basis φ(u, v) = [1, u, v, u², u v, v²] with weight w(r) = 1 / (1 + r²).
    let mut n_mat = [[0.0_f64; 6]; 6];
    let mut rhs = [0.0_f64; 6];

    // Centre vertex (u = 0, v = 0, w = 1): φ = [1, 0, 0, 0, 0, 0].
    n_mat[0][0] = 1.0;
    rhs[0] = f0;

    for &k in neighbours {
        let ki = k as usize;
        let d = det_points[ki] - p0;
        let u = d.x * inv_scale;
        let vv = d.y * inv_scale;
        let r2 = u * u + vv * vv;
        let w = 1.0 / (1.0 + r2);
        let phi = [1.0, u, vv, u * u, u * vv, vv * vv];
        let fk = corner_f[ki];
        for i in 0..6 {
            let w_pi = w * phi[i];
            rhs[i] += w_pi * fk;
            for j in 0..=i {
                n_mat[i][j] += w_pi * phi[j];
            }
        }
    }
    for i in 0..6 {
        for j in (i + 1)..6 {
            n_mat[i][j] = n_mat[j][i];
        }
    }

    // Complete-pivoting LDLᵀ factorization on the 6×6 symmetric positive
    // semi-definite normal matrix: detects rank deficiency via diagonal pivots
    // without calling an eigensolver.
    let theta = solve_spd_pivoted_6x6(n_mat, rhs)?;

    let inv_s2 = inv_scale * inv_scale;
    let xx = 2.0 * theta[3] * inv_s2;
    let xy = theta[4] * inv_s2;
    let yy = 2.0 * theta[5] * inv_s2;
    if !(xx.is_finite() && xy.is_finite() && yy.is_finite()) {
        return None;
    }
    Some(Hessian2 { xx, xy, yy })
}

/// Solves a 6×6 symmetric positive semi-definite system `A x = b` via
/// diagonal-pivoted `LDLᵀ` factorization.
///
/// Returns `None` if any pivot drops below `HESSIAN_RANK_TOL` times the
/// leading pivot (rank-deficient / ill-conditioned normal equations).
fn solve_spd_pivoted_6x6(mut a: [[f64; 6]; 6], mut b: [f64; 6]) -> Option<[f64; 6]> {
    let mut perm = [0_usize, 1, 2, 3, 4, 5];
    let mut diag = [0.0_f64; 6];
    let mut first_piv = 0.0_f64;

    for k in 0..6 {
        // Choose the largest remaining diagonal pivot.
        let mut p = k;
        let mut max_d = a[k][k];
        for (i, row) in a.iter().enumerate().skip(k + 1) {
            if row[i] > max_d {
                max_d = row[i];
                p = i;
            }
        }
        if p != k {
            a.swap(k, p);
            for row in &mut a {
                row.swap(k, p);
            }
            b.swap(k, p);
            perm.swap(k, p);
        }

        let piv = a[k][k];
        if !piv.is_finite() || piv <= 0.0 {
            return None;
        }
        if k == 0 {
            first_piv = piv;
        } else if piv <= HESSIAN_RANK_TOL * first_piv {
            return None;
        }
        diag[k] = piv;

        let mut col_k = [0.0_f64; 6];
        for i in (k + 1)..6 {
            col_k[i] = a[i][k];
            a[i][k] = col_k[i] / piv;
        }
        for i in (k + 1)..6 {
            let li = a[i][k];
            for j in (k + 1)..=i {
                let v = a[i][j] - li * col_k[j];
                a[i][j] = v;
                a[j][i] = v;
            }
        }
    }

    // Forward substitution: L y = P b.
    for i in 0..6 {
        let mut sum = b[i];
        for j in 0..i {
            sum -= a[i][j] * b[j];
        }
        b[i] = sum;
    }
    // Diagonal scaling: D z = y.
    for i in 0..6 {
        b[i] /= diag[i];
    }
    // Backward substitution: Lᵀ (P x) = z.
    for i in (0..6).rev() {
        let mut sum = b[i];
        for j in (i + 1)..6 {
            sum -= a[j][i] * b[j];
        }
        b[i] = sum;
    }

    let mut x = [0.0_f64; 6];
    for i in 0..6 {
        x[perm[i]] = b[i];
    }
    Some(x)
}

/// Precomputed grid constants for triangle rasterization (avoids per-triangle
/// and per-pixel floating-point divisions).
#[derive(Debug, Clone, Copy)]
struct RasterGrid {
    x0: f64,
    y0: f64,
    dx: f64,
    dy: f64,
    inv_dx: f64,
    inv_dy: f64,
    nx: usize,
    max_ix: f64,
    max_iy: f64,
}

impl RasterGrid {
    #[inline]
    fn from_map_grid(grid: &MapGrid) -> Self {
        let dx = grid.dx();
        let dy = grid.dy();
        #[allow(clippy::cast_precision_loss)]
        Self {
            x0: grid.x_mm.0,
            y0: grid.y_mm.0,
            dx,
            dy,
            inv_dx: 1.0 / dx,
            inv_dy: 1.0 / dy,
            nx: grid.nx,
            max_ix: (grid.nx - 1) as f64,
            max_iy: (grid.ny - 1) as f64,
        }
    }
}

/// Integrates and rasterizes all live tubes of one sheet onto `values` (and
/// optional `uncertainty`) using a fixed partition and fixed reduction order,
/// guaranteeing bit-identical output regardless of thread count.
#[allow(clippy::too_many_arguments)]
fn integrate_and_rasterize_live_tubes(
    grid: &MapGrid,
    live_tubes: &[LiveTube],
    majority_pos: bool,
    det_points: &[Vec2],
    corner_f: &[f64],
    hessians: Option<&[Option<Hessian2>]>,
    values: &mut [f64],
    mut uncertainty: Option<&mut [f64]>,
) -> ChunkTallies {
    if live_tubes.is_empty() {
        return ChunkTallies::default();
    }

    let rg = RasterGrid::from_map_grid(grid);
    let n_tubes = live_tubes.len();
    let use_parallel = n_tubes >= PARALLEL_TRI_THRESHOLD;
    let with_unc = uncertainty.is_some();

    if use_parallel && grid.len() <= CHUNK_BUFFER_MAX_CELLS {
        // Fixed partition into `FIXED_RASTER_CHUNKS` contiguous slices
        // (independent of thread count), each rasterizing into a small private
        // grid buffer, then reduced in fixed chunk order `0..FIXED_RASTER_CHUNKS`.
        let chunk_len = n_tubes.div_ceil(FIXED_RASTER_CHUNKS);
        let grid_len = grid.len();
        let results: Vec<(Vec<f64>, Option<Vec<f64>>, ChunkTallies)> = live_tubes
            .par_chunks(chunk_len)
            .map(|chunk| {
                let mut local_vals = vec![0.0_f64; grid_len];
                let mut local_unc = if with_unc { Some(vec![0.0_f64; grid_len]) } else { None };
                let mut tallies = ChunkTallies::default();
                for t in chunk {
                    let [a, b, c] = t.tri;
                    let p0 = det_points[a as usize];
                    let p1 = det_points[b as usize];
                    let p2 = det_points[c as usize];
                    let f0 = corner_f[a as usize];
                    let f1 = corner_f[b as usize];
                    let f2 = corner_f[c as usize];

                    let is_fold = t.rel_positive != majority_pos;
                    let corner_hs = if is_fold {
                        None
                    } else {
                        hessians.and_then(|hs| Some([hs[a as usize]?, hs[b as usize]?, hs[c as usize]?]))
                    };

                    let (in_e, out_e) = integrate_and_rasterize_triangle(
                        grid,
                        &rg,
                        &mut local_vals,
                        local_unc.as_deref_mut(),
                        p0,
                        f0,
                        p1,
                        f1,
                        p2,
                        f2,
                        corner_hs,
                    );
                    tallies.tube_energy += in_e;
                    tallies.outside_energy += out_e;
                    tallies.total_tube_all += in_e + out_e;

                    if is_fold {
                        tallies.flipped_tubes += 1;
                        tallies.flipped_energy += in_e + out_e;
                    }
                }
                (local_vals, local_unc, tallies)
            })
            .collect();

        let mut total = ChunkTallies::default();
        for (local_vals, local_unc, ct) in results {
            total.tube_energy += ct.tube_energy;
            total.outside_energy += ct.outside_energy;
            total.total_tube_all += ct.total_tube_all;
            total.flipped_tubes += ct.flipped_tubes;
            total.flipped_energy += ct.flipped_energy;
            for (dst, &src) in values.iter_mut().zip(&local_vals) {
                *dst += src;
            }
            if let (Some(dst_u), Some(src_u)) = (uncertainty.as_deref_mut(), local_unc.as_ref()) {
                for (dst, &src) in dst_u.iter_mut().zip(src_u) {
                    *dst += src;
                }
            }
        }
        return total;
    }

    if use_parallel {
        // Very large grid (> CHUNK_BUFFER_MAX_CELLS): parallelize energy
        // integration in fixed chunks, and rasterize in fixed row bands so
        // memory stays O(grid.len()).
        let chunk_len = n_tubes.div_ceil(FIXED_RASTER_CHUNKS);
        let chunk_tallies: Vec<ChunkTallies> = live_tubes
            .par_chunks(chunk_len)
            .map(|chunk| {
                let mut tallies = ChunkTallies::default();
                for t in chunk {
                    let [a, b, c] = t.tri;
                    let (in_e, out_e) = integrate_triangle_on_grid(
                        grid,
                        det_points[a as usize],
                        corner_f[a as usize],
                        det_points[b as usize],
                        corner_f[b as usize],
                        det_points[c as usize],
                        corner_f[c as usize],
                    );
                    tallies.tube_energy += in_e;
                    tallies.outside_energy += out_e;
                    tallies.total_tube_all += in_e + out_e;
                    if t.rel_positive != majority_pos {
                        tallies.flipped_tubes += 1;
                        tallies.flipped_energy += in_e + out_e;
                    }
                }
                tallies
            })
            .collect();

        let mut total = ChunkTallies::default();
        for ct in chunk_tallies {
            total.tube_energy += ct.tube_energy;
            total.outside_energy += ct.outside_energy;
            total.total_tube_all += ct.total_tube_all;
            total.flipped_tubes += ct.flipped_tubes;
            total.flipped_energy += ct.flipped_energy;
        }

        let band_rows = (grid.ny / TARGET_ROW_BANDS).max(1);
        let band_len = band_rows * grid.nx;
        match uncertainty {
            Some(unc_buf) => {
                values
                    .par_chunks_mut(band_len)
                    .zip(unc_buf.par_chunks_mut(band_len))
                    .enumerate()
                    .for_each(|(band_idx, (val_band, unc_band))| {
                        let y0 = band_idx * band_rows;
                        let y1 = (y0 + band_rows).min(grid.ny);
                        for t in live_tubes {
                            let [a, b, c] = t.tri;
                            let is_fold = t.rel_positive != majority_pos;
                            let corner_hs = if is_fold {
                                None
                            } else {
                                hessians.and_then(|hs| Some([hs[a as usize]?, hs[b as usize]?, hs[c as usize]?]))
                            };
                            rasterize_triangle_in_band(
                                &rg,
                                y0,
                                y1,
                                val_band,
                                Some(unc_band),
                                det_points[a as usize],
                                corner_f[a as usize],
                                det_points[b as usize],
                                corner_f[b as usize],
                                det_points[c as usize],
                                corner_f[c as usize],
                                corner_hs,
                            );
                        }
                    });
            }
            None => {
                values
                    .par_chunks_mut(band_len)
                    .enumerate()
                    .for_each(|(band_idx, val_band)| {
                        let y0 = band_idx * band_rows;
                        let y1 = (y0 + band_rows).min(grid.ny);
                        for t in live_tubes {
                            let [a, b, c] = t.tri;
                            rasterize_triangle_in_band(
                                &rg,
                                y0,
                                y1,
                                val_band,
                                None,
                                det_points[a as usize],
                                corner_f[a as usize],
                                det_points[b as usize],
                                corner_f[b as usize],
                                det_points[c as usize],
                                corner_f[c as usize],
                                None,
                            );
                        }
                    });
            }
        }
        return total;
    }

    // Small mesh: serial path.
    let mut tallies = ChunkTallies::default();
    for t in live_tubes {
        let [a, b, c] = t.tri;
        let p0 = det_points[a as usize];
        let p1 = det_points[b as usize];
        let p2 = det_points[c as usize];
        let f0 = corner_f[a as usize];
        let f1 = corner_f[b as usize];
        let f2 = corner_f[c as usize];

        let (in_e, out_e) = integrate_triangle_on_grid(grid, p0, f0, p1, f1, p2, f2);
        tallies.tube_energy += in_e;
        tallies.outside_energy += out_e;
        tallies.total_tube_all += in_e + out_e;

        let is_fold = t.rel_positive != majority_pos;
        if is_fold {
            tallies.flipped_tubes += 1;
            tallies.flipped_energy += in_e + out_e;
        }

        let corner_hs = if is_fold {
            None
        } else {
            hessians.and_then(|hs| Some([hs[a as usize]?, hs[b as usize]?, hs[c as usize]?]))
        };

        rasterize_triangle_in_band(
            &rg,
            0,
            grid.ny,
            values,
            uncertainty.as_deref_mut(),
            p0,
            f0,
            p1,
            f1,
            p2,
            f2,
            corner_hs,
        );
    }
    tallies
}

/// Fused exact grid integration and full-grid rasterization for one triangle,
/// computing `area2` and the bounding box once.
#[allow(clippy::too_many_arguments)]
fn integrate_and_rasterize_triangle(
    grid: &MapGrid,
    rg: &RasterGrid,
    values: &mut [f64],
    unc_band: Option<&mut [f64]>,
    v0: Vec2,
    f0: f64,
    mut v1: Vec2,
    mut f1: f64,
    mut v2: Vec2,
    mut f2: f64,
    mut corner_hessians: Option<[Hessian2; 3]>,
) -> (f64, f64) {
    let mut area2 = (v1.x - v0.x) * (v2.y - v0.y) - (v1.y - v0.y) * (v2.x - v0.x);
    let abs_area2 = area2.abs();
    if abs_area2 <= 2.0 * DEGENERATE_AREA_ABS_EPS {
        return (0.0, 0.0);
    }
    if area2 < 0.0 {
        std::mem::swap(&mut v1, &mut v2);
        std::mem::swap(&mut f1, &mut f2);
        if let Some(ref mut hs) = corner_hessians {
            hs.swap(1, 2);
        }
        area2 = -area2;
    }

    let min_x = v0.x.min(v1.x).min(v2.x);
    let max_x = v0.x.max(v1.x).max(v2.x);
    let min_y = v0.y.min(v1.y).min(v2.y);
    let max_y = v0.y.max(v1.y).max(v2.y);

    let total = 0.5 * area2 * (f0 + f1 + f2) / 3.0;
    let (in_e, out_e) = if min_x >= grid.x_mm.0 && max_x <= grid.x_mm.1 && min_y >= grid.y_mm.0 && max_y <= grid.y_mm.1
    {
        (total, 0.0)
    } else if max_x <= grid.x_mm.0 || min_x >= grid.x_mm.1 || max_y <= grid.y_mm.0 || min_y >= grid.y_mm.1 {
        return (0.0, total);
    } else {
        integrate_triangle_clipped(grid, v0, f0, v1, f1, v2, f2, total)
    };

    let ix_lo_f = ((min_x - rg.x0) * rg.inv_dx - 0.5).ceil();
    let ix_hi_f = ((max_x - rg.x0) * rg.inv_dx - 0.5).floor();
    let iy_lo_f = ((min_y - rg.y0) * rg.inv_dy - 0.5).ceil();
    let iy_hi_f = ((max_y - rg.y0) * rg.inv_dy - 0.5).floor();

    if ix_hi_f < 0.0 || iy_hi_f < 0.0 || ix_lo_f > rg.max_ix || iy_lo_f > rg.max_iy {
        return (in_e, out_e);
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_start = ix_lo_f.max(0.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_end = ix_hi_f.min(rg.max_ix) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_start = iy_lo_f.max(0.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_end = iy_hi_f.min(rg.max_iy) as usize;

    if ix_start > ix_end || iy_start > iy_end {
        return (in_e, out_e);
    }

    let tl0 = is_top_left(v1, v2);
    let tl1 = is_top_left(v2, v0);
    let tl2 = is_top_left(v0, v1);
    let inv_area2 = 1.0 / area2;
    let nx = rg.nx;
    let x0 = rg.x0;
    let y_origin = rg.y0;
    let dx = rg.dx;
    let dy = rg.dy;

    if let (Some(u_buf), Some([h0, h1, h2])) = (unc_band, corner_hessians) {
        let e01 = v1 - v0;
        let e12 = v2 - v1;
        let e20 = v0 - v2;
        let q01 = [h0.quad_form(e01), h1.quad_form(e01), h2.quad_form(e01)];
        let q12 = [h0.quad_form(e12), h1.quad_form(e12), h2.quad_form(e12)];
        let q20 = [h0.quad_form(e20), h1.quad_form(e20), h2.quad_form(e20)];

        for iy in iy_start..=iy_end {
            #[allow(clippy::cast_precision_loss)]
            let py = y_origin + (iy as f64 + 0.5) * dy;
            let row = iy * nx;
            for ix in ix_start..=ix_end {
                #[allow(clippy::cast_precision_loss)]
                let p = Vec2::new(x0 + (ix as f64 + 0.5) * dx, py);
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
                let idx = row + ix;
                values[idx] += w0 * f0 + w1 * f1 + w2 * f2;
                let s01 = w0 * q01[0] + w1 * q01[1] + w2 * q01[2];
                let s12 = w0 * q12[0] + w1 * q12[1] + w2 * q12[2];
                let s20 = w0 * q20[0] + w1 * q20[1] + w2 * q20[2];
                u_buf[idx] += 0.5 * (w0 * w1 * s01 + w1 * w2 * s12 + w2 * w0 * s20);
            }
        }
    } else {
        for iy in iy_start..=iy_end {
            #[allow(clippy::cast_precision_loss)]
            let py = y_origin + (iy as f64 + 0.5) * dy;
            let row = iy * nx;
            for ix in ix_start..=ix_end {
                #[allow(clippy::cast_precision_loss)]
                let p = Vec2::new(x0 + (ix as f64 + 0.5) * dx, py);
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
                values[row + ix] += w0 * f0 + w1 * f1 + w2 * f2;
            }
        }
    }
    (in_e, out_e)
}

/// Rasterizes a linear triangle additively onto `values` (and optional
/// `uncertainty`) at cell centres using the exact top-left fill rule.
#[allow(clippy::too_many_arguments)]
fn rasterize_triangle_direct(
    grid: &MapGrid,
    values: &mut [f64],
    uncertainty: Option<&mut [f64]>,
    v0: Vec2,
    f0: f64,
    v1: Vec2,
    f1: f64,
    v2: Vec2,
    f2: f64,
    corner_hessians: Option<[Hessian2; 3]>,
) {
    let rg = RasterGrid::from_map_grid(grid);
    rasterize_triangle_in_band(
        &rg,
        0,
        grid.ny,
        values,
        uncertainty,
        v0,
        f0,
        v1,
        f1,
        v2,
        f2,
        corner_hessians,
    );
}

/// Rasterizes a triangle clipped to row band `[y0, y1)` into `val_band` (and
/// optional `unc_band`).
#[allow(clippy::too_many_arguments)]
fn rasterize_triangle_in_band(
    rg: &RasterGrid,
    y0: usize,
    y1: usize,
    val_band: &mut [f64],
    unc_band: Option<&mut [f64]>,
    v0: Vec2,
    f0: f64,
    mut v1: Vec2,
    mut f1: f64,
    mut v2: Vec2,
    mut f2: f64,
    mut corner_hessians: Option<[Hessian2; 3]>,
) {
    let mut area2 = (v1.x - v0.x) * (v2.y - v0.y) - (v1.y - v0.y) * (v2.x - v0.x);
    if area2.abs() <= 2.0 * DEGENERATE_AREA_ABS_EPS {
        return;
    }
    // Orient CCW so all three interior edge functions are non-negative.
    if area2 < 0.0 {
        std::mem::swap(&mut v1, &mut v2);
        std::mem::swap(&mut f1, &mut f2);
        if let Some(ref mut hs) = corner_hessians {
            hs.swap(1, 2);
        }
        area2 = -area2;
    }

    let min_x = v0.x.min(v1.x).min(v2.x);
    let max_x = v0.x.max(v1.x).max(v2.x);
    let min_y = v0.y.min(v1.y).min(v2.y);
    let max_y = v0.y.max(v1.y).max(v2.y);

    let ix_lo_f = ((min_x - rg.x0) * rg.inv_dx - 0.5).ceil();
    let ix_hi_f = ((max_x - rg.x0) * rg.inv_dx - 0.5).floor();
    let iy_lo_f = ((min_y - rg.y0) * rg.inv_dy - 0.5).ceil();
    let iy_hi_f = ((max_y - rg.y0) * rg.inv_dy - 0.5).floor();

    if ix_hi_f < 0.0 || iy_hi_f < 0.0 || ix_lo_f > rg.max_ix || iy_lo_f > rg.max_iy {
        return;
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_start = ix_lo_f.max(0.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ix_end = ix_hi_f.min(rg.max_ix) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_start = (iy_lo_f.max(0.0) as usize).max(y0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let iy_end = (iy_hi_f.min(rg.max_iy) as usize).min(y1 - 1);

    if ix_start > ix_end || iy_start > iy_end {
        return;
    }

    let tl0 = is_top_left(v1, v2);
    let tl1 = is_top_left(v2, v0);
    let tl2 = is_top_left(v0, v1);
    let inv_area2 = 1.0 / area2;
    let nx = rg.nx;
    let x0 = rg.x0;
    let y_origin = rg.y0;
    let dx = rg.dx;
    let dy = rg.dy;

    if let (Some(u_buf), Some([h0, h1, h2])) = (unc_band, corner_hessians) {
        let e01 = v1 - v0;
        let e12 = v2 - v1;
        let e20 = v0 - v2;
        let q01 = [h0.quad_form(e01), h1.quad_form(e01), h2.quad_form(e01)];
        let q12 = [h0.quad_form(e12), h1.quad_form(e12), h2.quad_form(e12)];
        let q20 = [h0.quad_form(e20), h1.quad_form(e20), h2.quad_form(e20)];

        for iy in iy_start..=iy_end {
            #[allow(clippy::cast_precision_loss)]
            let py = y_origin + (iy as f64 + 0.5) * dy;
            let local_row = (iy - y0) * nx;
            for ix in ix_start..=ix_end {
                #[allow(clippy::cast_precision_loss)]
                let p = Vec2::new(x0 + (ix as f64 + 0.5) * dx, py);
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
                let idx = local_row + ix;
                val_band[idx] += w0 * f0 + w1 * f1 + w2 * f2;
                let s01 = w0 * q01[0] + w1 * q01[1] + w2 * q01[2];
                let s12 = w0 * q12[0] + w1 * q12[1] + w2 * q12[2];
                let s20 = w0 * q20[0] + w1 * q20[1] + w2 * q20[2];
                u_buf[idx] += 0.5 * (w0 * w1 * s01 + w1 * w2 * s12 + w2 * w0 * s20);
            }
        }
    } else {
        for iy in iy_start..=iy_end {
            #[allow(clippy::cast_precision_loss)]
            let py = y_origin + (iy as f64 + 0.5) * dy;
            let local_row = (iy - y0) * nx;
            for ix in ix_start..=ix_end {
                #[allow(clippy::cast_precision_loss)]
                let p = Vec2::new(x0 + (ix as f64 + 0.5) * dx, py);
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
                val_band[local_row + ix] += w0 * f0 + w1 * f1 + w2 * f2;
            }
        }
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
    integrate_triangle_clipped(grid, p0, f0, p1, f1, p2, f2, total)
}

/// Clips a triangle against the 4 grid half-planes on the stack and returns
/// `(in_grid_energy, outside_energy)`.
#[allow(clippy::too_many_arguments)]
fn integrate_triangle_clipped(
    grid: &MapGrid,
    p0: Vec2,
    f0: f64,
    p1: Vec2,
    f1: f64,
    p2: Vec2,
    f2: f64,
    total: f64,
) -> (f64, f64) {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_quadratic_sign_convention_and_zero_residual() {
        // f(x, y) = 20 + 0.5 x - 0.3 y - 1.2 x² + 0.4 x y - 0.8 y²
        // (strictly positive on [-3, 3]², concave down so H ≺ 0).
        let quad = |p: Vec2| 20.0 + 0.5 * p.x - 0.3 * p.y - 1.2 * p.x * p.x + 0.4 * p.x * p.y - 0.8 * p.y * p.y;

        let nx = 7;
        let ny = 7;
        let mut pts = Vec::with_capacity(nx * ny);
        for j in 0..ny {
            let y = -3.0 + 6.0 * j as f64 / (ny - 1) as f64;
            for i in 0..nx {
                let x = -3.0 + 6.0 * i as f64 / (nx - 1) as f64;
                pts.push(Vec2::new(x, y));
            }
        }
        let mesh = TubeMesh::rectangular(nx, ny);
        let a_src = mesh.source_areas(&pts);
        let samples: Vec<RaySample> = pts
            .iter()
            .zip(a_src)
            .map(|(&p, area)| RaySample {
                source: p,
                hit: Some(p),
                energy: quad(p) * area,
                sheet: 0,
            })
            .collect();

        let grid = MapGrid::new((-2.5, 2.5), (-2.5, 2.5), 25, 25).ok();
        let Some(grid) = grid else {
            panic!("valid grid");
        };
        let map = RayTubes::new()
            .with_uncertainty(true)
            .estimate(&grid, &samples, Some(&mesh))
            .ok();
        let Some(map) = map else {
            panic!("estimate failed");
        };
        let Some(unc) = map.uncertainty.as_ref() else {
            panic!("uncertainty must be Some");
        };
        let Some(corrected) = map.corrected_values() else {
            panic!("corrected_values must be Some");
        };

        let mut max_raw_err = 0.0_f64;
        let mut max_corr_err = 0.0_f64;
        for iy in 0..grid.ny {
            for ix in 0..grid.nx {
                let c = grid.cell_center(ix, iy);
                let idx = iy * grid.nx + ix;
                let true_v = quad(c);
                let raw_v = map.values[idx];
                let corr_v = corrected[idx];
                // Concave-down quadratic: linear interpolant <= true value,
                // so signed error estimate `unc[idx] = L - f <= 0`.
                assert!(
                    unc[idx] <= 1e-12,
                    "concave-down quadratic must have non-positive L-f error at ({ix},{iy}), got {}",
                    unc[idx]
                );
                max_raw_err = max_raw_err.max((raw_v - true_v).abs());
                max_corr_err = max_corr_err.max((corr_v - true_v).abs());
            }
        }
        assert!(max_raw_err > 0.1, "linear map should have non-trivial curvature error");
        assert!(
            max_corr_err < 1e-11,
            "values - uncertainty must reproduce exact quadratic, got max_err={max_corr_err:.3e}"
        );
        let Some(peak_u) = map.peak_uncertainty else {
            panic!("peak_uncertainty must be Some");
        };
        assert!(peak_u <= 1e-12, "peak_uncertainty must be <= 0 at concave-down peak");
    }

    #[test]
    fn rank_deficient_mesh_vertices_are_unfit_and_yield_zero_uncertainty() {
        // Single triangle (only 3 vertices total -> each vertex has 2 neighbours < 5).
        let pts = vec![Vec2::new(0.0, 0.0), Vec2::new(2.0, 0.0), Vec2::new(0.0, 2.0)];
        let mesh = TubeMesh::from_triangles(3, vec![[0, 1, 2]]).ok();
        let Some(mesh) = mesh else {
            panic!("valid mesh");
        };
        let a_src = mesh.source_areas(&pts);
        let samples: Vec<RaySample> = pts
            .iter()
            .zip(a_src)
            .map(|(&p, area)| RaySample {
                source: p,
                hit: Some(p),
                energy: (1.0 + p.x * p.x) * area,
                sheet: 0,
            })
            .collect();
        let grid = MapGrid::new((-0.5, 2.5), (-0.5, 2.5), 10, 10).ok();
        let Some(grid) = grid else {
            panic!("valid grid");
        };
        let map = RayTubes::new()
            .with_uncertainty(true)
            .estimate(&grid, &samples, Some(&mesh))
            .ok();
        let Some(map) = map else {
            panic!("estimate failed");
        };
        let Some(unc) = map.uncertainty.as_ref() else {
            panic!("uncertainty must be Some");
        };
        assert!(
            unc.iter().all(|&u| u == 0.0),
            "unfit vertices must produce 0.0 uncertainty without guessing"
        );
    }
}
