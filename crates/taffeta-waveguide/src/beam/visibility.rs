//! Planar beam propagation and exact front-surface visibility splitting.
//!
//! A beam leaving a starting plane `Π_start` along unit direction `d` is
//! projected into a cross-section plane `(U, V)` normal to `d`. On that
//! cross-section, the travel distance `t_s(u, v)` from `Π_start` to any planar
//! surface `s` is affine:
//!
//! ```text
//! t_s(u, v) = a_s · u + b_s · v + c_s
//! ```
//!
//! Therefore:
//! - the forward half-space `{t_s >= 0}` is a half-plane;
//! - the region where surface `o` is nearer than surface `s`, `{t_o < t_s}`,
//!   is also a half-plane.
//!
//! The exact first-hit region of surface `s` is
//! `cand_s \ ⋃_{o ≠ s} (cand_o ∩ {t_o < t_s})`, where
//! `cand_s = P_uv ∩ proj(aperture_s) ∩ {t_s >= 0}` and `P_uv` is the beam's
//! projected cross-section. Ties between coplanar surfaces (`t_o == t_s`) break
//! to the lower surface id, matching [`Scene::nearest`](crate::Scene::nearest).
//!
//! For a parallel-face grating slab (`Plate`) with no internal tilted facets,
//! [`SlabFastPath`] replaces the general 3-D visibility loop with a direct 2-D
//! translate-and-clip in plate `(x, y)` coordinates, giving identical results
//! to machine precision.

use taffeta_core::interaction::InteractionKind;
use taffeta_core::{Surface, Vec3};

use crate::beam::aperture::aperture_to_poly;
use crate::beam::poly::{MIN_AREA, Poly2, bbox_overlaps, difference_shapes, intersect_shapes};
use crate::scene::{Scene, SurfaceRole};

/// Precomputed planar geometry for one surface in a [`Scene`].
#[derive(Debug, Clone)]
pub(crate) struct PlanarSurface {
    /// World origin of the plane (`surface.frame.origin()`).
    pub(crate) origin: Vec3,
    /// Unit normal of the plane in world space (`surface.frame.axis()`, local `+z`).
    pub(crate) normal: Vec3,
    /// Local-frame aperture polygon and `is_obscuration`, if any.
    pub(crate) local_aperture: Option<(Poly2, bool)>,
    /// Optional aperture polygon in world 3-D coordinates, plus `is_obscuration`.
    pub(crate) world_aperture: Option<(Vec<Vec3>, Vec<Vec<Vec3>>, bool)>,
    /// Precomputed local-frame region polygons for `Regional` interactions,
    /// in resolution order, each `(poly, is_obscuration)`.
    pub(crate) regions: Vec<(Poly2, bool)>,
}

impl PlanarSurface {
    /// Builds precomputed planar data for `surface`.
    pub(crate) fn of(surface: &Surface) -> Self {
        let origin = surface.frame.origin();
        let normal = surface.frame.axis();
        let local_aperture = surface
            .aperture
            .as_ref()
            .and_then(|ap| Some((aperture_to_poly(ap)?, ap.is_obscuration)));
        let world_aperture = local_aperture.as_ref().map(|(poly, is_obsc)| {
            let outer = poly
                .outer
                .iter()
                .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                .collect();
            let holes = poly
                .holes
                .iter()
                .map(|h| {
                    h.iter()
                        .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                        .collect()
                })
                .collect();
            (outer, holes, *is_obsc)
        });
        let regions = surface
            .interaction
            .regions()
            .iter()
            .filter_map(|(ap, _)| Some((aperture_to_poly(ap)?, ap.is_obscuration)))
            .collect();
        Self {
            origin,
            normal,
            local_aperture,
            world_aperture,
            regions,
        }
    }

    /// Projects this surface's aperture into the cross-section plane `(u_axis, v_axis)`
    /// relative to `p_start`. Returns `None` if unbounded, or `Some((poly, is_obscuration))`.
    fn project_aperture(&self, p_start: Vec3, u_axis: Vec3, v_axis: Vec3) -> Option<(Poly2, bool)> {
        let (world_outer, world_holes, is_obsc) = self.world_aperture.as_ref()?;
        let outer: Vec<[f64; 2]> = world_outer
            .iter()
            .map(|p| {
                let r = *p - p_start;
                [r.dot(&u_axis), r.dot(&v_axis)]
            })
            .collect();
        let holes: Vec<Vec<[f64; 2]>> = world_holes
            .iter()
            .map(|h| {
                h.iter()
                    .map(|p| {
                        let r = *p - p_start;
                        [r.dot(&u_axis), r.dot(&v_axis)]
                    })
                    .collect()
            })
            .collect();
        let poly = Poly2::with_holes(outer, holes)?;
        Some((poly, *is_obsc))
    }
}

/// Fast-path geometry for a parallel-face grating slab (`Plate`) with no
/// internal tilted facets.
#[derive(Debug, Clone)]
pub(crate) struct SlabFastPath {
    /// Bottom face surface id (`z = z_bottom`).
    bottom_id: usize,
    /// Top face surface id (`z = z_top > z_bottom`).
    top_id: usize,
    /// z-coordinate of bottom face, mm.
    z_bottom: f64,
    /// z-coordinate of top face, mm.
    z_top: f64,
    /// Shared rectangular outline of both slab faces `[x0, x1, y0, y1]`.
    outline_bbox: [f64; 4],
    /// Shared rectangular outline polygon.
    outline_poly: Poly2,
    /// Whether the slab has 4 absorbing edge walls (`true`) or open rim (`false`).
    absorbing_rim: bool,
    /// Optional parallel detector above `z_top`: `(id, z_det)`.
    top_detector: Option<(usize, f64)>,
    /// Optional parallel detector below `z_bottom`: `(id, z_det)`.
    bottom_detector: Option<(usize, f64)>,
}

impl SlabFastPath {
    /// Detects whether `scene` is a parallel-face slab eligible for the 2-D
    /// translate-and-clip fast path.
    pub(crate) fn detect(scene: &Scene, planes: &[PlanarSurface]) -> Option<Self> {
        let mut optical_ids = Vec::new();
        let mut edge_ids = Vec::new();
        let mut detector_ids = Vec::new();
        for (id, ss) in scene.surfaces().iter().enumerate() {
            match ss.role {
                SurfaceRole::Optical => optical_ids.push(id),
                SurfaceRole::Edge => edge_ids.push(id),
                SurfaceRole::Detector => detector_ids.push(id),
            }
        }
        if optical_ids.len() != 2 {
            return None;
        }
        let is_z_aligned_plane = |id: usize| -> Option<f64> {
            let s = &scene.surfaces()[id].surface;
            let orig = s.frame.origin();
            let ax = s.frame.axis();
            let ex = s.frame.to_global_direction(Vec3::x());
            let ey = s.frame.to_global_direction(Vec3::y());
            if orig.x.abs() < 1e-12
                && orig.y.abs() < 1e-12
                && (ax - Vec3::z()).norm() < 1e-12
                && (ex - Vec3::x()).norm() < 1e-12
                && (ey - Vec3::y()).norm() < 1e-12
            {
                Some(orig.z)
            } else {
                None
            }
        };

        let z0 = is_z_aligned_plane(optical_ids[0])?;
        let z1 = is_z_aligned_plane(optical_ids[1])?;
        if (z1 - z0).abs() <= 1e-12 {
            return None;
        }
        let (bottom_id, z_bottom, top_id, z_top) = if z0 < z1 {
            (optical_ids[0], z0, optical_ids[1], z1)
        } else {
            (optical_ids[1], z1, optical_ids[0], z0)
        };

        // Both faces must share the same clear rectangular outline.
        let (ap_b, obsc_b) = planes[bottom_id].local_aperture.as_ref()?;
        let (ap_t, obsc_t) = planes[top_id].local_aperture.as_ref()?;
        if *obsc_b
            || *obsc_t
            || !ap_b.is_convex()
            || !ap_t.is_convex()
            || ap_b.outer.len() != 4
            || ap_t.outer.len() != 4
        {
            return None;
        }
        let bb = ap_b.bbox();
        let bt = ap_t.bbox();
        if (bb[0] - bt[0]).abs() > 1e-12
            || (bb[1] - bt[1]).abs() > 1e-12
            || (bb[2] - bt[2]).abs() > 1e-12
            || (bb[3] - bt[3]).abs() > 1e-12
        {
            return None;
        }
        let outline_poly = Poly2::rect(bb[0], bb[1], bb[2], bb[3])?;

        // Edge walls must either be completely absent (open rim) or 4 absorbing
        // walls enclosing the outline.
        let absorbing_rim = if edge_ids.is_empty() {
            false
        } else if edge_ids.len() == 4 {
            for &eid in &edge_ids {
                if scene.surfaces()[eid].surface.interaction.kind() != InteractionKind::Absorb {
                    return None;
                }
            }
            true
        } else {
            return None;
        };

        // Detectors must be z-aligned planes strictly outside [z_bottom, z_top],
        // at most one on each side.
        let mut top_detector = None;
        let mut bottom_detector = None;
        for &did in &detector_ids {
            let zd = is_z_aligned_plane(did)?;
            if zd > z_top + 1e-12 {
                if top_detector.is_some() {
                    return None;
                }
                top_detector = Some((did, zd));
            } else if zd < z_bottom - 1e-12 {
                if bottom_detector.is_some() {
                    return None;
                }
                bottom_detector = Some((did, zd));
            } else {
                return None;
            }
        }

        Some(Self {
            bottom_id,
            top_id,
            z_bottom,
            z_top,
            outline_bbox: bb,
            outline_poly,
            absorbing_rim,
            top_detector,
            bottom_detector,
        })
    }

    /// Attempts a 2-D translate-and-clip hop directly from a local-frame
    /// [`Poly2`] on one of the two slab faces (avoiding 3-D world round-trips
    /// for merged arrangements).
    pub(crate) fn try_propagate_local(
        &self,
        planes: &[PlanarSurface],
        beam_xy: &Poly2,
        direction: Vec3,
        from_id: usize,
    ) -> Option<Propagation> {
        if from_id != self.bottom_id && from_id != self.top_id {
            return None;
        }
        if direction.z.abs() < 1e-14 {
            return None;
        }
        let beam_area = beam_xy.area();
        if beam_area <= MIN_AREA {
            return None;
        }
        self.propagate_xy(planes, beam_xy, beam_area, direction, from_id)
    }

    /// Attempts a 2-D translate-and-clip hop for a beam leaving one of the two
    /// slab faces. Returns `None` if the hop should fall back to the general
    /// 3-D visibility engine.
    pub(crate) fn try_propagate(
        &self,
        planes: &[PlanarSurface],
        outer: &[Vec3],
        holes: &[Vec<Vec3>],
        direction: Vec3,
        from: Option<usize>,
    ) -> Option<Propagation> {
        let from_id = from?;
        if from_id != self.bottom_id && from_id != self.top_id {
            return None;
        }
        if direction.z.abs() < 1e-14 || outer.len() < 3 {
            return None;
        }

        // Extract beam polygon in plate (x, y) coordinates.
        let xy_outer: Vec<[f64; 2]> = outer.iter().map(|p| [p.x, p.y]).collect();
        let xy_holes: Vec<Vec<[f64; 2]>> = holes.iter().map(|h| h.iter().map(|p| [p.x, p.y]).collect()).collect();
        let beam_xy = Poly2::with_holes(xy_outer, xy_holes)?;
        let beam_area = beam_xy.area();
        if beam_area <= MIN_AREA {
            return None;
        }
        self.propagate_xy(planes, &beam_xy, beam_area, direction, from_id)
    }

    fn propagate_xy(
        &self,
        planes: &[PlanarSurface],
        beam_xy: &Poly2,
        beam_area: f64,
        direction: Vec3,
        from_id: usize,
    ) -> Option<Propagation> {
        let going_up = direction.z > 0.0;
        let from_bottom = from_id == self.bottom_id;

        // Case 1: Internal guided hop between bottom and top faces.
        if (from_bottom && going_up) || (!from_bottom && !going_up) {
            let (target_id, dz) = if from_bottom {
                (self.top_id, self.z_top - self.z_bottom)
            } else {
                (self.bottom_id, self.z_bottom - self.z_top)
            };
            let dt = dz / direction.z;
            let shifted = translate_poly(beam_xy, direction.x * dt, direction.y * dt);
            let shifted_bbox = shifted.bbox();

            let inside = if shifted_bbox[0] >= self.outline_bbox[0]
                && shifted_bbox[1] <= self.outline_bbox[1]
                && shifted_bbox[2] >= self.outline_bbox[2]
                && shifted_bbox[3] <= self.outline_bbox[3]
            {
                vec![shifted]
            } else {
                // If open rim and a detector exists on the far side, the part
                // exiting past the slab edge might still hit the detector: fall
                // back to general 3-D visibility when that is possible.
                if !self.absorbing_rim {
                    let det = if going_up {
                        self.top_detector
                    } else {
                        self.bottom_detector
                    };
                    if let Some((did, zd)) = det {
                        let dt_det = (zd - if from_bottom { self.z_bottom } else { self.z_top }) / direction.z;
                        let det_shifted = translate_poly(beam_xy, direction.x * dt_det, direction.y * dt_det);
                        let overlaps_det = match &planes[did].local_aperture {
                            Some((ap, false)) => bbox_overlaps(det_shifted.bbox(), ap.bbox()),
                            _ => true,
                        };
                        if overlaps_det {
                            return None;
                        }
                    }
                }
                intersect_shapes(&[shifted], std::slice::from_ref(&self.outline_poly))
            };

            let mut pieces = Vec::new();
            let mut hit_area = 0.0;
            for poly in inside {
                for (region_index, sub) in split_by_regions(poly, &planes[target_id].regions) {
                    let a = sub.area();
                    if a <= MIN_AREA {
                        continue;
                    }
                    hit_area += a;
                    pieces.push(HitPiece {
                        surface_id: target_id,
                        region_index,
                        local_poly: sub,
                        area_fraction: a / beam_area,
                    });
                }
            }
            let outside_fraction = if hit_area >= beam_area {
                let scale = beam_area / hit_area;
                for p in &mut pieces {
                    p.area_fraction *= scale;
                }
                0.0
            } else {
                (beam_area - hit_area) / beam_area
            };
            let (edge_fraction, escaped_fraction) = if self.absorbing_rim {
                (outside_fraction, 0.0)
            } else {
                (0.0, outside_fraction)
            };
            return Some(Propagation {
                pieces,
                escaped_fraction,
                edge_fraction,
            });
        }

        // Case 2: Beam leaving the slab into ambient air toward an optional
        // parallel detector.
        let (det_opt, z_from) = if going_up {
            (self.top_detector, self.z_top)
        } else {
            (self.bottom_detector, self.z_bottom)
        };
        let Some((did, zd)) = det_opt else {
            return Some(Propagation {
                pieces: Vec::new(),
                escaped_fraction: 1.0,
                edge_fraction: 0.0,
            });
        };
        let dt = (zd - z_from) / direction.z;
        let shifted = translate_poly(beam_xy, direction.x * dt, direction.y * dt);
        let hit_polys = match &planes[did].local_aperture {
            None => vec![shifted],
            Some((ap, false)) => {
                if bbox_overlaps(shifted.bbox(), ap.bbox()) {
                    intersect_shapes(&[shifted], std::slice::from_ref(ap))
                } else {
                    Vec::new()
                }
            }
            Some((ap, true)) => {
                if bbox_overlaps(shifted.bbox(), ap.bbox()) {
                    difference_shapes(&[shifted], std::slice::from_ref(ap))
                } else {
                    vec![shifted]
                }
            }
        };
        let mut pieces = Vec::new();
        let mut hit_area = 0.0;
        for poly in hit_polys {
            let a = poly.area();
            if a <= MIN_AREA {
                continue;
            }
            hit_area += a;
            pieces.push(HitPiece {
                surface_id: did,
                region_index: None,
                local_poly: poly,
                area_fraction: a / beam_area,
            });
        }
        let escaped_fraction = if hit_area >= beam_area {
            let scale = beam_area / hit_area;
            for p in &mut pieces {
                p.area_fraction *= scale;
            }
            0.0
        } else {
            (beam_area - hit_area) / beam_area
        };
        Some(Propagation {
            pieces,
            escaped_fraction,
            edge_fraction: 0.0,
        })
    }
}

/// Translates every vertex of `poly` by `(dx, dy)`.
fn translate_poly(poly: &Poly2, dx: f64, dy: f64) -> Poly2 {
    Poly2 {
        outer: poly.outer.iter().map(|&[x, y]| [x + dx, y + dy]).collect(),
        holes: poly
            .holes
            .iter()
            .map(|h| h.iter().map(|&[x, y]| [x + dx, y + dy]).collect())
            .collect(),
    }
}

/// Affine distance function `t(u, v) = a * u + b * v + c` along `direction`.
#[derive(Debug, Clone, Copy)]
struct AffineT {
    a: f64,
    b: f64,
    c: f64,
}

impl AffineT {
    #[inline]
    fn eval(self, u: f64, v: f64) -> f64 {
        self.a * u + self.b * v + self.c
    }

    /// Minimum and maximum of `self` over an axis-aligned box `[x0, x1, y0, y1]`.
    #[inline]
    fn range_over_box(self, bbox: [f64; 4]) -> (f64, f64) {
        let corners = [
            self.eval(bbox[0], bbox[2]),
            self.eval(bbox[1], bbox[2]),
            self.eval(bbox[1], bbox[3]),
            self.eval(bbox[0], bbox[3]),
        ];
        let min = corners.iter().copied().fold(f64::INFINITY, f64::min);
        let max = corners.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (min, max)
    }
}

/// One first-hit piece on a surface, in the surface's local `(x, y)` plane.
#[derive(Debug, Clone)]
pub(crate) struct HitPiece {
    /// Surface id in the scene.
    pub(crate) surface_id: usize,
    /// Index into `Regional::regions()`, or `None` for the default interaction.
    pub(crate) region_index: Option<usize>,
    /// Polygon in the surface's local `(x, y)` coordinates.
    pub(crate) local_poly: Poly2,
    /// Fraction of the parent beam's cross-section area carried by this piece.
    pub(crate) area_fraction: f64,
}

/// Output of propagating one beam through the scene.
#[derive(Debug, Clone)]
pub(crate) struct Propagation {
    /// First-hit pieces, already split by `Regional` footprints on each hit surface.
    pub(crate) pieces: Vec<HitPiece>,
    /// Fraction of the parent beam's cross-section area that hit nothing (`escaped`).
    pub(crate) escaped_fraction: f64,
    /// Fraction directly absorbed by an enclosing absorbing rim (slab fast path).
    pub(crate) edge_fraction: f64,
}

/// Builds an orthonormal basis `(u, v)` in the plane perpendicular to unit `d`.
#[must_use]
pub(crate) fn cross_section_basis(d: &Vec3) -> (Vec3, Vec3) {
    let helper = if d.x.abs() < 0.9 { Vec3::x() } else { Vec3::y() };
    let u = d.cross(&helper).normalize();
    let v = d.cross(&u).normalize();
    (u, v)
}

/// Computes a plane `(origin, unit_normal)` containing the world polygon `outer`.
///
/// Falls back to `d` as the plane normal if the polygon is degenerate.
pub(crate) fn polygon_plane(outer: &[Vec3], d: &Vec3) -> (Vec3, Vec3) {
    let origin = outer[0];
    let mut n = Vec3::zeros();
    let len = outer.len();
    for i in 0..len {
        let a = outer[i] - origin;
        let b = outer[(i + 1) % len] - origin;
        n += a.cross(&b);
    }
    let norm = n.norm();
    if norm > 1e-24 { (origin, n / norm) } else { (origin, *d) }
}

/// Propagates a beam from its world polygon `(outer, holes)` along unit
/// `direction`, leaving surface `from`, and returns all first-hit region
/// pieces plus the escaped area fraction.
pub(crate) fn propagate_beam(
    scene: &Scene,
    planes: &[PlanarSurface],
    outer: &[Vec3],
    holes: &[Vec<Vec3>],
    direction: Vec3,
    from: Option<usize>,
) -> Propagation {
    if outer.len() < 3 {
        return Propagation {
            pieces: Vec::new(),
            escaped_fraction: 1.0,
            edge_fraction: 0.0,
        };
    }
    let (p_start, n_start) = match from.and_then(|id| planes.get(id)) {
        Some(pl) => (outer[0], pl.normal),
        None => polygon_plane(outer, &direction),
    };
    let d_dot_n_start = direction.dot(&n_start);
    if d_dot_n_start.abs() < 1e-12 {
        return Propagation {
            pieces: Vec::new(),
            escaped_fraction: 1.0,
            edge_fraction: 0.0,
        };
    }

    let (u_axis, v_axis) = cross_section_basis(&direction);
    let proj_outer: Vec<[f64; 2]> = outer
        .iter()
        .map(|p| {
            let r = *p - p_start;
            [r.dot(&u_axis), r.dot(&v_axis)]
        })
        .collect();
    let proj_holes: Vec<Vec<[f64; 2]>> = holes
        .iter()
        .map(|h| {
            h.iter()
                .map(|p| {
                    let r = *p - p_start;
                    [r.dot(&u_axis), r.dot(&v_axis)]
                })
                .collect()
        })
        .collect();

    let Some(beam_uv) = Poly2::with_holes(proj_outer, proj_holes) else {
        return Propagation {
            pieces: Vec::new(),
            escaped_fraction: 1.0,
            edge_fraction: 0.0,
        };
    };
    let beam_area_uv = beam_uv.area();
    if beam_area_uv <= MIN_AREA {
        return Propagation {
            pieces: Vec::new(),
            escaped_fraction: 1.0,
            edge_fraction: 0.0,
        };
    }
    let beam_bbox = beam_uv.bbox();
    let u_dot_n_start = u_axis.dot(&n_start);
    let v_dot_n_start = v_axis.dot(&n_start);
    let a_start = u_dot_n_start / d_dot_n_start;
    let b_start = v_dot_n_start / d_dot_n_start;

    struct Candidate {
        id: usize,
        polys: Vec<Poly2>,
        bbox: [f64; 4],
        affine_t: AffineT,
        lambda_a: f64,
        lambda_b: f64,
        lambda_c: f64,
        d_dot_n: f64,
        t_min: f64,
    }

    let mut candidates: Vec<Candidate> = Vec::new();
    for (id, pl) in planes.iter().enumerate() {
        if from == Some(id) {
            continue;
        }
        let denom = direction.dot(&pl.normal);
        if denom.abs() < 1e-14 {
            continue;
        }
        let u_dot_ns = u_axis.dot(&pl.normal);
        let v_dot_ns = v_axis.dot(&pl.normal);
        let lambda_a = -u_dot_ns / denom;
        let lambda_b = -v_dot_ns / denom;
        let lambda_c = (pl.origin - p_start).dot(&pl.normal) / denom;
        let affine_t = AffineT {
            a: lambda_a + a_start,
            b: lambda_b + b_start,
            c: lambda_c,
        };

        let (t_lo, t_hi) = affine_t.range_over_box(beam_bbox);
        if t_hi <= 0.0 {
            continue;
        }

        let forward_polys = if t_lo >= 0.0 {
            vec![beam_uv.clone()]
        } else {
            beam_uv.clip_half_plane(affine_t.a, affine_t.b, affine_t.c)
        };
        if forward_polys.is_empty() {
            continue;
        }

        let cand_polys = match pl.project_aperture(p_start, u_axis, v_axis) {
            None => {
                if pl.world_aperture.is_some() {
                    Vec::new()
                } else {
                    forward_polys
                }
            }
            Some((ap_uv, is_obsc)) => {
                let ap_bbox = ap_uv.bbox();
                if !is_obsc {
                    if !bbox_overlaps(beam_bbox, ap_bbox) {
                        Vec::new()
                    } else {
                        intersect_shapes(&forward_polys, &[ap_uv])
                    }
                } else if !bbox_overlaps(beam_bbox, ap_bbox) {
                    forward_polys
                } else {
                    difference_shapes(&forward_polys, &[ap_uv])
                }
            }
        };
        if cand_polys.is_empty() {
            continue;
        }

        let bbox = shapes_bbox(&cand_polys);
        let (t_min, _) = affine_t.range_over_box(bbox);
        candidates.push(Candidate {
            id,
            polys: cand_polys,
            bbox,
            affine_t,
            lambda_a,
            lambda_b,
            lambda_c,
            d_dot_n: denom,
            t_min,
        });
    }

    if candidates.is_empty() {
        return Propagation {
            pieces: Vec::new(),
            escaped_fraction: 1.0,
            edge_fraction: 0.0,
        };
    }

    candidates.sort_by(|a, b| a.t_min.total_cmp(&b.t_min).then_with(|| a.id.cmp(&b.id)));

    let mut pieces: Vec<HitPiece> = Vec::new();
    let mut hit_area_uv = 0.0;

    for i in 0..candidates.len() {
        let mut vis = candidates[i].polys.clone();
        let mut vis_bbox = candidates[i].bbox;
        let t_s = candidates[i].affine_t;
        let id_s = candidates[i].id;

        for (j, other) in candidates.iter().enumerate() {
            if i == j || !bbox_overlaps(vis_bbox, other.bbox) {
                continue;
            }
            let overlap = [
                vis_bbox[0].max(other.bbox[0]),
                vis_bbox[1].min(other.bbox[1]),
                vis_bbox[2].max(other.bbox[2]),
                vis_bbox[3].min(other.bbox[3]),
            ];
            let diff = AffineT {
                a: t_s.a - other.affine_t.a,
                b: t_s.b - other.affine_t.b,
                c: t_s.c - other.affine_t.c,
            };
            let (d_min, d_max) = diff.range_over_box(overlap);
            let tol = 1e-12 * (t_s.c.abs().max(other.affine_t.c.abs()).max(1.0));
            if d_max < -tol || (d_max <= tol && d_min >= -tol && id_s < other.id) {
                continue;
            }
            if d_min > tol || (d_max <= tol && d_min >= -tol && other.id < id_s) {
                vis = difference_shapes(&vis, &other.polys);
            } else {
                let mut occluder = Vec::new();
                for p in &other.polys {
                    occluder.extend(p.clip_half_plane(diff.a, diff.b, diff.c));
                }
                if !occluder.is_empty() {
                    vis = difference_shapes(&vis, &occluder);
                }
            }
            if vis.is_empty() {
                break;
            }
            vis_bbox = shapes_bbox(&vis);
        }

        if vis.is_empty() {
            continue;
        }

        let cand = &candidates[i];
        let surface = &scene.surfaces()[cand.id].surface;
        let pl = &planes[cand.id];
        let cos_proj = cand.d_dot_n.abs();

        for poly_uv in &vis {
            let local_outer: Vec<[f64; 2]> = poly_uv
                .outer
                .iter()
                .map(|&[u, v]| {
                    let lam = cand.lambda_a * u + cand.lambda_b * v + cand.lambda_c;
                    let world = p_start + u_axis * u + v_axis * v + direction * lam;
                    let loc = surface.frame.to_local_point(world);
                    [loc.x, loc.y]
                })
                .collect();
            let local_holes: Vec<Vec<[f64; 2]>> = poly_uv
                .holes
                .iter()
                .map(|h| {
                    h.iter()
                        .map(|&[u, v]| {
                            let lam = cand.lambda_a * u + cand.lambda_b * v + cand.lambda_c;
                            let world = p_start + u_axis * u + v_axis * v + direction * lam;
                            let loc = surface.frame.to_local_point(world);
                            [loc.x, loc.y]
                        })
                        .collect()
                })
                .collect();
            let Some(local_poly) = Poly2::with_holes(local_outer, local_holes) else {
                continue;
            };

            let sub_pieces = split_by_regions(local_poly, &pl.regions);
            for (region_index, sub) in sub_pieces {
                let piece_uv_area = sub.area() * cos_proj;
                if piece_uv_area <= MIN_AREA {
                    continue;
                }
                hit_area_uv += piece_uv_area;
                pieces.push(HitPiece {
                    surface_id: cand.id,
                    region_index,
                    local_poly: sub,
                    area_fraction: piece_uv_area / beam_area_uv,
                });
            }
        }
    }

    let escaped_fraction = if hit_area_uv >= beam_area_uv {
        let scale = beam_area_uv / hit_area_uv;
        for piece in &mut pieces {
            piece.area_fraction *= scale;
        }
        0.0
    } else {
        (beam_area_uv - hit_area_uv) / beam_area_uv
    };
    Propagation {
        pieces,
        escaped_fraction,
        edge_fraction: 0.0,
    }
}

/// Splits a local-frame hit polygon by a surface's `Regional` footprints in
/// resolution order, tagging each resulting piece with `Some(region_idx)` or
/// `None` for the default interaction.
fn split_by_regions(poly: Poly2, regions: &[(Poly2, bool)]) -> Vec<(Option<usize>, Poly2)> {
    if regions.is_empty() {
        return vec![(None, poly)];
    }
    let mut out = Vec::new();
    let mut rest = vec![poly];
    for (r_idx, (reg_poly, is_obsc)) in regions.iter().enumerate() {
        if rest.is_empty() {
            break;
        }
        let rest_bbox = shapes_bbox(&rest);
        let reg_bbox = reg_poly.bbox();
        if !*is_obsc {
            if !bbox_overlaps(rest_bbox, reg_bbox) {
                continue;
            }
            let inside = intersect_shapes(&rest, std::slice::from_ref(reg_poly));
            if !inside.is_empty() {
                for p in inside {
                    out.push((Some(r_idx), p));
                }
                rest = difference_shapes(&rest, std::slice::from_ref(reg_poly));
            }
        } else {
            if !bbox_overlaps(rest_bbox, reg_bbox) {
                for p in rest.drain(..) {
                    out.push((Some(r_idx), p));
                }
                break;
            }
            let outside = difference_shapes(&rest, std::slice::from_ref(reg_poly));
            if !outside.is_empty() {
                for p in outside {
                    out.push((Some(r_idx), p));
                }
                rest = intersect_shapes(&rest, std::slice::from_ref(reg_poly));
            }
        }
    }
    for p in rest {
        out.push((None, p));
    }
    out
}

/// Combined bounding box of a non-empty slice of polygons.
pub(crate) fn shapes_bbox(polys: &[Poly2]) -> [f64; 4] {
    let mut acc = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    for p in polys {
        let b = p.bbox();
        acc[0] = acc[0].min(b[0]);
        acc[1] = acc[1].max(b[1]);
        acc[2] = acc[2].min(b[2]);
        acc[3] = acc[3].max(b[3]);
    }
    acc
}

/// Pre-projected surface data shared across all pieces of a popped arrangement
/// leaving the same surface `from_id` in the same unit `direction`.
struct PreparedSurface {
    id: usize,
    affine_t: AffineT,
    lambda_a: f64,
    lambda_b: f64,
    lambda_c: f64,
    d_dot_n: f64,
    /// `None` if unbounded; `Some((ap_uv, ap_bbox, is_obscuration))` otherwise.
    aperture: Option<(Poly2, [f64; 4], bool)>,
}

/// Shared visibility context for propagating an entire arrangement of disjoint
/// local polygons leaving `from_id` along `direction`.
pub(crate) struct ArrangementVisibility<'a> {
    scene: &'a Scene,
    planes: &'a [PlanarSurface],
    p_start: Vec3,
    u_axis: Vec3,
    v_axis: Vec3,
    direction: Vec3,
    /// Affine projection of `from_id`'s local `(x, y)` axes onto `(u_axis, v_axis)`.
    lx_u: f64,
    ly_u: f64,
    lx_v: f64,
    ly_v: f64,
    surfaces: Vec<PreparedSurface>,
}

impl<'a> ArrangementVisibility<'a> {
    /// Builds shared cross-section projection and pre-filters scene surfaces
    /// against the union bounding box of `pieces`.
    pub(crate) fn prepare(
        scene: &'a Scene,
        planes: &'a [PlanarSurface],
        from_id: usize,
        direction: Vec3,
        pieces: &[crate::beam::merge::ArrPiece],
    ) -> Option<(Self, Vec<Option<Poly2>>)> {
        let pl_start = planes.get(from_id)?;
        let p_start = pl_start.origin;
        let n_start = pl_start.normal;
        let d_dot_n_start = direction.dot(&n_start);
        if d_dot_n_start.abs() < 1e-12 {
            return None;
        }
        let (u_axis, v_axis) = cross_section_basis(&direction);
        let from_frame = &scene.surfaces()[from_id].surface.frame;
        let ex = from_frame.to_global_direction(Vec3::x());
        let ey = from_frame.to_global_direction(Vec3::y());
        let lx_u = ex.dot(&u_axis);
        let ly_u = ey.dot(&u_axis);
        let lx_v = ex.dot(&v_axis);
        let ly_v = ey.dot(&v_axis);

        let proj_pt = |[x, y]: [f64; 2]| -> [f64; 2] { [lx_u * x + ly_u * y, lx_v * x + ly_v * y] };

        let mut projected: Vec<Option<Poly2>> = Vec::with_capacity(pieces.len());
        let mut union_bbox = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        let mut any_valid = false;
        for piece in pieces {
            let lp = &piece.poly;
            let outer: Vec<[f64; 2]> = lp.outer.iter().copied().map(proj_pt).collect();
            let holes: Vec<Vec<[f64; 2]>> = lp
                .holes
                .iter()
                .map(|h| h.iter().copied().map(proj_pt).collect())
                .collect();
            let uv = Poly2::with_holes(outer, holes);
            if let Some(ref p) = uv {
                let b = p.bbox();
                union_bbox[0] = union_bbox[0].min(b[0]);
                union_bbox[1] = union_bbox[1].max(b[1]);
                union_bbox[2] = union_bbox[2].min(b[2]);
                union_bbox[3] = union_bbox[3].max(b[3]);
                any_valid = true;
            }
            projected.push(uv);
        }
        if !any_valid {
            return None;
        }

        let u_dot_n_start = u_axis.dot(&n_start);
        let v_dot_n_start = v_axis.dot(&n_start);
        let a_start = u_dot_n_start / d_dot_n_start;
        let b_start = v_dot_n_start / d_dot_n_start;

        let mut surfaces = Vec::new();
        for (id, pl) in planes.iter().enumerate() {
            if id == from_id {
                continue;
            }
            let denom = direction.dot(&pl.normal);
            if denom.abs() < 1e-14 {
                continue;
            }
            let u_dot_ns = u_axis.dot(&pl.normal);
            let v_dot_ns = v_axis.dot(&pl.normal);
            let lambda_a = -u_dot_ns / denom;
            let lambda_b = -v_dot_ns / denom;
            let lambda_c = (pl.origin - p_start).dot(&pl.normal) / denom;
            let affine_t = AffineT {
                a: lambda_a + a_start,
                b: lambda_b + b_start,
                c: lambda_c,
            };
            let (_, t_hi) = affine_t.range_over_box(union_bbox);
            if t_hi <= 0.0 {
                continue;
            }
            let aperture = match pl.project_aperture(p_start, u_axis, v_axis) {
                None => {
                    if pl.world_aperture.is_some() {
                        continue;
                    }
                    None
                }
                Some((ap_uv, is_obsc)) => {
                    let ap_bbox = ap_uv.bbox();
                    if !is_obsc && !bbox_overlaps(union_bbox, ap_bbox) {
                        continue;
                    }
                    Some((ap_uv, ap_bbox, is_obsc))
                }
            };
            surfaces.push(PreparedSurface {
                id,
                affine_t,
                lambda_a,
                lambda_b,
                lambda_c,
                d_dot_n: denom,
                aperture,
            });
        }

        Some((
            Self {
                scene,
                planes,
                p_start,
                u_axis,
                v_axis,
                direction,
                lx_u,
                ly_u,
                lx_v,
                ly_v,
                surfaces,
            },
            projected,
        ))
    }

    /// Propagates one pre-projected `(u, v)` piece through the pre-filtered
    /// candidate surfaces.
    pub(crate) fn propagate_uv(&self, beam_uv: &Poly2) -> Propagation {
        let _ = (self.lx_u, self.ly_u, self.lx_v, self.ly_v);
        let beam_area_uv = beam_uv.area();
        if beam_area_uv <= MIN_AREA || self.surfaces.is_empty() {
            return Propagation {
                pieces: Vec::new(),
                escaped_fraction: 1.0,
                edge_fraction: 0.0,
            };
        }
        let beam_bbox = beam_uv.bbox();

        struct Cand<'b> {
            surf: &'b PreparedSurface,
            polys: Vec<Poly2>,
            bbox: [f64; 4],
            t_min: f64,
        }

        let mut candidates: Vec<Cand<'_>> = Vec::new();
        for surf in &self.surfaces {
            let (t_lo, t_hi) = surf.affine_t.range_over_box(beam_bbox);
            if t_hi <= 0.0 {
                continue;
            }
            if let Some((_, ap_bbox, false)) = &surf.aperture
                && !bbox_overlaps(beam_bbox, *ap_bbox)
            {
                continue;
            }
            let forward_polys = if t_lo >= 0.0 {
                vec![beam_uv.clone()]
            } else {
                beam_uv.clip_half_plane(surf.affine_t.a, surf.affine_t.b, surf.affine_t.c)
            };
            if forward_polys.is_empty() {
                continue;
            }
            let cand_polys = match &surf.aperture {
                None => forward_polys,
                Some((ap_uv, ap_bbox, false)) => {
                    if !bbox_overlaps(beam_bbox, *ap_bbox) {
                        Vec::new()
                    } else {
                        intersect_shapes(&forward_polys, std::slice::from_ref(ap_uv))
                    }
                }
                Some((ap_uv, ap_bbox, true)) => {
                    if !bbox_overlaps(beam_bbox, *ap_bbox) {
                        forward_polys
                    } else {
                        difference_shapes(&forward_polys, std::slice::from_ref(ap_uv))
                    }
                }
            };
            if cand_polys.is_empty() {
                continue;
            }
            let bbox = shapes_bbox(&cand_polys);
            let (t_min, _) = surf.affine_t.range_over_box(bbox);
            candidates.push(Cand {
                surf,
                polys: cand_polys,
                bbox,
                t_min,
            });
        }

        if candidates.is_empty() {
            return Propagation {
                pieces: Vec::new(),
                escaped_fraction: 1.0,
                edge_fraction: 0.0,
            };
        }

        candidates.sort_by(|a, b| a.t_min.total_cmp(&b.t_min).then_with(|| a.surf.id.cmp(&b.surf.id)));

        let mut pieces: Vec<HitPiece> = Vec::new();
        let mut hit_area_uv = 0.0;

        for i in 0..candidates.len() {
            let mut vis = candidates[i].polys.clone();
            let mut vis_bbox = candidates[i].bbox;
            let t_s = candidates[i].surf.affine_t;
            let id_s = candidates[i].surf.id;

            for (j, other) in candidates.iter().enumerate() {
                if i == j || !bbox_overlaps(vis_bbox, other.bbox) {
                    continue;
                }
                let overlap = [
                    vis_bbox[0].max(other.bbox[0]),
                    vis_bbox[1].min(other.bbox[1]),
                    vis_bbox[2].max(other.bbox[2]),
                    vis_bbox[3].min(other.bbox[3]),
                ];
                let diff = AffineT {
                    a: t_s.a - other.surf.affine_t.a,
                    b: t_s.b - other.surf.affine_t.b,
                    c: t_s.c - other.surf.affine_t.c,
                };
                let (d_min, d_max) = diff.range_over_box(overlap);
                let tol = 1e-12 * (t_s.c.abs().max(other.surf.affine_t.c.abs()).max(1.0));
                if d_max < -tol || (d_max <= tol && d_min >= -tol && id_s < other.surf.id) {
                    continue;
                }
                if d_min > tol || (d_max <= tol && d_min >= -tol && other.surf.id < id_s) {
                    vis = difference_shapes(&vis, &other.polys);
                } else {
                    let mut occluder = Vec::new();
                    for p in &other.polys {
                        occluder.extend(p.clip_half_plane(diff.a, diff.b, diff.c));
                    }
                    if !occluder.is_empty() {
                        vis = difference_shapes(&vis, &occluder);
                    }
                }
                if vis.is_empty() {
                    break;
                }
                vis_bbox = shapes_bbox(&vis);
            }

            if vis.is_empty() {
                continue;
            }

            let surf = candidates[i].surf;
            let surface = &self.scene.surfaces()[surf.id].surface;
            let pl = &self.planes[surf.id];
            let cos_proj = surf.d_dot_n.abs();

            for poly_uv in &vis {
                let local_outer: Vec<[f64; 2]> = poly_uv
                    .outer
                    .iter()
                    .map(|&[u, v]| {
                        let lam = surf.lambda_a * u + surf.lambda_b * v + surf.lambda_c;
                        let world = self.p_start + self.u_axis * u + self.v_axis * v + self.direction * lam;
                        let loc = surface.frame.to_local_point(world);
                        [loc.x, loc.y]
                    })
                    .collect();
                let local_holes: Vec<Vec<[f64; 2]>> = poly_uv
                    .holes
                    .iter()
                    .map(|h| {
                        h.iter()
                            .map(|&[u, v]| {
                                let lam = surf.lambda_a * u + surf.lambda_b * v + surf.lambda_c;
                                let world = self.p_start + self.u_axis * u + self.v_axis * v + self.direction * lam;
                                let loc = surface.frame.to_local_point(world);
                                [loc.x, loc.y]
                            })
                            .collect()
                    })
                    .collect();
                let Some(local_poly) = Poly2::with_holes(local_outer, local_holes) else {
                    continue;
                };

                let sub_pieces = split_by_regions(local_poly, &pl.regions);
                for (region_index, sub) in sub_pieces {
                    let piece_uv_area = sub.area() * cos_proj;
                    if piece_uv_area <= MIN_AREA {
                        continue;
                    }
                    hit_area_uv += piece_uv_area;
                    pieces.push(HitPiece {
                        surface_id: surf.id,
                        region_index,
                        local_poly: sub,
                        area_fraction: piece_uv_area / beam_area_uv,
                    });
                }
            }
        }

        let escaped_fraction = if hit_area_uv >= beam_area_uv {
            let scale = beam_area_uv / hit_area_uv;
            for piece in &mut pieces {
                piece.area_fraction *= scale;
            }
            0.0
        } else {
            (beam_area_uv - hit_area_uv) / beam_area_uv
        };
        Propagation {
            pieces,
            escaped_fraction,
            edge_fraction: 0.0,
        }
    }
}
