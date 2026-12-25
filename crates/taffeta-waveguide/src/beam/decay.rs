//! Beams through media that absorb.
//!
//! Between two planes the length of a parallel beam is linear across it, so the
//! light left on the far plane is the light on the near one times the
//! exponential of a linear function. A beam that starts uniform therefore keeps
//! a density `ρ₀·exp(−slope·r)` on every surface it meets, exactly, and one
//! two-dimensional slope per beam is all that absorption adds.
//!
//! Parallel faces leave the slope as it is. Only a tilted face changes it, and
//! beams of one direction that met the same faces have the same one, so merging
//! keeps working: beams merge when their slopes agree.

use taffeta_core::{Frame, Vec3};
use taffeta_gain::HostLoss;

use crate::beam::aperture::circle_polygon;
use crate::beam::poly::{MIN_AREA, Poly2, clip_contour_half_plane, intersect_shapes};
use crate::beam::visibility::{HitPiece, PlanarSurface, Propagation};
use crate::error::{Error, Result};
use crate::scene::Scene;

/// Largest exponent for which the power series is used.
const SERIES_REACH: f64 = 4.0;

/// Slopes below this share of the terms they are the difference of are round-off.
const SLOPE_NOISE: f64 = 1e-13;

/// Width of the bins, per mm, in which two slopes count as equal for merging.
/// Across a metre the exponent then differs by less than 1e-10.
const SLOPE_BIN: f64 = 1.0 / (1_u64 << 44) as f64;

/// A slope as a merge key.
#[allow(clippy::cast_possible_truncation)]
pub(crate) fn slope_bins(slope: [f64; 2]) -> [i64; 2] {
    slope.map(|s| (s / SLOPE_BIN).round() as i64)
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// The weight `exp(−slope·(r − anchor))`, with the anchor where the polygon it
/// was made for is brightest, so that it is at most one there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Decay {
    slope: [f64; 2],
    anchor: [f64; 2],
}

impl Decay {
    pub(crate) fn on(polygon: &Poly2, slope: [f64; 2]) -> Self {
        let anchor = if slope == [0.0; 2] {
            None
        } else {
            polygon
                .outer
                .iter()
                .copied()
                .min_by(|a, b| dot(slope, *a).total_cmp(&dot(slope, *b)))
        };
        Self {
            slope,
            anchor: anchor.unwrap_or([0.0; 2]),
        }
    }

    pub(crate) fn is_uniform(&self) -> bool {
        self.slope == [0.0; 2]
    }

    pub(crate) fn slope(&self) -> [f64; 2] {
        self.slope
    }

    /// `slope·(r − anchor)`.
    pub(crate) fn exponent(&self, r: [f64; 2]) -> f64 {
        dot(self.slope, [r[0] - self.anchor[0], r[1] - self.anchor[1]])
    }

    /// The integral of the weight over `polygon`; its area without a slope.
    pub(crate) fn measure(&self, polygon: &Poly2) -> f64 {
        if self.is_uniform() {
            return polygon.area();
        }
        let holes: f64 = polygon.holes.iter().map(|hole| self.contour(hole)).sum();
        (self.contour(&polygon.outer) + holes).max(0.0)
    }

    /// The integral over the part of `polygon` inside a rectangle.
    pub(crate) fn rect_measure(&self, polygon: &Poly2, x0: f64, x1: f64, y0: f64, y1: f64) -> f64 {
        let area = polygon.rect_overlap_area(x0, x1, y0, y1);
        if self.is_uniform() || area <= 0.0 {
            return area;
        }
        let [bx0, bx1, by0, by1] = polygon.bbox();
        if bx0 >= x0 && bx1 <= x1 && by0 >= y0 && by1 <= y1 {
            return self.measure(polygon);
        }
        let clipped = |contour: &[[f64; 2]]| {
            let sides = [(1.0, 0.0, -x0), (-1.0, 0.0, x1), (0.0, 1.0, -y0), (0.0, -1.0, y1)];
            let inside = sides
                .iter()
                .fold(contour.to_vec(), |c, &(a, b, d)| clip_contour_half_plane(&c, a, b, d));
            self.contour(&inside)
        };
        let holes: f64 = polygon.holes.iter().map(|hole| clipped(hole)).sum();
        (clipped(&polygon.outer) + holes).max(0.0)
    }

    /// The integral over the part of `polygon` inside a disc. With a slope the
    /// disc is a polygon of equal area, as for curved apertures.
    pub(crate) fn circle_measure(&self, polygon: &Poly2, cx: f64, cy: f64, radius: f64) -> f64 {
        let area = polygon.circle_overlap_area(cx, cy, radius);
        if self.is_uniform() || area <= 0.0 {
            return area;
        }
        let far = |p: &[f64; 2]| (p[0] - cx).hypot(p[1] - cy) > radius;
        if !polygon.outer.iter().any(far) {
            return self.measure(polygon);
        }
        let Some(disc) = circle_polygon(cx, cy, radius) else {
            return 0.0;
        };
        intersect_shapes(std::slice::from_ref(polygon), &[disc])
            .iter()
            .map(|part| self.measure(part))
            .sum()
    }

    /// The integral over the area on the left of a contour, negative for a
    /// clockwise one.
    fn contour(&self, contour: &[[f64; 2]]) -> f64 {
        let n = contour.len();
        if n < 3 {
            return 0.0;
        }
        let reach = contour.iter().map(|&p| self.exponent(p).abs()).fold(0.0, f64::max);
        let edges = (0..n).map(|i| (contour[i], contour[(i + 1) % n]));
        if reach < SERIES_REACH {
            // Triangles between the anchor and each edge. One with exponents
            // 0, a, b at its corners has the integral
            // (r_a × r_b) Σ (−1)ⁿ hₙ(a, b)/(n + 2)!, with hₙ the sum of all
            // monomials aʲ bⁿ⁻ʲ.
            let mut terms = 1_u32;
            let mut size = 1.0;
            while size > 0.01 * f64::EPSILON {
                size *= reach / f64::from(terms);
                terms += 1;
            }
            let relative = |p: [f64; 2]| [p[0] - self.anchor[0], p[1] - self.anchor[1]];
            edges
                .map(|(p, q)| {
                    let (a, b) = (-self.exponent(p), -self.exponent(q));
                    let (mut homogeneous, mut power, mut factorial, mut sum) = (1.0, 1.0, 0.5, 0.0);
                    for n in 0..terms {
                        sum += homogeneous * factorial;
                        power *= b;
                        homogeneous = a * homogeneous + power;
                        factorial /= f64::from(n + 3);
                    }
                    cross(relative(p), relative(q)) * sum
                })
                .sum()
        } else {
            // The flux of −slope/|slope|²·weight through the contour.
            let flux: f64 = edges
                .map(|(p, q)| {
                    let (a, b) = (self.exponent(p), self.exponent(q));
                    let half = 0.5 * (b - a);
                    let mean = if half.abs() < 1.0 {
                        let sinhc = if half == 0.0 { 1.0 } else { half.sinh() / half };
                        (-0.5 * (a + b)).exp() * sinhc
                    } else {
                        ((-a).exp() - (-b).exp()) / (b - a)
                    };
                    cross(self.slope, [q[0] - p[0], q[1] - p[1]]) * mean
                })
                .sum();
            -flux / dot(self.slope, self.slope)
        }
    }
}

/// The integral of `exp(−slope·r)` over `polygon`, with `r` from the origin of
/// its coordinates: its area without a slope. Zero or infinite when the origin
/// is too far away for the slope.
pub(crate) fn measure_from_origin(polygon: &Poly2, slope: [f64; 2]) -> f64 {
    let decay = Decay::on(polygon, slope);
    let value = decay.measure(polygon);
    if decay.is_uniform() {
        value
    } else {
        value * decay.exponent([0.0; 2]).exp()
    }
}

/// Absorption per mm in front of and behind every surface, at one wavelength.
#[derive(Debug)]
pub(crate) struct BulkLoss {
    per_mm: Vec<[f64; 2]>,
}

impl BulkLoss {
    /// `None` when no medium of the scene absorbs.
    pub(crate) fn of(scene: &Scene, wavelength_nm: f64) -> Result<Option<Self>> {
        let mut any = false;
        let mut per_mm = Vec::with_capacity(scene.len());
        for (id, surface) in scene.surfaces().iter().enumerate() {
            let sides = [true, false]
                .map(|front| HostLoss::Material.per_mm(surface.bulk_extinction(front, wavelength_nm), wavelength_nm));
            if !sides.iter().all(|a| a.is_finite()) {
                return Err(Error::InvalidParameter(format!(
                    "a medium at surface {id} has no finite absorption at {wavelength_nm} nm"
                )));
            }
            any |= sides != [0.0; 2];
            per_mm.push(sides);
        }
        Ok(any.then_some(Self { per_mm }))
    }
}

/// What is left of a piece of a beam when it reaches a surface.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Arrival {
    /// Share of the piece's power that was not absorbed on the way.
    pub(crate) kept: f64,
    /// Slope of its density on the surface, in the surface's coordinates.
    pub(crate) slope: [f64; 2],
}

impl Arrival {
    /// A uniform piece after a run without loss.
    pub(crate) const CLEAR: Self = Self {
        kept: 1.0,
        slope: [0.0; 2],
    };
}

/// A beam between leaving one plane and reaching the next.
#[derive(Debug)]
pub(crate) struct Run<'a> {
    loss: &'a BulkLoss,
    direction: Vec3,
    /// A point of the plane it leaves, from which its density is counted.
    start: Vec3,
    /// Slope of the density across the beam, perpendicular to its direction.
    slope: Vec3,
    /// Change of the length travelled per mm across a plane that is reached.
    lengthening: Vec3,
    /// `|cos|` of the angle to the normal of the plane it leaves.
    cosine: f64,
}

impl<'a> Run<'a> {
    /// A uniform beam from any plane.
    pub(crate) fn launch(loss: &'a BulkLoss, start: Vec3, normal: Vec3, direction: Vec3) -> Self {
        let cosine = direction.dot(&normal);
        Self {
            loss,
            direction,
            start,
            slope: Vec3::zeros(),
            lengthening: normal / cosine,
            cosine: cosine.abs(),
        }
    }

    /// A beam from a surface, with the slope of its density in the surface's
    /// coordinates.
    pub(crate) fn leaving(loss: &'a BulkLoss, frame: &Frame, slope: [f64; 2], direction: Vec3) -> Self {
        let normal = frame.axis();
        let mut run = Self::launch(loss, frame.origin(), normal, direction);
        if slope != [0.0; 2] {
            // Adding a multiple of the normal changes nothing on the surface.
            let on_surface = frame.to_global_direction(Vec3::new(slope[0], slope[1], 0.0));
            run.slope = on_surface - run.lengthening * on_surface.dot(&direction);
        }
        run
    }

    /// Corrects the shares of the pieces, which are shares of area, for a beam
    /// that is not uniform. `polygon` is the beam on the surface it left, with
    /// `slope` its density there.
    pub(crate) fn share_out(
        &self,
        scene: &Scene,
        planes: &[PlanarSurface],
        slope: [f64; 2],
        polygon: impl FnOnce() -> Option<Poly2>,
        found: &mut Propagation,
    ) {
        if slope == [0.0; 2] || found.pieces.is_empty() {
            return;
        }
        let Some(polygon) = polygon() else {
            return;
        };
        let decay = Decay::on(&polygon, slope);
        let whole = decay.measure(&polygon) * self.cosine;
        // Exponents are taken relative to the brightest point of the beam.
        let brightest = -decay.exponent([0.0; 2]);
        if whole <= 0.0 {
            return;
        }
        let mut hit = 0.0;
        for piece in &mut found.pieces {
            let frame = &scene.surfaces()[piece.surface_id].surface.frame;
            let on_surface = Decay::on(&piece.local_poly, self.on(frame, self.slope, 0.0));
            let from_start = self.slope.dot(&(frame.origin() - self.start)) - on_surface.exponent([0.0; 2]);
            let cosine = self.direction.dot(&planes[piece.surface_id].normal).abs();
            piece.area_fraction =
                on_surface.measure(&piece.local_poly) * cosine * (brightest - from_start).exp() / whole;
            hit += piece.area_fraction;
        }
        let all_hit = found.escaped_fraction <= 0.0 && found.edge_fraction <= 0.0;
        if hit > 0.0 && (all_hit || hit > 1.0) {
            for piece in &mut found.pieces {
                piece.area_fraction /= hit;
            }
            hit = 1.0;
        }
        let missed = (1.0 - hit).max(0.0);
        if found.edge_fraction > 0.0 {
            found.edge_fraction = missed;
        } else {
            found.escaped_fraction = missed;
        }
    }

    /// The loss of `piece` on its way, and its density on the surface it hits.
    pub(crate) fn arrive(&self, scene: &Scene, piece: &HitPiece) -> Arrival {
        let frame = &scene.surfaces()[piece.surface_id].surface.frame;
        let front = self.direction.dot(&frame.axis()) > 0.0;
        let per_mm = self.loss.per_mm[piece.surface_id][usize::from(!front)];
        if per_mm == 0.0 && self.slope == Vec3::zeros() {
            return Arrival::CLEAR;
        }
        let noise = SLOPE_NOISE * (self.slope.norm() + per_mm.abs() * self.lengthening.norm());
        let before = Decay::on(&piece.local_poly, self.on(frame, self.slope, noise));
        let slope = self.on(frame, self.slope + self.lengthening * per_mm, noise);
        if per_mm == 0.0 {
            return Arrival { kept: 1.0, slope };
        }
        let after = Decay::on(&piece.local_poly, slope);
        // The difference of both exponents at the origin of the surface.
        let length = self.lengthening.dot(&(frame.origin() - self.start));
        let exponent = per_mm * length - after.exponent([0.0; 2]) + before.exponent([0.0; 2]);
        let full = before.measure(&piece.local_poly);
        let kept = if full > MIN_AREA * f64::EPSILON {
            (-exponent).exp() * after.measure(&piece.local_poly) / full
        } else {
            0.0
        };
        Arrival {
            kept: if per_mm > 0.0 { kept.min(1.0) } else { kept },
            slope,
        }
    }

    /// A slope in space as a slope on a surface.
    fn on(&self, frame: &Frame, slope: Vec3, noise: f64) -> [f64; 2] {
        let local = frame.to_local_direction(slope);
        if local.x.hypot(local.y) <= noise {
            [0.0; 2]
        } else {
            [local.x, local.y]
        }
    }
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;

    /// The integral over a rectangle, in closed form.
    fn over_rect(slope: [f64; 2], x: [f64; 2], y: [f64; 2]) -> f64 {
        let along = |s: f64, [a, b]: [f64; 2]| {
            if s == 0.0 {
                b - a
            } else {
                (-s * a).exp() * -(-s * (b - a)).exp_m1() / s
            }
        };
        along(slope[0], x) * along(slope[1], y)
    }

    fn close(got: f64, want: f64, tolerance: f64, what: &str) {
        assert!((got - want).abs() <= tolerance * want.abs(), "{what}: {got} for {want}");
    }

    const SLOPES: [[f64; 2]; 9] = [
        [1e-14, 0.0],
        [1e-6, -3e-6],
        [2e-3, 1e-3],
        [0.0, 0.2],
        [0.7, -0.4],
        [1.33, 0.0],
        [-1.4, 0.9],
        [4.0, 4.0],
        [-30.0, 7.0],
    ];

    #[test]
    fn the_integral_matches_the_closed_form_of_a_rectangle() {
        let (x, y) = ([2.0, 5.0], [-1.0, 1.0]);
        let rect = Poly2::rect(x[0], x[1], y[0], y[1]).unwrap();
        for slope in SLOPES {
            close(
                measure_from_origin(&rect, slope),
                over_rect(slope, x, y),
                2e-14,
                "whole",
            );
            let decay = Decay::on(&rect, slope);
            let scale = decay.exponent([0.0; 2]).exp();
            let part = decay.rect_measure(&rect, 1.0, 3.5, 0.25, 4.0) * scale;
            close(part, over_rect(slope, [2.0, 3.5], [0.25, 1.0]), 2e-13, "part");
        }
        assert_eq!(measure_from_origin(&rect, [0.0; 2]).to_bits(), rect.area().to_bits());
    }

    #[test]
    fn holes_and_discs_are_sums_of_parts() {
        let outer = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]];
        let hole = vec![[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]];
        let ring = Poly2::with_holes(outer.clone(), vec![hole]).unwrap();
        let full = Poly2::from_outer(outer).unwrap();
        for slope in SLOPES {
            let want = over_rect(slope, [0.0, 4.0], [0.0, 3.0]) - over_rect(slope, [1.0, 2.0], [1.0, 2.0]);
            close(measure_from_origin(&ring, slope), want, 1e-13, "ring");

            // Cut in two, a disc has the integral of both parts.
            let decay = Decay::on(&full, slope);
            let whole = decay.circle_measure(&full, 2.0, 1.5, 1.0);
            let halves: f64 = [(0.0, 1.7), (1.7, 4.0)]
                .iter()
                .map(|&(a, b)| decay.circle_measure(&Poly2::rect(a, b, 0.0, 3.0).unwrap(), 2.0, 1.5, 1.0))
                .sum();
            close(halves, whole, 1e-10, "disc");
        }
        // ∫ exp(−s·x) over a unit disc is 2π·I₁(s)/s: 3.5509993784243618 at s = 1.
        let square = Poly2::rect(-2.0, 2.0, -2.0, 2.0).unwrap();
        let decay = Decay::on(&square, [1.0, 0.0]);
        let disc = decay.circle_measure(&square, 0.0, 0.0, 1.0) * decay.exponent([0.0; 2]).exp();
        close(disc, 3.550_999_378_424_361_8, 1e-9, "Bessel");
    }
}
