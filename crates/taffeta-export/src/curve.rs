//! Plane curves of a layout, in millimetres.

use taffeta_core::Conic;
use taffeta_core::Vec2;

/// Below this height over its chord, in mm, a curve is written as a line. It is
/// the last digit the writers print.
pub const FLAT_MM: f64 = 1e-9;

/// The most halvings of one curve when it is turned into lines or parabolas.
const MAX_DEPTH: u32 = 16;

/// One piece of a path. It starts where the piece before it ends.
#[derive(Debug, Clone, PartialEq)]
pub enum Curve {
    /// A straight line.
    Line {
        /// The end point.
        to: Vec2,
    },
    /// An exact arc of a circle, of at most half a turn.
    Arc {
        /// The centre of the circle.
        center: Vec2,
        /// Its radius in mm.
        radius: f64,
        /// Whether the arc runs counter-clockwise, with the second axis up.
        ccw: bool,
        /// The end point.
        to: Vec2,
    },
    /// An exact arc of a conic, as a rational quadratic Bézier curve
    /// `(P0 (1-t)² + 2 w P1 t (1-t) + P2 t²) / ((1-t)² + 2 w t (1-t) + t²)`.
    ///
    /// It is an ellipse for `w < 1`, a parabola for `w = 1` and a hyperbola for
    /// `w > 1`.
    Conic {
        /// The control point `P1`.
        control: Vec2,
        /// The weight `w` of the control point.
        weight: f64,
        /// The end point `P2`.
        to: Vec2,
        /// The same arc as a part of an ellipse, where it is one.
        ellipse: Option<Ellipse>,
    },
    /// Points on a curve that has no exact form here, joined by lines.
    Sampled {
        /// The points after the start.
        points: Vec<Vec2>,
        /// The largest distance in mm between the lines and the curve.
        error_mm: f64,
    },
}

/// The ellipse that an arc belongs to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse {
    /// Semi-axis in mm along [`Ellipse::direction`].
    pub along: f64,
    /// Semi-axis in mm across it.
    pub across: f64,
    /// Unit vector along the first semi-axis.
    pub direction: Vec2,
    /// Whether the arc runs counter-clockwise, with the second axis up.
    pub ccw: bool,
}

impl Curve {
    /// The end point.
    #[must_use]
    pub fn to(&self, from: Vec2) -> Vec2 {
        match self {
            Self::Line { to } | Self::Arc { to, .. } | Self::Conic { to, .. } => *to,
            Self::Sampled { points, .. } => points.last().copied().unwrap_or(from),
        }
    }

    /// The same curve run from its end to `from`, its start.
    #[must_use]
    pub fn reversed(&self, from: Vec2) -> Self {
        match self.clone() {
            Self::Line { .. } => Self::Line { to: from },
            Self::Arc {
                center, radius, ccw, ..
            } => Self::Arc {
                center,
                radius,
                ccw: !ccw,
                to: from,
            },
            Self::Conic {
                control,
                weight,
                ellipse,
                ..
            } => Self::Conic {
                control,
                weight,
                to: from,
                ellipse: ellipse.map(|e| Ellipse { ccw: !e.ccw, ..e }),
            },
            Self::Sampled { mut points, error_mm } => {
                points.pop();
                points.reverse();
                points.push(from);
                Self::Sampled { points, error_mm }
            }
        }
    }

    /// Points on the curve after `from`, whose lines stay within `tolerance_mm`
    /// of an arc or a conic. A sampled curve keeps the points it has.
    #[must_use]
    pub fn flattened(&self, from: Vec2, tolerance_mm: f64) -> Vec<Vec2> {
        match self {
            Self::Line { to } => vec![*to],
            Self::Sampled { points, .. } => points.clone(),
            Self::Arc {
                center,
                radius,
                ccw,
                to,
            } => {
                let sweep = sweep(from - center, to - center, *ccw);
                let step = 2.0 * (1.0 - (tolerance_mm / radius).min(1.0)).acos();
                let count = (sweep.abs() / step.max(1e-4)).ceil().max(1.0) as usize;
                let start = from - center;
                let mut points: Vec<Vec2> = (1..count)
                    .map(|i| {
                        let (sin, cos) = (sweep * i as f64 / count as f64).sin_cos();
                        center + Vec2::new(start.x * cos - start.y * sin, start.x * sin + start.y * cos)
                    })
                    .collect();
                points.push(*to);
                points
            }
            Self::Conic {
                control, weight, to, ..
            } => {
                let mut points = Vec::new();
                flatten(from, *control, *weight, *to, tolerance_mm, MAX_DEPTH, &mut points);
                points
            }
        }
    }
}

/// The signed angle of an arc of at most half a turn.
pub(crate) fn sweep(start: Vec2, end: Vec2, ccw: bool) -> f64 {
    let angle = start.perp(&end).atan2(start.dot(&end)).abs();
    if ccw { angle } else { -angle }
}

/// The middle of a rational quadratic, where its tangent is parallel to the
/// chord: no other point is further from the chord.
fn shoulder(start: Vec2, control: Vec2, weight: f64, end: Vec2) -> Vec2 {
    ((start + end) * 0.5 + control * weight) / (1.0 + weight)
}

/// Cuts a rational quadratic at its shoulder: the two control points, the
/// shoulder, and the weight of both halves.
fn halves(start: Vec2, control: Vec2, weight: f64, end: Vec2) -> (Vec2, Vec2, Vec2, f64) {
    let first = (start + control * weight) / (1.0 + weight);
    let second = (control * weight + end) / (1.0 + weight);
    (
        first,
        shoulder(start, control, weight, end),
        second,
        ((1.0 + weight) * 0.5).sqrt(),
    )
}

fn flatten(start: Vec2, control: Vec2, weight: f64, end: Vec2, tolerance: f64, depth: u32, out: &mut Vec<Vec2>) {
    let height = (shoulder(start, control, weight, end) - (start + end) * 0.5).norm();
    if height <= tolerance || depth == 0 {
        out.push(end);
        return;
    }
    let (first, middle, second, weight) = halves(start, control, weight, end);
    flatten(start, first, weight, middle, tolerance, depth - 1, out);
    flatten(middle, second, weight, end, tolerance, depth - 1, out);
}

/// Parabolas (control point and end point) within `tolerance_mm` of a rational
/// quadratic. A parabola comes back as it is.
///
/// The bound for each piece is `|w - 1| / (4 (1 + w)) · |P0 - 2 P1 + P2|`, from
/// Floater, "High-order approximation of conic sections by quadratic splines",
/// CAGD 12 (1995).
#[must_use]
pub fn parabolas(start: Vec2, control: Vec2, weight: f64, end: Vec2, tolerance_mm: f64) -> Vec<[Vec2; 2]> {
    fn split(p0: Vec2, p1: Vec2, w: f64, p2: Vec2, tolerance: f64, depth: u32, out: &mut Vec<[Vec2; 2]>) {
        let bound = (w - 1.0).abs() / (4.0 * (1.0 + w)) * (p0 - p1 * 2.0 + p2).norm();
        if bound <= tolerance || depth == 0 {
            out.push([p1, p2]);
            return;
        }
        let (first, middle, second, w) = halves(p0, p1, w, p2);
        split(p0, first, w, middle, tolerance, depth - 1, out);
        split(middle, second, w, p2, tolerance, depth - 1, out);
    }
    let mut out = Vec::new();
    split(start, control, weight, end, tolerance_mm, MAX_DEPTH, &mut out);
    out
}

/// A conic `z(s)` in a plane that runs along the axis at the distance `offset`
/// from it: `c (s² + offset²) - 2 z + (1 + k) c z² = 0`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Section {
    pub(crate) conic: Conic,
    pub(crate) offset: f64,
}

impl Section {
    pub(crate) fn z(&self, s: f64) -> f64 {
        let Conic {
            curvature: c,
            conic_constant: k,
        } = self.conic;
        let r2 = s * s + self.offset * self.offset;
        c * r2 / (1.0 + (1.0 - (1.0 + k) * c * c * r2).max(0.0).sqrt())
    }

    /// The curves from `s0` to `s1` in the plane `(s, z)`.
    pub(crate) fn curves(&self, s0: f64, s1: f64) -> Vec<Curve> {
        let point = |s: f64| Vec2::new(s, self.z(s));
        let (start, end) = (point(s0), point(s1));
        let Conic {
            curvature: c,
            conic_constant: k,
        } = self.conic;
        let bow = c.abs() * (s1 - s0).powi(2) / 8.0;
        if bow < FLAT_MM {
            return vec![Curve::Line { to: end }];
        }
        if k == 0.0 {
            let radius = 1.0 / c.abs();
            return vec![Curve::Arc {
                center: Vec2::new(0.0, 1.0 / c),
                radius: if self.offset == 0.0 {
                    radius
                } else {
                    (radius * radius - self.offset * self.offset).sqrt()
                },
                ccw: c > 0.0,
                to: end,
            }];
        }
        // Halves on both sides of the axis turn by a quarter at most, so their
        // tangents always meet.
        if s0 < 0.0 && s1 > 0.0 {
            let middle = point(0.0);
            return vec![self.arc(start, middle), self.arc(middle, end)];
        }
        vec![self.arc(start, end)]
    }

    fn arc(&self, start: Vec2, end: Vec2) -> Curve {
        let Conic {
            curvature: c,
            conic_constant: k,
        } = self.conic;
        let gradient = |p: Vec2| Vec2::new(c * p.x, (1.0 + k) * c * p.y - 1.0);
        let form = |p: Vec2, q: Vec2| c * p.x * q.x + (1.0 + k) * c * p.y * q.y;
        let value = |p: Vec2| form(p, p) + c * self.offset * self.offset - 2.0 * p.y;
        let (g0, g1) = (gradient(start), gradient(end));
        let turn = g0.perp(&g1);
        if turn.abs() * (end - start).norm() < FLAT_MM {
            return Curve::Line { to: end };
        }
        // The tangents g0·(p - start) = 0 and g1·(p - end) = 0 meet in the
        // control point.
        let (a, b) = (g0.dot(&start), g1.dot(&end));
        let control = Vec2::new(a * g1.y - b * g0.y, b * g0.x - a * g1.x) / turn;
        // The line from the middle of the chord to the control point meets the
        // conic in the shoulder, at the fraction w / (1 + w).
        let middle = (start + end) * 0.5;
        let ray = control - middle;
        let (qa, qb, qc) = (form(ray, ray), 2.0 * (form(middle, ray) - ray.y), value(middle));
        let root = (qb * qb - 4.0 * qa * qc).max(0.0).sqrt();
        let fraction = -2.0 * qc / (qb + root.copysign(qb));
        let weight = if k == -1.0 { 1.0 } else { fraction / (1.0 - fraction) };
        // On an ellipse far larger than the arc, an SVG arc is badly
        // conditioned; the rational form is not.
        let size = 1.0 / ((1.0 + k) * c * c) - self.offset * self.offset;
        let ellipse = (k > -1.0 && size > 0.0)
            .then(|| Ellipse {
                along: size.sqrt(),
                across: (size / (1.0 + k)).sqrt(),
                direction: Vec2::x(),
                ccw: c > 0.0,
            })
            .filter(|e| e.along.max(e.across) < 1e4 * (end - start).norm());
        Curve::Conic {
            control,
            weight,
            to: end,
            ellipse,
        }
    }
}

/// Lines within `tolerance_mm` of the curve `point(s)` from `s0` to `s1`.
///
/// The distance is looked at in seven places of every line, and a line is
/// halved until it is below half the tolerance there.
pub(crate) fn sampled<E>(
    point: impl Fn(f64) -> Result<Vec2, E>,
    s0: f64,
    s1: f64,
    tolerance_mm: f64,
) -> Result<(Vec2, Curve), E> {
    const START: usize = 32;
    const LOOK: usize = 8;
    let first = point(s0)?;
    let mut points = Vec::new();
    let mut from = (s0, first);
    for i in 1..=START {
        let s = if i == START {
            s1
        } else {
            s0 + (s1 - s0) * i as f64 / START as f64
        };
        let mut open = vec![(s, point(s)?, 0_u32)];
        while let Some(&(to, end, depth)) = open.last() {
            let chord = end - from.1;
            let mut far = 0.0_f64;
            for j in 1..LOOK {
                let p = point(from.0 + (to - from.0) * j as f64 / LOOK as f64)? - from.1;
                let along = (p.dot(&chord) / chord.norm_squared()).clamp(0.0, 1.0);
                far = far.max((p - chord * along).norm());
            }
            if far > 0.5 * tolerance_mm && depth < 24 {
                let middle = (from.0 + to) * 0.5;
                if let Some(last) = open.last_mut() {
                    last.2 += 1;
                }
                open.push((middle, point(middle)?, depth + 1));
            } else {
                points.push(end);
                from = (to, end);
                open.pop();
            }
        }
    }
    let curve = Curve::Sampled {
        points,
        error_mm: tolerance_mm,
    };
    Ok((first, curve))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(start: Vec2, control: Vec2, w: f64, end: Vec2, t: f64) -> Vec2 {
        let (a, b, c) = ((1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t);
        (start * a + control * b + end * c) / (a + b + c)
    }

    /// The rational curves lie on the sag of the conic, and the parabolas and
    /// lines made from them stay within the error they state.
    #[test]
    fn conic_sections_are_exact_and_their_pieces_within_the_bound() -> Result<(), Box<dyn std::error::Error>> {
        for k in [-3.0, -1.5, -1.0, -0.999_999, -0.5, 0.4, 2.0] {
            for radius in [25.0, -40.0, 2000.0] {
                for offset in [0.0, 3.0] {
                    for (s0, s1) in [(-12.0, 12.0), (2.0, 9.0), (-11.0, -1.0), (-4.0, 13.0)] {
                        let section = Section {
                            conic: Conic::from_radius(radius, k)?,
                            offset,
                        };
                        let mut from = Vec2::new(s0, section.z(s0));
                        for curve in section.curves(s0, s1) {
                            let Curve::Conic {
                                control,
                                weight,
                                to,
                                ellipse,
                            } = curve
                            else {
                                return Err(format!("{curve:?}").into());
                            };
                            for i in 0..=40 {
                                let p = at(from, control, weight, to, f64::from(i) / 40.0);
                                let off = (p.y - section.z(p.x)).abs();
                                assert!(off < 1e-10, "k {k} R {radius} offset {offset}: {off:e}");
                                if let Some(e) = ellipse {
                                    let across = (p.y - e.across.copysign(radius)) / e.across;
                                    let far = (p.x / e.along).powi(2) + across.powi(2) - 1.0;
                                    // The centre is a semi-axis from the vertex only on the axis.
                                    assert!(offset != 0.0 || far.abs() < 1e-9, "k {k}: {far:e}");
                                }
                            }
                            let mut start = from;
                            for [p1, p2] in parabolas(from, control, weight, to, 1e-6) {
                                for i in 0..=20 {
                                    let p = at(start, p1, 1.0, p2, f64::from(i) / 20.0);
                                    assert!((p.y - section.z(p.x)).abs() < 1.5e-6, "k {k} R {radius}");
                                }
                                start = p2;
                            }
                            assert_eq!(start, to);
                            from = to;
                        }
                        assert!((from - Vec2::new(s1, section.z(s1))).norm() < 1e-12);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn a_reversed_curve_passes_the_same_points() {
        let from = Vec2::new(-5.0, 1.0);
        let section = Section {
            conic: Conic {
                curvature: 0.05,
                conic_constant: 0.0,
            },
            offset: 0.0,
        };
        let start = Vec2::new(-5.0, section.z(-5.0));
        for arc in section.curves(-5.0, 7.0) {
            let end = arc.to(start);
            let mut there = arc.flattened(start, 1e-3);
            let back = arc.reversed(start).flattened(end, 1e-3);
            there.pop();
            there.reverse();
            assert_eq!(back.last(), Some(&start));
            for (a, b) in there.iter().zip(&back) {
                assert!((a - b).norm() < 1e-12);
                assert!((a.y - section.z(a.x)).abs() < 1e-12);
            }
        }
        let line = Curve::Line { to: Vec2::zeros() };
        assert_eq!(line.reversed(from), Curve::Line { to: from });
    }
}
