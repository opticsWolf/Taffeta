//! Where a medium is pumped, and how much of the pump a chord sees.
//!
//! A [`Pump`] is a relative shape `β(r)`: the local gain is the peak gain times
//! `β`. Positions are local to the element, with the pump's axis along `z`.
//!
//! The one question a trace asks is `∫β ds` along a straight run:
//!
//! | Shape | Integral |
//! |---|---|
//! | flat or [`Across::TopHat`] across, with or without a decay | closed form |
//! | [`Across::SuperGaussian`] of order 2, with or without a decay | closed form (error function) |
//! | [`Across::SuperGaussian`] of another order | closed form if the chord keeps its distance from the axis and there is no more than a decay, else quadrature |
//! | [`VoxelGrid`] | sum over the cells, exact for the grid |
//!
//! Quadrature is adaptive Gauss-Kronrod with 7 and 15 points. It stops at a
//! relative error of 1e-12 and returns its own error estimate, which reaches the
//! caller in [`Pass::error`](crate::Pass::error).

use taffeta_core::Vec3;

use crate::error::{GainError, Result, positive};

/// The pump across the element's axis.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Across {
    /// The same everywhere.
    Flat,
    /// One inside a circle, zero outside.
    TopHat {
        /// Radius in mm.
        radius_mm: f64,
        /// Centre in the element's `x` and `y`, mm.
        centre_mm: [f64; 2],
    },
    /// `exp(−(ρ/w)^p)` at the distance `ρ` from the centre.
    ///
    /// `p = 2` is a Gaussian whose `1/e` radius is `w`. A Gaussian given by its
    /// `1/e²` radius `w₂` has `w = w₂/√2`; in general divide by `2^(1/p)`.
    SuperGaussian {
        /// The `1/e` radius `w` in mm.
        radius_mm: f64,
        /// The order `p`, at least 1.
        order: f64,
        /// Centre in the element's `x` and `y`, mm.
        centre_mm: [f64; 2],
    },
}

/// The pump along one direction.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Along {
    /// The same everywhere.
    Flat,
    /// `exp(−α·d·(r − r₀))`: pump light of direction `d` that is absorbed on its
    /// way from the point `r₀`.
    ///
    /// `d` along `z` is an end pump, `d` across it a side pump. The formula is
    /// not cut off in front of `r₀`: set it where the pump light enters.
    BeerLambert {
        /// Absorption coefficient of the pump light, per mm.
        absorption_per_mm: f64,
        /// Direction of the pump light in the element's frame, a unit vector.
        direction: Vec3,
        /// A point where the pump is at its full strength.
        entrance_mm: Vec3,
    },
}

/// The relative pump strength `β(r)` of an element.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Pump {
    /// The product of a shape across and a shape along.
    Shape {
        /// Across the axis.
        across: Across,
        /// Along one direction.
        along: Along,
    },
    /// Constant in every cell of a grid.
    Grid(VoxelGrid),
}

/// An integral and the estimate of its error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChordIntegral {
    /// `∫β ds` in mm.
    pub value: f64,
    /// Estimated absolute error of the quadrature; zero for a closed form.
    pub error: f64,
}

impl ChordIntegral {
    const fn exact(value: f64) -> Self {
        Self { value, error: 0.0 }
    }
}

impl Pump {
    /// A pump that is the same everywhere.
    #[must_use]
    pub const fn flat() -> Self {
        Self::Shape {
            across: Across::Flat,
            along: Along::Flat,
        }
    }

    /// The product of a shape across the axis and a shape along a direction.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for a radius or an absorption that is not
    /// positive, an order below 1, a centre or point that is not finite, or a
    /// direction of no length. The direction is normalized.
    pub fn shape(across: Across, along: Along) -> Result<Self> {
        let centred = |centre: [f64; 2]| {
            if centre.iter().all(|v| v.is_finite()) {
                Ok(())
            } else {
                Err(GainError::InvalidParameter("the pump's centre is not finite".into()))
            }
        };
        match across {
            Across::Flat => {}
            Across::TopHat { radius_mm, centre_mm } => {
                positive(radius_mm, "the pump radius")?;
                centred(centre_mm)?;
            }
            Across::SuperGaussian {
                radius_mm,
                order,
                centre_mm,
            } => {
                positive(radius_mm, "the pump radius")?;
                centred(centre_mm)?;
                if !(order.is_finite() && order >= 1.0) {
                    return Err(GainError::InvalidParameter(format!(
                        "the super-Gaussian order must be at least 1, got {order}"
                    )));
                }
            }
        }
        let along = match along {
            Along::Flat => along,
            Along::BeerLambert {
                absorption_per_mm,
                direction,
                entrance_mm,
            } => {
                positive(absorption_per_mm, "the pump absorption")?;
                let length = direction.norm();
                if !(length.is_finite() && length > 0.0 && entrance_mm.iter().all(|v| v.is_finite())) {
                    return Err(GainError::InvalidParameter(
                        "the pump needs a direction and a finite entrance point".into(),
                    ));
                }
                Along::BeerLambert {
                    absorption_per_mm,
                    direction: direction / length,
                    entrance_mm,
                }
            }
        };
        Ok(Self::Shape { across, along })
    }

    /// `β` at a point.
    #[must_use]
    pub fn at(&self, point: &Vec3) -> f64 {
        match self {
            Self::Shape { across, along } => {
                let side = match *across {
                    Across::Flat => 1.0,
                    Across::TopHat { radius_mm, centre_mm } => f64::from(distance(point, centre_mm) <= radius_mm),
                    Across::SuperGaussian {
                        radius_mm,
                        order,
                        centre_mm,
                    } => (-(distance(point, centre_mm) / radius_mm).powf(order)).exp(),
                };
                let depth = match along {
                    Along::Flat => 1.0,
                    Along::BeerLambert {
                        absorption_per_mm,
                        direction,
                        entrance_mm,
                    } => (-absorption_per_mm * direction.dot(&(point - entrance_mm))).exp(),
                };
                side * depth
            }
            Self::Grid(grid) => grid.at(point),
        }
    }

    /// `∫β ds` on the straight line between two points.
    #[must_use]
    pub fn along_chord(&self, from: &Vec3, to: &Vec3) -> ChordIntegral {
        let run = to - from;
        let length = run.norm();
        if length <= 0.0 {
            return ChordIntegral::exact(0.0);
        }
        match self {
            Self::Grid(grid) => {
                let mut value = 0.0;
                grid.walk(from, to, |cell, mm| value += grid.values[cell] * mm);
                ChordIntegral::exact(value)
            }
            Self::Shape { across, along } => {
                // The decay is `exp(−a − b·s)` at the distance `s` from the start.
                let (a, b) = match along {
                    Along::Flat => (0.0, 0.0),
                    Along::BeerLambert {
                        absorption_per_mm,
                        direction,
                        entrance_mm,
                    } => (
                        absorption_per_mm * direction.dot(&(from - entrance_mm)),
                        absorption_per_mm * direction.dot(&run) / length,
                    ),
                };
                match *across {
                    Across::Flat => ChordIntegral::exact(decay(a, b, 0.0, length)),
                    Across::TopHat { radius_mm, centre_mm } => {
                        let line = Offset::new(from, &run, length, centre_mm);
                        let (start, end) = line.within(radius_mm, length);
                        ChordIntegral::exact(decay(a, b, start, end))
                    }
                    Across::SuperGaussian {
                        radius_mm,
                        order,
                        centre_mm,
                    } => {
                        let line = Offset::new(from, &run, length, centre_mm);
                        super_gaussian(&line, (radius_mm, order), (a, b), length)
                    }
                }
            }
        }
    }
}

fn distance(point: &Vec3, centre: [f64; 2]) -> f64 {
    (point.x - centre[0]).hypot(point.y - centre[1])
}

/// `∫exp(−a − b·s) ds` from `start` to `end`; zero for an empty interval.
fn decay(a: f64, b: f64, start: f64, end: f64) -> f64 {
    let length = end - start;
    if length <= 0.0 {
        return 0.0;
    }
    let x = -b * length;
    let mean = if x == 0.0 { 1.0 } else { x.exp_m1() / x };
    (-a - b * start).exp() * mean * length
}

/// The squared distance of a chord from the axis, `q·s² + 2·h·s + c`.
struct Offset {
    q: f64,
    h: f64,
    c: f64,
    /// Distance of the chord's line from the axis, times `√q`.
    aside: f64,
}

impl Offset {
    fn new(from: &Vec3, run: &Vec3, length: f64, centre: [f64; 2]) -> Self {
        let (x, y) = (from.x - centre[0], from.y - centre[1]);
        let (dx, dy) = (run.x / length, run.y / length);
        Self {
            q: dx * dx + dy * dy,
            h: x * dx + y * dy,
            c: x * x + y * y,
            aside: x * dy - y * dx,
        }
    }

    fn squared(&self, s: f64) -> f64 {
        ((self.q * s + 2.0 * self.h) * s + self.c).max(0.0)
    }

    /// Where the chord comes closest to the axis.
    fn closest(&self) -> Option<f64> {
        (self.q > 0.0).then(|| -self.h / self.q)
    }

    /// The part of `0..length` inside `radius`.
    fn within(&self, radius: f64, length: f64) -> (f64, f64) {
        let Some(closest) = self.closest() else {
            let inside = self.c <= radius * radius;
            return if inside { (0.0, length) } else { (0.0, 0.0) };
        };
        let squared = self.q * radius * radius - self.aside * self.aside;
        if squared <= 0.0 {
            return (0.0, 0.0);
        }
        let half = squared.sqrt() / self.q;
        ((closest - half).max(0.0), (closest + half).min(length))
    }
}

fn super_gaussian(line: &Offset, (w, order): (f64, f64), (a, b): (f64, f64), length: f64) -> ChordIntegral {
    // The chord runs along the axis: the distance does not change.
    if line.q == 0.0 {
        let side = (line.c.sqrt() / w).powf(order);
        return ChordIntegral::exact(decay(a + side, b, 0.0, length));
    }
    if order == 2.0 {
        let q = line.q / (w * w);
        let h = 2.0 * line.h / (w * w) + b;
        let c = line.c / (w * w) + a;
        if let Some(value) = gaussian(q, h, c, length) {
            return ChordIntegral::exact(value);
        }
    }
    let f = |s: f64| (-(line.squared(s).sqrt() / w).powf(order) - a - b * s).exp();
    // Split where the shape changes its character: closest to the axis, and on
    // the rim, where a high order falls off within a small part of `w`.
    let mut cuts = vec![0.0, length];
    let (enter, leave) = line.within(w, length);
    cuts.extend(line.closest());
    cuts.extend([enter, leave]);
    cuts.retain(|s| (0.0..=length).contains(s));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    adaptive(&f, &cuts)
}

/// `∫₀ᴸ exp(−(q·s² + h·s + c)) ds` by the error function, or `None` where the
/// difference of two error functions would lose digits.
fn gaussian(q: f64, h: f64, c: f64, length: f64) -> Option<f64> {
    let root = q.sqrt();
    let (u, v) = (0.5 * h / root, root * length + 0.5 * h / root);
    if v - u < 1.0 {
        return None;
    }
    let scale = 0.5 * core::f64::consts::PI.sqrt() / root;
    let at = |s: f64| (-((q * s + h) * s + c)).exp();
    Some(if u >= 1.0 {
        scale * (at(0.0) * erfcx(u) - at(length) * erfcx(v))
    } else if v <= -1.0 {
        scale * (at(length) * erfcx(-v) - at(0.0) * erfcx(-u))
    } else {
        // The peak of the exponential is inside the chord or close to its end.
        scale * (u * u - c).exp() * (erf(v) - erf(u))
    })
}

/// `erf(x)`.
fn erf(x: f64) -> f64 {
    if x.abs() > 2.5 {
        return (1.0 - (-x * x).exp() * erfcx(x.abs())).copysign(x);
    }
    // e^(−x²)·2x/√π·Σ (2x²)ⁿ/(2n+1)!!, all terms of one sign.
    let (mut term, mut sum, mut n) = (1.0, 1.0, 1.0);
    while term > sum * 1e-17 {
        term *= 2.0 * x * x / (2.0 * n + 1.0);
        sum += term;
        n += 1.0;
    }
    2.0 * x / core::f64::consts::PI.sqrt() * (-x * x).exp() * sum
}

/// `exp(x²)·erfc(x)` for `x ≥ 1`.
fn erfcx(x: f64) -> f64 {
    if x < 2.5 {
        return (x * x).exp() * (1.0 - erf(x));
    }
    // Laplace's continued fraction, 1/√π · 1/(x + ½/(x + 1/(x + ³⁄₂/(x + …)))).
    let tail = (1..=60).rev().fold(x, |below, k| x + 0.5 * f64::from(k) / below);
    1.0 / (core::f64::consts::PI.sqrt() * tail)
}

/// Kronrod's nodes on `0..1`; every other one, from the second, is Gauss's.
const NODES: [f64; 8] = [
    0.991_455_371_120_812_6,
    0.949_107_912_342_758_5,
    0.864_864_423_359_769_1,
    0.741_531_185_599_394_4,
    0.586_087_235_467_691_1,
    0.405_845_151_377_397_2,
    0.207_784_955_007_898_47,
    0.0,
];
const KRONROD: [f64; 8] = [
    0.022_935_322_010_529_224,
    0.063_092_092_629_978_56,
    0.104_790_010_322_250_18,
    0.140_653_259_715_525_92,
    0.169_004_726_639_267_9,
    0.190_350_578_064_785_4,
    0.204_432_940_075_298_9,
    0.209_482_141_084_727_82,
];
const GAUSS: [f64; 4] = [
    0.129_484_966_168_869_7,
    0.279_705_391_489_276_64,
    0.381_830_050_505_118_9,
    0.417_959_183_673_469_4,
];

/// `(K15, |K15 − G7|)` on one interval.
fn panel(f: &impl Fn(f64) -> f64, start: f64, end: f64) -> (f64, f64) {
    let (middle, half) = (0.5 * (start + end), 0.5 * (end - start));
    let centre = f(middle);
    let (mut kronrod, mut gauss) = (KRONROD[7] * centre, GAUSS[3] * centre);
    for i in 0..7 {
        let pair = f(middle - half * NODES[i]) + f(middle + half * NODES[i]);
        kronrod += KRONROD[i] * pair;
        if i % 2 == 1 {
            gauss += GAUSS[i / 2] * pair;
        }
    }
    (kronrod * half, ((kronrod - gauss) * half).abs())
}

/// Adaptive quadrature between the first and the last of the sorted `cuts`.
fn adaptive(f: &impl Fn(f64) -> f64, cuts: &[f64]) -> ChordIntegral {
    /// Relative error to stop at.
    const RELATIVE: f64 = 1e-12;
    /// Panels after which the error is reported as it is.
    const PANELS: usize = 400;

    let mut panels: Vec<(f64, f64, f64, f64)> = cuts
        .windows(2)
        .map(|w| {
            let (value, error) = panel(f, w[0], w[1]);
            (w[0], w[1], value, error)
        })
        .collect();
    loop {
        let value: f64 = panels.iter().map(|p| p.2).sum();
        let error: f64 = panels.iter().map(|p| p.3).sum();
        if error <= RELATIVE * value.abs() || panels.len() >= PANELS {
            return ChordIntegral { value, error };
        }
        let worst = panels
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.3.total_cmp(&b.1.3))
            .map_or(0, |(i, _)| i);
        let (start, end, ..) = panels.swap_remove(worst);
        let middle = 0.5 * (start + end);
        for (start, end) in [(start, middle), (middle, end)] {
            let (value, error) = panel(f, start, end);
            panels.push((start, end, value, error));
        }
    }
}

/// A box of equal cells, each with its own value; zero outside.
///
/// Cell `(i, j, k)` spans `corner + (i, j, k)·cell` to one cell further, and its
/// value is `values[i + nx·(j + ny·k)]`: `x` runs fastest.
#[derive(Debug, Clone, PartialEq)]
pub struct VoxelGrid {
    corner: Vec3,
    cell: Vec3,
    counts: [usize; 3],
    values: Vec<f64>,
}

impl VoxelGrid {
    /// A grid of `counts` cells of size `cell` from `corner` on.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if a cell size is not positive, a count is
    /// zero, or the values are not finite or not one per cell.
    pub fn new(corner: Vec3, cell: Vec3, counts: [usize; 3], values: Vec<f64>) -> Result<Self> {
        for size in cell.iter() {
            positive(*size, "a cell size")?;
        }
        if !corner.iter().all(|v| v.is_finite()) {
            return Err(GainError::InvalidParameter("the grid's corner is not finite".into()));
        }
        let cells = counts.iter().try_fold(1_usize, |all, &n| all.checked_mul(n));
        if cells != Some(values.len()) || values.is_empty() {
            return Err(GainError::InvalidParameter(format!(
                "a grid of {counts:?} cells got {} values",
                values.len()
            )));
        }
        if !values.iter().all(|v| v.is_finite()) {
            return Err(GainError::InvalidParameter("a grid value is not finite".into()));
        }
        Ok(Self {
            corner,
            cell,
            counts,
            values,
        })
    }

    /// The same box with the values of `shape` at the cell centres.
    ///
    /// # Errors
    /// As [`Self::new`].
    pub fn sampled(corner: Vec3, cell: Vec3, counts: [usize; 3], mut shape: impl FnMut(&Vec3) -> f64) -> Result<Self> {
        let mut values = Vec::new();
        for k in 0..counts[2] {
            for j in 0..counts[1] {
                for i in 0..counts[0] {
                    #[allow(clippy::cast_precision_loss)]
                    let steps = Vec3::new(i as f64 + 0.5, j as f64 + 0.5, k as f64 + 0.5);
                    values.push(shape(&(corner + cell.component_mul(&steps))));
                }
            }
        }
        Self::new(corner, cell, counts, values)
    }

    /// The corner with the smallest coordinates.
    #[must_use]
    pub fn corner(&self) -> Vec3 {
        self.corner
    }

    /// Size of one cell.
    #[must_use]
    pub fn cell(&self) -> Vec3 {
        self.cell
    }

    /// Cells along `x`, `y` and `z`.
    #[must_use]
    pub fn counts(&self) -> [usize; 3] {
        self.counts
    }

    /// The values, `x` fastest.
    #[must_use]
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// The values, to change in place.
    pub(crate) fn values_mut(&mut self) -> &mut [f64] {
        &mut self.values
    }

    /// The value at a point; zero outside the box.
    #[must_use]
    pub fn at(&self, point: &Vec3) -> f64 {
        self.index_at(point).map_or(0.0, |i| self.values[i])
    }

    fn index_at(&self, point: &Vec3) -> Option<usize> {
        let mut at = [0_usize; 3];
        for axis in 0..3 {
            let step = ((point[axis] - self.corner[axis]) / self.cell[axis]).floor();
            #[allow(clippy::cast_precision_loss)]
            let inside = step >= 0.0 && step < self.counts[axis] as f64;
            if !inside {
                return None;
            }
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            {
                at[axis] = step as usize;
            }
        }
        Some(at[0] + self.counts[0] * (at[1] + self.counts[1] * at[2]))
    }

    /// Calls `visit(cell, length in mm)` for every cell the line passes, in
    /// order.
    pub(crate) fn walk(&self, from: &Vec3, to: &Vec3, mut visit: impl FnMut(usize, f64)) {
        let run = to - from;
        let length = run.norm();
        // Per axis: the next wall ahead and the step to the one after. A wall's
        // place comes from its number each time, so nothing accumulates.
        let mut next = [0.0_f64; 3];
        let mut step = [0.0_f64; 3];
        for axis in 0..3 {
            let at = (from[axis] - self.corner[axis]) / self.cell[axis];
            if run[axis] > 0.0 {
                (next[axis], step[axis]) = (at.floor() + 1.0, 1.0);
            } else if run[axis] < 0.0 {
                (next[axis], step[axis]) = (at.ceil() - 1.0, -1.0);
            }
            // Skip what lies in front of the box.
            #[allow(clippy::cast_precision_loss)]
            let count = self.counts[axis] as f64;
            if step[axis] > 0.0 {
                next[axis] = next[axis].max(0.0);
            } else if step[axis] < 0.0 {
                next[axis] = next[axis].min(count);
            }
        }
        let wall = |axis: usize, number: f64| {
            if run[axis] == 0.0 {
                f64::INFINITY
            } else {
                (self.corner[axis] + number * self.cell[axis] - from[axis]) / run[axis]
            }
        };
        let mut here = 0.0;
        while here < 1.0 {
            let ahead: [f64; 3] = core::array::from_fn(|axis| wall(axis, next[axis]));
            let nearest = ahead.iter().copied().fold(1.0, f64::min).max(here);
            if nearest > here
                && let Some(cell) = self.index_at(&(from + run * (0.5 * (here + nearest))))
            {
                visit(cell, (nearest - here) * length);
            }
            for axis in 0..3 {
                if ahead[axis] <= nearest {
                    next[axis] += step[axis];
                }
            }
            // Past the last wall of an axis the line is outside for good.
            #[allow(clippy::cast_precision_loss)]
            let left = (0..3).any(|axis| {
                (step[axis] > 0.0 && next[axis] > self.counts[axis] as f64) || (step[axis] < 0.0 && next[axis] < 0.0)
            });
            if left {
                break;
            }
            here = nearest;
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn the_quadrature_rules_have_their_degree() {
        // Kronrod's 15 points are exact to degree 22, Gauss's 7 to 13.
        for degree in 0..=22 {
            let (value, error) = panel(&|x: f64| x.powi(degree), 0.0, 1.0);
            assert!((value - 1.0 / f64::from(degree + 1)).abs() < 1e-16 * 4.0, "{degree}");
            assert_eq!(error < 1e-15, degree <= 13 || error < 1e-15, "{degree}");
            if degree <= 13 {
                assert!(error < 1e-15, "{degree}: {error}");
            }
        }
    }

    #[test]
    fn erf_agrees_with_known_values_and_across_its_switch() {
        // Abramowitz & Stegun, table 7.1.
        assert!((erf(0.5) - 0.520_499_877_8).abs() < 1e-10);
        assert!((erf(1.0) - 0.842_700_792_9).abs() < 1e-10);
        assert!((erf(2.0) - 0.995_322_265_0).abs() < 1e-10);
        assert_eq!(erf(-1.0), -erf(1.0));
        let (below, above) = (erfcx(2.5 - 1e-12), erfcx(2.5));
        assert!((below - above).abs() < 1e-12 * above, "{below} {above}");
    }

    #[test]
    fn the_error_function_form_is_the_quadrature() {
        let mut met = 0;
        for i in 0..4000_u32 {
            // A fixed spread of exponents, peaks inside and far outside.
            let part = |k: u32| f64::from(i.wrapping_mul(2_654_435_761).wrapping_add(k * 40_503) % 1000) / 1000.0;
            let (q, h, c) = (10f64.powf(3.0 * part(1) - 2.0), 12.0 * part(2) - 6.0, part(3));
            let length = 0.1 + 12.0 * part(4);
            let Some(closed) = gaussian(q, h, c, length) else {
                continue;
            };
            met += 1;
            let f = |s: f64| (-((q * s + h) * s + c)).exp();
            let peak = (-0.5 * h / q).clamp(0.0, length);
            let numeric = adaptive(&f, &[0.0, peak, length].map(|s| s)).value;
            assert!(
                (closed - numeric).abs() < 2e-12 * numeric,
                "{q} {h} {c} {length}: {closed} {numeric}"
            );
        }
        assert!(met > 1000, "{met}");
    }

    #[test]
    fn a_line_through_a_grid_visits_every_cell_once() {
        let grid =
            VoxelGrid::sampled(Vec3::new(-1.0, -1.0, 0.0), Vec3::new(0.5, 0.5, 1.0), [4, 4, 3], |p| p.x).unwrap();
        // From outside to outside along a skew line; the length inside is known.
        let (from, to) = (Vec3::new(-0.8, -0.9, -2.0), Vec3::new(0.7, 0.6, 5.0));
        let mut seen = Vec::new();
        let mut inside = 0.0;
        grid.walk(&from, &to, |cell, mm| {
            assert!(mm > 0.0);
            seen.push(cell);
            inside += mm;
        });
        assert!((inside - (to - from).norm() * 3.0 / 7.0).abs() < 1e-13);
        let count = seen.len();
        seen.dedup();
        assert_eq!(seen.len(), count);
        // Backwards it is the same cells the other way round.
        let mut back = Vec::new();
        grid.walk(&to, &from, |cell, _| back.push(cell));
        back.reverse();
        assert_eq!(back, seen);
        // Along the walls and past the box.
        let mut mm = 0.0;
        grid.walk(&Vec3::new(0.0, 0.0, -1.0), &Vec3::new(0.0, 0.0, 9.0), |_, l| mm += l);
        assert!((mm - 3.0).abs() < 1e-14);
        grid.walk(
            &Vec3::new(3.0, 0.0, -1.0),
            &Vec3::new(3.0, 0.0, 9.0),
            |_, _| unreachable!(),
        );
    }

    #[test]
    fn bad_shapes_are_refused() {
        let hat = |radius_mm| Across::TopHat {
            radius_mm,
            centre_mm: [0.0; 2],
        };
        assert!(Pump::shape(hat(0.0), Along::Flat).is_err());
        assert!(Pump::shape(hat(f64::NAN), Along::Flat).is_err());
        let bell = |order| Across::SuperGaussian {
            radius_mm: 1.0,
            order,
            centre_mm: [0.0; 2],
        };
        assert!(Pump::shape(bell(0.5), Along::Flat).is_err());
        let along = |direction| Along::BeerLambert {
            absorption_per_mm: 0.1,
            direction,
            entrance_mm: Vec3::zeros(),
        };
        assert!(Pump::shape(Across::Flat, along(Vec3::zeros())).is_err());
        assert!(Pump::shape(Across::Flat, along(Vec3::new(0.0, 0.0, 7.0))).is_ok());
        let unit = Vec3::new(1.0, 1.0, 1.0);
        assert!(VoxelGrid::new(Vec3::zeros(), unit, [2, 1, 1], vec![1.0]).is_err());
        assert!(VoxelGrid::new(Vec3::zeros(), Vec3::zeros(), [1, 1, 1], vec![1.0]).is_err());
        assert!(VoxelGrid::new(Vec3::zeros(), unit, [1, 1, 1], vec![f64::NAN]).is_err());
        assert!(VoxelGrid::new(Vec3::zeros(), unit, [0, 1, 1], vec![]).is_err());
    }
}
