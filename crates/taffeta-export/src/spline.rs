//! Cubic B-splines through sampled curves and height fields.
//!
//! The parameter runs from 0 to 1. The samples lie at equal steps, and the
//! knots are the samples without the second and the last but one ("not a
//! knot"), so no slope at the ends has to be known. The error falls with the
//! fourth power of the step.

use nalgebra::DMatrix;

/// The fewest poles of a spline here.
pub(crate) const FEWEST: usize = 9;

/// The knots of a spline with `poles` poles, each as often as it counts.
pub(crate) fn knots(poles: usize) -> Vec<f64> {
    let last = (poles - 1) as f64;
    let mut knots = vec![0.0; 4];
    knots.extend((2..poles - 2).map(|j| j as f64 / last));
    knots.extend([1.0; 4]);
    knots
}

/// The next finer count of poles. It keeps every sample.
pub(crate) fn finer(poles: usize) -> usize {
    2 * poles - 1
}

/// The first of the four poles that reach `t`, and their weights.
fn weights(knots: &[f64], t: f64) -> (usize, [f64; 4]) {
    let poles = knots.len() - 4;
    let span = (knots.partition_point(|&k| k <= t).max(4) - 1).min(poles - 1);
    // Cox and de Boor, without the terms that are zero.
    let mut n = [1.0, 0.0, 0.0, 0.0];
    for degree in 1..4 {
        let mut saved = 0.0;
        for r in 0..degree {
            let (right, left) = (knots[span + r + 1], knots[span + 1 + r - degree]);
            let share = n[r] / (right - left);
            n[r] = saved + (right - t) * share;
            saved = (t - left) * share;
        }
        n[degree] = saved;
    }
    (span - 3, n)
}

/// The poles of the splines through the columns of `samples`.
///
/// The matrix of the samples is banded and totally positive, so elimination
/// without pivoting is stable (de Boor, A Practical Guide to Splines, XIII).
fn solve(mut samples: DMatrix<f64>) -> DMatrix<f64> {
    let poles = samples.nrows();
    let knots = knots(poles);
    // Entry (row, column) at [row][column + 3 - row].
    let mut band = vec![[0.0; 7]; poles];
    for (row, entries) in band.iter_mut().enumerate() {
        let (first, w) = weights(&knots, row as f64 / (poles - 1) as f64);
        for (k, value) in w.into_iter().enumerate() {
            // A weight outside the band is zero at a sample.
            if let Some(entry) = (first + k + 3).checked_sub(row).and_then(|at| entries.get_mut(at)) {
                *entry = value;
            }
        }
    }
    for k in 0..poles {
        for row in k + 1..(k + 4).min(poles) {
            let factor = band[row][k + 3 - row] / band[k][3];
            if factor == 0.0 {
                continue;
            }
            for column in k..(k + 4).min(poles) {
                band[row][column + 3 - row] -= factor * band[k][column + 3 - k];
            }
            for c in 0..samples.ncols() {
                samples[(row, c)] -= factor * samples[(k, c)];
            }
        }
    }
    for k in (0..poles).rev() {
        for c in 0..samples.ncols() {
            let known: f64 = (k + 1..(k + 4).min(poles))
                .map(|column| band[k][column + 3 - k] * samples[(column, c)])
                .sum();
            samples[(k, c)] = (samples[(k, c)] - known) / band[k][3];
        }
    }
    samples
}

/// A curve in `N` dimensions.
#[derive(Debug, Clone)]
pub(crate) struct Curve<const N: usize> {
    pub(crate) poles: Vec<[f64; N]>,
}

impl<const N: usize> Curve<N> {
    /// The curve through `at(t)`, or `None` where that is undefined.
    pub(crate) fn through(poles: usize, at: impl Fn(f64) -> Option<[f64; N]>) -> Option<Self> {
        let samples: Vec<[f64; N]> = (0..poles)
            .map(|j| at(j as f64 / (poles - 1) as f64))
            .collect::<Option<_>>()?;
        let solved = solve(DMatrix::from_fn(poles, N, |j, c| samples[j][c]));
        let poles = (0..poles).map(|j| std::array::from_fn(|c| solved[(j, c)])).collect();
        Some(Self { poles })
    }

    pub(crate) fn at(&self, t: f64) -> [f64; N] {
        let (first, w) = weights(&knots(self.poles.len()), t);
        std::array::from_fn(|c| (0..4).map(|k| w[k] * self.poles[first + k][c]).sum())
    }
}

/// Parameters between the samples of `poles` poles, where the error is largest.
pub(crate) fn between(poles: usize) -> impl Iterator<Item = f64> + Clone {
    let last = (poles - 1) as f64;
    (0..poles - 1).flat_map(move |j| [0.2, 0.5].map(|part| (j as f64 + part) / last))
}

/// A height over a rectangle: `x` and `y` run evenly with the two parameters.
#[derive(Debug, Clone)]
pub(crate) struct Patch {
    /// The rectangle, as two corners.
    pub(crate) from: [f64; 2],
    pub(crate) to: [f64; 2],
    /// The heights of the poles, a row for each step in `x`.
    pub(crate) heights: DMatrix<f64>,
}

impl Patch {
    /// The patch through `height(x, y)`, or `None` where that is undefined.
    pub(crate) fn through(
        from: [f64; 2],
        to: [f64; 2],
        poles: [usize; 2],
        height: impl Fn(f64, f64) -> Option<f64>,
    ) -> Option<Self> {
        let at = |axis: usize, j: usize| {
            let share = j as f64 / (poles[axis] - 1) as f64;
            from[axis] * (1.0 - share) + to[axis] * share
        };
        let mut samples = DMatrix::zeros(poles[0], poles[1]);
        for i in 0..poles[0] {
            for j in 0..poles[1] {
                samples[(i, j)] = height(at(0, i), at(1, j)).filter(|z| z.is_finite())?;
            }
        }
        let along_x = solve(samples);
        let heights = solve(along_x.transpose()).transpose();
        Some(Self { from, to, heights })
    }

    /// The pole `(i, j)`. Along `x` and `y` the poles are the means of three
    /// knots, which makes both run evenly.
    pub(crate) fn pole(&self, i: usize, j: usize) -> [f64; 3] {
        let place = |axis: usize, count: usize, at: usize| {
            let k = knots(count);
            let share = (k[at + 1] + k[at + 2] + k[at + 3]) / 3.0;
            self.from[axis] * (1.0 - share) + self.to[axis] * share
        };
        [
            place(0, self.heights.nrows(), i),
            place(1, self.heights.ncols(), j),
            self.heights[(i, j)],
        ]
    }

    /// The largest value of `error(x, y, z)` between the samples.
    pub(crate) fn largest(&self, error: impl Fn(f64, f64, f64) -> f64) -> f64 {
        let row = |axis: usize, count: usize| -> Vec<(f64, usize, [f64; 4])> {
            let knots = knots(count);
            between(count)
                .map(|t| {
                    let (first, w) = weights(&knots, t);
                    (self.from[axis] * (1.0 - t) + self.to[axis] * t, first, w)
                })
                .collect()
        };
        let (rows, columns) = (row(0, self.heights.nrows()), row(1, self.heights.ncols()));
        let mut largest = 0.0_f64;
        for (x, first, wx) in &rows {
            for (y, start, wy) in &columns {
                let mut z = 0.0;
                for (i, a) in wx.iter().enumerate() {
                    for (j, b) in wy.iter().enumerate() {
                        z += a * b * self.heights[(first + i, start + j)];
                    }
                }
                let off = error(*x, *y, z);
                // A result that is not a number is no fit.
                largest = if off.is_nan() { f64::INFINITY } else { largest.max(off) };
            }
        }
        largest
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cubic_comes_back_exactly_and_a_sine_to_fourth_order() {
        let cubic = |t: f64| 2.0 - t + 3.0 * t * t - 5.0 * t * t * t;
        let curve = Curve::through(FEWEST, |t| Some([cubic(t)])).unwrap_or(Curve { poles: Vec::new() });
        for t in between(40).chain([0.0, 1.0]) {
            assert!((curve.at(t)[0] - cubic(t)).abs() < 1e-14, "{t}");
        }
        let error = |poles: usize| {
            let curve = Curve::through(poles, |t| Some([(6.0 * t).sin()])).unwrap_or(Curve { poles: Vec::new() });
            between(poles)
                .map(|t| (curve.at(t)[0] - (6.0 * t).sin()).abs())
                .fold(0.0, f64::max)
        };
        let ratio = error(33) / error(65);
        assert!((12.0..24.0).contains(&ratio), "{ratio}");
    }

    #[test]
    fn a_patch_keeps_products_of_cubics_and_places_its_poles() {
        let height = |x: f64, y: f64| x * x * x * y - 2.0 * x * y * y + 0.5;
        let patch = Patch::through([-2.0, 1.0], [3.0, 4.0], [9, 17], |x, y| Some(height(x, y)));
        let Some(patch) = patch else {
            panic!("no patch");
        };
        assert!(patch.largest(|x, y, z| (z - height(x, y)).abs()) < 1e-12);
        assert_eq!(patch.pole(0, 0)[..2], [-2.0, 1.0]);
        assert_eq!(patch.pole(8, 16)[..2], [3.0, 4.0]);
        assert!(Patch::through([0.0; 2], [1.0; 2], [9, 9], |_, _| None).is_none());
    }
}
