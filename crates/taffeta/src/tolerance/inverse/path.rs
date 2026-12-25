//! The one path of budgets from loose to tight, and what to expect along it.
//!
//! The path must not know the target. Then a looser target can only stop earlier
//! on it, and every single tolerance is at least as loose there.

use super::ladder::StandardValues;
use crate::tolerance::metric::Metric;
use crate::tolerance::model::{Tolerance, ToleranceKind};
use crate::tolerance::monte_carlo::Requirement;
use crate::tolerance::sensitivity::{Effect, Scale, SensitivityReport};

/// How many standard deviations count next to the mean shift when tolerances
/// are weighed against each other: the 90 % point of a normal distribution. It
/// is fixed, because the path may not depend on the required yield.
const SPREAD_WEIGHT: f64 = 1.281_551_565_544_6;

/// One tolerance the path may change.
#[derive(Debug, Clone)]
pub(super) struct Rung {
    /// Allowed values, loosest first.
    pub(super) values: Vec<f64>,
    /// Which of them the sensitivities were measured at.
    pub(super) measured_at: usize,
    pub(super) cost: f64,
    pub(super) standard: &'static StandardValues,
    /// The model's tolerances it sets.
    pub(super) members: Vec<usize>,
}

/// A metric with a requirement, and every tolerance's effect on it.
#[derive(Debug, Clone)]
pub(super) struct Figure {
    scale: Scale,
    requirement: Requirement,
    nominal: f64,
    effects: Vec<Effect>,
    /// The symmetry of the aberration each tolerance makes.
    symmetries: Vec<usize>,
}

/// Errors of one symmetry make the same kind of aberration and add up as
/// amplitudes: round errors, tilts and decenters (coma), irregularity
/// (astigmatism).
const SYMMETRIES: usize = 3;

fn symmetry(kind: ToleranceKind) -> usize {
    match kind {
        ToleranceKind::Tilt
        | ToleranceKind::Decenter
        | ToleranceKind::MountTilt
        | ToleranceKind::MountDecenter
        | ToleranceKind::CementWedge => 1,
        ToleranceKind::Irregularity | ToleranceKind::Roll => 2,
        _ => 0,
    }
}

/// The figures that carry a requirement.
pub(super) fn figures(
    report: &SensitivityReport,
    metrics: &[Metric],
    requirements: &[Option<Requirement>],
    tolerances: &[Tolerance],
) -> Vec<Figure> {
    figures_on(report, metrics, requirements, tolerances, scale_of)
}

/// The same with another choice of scale.
pub(super) fn figures_on(
    report: &SensitivityReport,
    metrics: &[Metric],
    requirements: &[Option<Requirement>],
    tolerances: &[Tolerance],
    scale_of: impl Fn(&Metric) -> Scale,
) -> Vec<Figure> {
    let mut figures = Vec::new();
    for (index, (metric, requirement)) in metrics.iter().zip(requirements).enumerate() {
        if let Some(requirement) = *requirement {
            let scale = scale_of(metric);
            figures.push(Figure {
                scale,
                requirement,
                nominal: scale.of(report.nominal.values[index]),
                effects: report.effects(tolerances.len(), index, scale),
                symmetries: tolerances.iter().map(|tolerance| symmetry(tolerance.kind)).collect(),
            });
        }
    }
    figures
}

/// RMS figures and the boresight are lengths of vectors that errors add to.
pub(super) fn scale_of(metric: &Metric) -> Scale {
    match metric {
        Metric::RmsSpot { .. } | Metric::RmsWavefront { .. } | Metric::Boresight { .. } => Scale::Squared,
        Metric::Mtf { .. } | Metric::FocalLength { .. } | Metric::BackFocus { .. } => Scale::Plain,
    }
}

impl Figure {
    /// Forgets the mean shifts, which leaves the plain linear RSS.
    #[cfg(test)]
    pub(super) fn drop_shift(&mut self) {
        self.effects.iter_mut().for_each(|effect| effect.shift = 0.0);
    }

    /// The part of a mean shift that works against the requirement.
    fn harm(&self, shift: f64) -> f64 {
        match self.requirement {
            Requirement::AtMost(_) => shift.max(0.0),
            Requirement::AtLeast(_) => (-shift).max(0.0),
            Requirement::Between(..) => shift.abs(),
        }
    }

    /// Each tolerance's share of the change that a build near the 90 % point
    /// sees. The shares add up to one, unless nothing changes the figure.
    pub(super) fn shares(&self) -> Vec<f64> {
        let spread = self.effects.iter().map(|effect| effect.variance).sum::<f64>().sqrt();
        self.normalised(SPREAD_WEIGHT / spread)
    }

    /// How fast the figure at the 90 % point worsens with the square of each
    /// tolerance, normalised.
    fn weights(&self) -> Vec<f64> {
        let spread = self.effects.iter().map(|effect| effect.variance).sum::<f64>().sqrt();
        self.normalised(0.5 * SPREAD_WEIGHT / spread)
    }

    fn normalised(&self, per_variance: f64) -> Vec<f64> {
        let parts: Vec<f64> = self
            .effects
            .iter()
            .map(|effect| {
                let spread = if effect.variance > 0.0 {
                    per_variance * effect.variance
                } else {
                    0.0
                };
                self.harm(effect.shift) + spread
            })
            .collect();
        let unbounded = parts.iter().filter(|part| !part.is_finite()).count();
        if unbounded > 0 {
            // A tolerance that breaks the system outweighs every other.
            let share = 1.0 / unbounded as f64;
            return parts
                .iter()
                .map(|part| if part.is_finite() { 0.0 } else { share })
                .collect();
        }
        let total: f64 = parts.iter().sum();
        if total > 0.0 {
            parts.into_iter().map(|part| part / total).collect()
        } else {
            parts
        }
    }

    /// Mean and variance on the figure's scale, with every effect multiplied by
    /// `factors`.
    ///
    /// The mean shift is the expected square of an aberration. The two amplitudes
    /// of a coma or an astigmatism are close to normal when several surfaces add
    /// to them, and the square then has a variance equal to its mean squared.
    pub(super) fn moments(&self, factors: &[f64]) -> (f64, f64) {
        let (mut mean, mut variance) = (self.nominal, self.squares(factors));
        for (effect, factor) in self.effects.iter().zip(factors) {
            mean += effect.shift * factor;
            variance += effect.variance * factor;
        }
        (mean, variance)
    }

    /// The part of the variance that comes from the squares of aberrations.
    pub(super) fn squares(&self, factors: &[f64]) -> f64 {
        let mut shifts = [0.0; SYMMETRIES];
        for ((effect, &symmetry), factor) in self.effects.iter().zip(&self.symmetries).zip(factors) {
            shifts[symmetry] += effect.shift * factor;
        }
        shifts.iter().map(|shift| shift * shift).sum()
    }

    /// The expected share of passing builds, when the figure is taken as normal
    /// on its scale.
    fn expected_yield(&self, factors: &[f64]) -> f64 {
        let (mean, variance) = self.moments(factors);
        if !(mean.is_finite() && variance.is_finite()) {
            return 0.0;
        }
        let below = |limit: f64| {
            let distance = self.scale.of(limit) - mean;
            if variance > 0.0 {
                normal_cdf(distance / variance.sqrt())
            } else {
                f64::from(u8::from(distance >= 0.0))
            }
        };
        match self.requirement {
            Requirement::AtMost(limit) => below(limit),
            Requirement::AtLeast(limit) => 1.0 - below(limit),
            Requirement::Between(low, high) => (below(high) - below(low)).max(0.0),
        }
    }
}

/// How much larger than measured the square of each tolerance is.
pub(super) fn factors(rungs: &[Rung], levels: &[usize], tolerances: usize) -> Vec<f64> {
    let mut factors = vec![1.0; tolerances];
    for (rung, &level) in rungs.iter().zip(levels) {
        for &member in &rung.members {
            factors[member] = (rung.values[level] / rung.values[rung.measured_at]).powi(2);
        }
    }
    factors
}

/// The normal distribution function, which stays inside 0 to 1 far out.
fn normal_cdf(x: f64) -> f64 {
    if x.abs() > 8.0 {
        f64::from(u8::from(x > 0.0))
    } else {
        crate::tolerance::distribution::normal_cdf(x)
    }
}

/// The path: which tolerance goes one value tighter at each step.
#[derive(Debug, Clone)]
pub(super) struct Path {
    steps: Vec<usize>,
}

impl Path {
    /// Orders the steps by what they gain for what they cost, best first.
    ///
    /// A tolerance t costs weight · reference / t, and its share of the figure
    /// grows with t². Along a ladder the gain per cost falls, so the order never
    /// asks for a step before the one it follows. Taking every step above some
    /// gain per cost is the cheapest way to that total. The rank of a step
    /// depends on its own tolerance and on sensitivities only, so another cost
    /// weight moves the steps of that tolerance and leaves the rest in order.
    pub(super) fn new(rungs: &[Rung], figures: &[Figure], tolerances: usize) -> Self {
        let mut weights = vec![0.0; tolerances];
        for figure in figures {
            for (sum, weight) in weights.iter_mut().zip(figure.weights()) {
                *sum += weight;
            }
        }
        let mut steps: Vec<(f64, usize)> = Vec::new();
        for (index, rung) in rungs.iter().enumerate() {
            let weight: f64 = rung.members.iter().map(|&member| weights[member]).sum();
            let measured = rung.values[rung.measured_at];
            for pair in rung.values.windows(2) {
                let gain = weight * (pair[0].powi(2) - pair[1].powi(2)) / measured.powi(2);
                let price = rung.cost * rung.standard.reference * (1.0 / pair[1] - 1.0 / pair[0]);
                steps.push((gain / price, index));
            }
        }
        // Stable, so equal steps keep the order of the document.
        steps.sort_by(|a, b| b.0.total_cmp(&a.0));
        Self {
            steps: steps.into_iter().map(|(_, index)| index).collect(),
        }
    }

    /// The last position, where every tolerance is at its tightest value.
    pub(super) fn end(&self) -> usize {
        self.steps.len()
    }

    /// Which value of its ladder each rung has at a position.
    pub(super) fn levels(&self, rungs: usize, position: usize) -> Vec<usize> {
        let mut levels = vec![0; rungs];
        for &step in &self.steps[..position] {
            levels[step] += 1;
        }
        levels
    }

    /// The expected yield at every position. Several figures are taken as
    /// independent.
    pub(super) fn expected_yields(&self, rungs: &[Rung], figures: &[Figure], tolerances: usize) -> Vec<f64> {
        let mut levels = vec![0; rungs.len()];
        let mut expected = Vec::with_capacity(self.steps.len() + 1);
        for position in 0..=self.steps.len() {
            if position > 0 {
                levels[self.steps[position - 1]] += 1;
            }
            let factors = factors(rungs, &levels, tolerances);
            expected.push(figures.iter().map(|figure| figure.expected_yield(&factors)).product());
        }
        expected
    }
}
