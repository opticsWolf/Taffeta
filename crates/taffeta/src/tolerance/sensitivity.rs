//! One error at a time: which tolerance matters, and what they add up to.

use rayon::prelude::*;

use super::metric::{Evaluation, Measured, Prepared};
use super::model::ToleranceModel;
use crate::Result;

/// The effect of one component of one tolerance.
#[derive(Debug, Clone, PartialEq)]
pub struct Sensitivity {
    /// Index into [`ToleranceModel::tolerances`].
    pub tolerance: usize,
    /// Which component of it, for a tilt or an oriented form error.
    pub component: usize,
    /// The build with only this error, at its lower limit. `None` if it could
    /// not be measured.
    pub at_minus: Option<Measured>,
    /// The same at its upper limit.
    pub at_plus: Option<Measured>,
    minus: f64,
    plus: f64,
    centre: f64,
    std_dev: f64,
}

/// What the sensitivities predict for a random build.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RssPrediction {
    /// Expected value: nominal, plus band centres off zero, plus the curvature
    /// of the metric.
    pub mean: f64,
    /// Standard deviation: the root sum of squares of each error's own. It only
    /// holds the linear part of each error.
    pub std_dev: f64,
    /// Root sum of squares of the largest change each error makes at a limit.
    pub change_at_limits: f64,
}

/// The scale a metric is added up on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Scale {
    /// The metric itself.
    Plain,
    /// Its square. An RMS figure is the length of an error vector, and small
    /// errors add as vectors, so its square is a quadratic form in them.
    Squared,
}

impl Scale {
    /// A value on this scale. It rises with the value, also below zero.
    pub(crate) fn of(self, value: f64) -> f64 {
        match self {
            Self::Plain => value,
            Self::Squared => value * value.abs(),
        }
    }
}

/// What one tolerance does to the distribution of a metric.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Effect {
    pub(crate) shift: f64,
    pub(crate) variance: f64,
}

/// The one-at-a-time pass over a model.
#[derive(Debug, Clone, PartialEq)]
pub struct SensitivityReport {
    /// The nominal build.
    pub nominal: Measured,
    /// One entry per component, in the order of the model's error list.
    pub entries: Vec<Sensitivity>,
}

impl Sensitivity {
    /// The metric's change from nominal at the lower and upper limit. A limit
    /// that could not be measured changes it without bound.
    fn changes(&self, metric: usize, nominal: f64) -> [f64; 2] {
        [&self.at_minus, &self.at_plus].map(|measured| {
            measured
                .as_ref()
                .map_or(f64::INFINITY, |measured| measured.values[metric] - nominal)
        })
    }

    /// The expected shift and the variance that this error alone gives the metric,
    /// from the parabola through both limits and nominal. Unbounded when a limit
    /// could not be measured.
    fn effect(&self, metric: usize, nominal: f64, scale: Scale) -> Effect {
        let value = |measured: &Option<Measured>| Some(scale.of(measured.as_ref()?.values[metric]));
        let (Some(at_minus), Some(at_plus)) = (value(&self.at_minus), value(&self.at_plus)) else {
            return Effect {
                shift: f64::INFINITY,
                variance: f64::INFINITY,
            };
        };
        let nominal = scale.of(nominal);
        let (slope, bend) = self.fit(at_minus - nominal, at_plus - nominal);
        let (centre, spread) = (self.centre, self.std_dev);
        Effect {
            shift: slope * centre + bend * (centre * centre + spread * spread),
            variance: ((slope + 2.0 * bend * centre) * spread).powi(2),
        }
    }

    /// Slope and half the second derivative of the metric at nominal, from the
    /// parabola through both limits and nominal.
    fn parabola(&self, metric: usize, nominal: f64) -> (f64, f64) {
        let [at_minus, at_plus] = self.changes(metric, nominal);
        self.fit(at_minus, at_plus)
    }

    /// Slope and half the second derivative from the changes at both limits.
    fn fit(&self, at_minus: f64, at_plus: f64) -> (f64, f64) {
        let (a, b) = (self.minus, self.plus);
        if a == 0.0 || b == 0.0 {
            // A band that starts at nominal has two points, so a line.
            return if b == 0.0 {
                (at_minus / a, 0.0)
            } else {
                (at_plus / b, 0.0)
            };
        }
        let bend = (at_plus / b - at_minus / a) / (b - a);
        (at_plus / b - bend * b, bend)
    }
}

impl SensitivityReport {
    /// Measures every error of the model alone, at both of its limits.
    ///
    /// # Errors
    /// When the nominal system cannot be measured.
    pub fn run(model: &ToleranceModel, evaluation: &Evaluation) -> Result<Self> {
        Ok(Self::with(model, &evaluation.prepare(model.nominal())?))
    }

    pub(crate) fn with(model: &ToleranceModel, prepared: &Prepared) -> Self {
        let mut plan = Vec::with_capacity(model.components());
        for (tolerance, item) in model.tolerances().iter().enumerate() {
            for (component, std_dev) in item.std_devs().into_iter().enumerate() {
                plan.push((tolerance, component, std_dev));
            }
        }
        let alone = |slot: usize, error: f64| -> Option<Measured> {
            let mut errors = vec![0.0; plan.len()];
            errors[slot] = error;
            let build = model.system(&errors).ok()?;
            prepared.measure(model.nominal(), build).ok()
        };
        let entries = plan
            .par_iter()
            .enumerate()
            .map(|(slot, &(tolerance, component, std_dev))| {
                let item = &model.tolerances()[tolerance];
                Sensitivity {
                    tolerance,
                    component,
                    at_minus: alone(slot, item.minus),
                    at_plus: alone(slot, item.plus),
                    minus: item.minus,
                    plus: item.plus,
                    centre: item.centre(),
                    std_dev,
                }
            })
            .collect();
        Self {
            nominal: prepared.nominal.clone(),
            entries,
        }
    }

    /// The tolerances by the largest change they make to one metric at a limit,
    /// largest first, with that change.
    ///
    /// # Panics
    /// If `metric` is not an index into the evaluation's metrics.
    #[must_use]
    pub fn ranking(&self, metric: usize) -> Vec<(usize, f64)> {
        let nominal = self.nominal.values[metric];
        let mut largest: Vec<(usize, f64)> = Vec::new();
        for entry in &self.entries {
            let change = entry
                .changes(metric, nominal)
                .into_iter()
                .fold(0.0, |a: f64, b| a.max(b.abs()));
            match largest.last_mut() {
                Some((tolerance, sum)) if *tolerance == entry.tolerance => *sum = sum.max(change),
                _ => largest.push((entry.tolerance, change)),
            }
        }
        largest.sort_by(|a, b| b.1.total_cmp(&a.1));
        largest
    }

    /// The tolerances by their share in all metrics together, largest first.
    /// This is the order in which they are given Sobol dimensions.
    #[must_use]
    pub fn order(&self) -> Vec<usize> {
        let count = self.entries.last().map_or(0, |entry| entry.tolerance + 1);
        let mut shares = vec![0.0; count];
        for metric in 0..self.nominal.values.len() {
            let ranking = self.ranking(metric);
            let total: f64 = ranking.iter().map(|(_, change)| change * change).sum();
            for (tolerance, change) in ranking {
                shares[tolerance] += if change.is_infinite() {
                    f64::INFINITY
                } else if total > 0.0 {
                    change * change / total
                } else {
                    0.0
                };
            }
        }
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by(|&a, &b| shares[b].total_cmp(&shares[a]));
        order
    }

    /// The effect of each of `tolerances` errors on one metric.
    pub(crate) fn effects(&self, tolerances: usize, metric: usize, scale: Scale) -> Vec<Effect> {
        let mut effects = vec![Effect::default(); tolerances];
        for entry in &self.entries {
            let own = entry.effect(metric, self.nominal.values[metric], scale);
            effects[entry.tolerance].shift += own.shift;
            effects[entry.tolerance].variance += own.variance;
        }
        effects
    }

    /// Adds the sensitivities up into a prediction for one metric.
    ///
    /// # Panics
    /// If `metric` is not an index into the evaluation's metrics.
    #[must_use]
    pub fn rss(&self, metric: usize) -> RssPrediction {
        let nominal = self.nominal.values[metric];
        let (mut mean, mut variance, mut limits) = (nominal, 0.0, 0.0);
        for entry in &self.entries {
            let (slope, bend) = entry.parabola(metric, nominal);
            let (centre, spread) = (entry.centre, entry.std_dev);
            mean += slope * centre + bend * (centre * centre + spread * spread);
            variance += ((slope + 2.0 * bend * centre) * spread).powi(2);
        }
        for (_, change) in self.ranking(metric) {
            limits += change * change;
        }
        RssPrediction {
            mean,
            std_dev: variance.sqrt(),
            change_at_limits: limits.sqrt(),
        }
    }
}
