//! Many random builds, and what share of them is good enough.

use std::fmt;

use rayon::prelude::*;
use taffeta_core::sampling::{MAX_SOBOL_DIMS, Sequence};

use super::metric::{Evaluation, Measured, Prepared};
use super::model::ToleranceModel;
use super::sensitivity::SensitivityReport;
use super::statistics::{Interval, batch_standard_error, percentile_interval, wilson_interval};
use crate::{Error, Result};

/// What a metric must do for a build to pass.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Requirement {
    /// At most this value.
    AtMost(f64),
    /// At least this value.
    AtLeast(f64),
    /// Between two values, both allowed.
    Between(f64, f64),
}

impl Requirement {
    /// Whether a value meets it.
    #[must_use]
    pub fn is_met(self, value: f64) -> bool {
        match self {
            Self::AtMost(limit) => value <= limit,
            Self::AtLeast(limit) => value >= limit,
            Self::Between(low, high) => (low..=high).contains(&value),
        }
    }
}

impl fmt::Display for Requirement {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::AtMost(limit) => write!(f, "at most {limit}"),
            Self::AtLeast(limit) => write!(f, "at least {limit}"),
            Self::Between(low, high) => write!(f, "between {low} and {high}"),
        }
    }
}

/// A Monte Carlo run over the tolerances of a model.
#[derive(Debug, Clone)]
pub struct MonteCarlo {
    /// Number of builds, a multiple of `batches`.
    pub trials: usize,
    /// Independent scrambles of the sequence, at least two. Trial `i` belongs to
    /// batch `i % batches`. A power of two of trials per batch samples best.
    pub batches: usize,
    /// Sobol or pseudo-random points.
    pub sequence: Sequence,
    /// Seed of the whole run.
    pub seed: u64,
    /// What is measured on each build.
    pub evaluation: Evaluation,
    /// One entry per metric: what it must do, or `None` to only report it.
    pub requirements: Vec<Option<Requirement>>,
    /// Shares, from 0 to 1, at which percentiles are reported.
    pub percentiles: Vec<f64>,
    /// Nominal confidence of the pooled Wilson and order-statistic intervals.
    /// They assume independent trials. With Sobol sampling, use the spread
    /// across independent scrambles to assess yield error.
    pub confidence: f64,
}

impl MonteCarlo {
    /// 1024 Sobol builds in 8 batches, with the 50th, 90th and 98th percentile
    /// at 95 % confidence.
    #[must_use]
    pub fn new(evaluation: Evaluation, requirements: Vec<Option<Requirement>>) -> Self {
        Self {
            trials: 1024,
            batches: 8,
            sequence: Sequence::Sobol,
            seed: 0,
            evaluation,
            requirements,
            percentiles: vec![0.5, 0.9, 0.98],
            confidence: 0.95,
        }
    }

    /// Measures the nominal system and assigns the sampling dimensions.
    ///
    /// With more than [`MAX_SOBOL_DIMS`] dimensions the sensitivity pass runs
    /// first. The tolerances it ranks highest get the Sobol dimensions and the
    /// rest are pseudo-random.
    ///
    /// The errors of the parts are served first and the
    /// [mounting errors](crate::tolerance::ToleranceKind::is_mounting) get
    /// what they leave. So a part is drawn the same with and without mounting
    /// tolerances in the document, and two such runs can be compared build by
    /// build.
    ///
    /// # Errors
    /// Settings that cannot be run, or a nominal system that cannot be measured.
    pub fn prepare<'a>(&'a self, model: &'a ToleranceModel) -> Result<MonteCarloRun<'a>> {
        let refuse = |what: String| Err(Error::InvalidParameter(what));
        if self.batches < 2 || self.trials == 0 || !self.trials.is_multiple_of(self.batches) {
            return refuse(format!(
                "{} trials cannot be split evenly into {} batches of at least two",
                self.trials, self.batches
            ));
        }
        if u32::try_from(self.trials / self.batches).is_err() {
            return refuse(format!("{} trials are more than a sequence holds", self.trials));
        }
        if self.requirements.len() != self.evaluation.metrics.len() {
            return refuse(format!(
                "{} metrics need as many requirements, got {}",
                self.evaluation.metrics.len(),
                self.requirements.len()
            ));
        }
        if !(self.confidence > 0.0 && self.confidence < 1.0)
            || self.percentiles.iter().any(|p| !(0.0..=1.0).contains(p))
        {
            return refuse("a confidence lies between 0 and 1, and so does a percentile".into());
        }
        let prepared = self.evaluation.prepare(model.nominal())?;
        let sobol = match self.sequence {
            Sequence::Pseudo => 0,
            Sequence::Sobol => MAX_SOBOL_DIMS,
        };
        let (parts, mounts): (Vec<usize>, Vec<usize>) =
            (0..model.tolerances().len()).partition(|&index| !model.tolerances()[index].kind.is_mounting());
        let dimensions =
            |group: &[usize]| -> usize { group.iter().map(|&index| model.tolerances()[index].dimensions()).sum() };
        let part_dimensions = dimensions(&parts);
        let ranked = |group: &[usize], report: &SensitivityReport| -> Vec<usize> {
            // Shares are taken within the group, so the other does not shift them.
            let own = SensitivityReport {
                nominal: report.nominal.clone(),
                entries: report
                    .entries
                    .iter()
                    .filter(|entry| group.contains(&entry.tolerance))
                    .cloned()
                    .collect(),
            };
            let mut order = own.order();
            order.retain(|index| group.contains(index));
            order
        };
        let order: Vec<usize> = if self.sequence == Sequence::Sobol && model.dimensions() > MAX_SOBOL_DIMS {
            let report = SensitivityReport::with(model, &prepared);
            let parts = if part_dimensions > MAX_SOBOL_DIMS {
                ranked(&parts, &report)
            } else {
                parts
            };
            [parts, ranked(&mounts, &report)].concat()
        } else {
            [parts, mounts].concat()
        };
        // Each tolerance is wholly in one sequence, so its own dimensions match.
        let mut slots = vec![Slot::default(); model.tolerances().len()];
        let (mut in_sobol, mut in_pseudo) = (0, 0);
        for tolerance in order {
            let wanted = model.tolerances()[tolerance].dimensions();
            let (next, pseudo) = if in_sobol + wanted <= sobol {
                (&mut in_sobol, false)
            } else {
                (&mut in_pseudo, true)
            };
            slots[tolerance] = Slot { first: *next, pseudo };
            *next += wanted;
        }
        Ok(MonteCarloRun {
            settings: self,
            model,
            prepared,
            slots,
            in_sobol,
            in_pseudo,
        })
    }

    /// Runs every trial on the current thread pool and sums them up. The result
    /// does not depend on the number of threads.
    ///
    /// # Errors
    /// Those of [`Self::prepare`]. A trial that cannot be measured is not an
    /// error: it is a build that fails.
    pub fn run(&self, model: &ToleranceModel) -> Result<MonteCarloResult> {
        let run = self.prepare(model)?;
        let trials: Vec<Trial> = (0..self.trials).into_par_iter().map(|index| run.trial(index)).collect();
        Ok(run.summarise(trials))
    }
}

/// Where a tolerance finds its uniform numbers.
#[derive(Debug, Clone, Copy, Default)]
struct Slot {
    first: usize,
    pseudo: bool,
}

/// One random build.
#[derive(Debug, Clone, PartialEq)]
pub struct Trial {
    /// Its number in the run.
    pub index: usize,
    /// Its errors, as [`ToleranceModel::system`] takes them.
    pub errors: Vec<f64>,
    /// What was measured, or why nothing could be.
    pub outcome: std::result::Result<Measured, String>,
}

/// A run whose nominal reference and sampling dimensions are fixed.
#[derive(Debug, Clone)]
pub struct MonteCarloRun<'a> {
    settings: &'a MonteCarlo,
    model: &'a ToleranceModel,
    prepared: Prepared,
    slots: Vec<Slot>,
    in_sobol: usize,
    in_pseudo: usize,
}

impl MonteCarloRun<'_> {
    /// The system without errors, compensated like every build.
    pub(crate) fn nominal(&self) -> &Measured {
        &self.prepared.nominal
    }

    /// The errors of trial `index`. They depend on the seed, the number of
    /// batches and the index, and on nothing that ran before.
    #[must_use]
    pub fn errors(&self, index: usize) -> Vec<f64> {
        let MonteCarlo { batches, seed, .. } = *self.settings;
        let scramble = mix(seed ^ mix((index % batches) as u64));
        // `prepare` checked that a run fits; a caller's larger index wraps around.
        #[allow(clippy::cast_possible_truncation)]
        let point = (index / batches) as u32;
        let mut sobol = vec![0.0; self.in_sobol];
        let mut pseudo = vec![0.0; self.in_pseudo];
        Sequence::Sobol.fill_point(point, scramble, &mut sobol);
        Sequence::Pseudo.fill_point(point, mix(scramble), &mut pseudo);
        let mut errors = vec![0.0; self.model.components()];
        let mut rest = errors.as_mut_slice();
        for (tolerance, slot) in self.model.tolerances().iter().zip(&self.slots) {
            let (own, after) = rest.split_at_mut(tolerance.components());
            let source = if slot.pseudo { &pseudo } else { &sobol };
            tolerance.sample(&source[slot.first..slot.first + tolerance.dimensions()], own);
            rest = after;
        }
        errors
    }

    /// Builds and measures trial `index` alone.
    #[must_use]
    pub fn trial(&self, index: usize) -> Trial {
        let errors = self.errors(index);
        let outcome = self
            .model
            .system(&errors)
            .and_then(|build| self.prepared.measure(self.model.nominal(), build))
            .map_err(|error| error.to_string());
        Trial { index, errors, outcome }
    }

    fn summarise(&self, trials: Vec<Trial>) -> MonteCarloResult {
        let settings = self.settings;
        let share_of = |passes: &dyn Fn(&Measured) -> bool| -> Yield {
            let mut batches = vec![0_usize; settings.batches];
            for trial in &trials {
                if trial.outcome.as_ref().is_ok_and(passes) {
                    batches[trial.index % settings.batches] += 1;
                }
            }
            let per_batch = (trials.len() / settings.batches) as f64;
            let shares: Vec<f64> = batches.iter().map(|&passed| passed as f64 / per_batch).collect();
            Yield {
                share: wilson_interval(batches.iter().sum(), trials.len(), settings.confidence),
                standard_error: batch_standard_error(&shares),
            }
        };
        let metrics = settings
            .requirements
            .iter()
            .enumerate()
            .map(|(metric, requirement)| {
                // A build that could not be measured is worse than any that could.
                let failed = if settings.evaluation.metrics[metric].larger_is_better() {
                    f64::NEG_INFINITY
                } else {
                    f64::INFINITY
                };
                let measured: Vec<f64> = trials
                    .iter()
                    .filter_map(|trial| Some(trial.outcome.as_ref().ok()?.values[metric]))
                    .collect();
                let n = measured.len() as f64;
                let mean = measured.iter().sum::<f64>() / n;
                let square = measured.iter().map(|value| (value - mean).powi(2)).sum::<f64>();
                let mut sorted = measured;
                sorted.resize(trials.len(), failed);
                sorted.sort_by(f64::total_cmp);
                MetricSummary {
                    nominal: self.prepared.nominal.values[metric],
                    mean,
                    std_dev: (square / (n - 1.0)).sqrt(),
                    percentiles: settings
                        .percentiles
                        .iter()
                        .map(|&share| (share, percentile_interval(&sorted, share, settings.confidence)))
                        .collect(),
                    yielded: requirement
                        .map(|requirement| share_of(&|measured| requirement.is_met(measured.values[metric]))),
                }
            })
            .collect();
        let yielded = share_of(&|measured| {
            measured
                .values
                .iter()
                .zip(&settings.requirements)
                .all(|(value, requirement)| requirement.is_none_or(|requirement| requirement.is_met(*value)))
        });
        MonteCarloResult {
            nominal: self.prepared.nominal.clone(),
            metrics,
            yielded,
            failed: trials.iter().filter(|trial| trial.outcome.is_err()).count(),
            sobol_dimensions: self.in_sobol,
            pseudo_dimensions: self.in_pseudo,
            trials,
        }
    }
}

/// A share of passing builds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Yield {
    /// The share with its Wilson interval, which treats the trials as
    /// independent.
    pub share: Interval,
    /// Standard error of the share from the spread between batches, which knows
    /// about the sequence. Zero if all batches agree.
    pub standard_error: f64,
}

/// The distribution of one metric.
#[derive(Debug, Clone, PartialEq)]
pub struct MetricSummary {
    /// Its value without errors.
    pub nominal: f64,
    /// Mean over the builds that could be measured.
    pub mean: f64,
    /// Standard deviation over the same builds.
    pub std_dev: f64,
    /// Each requested share and the value below which that share of all builds
    /// lies. A build that could not be measured counts as the worst value.
    /// The order-statistic intervals assume independent draws, so their
    /// coverage is not calibrated for Sobol sampling.
    pub percentiles: Vec<(f64, Interval)>,
    /// The share of all builds that meet this metric's requirement.
    pub yielded: Option<Yield>,
}

/// The result of a Monte Carlo run.
#[derive(Debug, Clone, PartialEq)]
pub struct MonteCarloResult {
    /// The system without errors, compensated like every build.
    pub nominal: Measured,
    /// One summary per metric.
    pub metrics: Vec<MetricSummary>,
    /// The share of builds that meet every requirement.
    pub yielded: Yield,
    /// Builds that could not be measured. They count as failures in every yield.
    pub failed: usize,
    /// Dimensions sampled with Sobol points.
    pub sobol_dimensions: usize,
    /// Dimensions sampled pseudo-randomly.
    pub pseudo_dimensions: usize,
    /// Every build, in order.
    pub trials: Vec<Trial>,
}

/// The SplitMix64 finalizer, which spreads neighbouring seeds apart.
const fn mix(z: u64) -> u64 {
    let z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}
