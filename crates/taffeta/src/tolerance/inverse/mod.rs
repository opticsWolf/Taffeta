//! From a requirement to the tolerances that meet it.
//!
//! [`InverseTolerancing`] takes a design, the limits of its metrics and a yield.
//! It returns a [`ToleranceBudget`]: the document with its tolerances filled in,
//! and the Monte Carlo run that confirms them.
//!
//! 1. The sensitivities, squared where the metric is an RMS figure, and the cost
//!    weights put every step to a tighter standard value in one order. That
//!    order is a path of budgets from the loosest to the tightest. It does not
//!    depend on the limits, the yield or the seed.
//! 2. The first pass predicts the yield along the path and picks a place on it.
//! 3. The second pass runs [`MonteCarlo`] there and walks along the path: tighter
//!    until the yield holds, or looser while it does.
//!
//! **A looser target never makes any tolerance tighter.** All budgets lie on one
//! path, the first pass starts a looser target no later on it, and a budget that
//! passes a target passes every looser one, because the builds are the same. This
//! holds for unfinished and unreachable results too, as long as only the limits
//! or the required yield change.

mod design;
mod ladder;
mod path;
#[cfg(test)]
mod tests;

use std::collections::BTreeMap;
use std::fmt;

use taffeta_core::material::{MaterialLibrary, lines};

use design::Callout;
pub use design::Design;
pub use ladder::{STANDARD_VALUES, StandardValues, standard_values};
use path::{Path, Rung, figures};

use super::model::{ToleranceFinding, ToleranceFindingKind, ToleranceKind, ToleranceModel, ToleranceOptions};
use super::monte_carlo::{MonteCarlo, MonteCarloResult, Yield};
use super::sensitivity::SensitivityReport;
use super::statistics::wilson_interval;
use crate::{Error, Result};

/// The largest radius tolerance a budget uses by default, as a share of the radius.
const LOOSEST_RADIUS_SHARE: f64 = 0.02;

/// What a budget does with a callout.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BudgetAction {
    /// Choose a standard value.
    Vary {
        /// The loosest value allowed, or the default of the ladder.
        loosest: Option<f64>,
        /// The tightest value allowed, or the default of the ladder.
        tightest: Option<f64>,
    },
    /// Write this value, simulate it, and never change it.
    Fixed(f64),
    /// Do not touch the callout. If the document states it, it is simulated as
    /// stated; if not, the budget assumes that the error does not exist.
    LeaveOut,
}

/// How one callout, or every callout of a kind, takes part in the budget.
///
/// Values are in the unit of [`StandardValues`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BudgetRule {
    /// What to do with it.
    pub action: BudgetAction,
    /// What it costs at the reference value of its ladder. Half the tolerance
    /// costs twice as much. Only ratios between callouts matter.
    pub cost: f64,
}

impl Default for BudgetRule {
    /// Any default value of the ladder, at a cost weight of 1.
    fn default() -> Self {
        Self {
            action: BudgetAction::Vary {
                loosest: None,
                tightest: None,
            },
            cost: 1.0,
        }
    }
}

impl BudgetRule {
    /// Standard values from `loosest` down to `tightest`.
    #[must_use]
    pub fn between(loosest: f64, tightest: f64) -> Self {
        Self {
            action: BudgetAction::Vary {
                loosest: Some(loosest),
                tightest: Some(tightest),
            },
            ..Self::default()
        }
    }

    /// Always this value.
    #[must_use]
    pub fn fixed(value: f64) -> Self {
        Self {
            action: BudgetAction::Fixed(value),
            ..Self::default()
        }
    }

    /// Not part of the budget.
    #[must_use]
    pub fn leave_out() -> Self {
        Self {
            action: BudgetAction::LeaveOut,
            ..Self::default()
        }
    }

    /// The same rule with another cost weight.
    #[must_use]
    pub fn with_cost(mut self, cost: f64) -> Self {
        self.cost = cost;
        self
    }
}

/// The search for a tolerance budget.
#[derive(Debug, Clone)]
pub struct InverseTolerancing {
    /// The run that confirms a budget: metrics, limits, compensator, seed, and
    /// trials per round. Its confidence decides how sure a yield must be.
    pub run: MonteCarlo,
    /// The share of builds that must meet every requirement, between 0 and 1. A
    /// budget passes when the lower end of the yield's Wilson interval reaches it.
    pub required_yield: f64,
    /// The largest number of Monte Carlo runs, at least 2.
    pub max_rounds: usize,
    /// The largest number of trials over all rounds.
    pub max_trials: usize,
    /// Rules for every callout of a kind. The last one given for a kind counts.
    pub kinds: Vec<(ToleranceKind, BudgetRule)>,
    /// Rules for single callouts, by [`BudgetEntry::path`]. They go before the
    /// rules for kinds.
    pub callouts: Vec<(String, BudgetRule)>,
}

/// Whether a budget was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BudgetOutcome {
    /// The budget reaches the required yield.
    Reached,
    /// The design misses a limit without any error.
    NominalMisses,
    /// The tightest allowed values miss the yield, beyond the noise of the run.
    TightestMisses,
    /// The rounds ran out first. The target can be reached with more.
    OutOfRounds,
    /// The limit on all trials ran out first. The target can be reached with more.
    OutOfTrials,
    /// The trials of one round are too few to tell whether the yield holds.
    TooFewTrials,
}

impl BudgetOutcome {
    /// Whether the budget reaches the target.
    #[must_use]
    pub fn is_reached(self) -> bool {
        self == Self::Reached
    }

    /// Whether the target was shown to be out of reach with the allowed values.
    #[must_use]
    pub fn is_unreachable(self) -> bool {
        matches!(self, Self::NominalMisses | Self::TightestMisses)
    }

    /// Whether the search stopped without an answer.
    #[must_use]
    pub fn is_unfinished(self) -> bool {
        matches!(self, Self::OutOfRounds | Self::OutOfTrials | Self::TooFewTrials)
    }
}

/// Where the value of a simulated tolerance comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BudgetStatus {
    /// The budget chose it.
    Budgeted,
    /// The caller fixed it.
    Fixed,
    /// The document stated it, and the budget left it alone.
    Stated,
}

/// One simulated tolerance of the budget.
#[derive(Debug, Clone, PartialEq)]
pub struct BudgetEntry {
    /// The kind of error.
    pub kind: ToleranceKind,
    /// The callout, as [`Tolerance::path`](super::Tolerance::path) gives it.
    pub path: String,
    /// Further callouts with the same value: the same part used twice, or
    /// another part from the same melt.
    pub shared_with: Vec<String>,
    /// Where the value comes from.
    pub status: BudgetStatus,
    /// The ± limit in `unit`. Half the band, for a stated one that is not symmetric.
    pub value: f64,
    /// The unit of `value`.
    pub unit: &'static str,
    /// What the document stated before, in the same unit.
    pub replaced: Option<f64>,
    /// The loosest and tightest value it could take.
    pub allowed: Option<[f64; 2]>,
    /// Its cost weight, for a budgeted one.
    pub cost: Option<f64>,
    /// Its share of the change that a build near the 90 % point sees, averaged
    /// over the metrics with a requirement. All shares add up to one.
    pub share: f64,
    /// Per metric, the largest change it makes alone at either limit.
    pub sensitivity: Vec<f64>,
}

/// One Monte Carlo run of the search.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BudgetRound {
    /// The place on the path from loose (0) to tight.
    pub position: usize,
    /// The yield the first pass expected there.
    pub expected: f64,
    /// The yield of the run.
    pub yielded: Yield,
    /// Whether it reached the target.
    pub passed: bool,
}

/// A budget and the evidence for it.
#[derive(Debug, Clone)]
pub struct ToleranceBudget {
    /// Whether the budget reaches the target.
    pub outcome: BudgetOutcome,
    /// The outcome in words, with its numbers.
    pub reason: String,
    /// The document with the budget written in. If the target was not reached,
    /// this holds the best budget found.
    pub design: Design,
    /// Every tolerance that was simulated.
    pub entries: Vec<BudgetEntry>,
    /// Everything that was not budgeted or not simulated as written.
    pub findings: Vec<ToleranceFinding>,
    /// The run at the values of `design`. A run of [`InverseTolerancing::run`]
    /// on the model of that document gives the same result.
    pub confirmation: MonteCarloResult,
    /// The yield that was asked for.
    pub required_yield: f64,
    /// Seed of every run.
    pub seed: u64,
    /// Every run of the search, in order.
    pub rounds: Vec<BudgetRound>,
    /// Trials over all rounds.
    pub trials: usize,
    /// The place of this budget on the path, and the path's last place.
    pub position: [usize; 2],
    /// The place the first pass chose.
    pub first_pass: usize,
}

impl ToleranceBudget {
    /// The confirmed yield with its interval.
    #[must_use]
    pub fn yielded(&self) -> Yield {
        self.confirmation.yielded
    }

    /// The total cost of the budgeted values, by the cost weights.
    #[must_use]
    pub fn cost(&self) -> f64 {
        self.entries
            .iter()
            .filter_map(|entry| Some(entry.cost? * standard_values(entry.kind).reference / entry.value))
            .sum()
    }
}

/// The parts of a search that do not change from round to round.
struct Setup {
    /// The design with fixed values, without the budgeted ones.
    base: Design,
    varied: Vec<(Callout, Rung)>,
    fixed: Vec<(Callout, f64)>,
    findings: Vec<ToleranceFinding>,
}

impl Setup {
    fn design(&self, levels: &[usize]) -> Design {
        let mut design = self.base.clone();
        for ((callout, rung), &level) in self.varied.iter().zip(levels) {
            design.write(callout, rung.values[level]);
        }
        design
    }

    fn measured_levels(&self) -> Vec<usize> {
        self.varied.iter().map(|(_, rung)| rung.measured_at).collect()
    }
}

impl InverseTolerancing {
    /// A search with up to 64 rounds, no limit on all trials, and the default
    /// rule for every callout.
    ///
    /// By default the budget covers power, irregularity, surface tilt, the
    /// decenter of aspheres, thickness, index and Abbe number. A radius or a
    /// rotationally symmetric irregularity joins when the document states one or
    /// a rule asks for it.
    ///
    /// Mounting errors are never budgeted by default. What a mount can hold and
    /// what that costs is not known here, and the ladders for them are
    /// provisional. One that the document states is simulated as stated. A rule
    /// with limits and a cost weight brings it into the budget, stated or not.
    #[must_use]
    pub fn new(run: MonteCarlo, required_yield: f64) -> Self {
        Self {
            run,
            required_yield,
            max_rounds: 64,
            max_trials: usize::MAX,
            kinds: Vec::new(),
            callouts: Vec::new(),
        }
    }

    /// Adds a rule for every callout of a kind.
    #[must_use]
    pub fn with_kind(mut self, kind: ToleranceKind, rule: BudgetRule) -> Self {
        self.kinds.push((kind, rule));
        self
    }

    /// Adds a rule for one callout.
    #[must_use]
    pub fn with_callout(mut self, path: impl Into<String>, rule: BudgetRule) -> Self {
        self.callouts.push((path.into(), rule));
        self
    }

    /// Finds the budget. The result does not depend on the number of threads.
    ///
    /// # Errors
    /// Settings that cannot be used, a document that does not validate or cannot
    /// be built, and a nominal system that cannot be measured. A target out of
    /// reach is not an error; see [`ToleranceBudget::outcome`].
    pub fn solve(
        &self,
        design: &Design,
        catalogue: &MaterialLibrary,
        options: &ToleranceOptions,
    ) -> Result<ToleranceBudget> {
        self.check()?;
        validated(design)?;
        let (setup, model) = self.set_up(design, catalogue, options)?;
        let count = model.tolerances().len();
        let nominal = self.run.prepare(&model)?.nominal().clone();
        let evaluation = &self.run.evaluation;
        let figures_of = |report: &SensitivityReport| {
            figures(report, &evaluation.metrics, &self.run.requirements, model.tolerances())
        };
        let measured = figures_of(&SensitivityReport::run(&model, evaluation)?);
        let rungs: Vec<Rung> = setup.varied.iter().map(|(_, rung)| rung.clone()).collect();
        let path = Path::new(&rungs, &measured, count);
        let expected = path.expected_yields(&rungs, &measured, count);
        let end = path.end();

        let mut rounds = Vec::new();
        let mut known: BTreeMap<usize, bool> = BTreeMap::new();
        let mut kept: Option<(usize, MonteCarloResult)> = None;
        let mut last: Option<(usize, MonteCarloResult)> = None;
        let mut passes = |position: usize| -> Result<bool> {
            if let Some(&passed) = known.get(&position) {
                return Ok(passed);
            }
            let design = setup.design(&path.levels(rungs.len(), position));
            let result = self.run.run(&design.model(catalogue, options)?)?;
            let passed = result.yielded.share.low >= self.required_yield;
            rounds.push(BudgetRound {
                position,
                expected: expected[position],
                yielded: result.yielded,
                passed,
            });
            known.insert(position, passed);
            // The end of the path, the last budget that passed and the last tried.
            if passed {
                kept = Some((position, result.clone()));
            }
            last = Some((position, result));
            Ok(passed)
        };

        // The tightest budget first: if it fails, no walk can help.
        let missed = self
            .run
            .requirements
            .iter()
            .zip(&nominal.values)
            .position(|(requirement, value)| requirement.is_some_and(|requirement| !requirement.is_met(*value)));
        let tightest_passes = passes(end)?;
        let needed = passes_needed(self.run.trials, self.required_yield, self.run.confidence);
        let affordable = self.affordable_rounds();
        let mut first_pass = end;
        let (outcome, position) = if missed.is_some() {
            (None, end)
        } else if tightest_passes {
            let aim = needed.map_or(1.0, |needed| needed as f64 / self.run.trials as f64);
            first_pass = expected.iter().position(|&share| share >= aim).unwrap_or(end);
            walk(first_pass, end, affordable - 1, &mut passes)?
        } else {
            (None, end)
        };

        let result = [kept, last]
            .into_iter()
            .flatten()
            .find(|(of, _)| *of == position)
            .map(|(_, result)| result);
        let design = setup.design(&path.levels(rungs.len(), position));
        validated(&design)?;
        let model = design.model(catalogue, options)?;
        let confirmation = match result {
            Some(result) => result,
            // The end of the path was run first and has been dropped since.
            None => self.run.run(&model)?,
        };
        let share = confirmation.yielded.share;
        let outcome = match outcome {
            Some(true) => BudgetOutcome::Reached,
            Some(false) if affordable < self.max_rounds => BudgetOutcome::OutOfTrials,
            Some(false) => BudgetOutcome::OutOfRounds,
            None if missed.is_some() => BudgetOutcome::NominalMisses,
            None if share.high < self.required_yield => BudgetOutcome::TightestMisses,
            None => BudgetOutcome::TooFewTrials,
        };
        let target = format!("the required {:.4}", self.required_yield);
        let found = format!("{:.4} [{:.4}, {:.4}]", share.value, share.low, share.high);
        let reason = match (outcome, missed) {
            (BudgetOutcome::NominalMisses, Some(metric)) => format!(
                "the design misses a limit without any error: metric {metric} is {} and must be {}",
                nominal.values[metric],
                self.run.requirements[metric].map_or_else(String::new, |requirement| requirement.to_string())
            ),
            (BudgetOutcome::Reached, _) => format!("the yield {found} reaches {target}"),
            (BudgetOutcome::TightestMisses, _) => {
                format!("the tightest allowed values give a yield of {found}, below {target}")
            }
            (BudgetOutcome::OutOfRounds | BudgetOutcome::OutOfTrials, _) => format!(
                "the {} ran out at a yield of {found}, before {target}; the tightest allowed values do reach it, so \
                 more effort will find a budget",
                if outcome == BudgetOutcome::OutOfTrials {
                    "trials"
                } else {
                    "rounds"
                }
            ),
            _ => match needed {
                None => format!(
                    "{} trials cannot show {target} even if every build passes; use more trials",
                    self.run.trials
                ),
                Some(_) => format!(
                    "the tightest allowed values give a yield of {found}, which is too uncertain to compare with \
                     {target}; use more trials"
                ),
            },
        };

        let report = SensitivityReport::run(&model, evaluation)?;
        let shares: Vec<Vec<f64>> = figures_of(&report).iter().map(path::Figure::shares).collect();
        let levels = path.levels(rungs.len(), position);
        let entries = entries(&setup, &levels, &model, &report, &shares);
        let mut findings = setup.findings;
        for entry in entries.iter().filter(|entry| entry.status == BudgetStatus::Budgeted) {
            if entry.share == 0.0 && entry.sensitivity.iter().all(|&change| change == 0.0) {
                findings.push(ToleranceFinding {
                    kind: ToleranceFindingKind::NoEffect,
                    path: entry.path.clone(),
                    detail: "no metric changes with this error, so nothing here supports its value".into(),
                });
            }
        }
        findings.extend_from_slice(model.findings());
        Ok(ToleranceBudget {
            outcome,
            reason,
            design,
            entries,
            findings,
            trials: rounds.len() * self.run.trials,
            confirmation,
            required_yield: self.required_yield,
            seed: self.run.seed,
            rounds,
            position: [position, end],
            first_pass,
        })
    }

    /// How many rounds both limits allow.
    fn affordable_rounds(&self) -> usize {
        self.max_rounds.min(self.max_trials / self.run.trials.max(1))
    }

    fn check(&self) -> Result<()> {
        let refuse = |what: String| Err(Error::InvalidParameter(what));
        if !(self.required_yield > 0.0 && self.required_yield < 1.0) {
            return refuse(format!(
                "a required yield lies between 0 and 1, got {}",
                self.required_yield
            ));
        }
        if self.run.requirements.iter().all(Option::is_none) {
            return refuse("a budget needs at least one metric with a requirement".into());
        }
        if self.affordable_rounds() < 2 {
            return refuse(format!(
                "a budget needs at least 2 rounds; {} rounds and {} trials in all allow {} of {} trials",
                self.max_rounds,
                self.max_trials,
                self.affordable_rounds(),
                self.run.trials
            ));
        }
        for (_, rule) in &self.kinds {
            rule.check()?;
        }
        self.callouts.iter().try_for_each(|(_, rule)| rule.check())
    }

    /// The rule for a callout, and whether the caller gave it.
    fn rule(&self, callout: &Callout) -> (BudgetRule, bool) {
        let own = self
            .callouts
            .iter()
            .rev()
            .find(|(path, _)| callout.paths.contains(path));
        let kind = self.kinds.iter().rev().find(|(kind, _)| *kind == callout.kind);
        match own.map(|(_, rule)| rule).or(kind.map(|(_, rule)| rule)) {
            Some(rule) => (*rule, true),
            None => (BudgetRule::default(), false),
        }
    }

    /// Sorts the callouts by what happens to them, and builds the model the
    /// sensitivities are measured on.
    fn set_up(
        &self,
        design: &Design,
        catalogue: &MaterialLibrary,
        options: &ToleranceOptions,
    ) -> Result<(Setup, ToleranceModel)> {
        let callouts = design.callouts(options.melt);
        for (path, _) in &self.callouts {
            if !callouts.iter().any(|callout| callout.paths.contains(path)) {
                return Err(Error::InvalidParameter(format!(
                    "no callout `{path}` can be written into this document"
                )));
            }
        }
        let mut setup = Setup {
            base: design.clone(),
            varied: Vec::new(),
            fixed: Vec::new(),
            findings: Vec::new(),
        };
        // A radius on a surface rules out its power, so it is decided first.
        let mut with_radius: Vec<String> = Vec::new();
        for callout in callouts {
            let (rule, given) = self.rule(&callout);
            let on_request = matches!(
                callout.kind,
                ToleranceKind::Radius | ToleranceKind::RotationalIrregularity
            );
            if on_request && !given && callout.stated.is_none() {
                continue;
            }
            if callout.kind.is_mounting() && !given {
                if callout.stated.is_some() {
                    setup.note(
                        &callout,
                        "a mounting error is budgeted only when a rule gives it limits and a cost; it is simulated as \
                         the document states it",
                    );
                }
                continue;
            }
            let surface = callout.paths[0].split(".tolerances").next().unwrap_or("").to_owned();
            let radius_stays = callout.kind == ToleranceKind::Radius
                && (rule.action != BudgetAction::LeaveOut || callout.stated.is_some());
            if radius_stays {
                with_radius.push(surface);
            } else if callout.kind == ToleranceKind::Power && with_radius.contains(&surface) {
                if callout.stated.is_some() || self.callouts.iter().any(|(path, _)| callout.paths.contains(path)) {
                    setup.note(&callout, "the radius tolerance of this surface covers the same error");
                }
                continue;
            }
            match rule.action {
                BudgetAction::LeaveOut => {
                    let detail = match callout.stated {
                        Some(_) => "left out of the budget; it is simulated as the document states it",
                        None => "left out of the budget and not stated, so the yield assumes that this error is zero",
                    };
                    setup.note(&callout, detail);
                }
                BudgetAction::Fixed(value) => setup.fixed.push((callout, value)),
                BudgetAction::Vary { loosest, tightest } => {
                    let rung = rung(&callout, loosest, tightest, rule.cost)?;
                    setup.varied.push((callout, rung));
                }
            }
        }

        // Write everything once and see which callouts reach the model.
        let probe = |setup: &Setup| -> Result<ToleranceModel> {
            let mut design = setup.design(&setup.measured_levels());
            for (callout, value) in &setup.fixed {
                design.write(callout, *value);
            }
            design.model(catalogue, options)
        };
        let model = probe(&setup)?;
        let Setup { varied, fixed, .. } = &mut setup;
        let mut dropped = Vec::new();
        varied.retain(|(callout, _)| keep(callout, &model, &mut dropped));
        fixed.retain(|(callout, _)| keep(callout, &model, &mut dropped));
        setup.findings.extend(dropped);
        for (callout, value) in &setup.fixed {
            if let Some(datum) = setup.base.write(callout, *value) {
                setup.findings.push(datum_added(callout, &datum));
            }
        }
        // Each datum is reported at the first callout that needs it.
        let mut scratch = setup.base.clone();
        for (callout, rung) in &setup.varied {
            if let Some(datum) = scratch.write(callout, rung.values[0]) {
                setup.findings.push(datum_added(callout, &datum));
            }
        }
        let model = probe(&setup)?;
        if let Design::Assembly { .. } = design {
            let mounting = model.tolerances().iter().any(|tolerance| tolerance.kind.is_mounting());
            setup.findings.push(ToleranceFinding {
                kind: ToleranceFindingKind::NotBudgeted,
                path: "instances".into(),
                detail: if mounting {
                    "only the mounting errors among the entries are simulated; the yield assumes that every other part, \
                     group and joint sits at its nominal place"
                } else {
                    "mounting errors and the air gaps between parts are not simulated, so the yield assumes that they \
                     are zero"
                }
                .into(),
            });
        }
        for (callout, rung) in &mut setup.varied {
            rung.members = members(callout, &model);
        }
        if model.tolerances().is_empty() {
            return Err(Error::InvalidParameter(
                "no tolerance of this document can be budgeted".into(),
            ));
        }
        Ok((setup, model))
    }
}

impl Setup {
    fn note(&mut self, callout: &Callout, detail: &str) {
        self.findings.push(ToleranceFinding {
            kind: ToleranceFindingKind::NotBudgeted,
            path: callout.paths[0].clone(),
            detail: detail.into(),
        });
    }
}

fn datum_added(callout: &Callout, datum: &str) -> ToleranceFinding {
    ToleranceFinding {
        kind: ToleranceFindingKind::Approximated,
        path: callout.paths[0].clone(),
        detail: if callout.kind.is_mounting() {
            format!("the assembly named no axis to mount on, so datum {datum}, its mechanical axis, was added")
        } else {
            format!("the part named no axis to centre on, so datum {datum}, its outer cylinder, was added")
        },
    }
}

/// The model's tolerances that a callout sets.
fn members(callout: &Callout, model: &ToleranceModel) -> Vec<usize> {
    let tolerances = model.tolerances().iter().enumerate();
    tolerances
        .filter(|(_, tolerance)| tolerance.kind == callout.kind && callout.paths.contains(&tolerance.path))
        .map(|(index, _)| index)
        .collect()
}

/// Whether a callout reaches the rays of the model. If not, says why.
fn keep(callout: &Callout, model: &ToleranceModel, dropped: &mut Vec<ToleranceFinding>) -> bool {
    let surfaces = &model.nominal().surfaces;
    let members = members(callout, model);
    let acts = |row: &usize| match callout.kind {
        // Air has no grade.
        ToleranceKind::Index | ToleranceKind::AbbeNumber => {
            (surfaces[*row].medium_after.n(lines::D) - 1.0).abs() > 0.01
        }
        ToleranceKind::Thickness | ToleranceKind::AxialPosition | ToleranceKind::BondThickness => true,
        _ => surfaces[*row].role.is_optical(),
    };
    if members
        .iter()
        .any(|&member| model.tolerances()[member].surfaces.iter().any(acts))
    {
        return true;
    }
    let reported = model.findings().iter().find(|finding| {
        callout
            .paths
            .iter()
            .any(|path| *path == finding.path || path.starts_with(&format!("{}.", finding.path)))
    });
    // A sphere has no decenter of its own, which is no news.
    let expected = callout.kind == ToleranceKind::Decenter && callout.stated.is_none();
    let air = !members.is_empty() && matches!(callout.kind, ToleranceKind::Index | ToleranceKind::AbbeNumber);
    if !expected && !air {
        dropped.push(ToleranceFinding {
            kind: ToleranceFindingKind::NotBudgeted,
            path: callout.paths[0].clone(),
            detail: reported.map_or_else(
                || "the error does not reach a surface that acts on the light".into(),
                |finding| finding.detail.clone(),
            ),
        });
    }
    false
}

impl BudgetRule {
    fn check(&self) -> Result<()> {
        let positive = |value: f64| value > 0.0 && value.is_finite();
        let refuse = |what: String| Err(Error::InvalidParameter(what));
        if !positive(self.cost) {
            return refuse(format!("a cost weight is a positive number, got {}", self.cost));
        }
        match self.action {
            BudgetAction::Fixed(value) if !positive(value) => refuse(format!(
                "a fixed tolerance is a positive number, got {value}; leave it out to assume no error"
            )),
            BudgetAction::Vary { loosest, tightest } if ![loosest, tightest].into_iter().flatten().all(positive) => {
                refuse("the loosest and tightest values are positive numbers".into())
            }
            _ => Ok(()),
        }
    }
}

/// The values a callout may take.
fn rung(callout: &Callout, loosest: Option<f64>, tightest: Option<f64>, cost: f64) -> Result<Rung> {
    let standard = standard_values(callout.kind);
    let limit = callout.radius_mm.map_or(standard.loosest, |radius| {
        // A flat has no finite radius and gets no radius tolerance at all.
        standard
            .loosest
            .min((radius.abs() * LOOSEST_RADIUS_SHARE).max(standard.tightest))
    });
    let (loosest, tightest) = (loosest.unwrap_or(limit), tightest.unwrap_or(standard.tightest));
    let values: Vec<f64> = standard
        .values
        .iter()
        .copied()
        .filter(|value| (tightest..=loosest).contains(value))
        .collect();
    if values.is_empty() {
        return Err(Error::InvalidParameter(format!(
            "{}: no standard value lies between {loosest} and {tightest} {}; they are {:?}",
            callout.paths[0], standard.unit, standard.values
        )));
    }
    Ok(Rung {
        measured_at: values.len() / 2,
        values,
        cost,
        standard,
        members: Vec::new(),
    })
}

/// The smallest number of passing builds whose Wilson interval clears the
/// required yield. `None` if not even all of them do.
fn passes_needed(trials: usize, required: f64, confidence: f64) -> Option<usize> {
    let clears = |passed: usize| wilson_interval(passed, trials, confidence).low >= required;
    clears(trials).then(|| {
        let (mut fails, mut holds) = (0, trials);
        while holds - fails > 1 {
            let middle = fails.midpoint(holds);
            if clears(middle) {
                holds = middle;
            } else {
                fails = middle;
            }
        }
        holds
    })
}

/// Walks from `start` over at most `limit` places: looser while they pass, or
/// tighter until one does. Returns the place, and whether it passed.
///
/// A looser target has every pass of a tighter one and starts no later, so it
/// never ends later. That holds for a walk that ran out as well.
fn walk(
    start: usize,
    end: usize,
    limit: usize,
    passes: &mut dyn FnMut(usize) -> Result<bool>,
) -> Result<(Option<bool>, usize)> {
    if passes(start)? {
        let mut best = start;
        for _ in 1..limit {
            if best == 0 || !passes(best - 1)? {
                break;
            }
            best -= 1;
        }
        return Ok((Some(true), best));
    }
    let last = end.min(start + limit - 1);
    for position in start + 1..=last {
        if passes(position)? {
            return Ok((Some(true), position));
        }
    }
    Ok((Some(false), last))
}

fn validated(design: &Design) -> Result<()> {
    match design.validate().into_iter().find(|diagnostic| diagnostic.is_error()) {
        Some(error) => Err(Error::InvalidParameter(format!(
            "the document does not validate: {} at {}: {}",
            error.code, error.path, error.message
        ))),
        None => Ok(()),
    }
}

/// One entry per callout, and one for every other tolerance the document states.
fn entries(
    setup: &Setup,
    levels: &[usize],
    model: &ToleranceModel,
    report: &SensitivityReport,
    shares: &[Vec<f64>],
) -> Vec<BudgetEntry> {
    let rankings: Vec<BTreeMap<usize, f64>> = (0..report.nominal.values.len())
        .map(|metric| report.ranking(metric).into_iter().collect())
        .collect();
    let share_of = |members: &[usize]| {
        let sum: f64 = members
            .iter()
            .map(|&member| shares.iter().map(|figure| figure[member]).sum::<f64>())
            .sum();
        let total: f64 = shares.iter().flatten().sum();
        if total > 0.0 { sum / total } else { 0.0 }
    };
    let sensitivity_of = |members: &[usize]| -> Vec<f64> {
        let largest = |ranking: &BTreeMap<usize, f64>| members.iter().map(|member| ranking[member]).fold(0.0, f64::max);
        rankings.iter().map(largest).collect()
    };
    let mut seen = vec![false; model.tolerances().len()];
    let mut entries = Vec::new();
    let varied = setup.varied.iter().zip(levels);
    let varied = varied.map(|((callout, rung), &level)| (callout, rung.values[level], Some(rung)));
    let fixed = setup.fixed.iter().map(|(callout, value)| (callout, *value, None));
    for (callout, value, rung) in varied.chain(fixed) {
        let members = members(callout, model);
        let Some(&first) = members.first() else {
            continue;
        };
        for &member in &members {
            seen[member] = true;
        }
        let standard = standard_values(callout.kind);
        entries.push((
            first,
            BudgetEntry {
                kind: callout.kind,
                path: callout.paths[0].clone(),
                shared_with: callout.paths[1..].to_vec(),
                status: if rung.is_some() {
                    BudgetStatus::Budgeted
                } else {
                    BudgetStatus::Fixed
                },
                value,
                unit: standard.unit,
                replaced: callout.stated,
                allowed: rung.and_then(|rung| Some([*rung.values.first()?, *rung.values.last()?])),
                cost: rung.map(|rung| rung.cost),
                share: share_of(&members),
                sensitivity: sensitivity_of(&members),
            },
        ));
    }
    for (index, tolerance) in model.tolerances().iter().enumerate().filter(|(index, _)| !seen[*index]) {
        entries.push((
            index,
            BudgetEntry {
                kind: tolerance.kind,
                path: tolerance.path.clone(),
                shared_with: Vec::new(),
                status: BudgetStatus::Stated,
                value: tolerance.half_width(),
                unit: tolerance.unit,
                replaced: None,
                allowed: None,
                cost: None,
                share: share_of(&[index]),
                sensitivity: sensitivity_of(&[index]),
            },
        ));
    }
    entries.sort_by_key(|(index, _)| *index);
    entries.into_iter().map(|(_, entry)| entry).collect()
}

impl fmt::Display for BudgetOutcome {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Reached => "reached",
            Self::NominalMisses => "unreachable: the nominal design misses a limit",
            Self::TightestMisses => "unreachable: the tightest allowed values miss the yield",
            Self::OutOfRounds => "unfinished: out of rounds",
            Self::OutOfTrials => "unfinished: out of trials",
            Self::TooFewTrials => "unfinished: too few trials per round",
        })
    }
}
