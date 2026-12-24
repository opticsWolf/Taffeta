//! From a requirement and a yield to the tolerances that meet them.
//!
//! The search is `taffeta::tolerance::InverseTolerancing`. The binding reads the
//! document, converts the rules and hands the budget back as a document.

use std::collections::{BTreeMap, HashMap};

use pyo3::IntoPyObjectExt;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use taffeta::core::material::MaterialLibrary;
use taffeta::io::document::{ComponentDocument, ComponentRef};
use taffeta::tolerance as engine;

use super::{DocumentArgument, Model, MonteCarlo, Options, Outcome, ToleranceFinding, Yield, count_of, kind_name};
use crate::error;
use crate::format1;
use crate::materials::{Library, shared_presets};

/// The values that are usual on a drawing for one kind of tolerance.
#[pyclass(module = "taffeta", name = "StandardValues", frozen, get_all)]
pub struct Ladder {
    /// The kind of tolerance.
    kind: &'static str,
    /// The unit of every value here.
    unit: &'static str,
    /// The ± limits, loosest first.
    values: Vec<f64>,
    /// The value at which one tolerance costs exactly its cost weight.
    reference: f64,
    /// The loosest value a budget uses by default.
    loosest: f64,
    /// The tightest value a budget uses by default.
    tightest: f64,
    /// Where the values come from.
    source: &'static str,
}

#[pymethods]
impl Ladder {
    fn __repr__(&self) -> String {
        format!("<StandardValues {} {:?} {}>", self.kind, self.values, self.unit)
    }
}

/// The values a budget chooses from, by the kind of tolerance.
#[pyfunction]
fn standard_values() -> BTreeMap<&'static str, Ladder> {
    engine::STANDARD_VALUES
        .iter()
        .map(|row| {
            let ladder = Ladder {
                kind: kind_name(row.kind),
                unit: row.unit,
                values: row.values.to_vec(),
                reference: row.reference,
                loosest: row.loosest,
                tightest: row.tightest,
                source: row.source,
            };
            (ladder.kind, ladder)
        })
        .collect()
}

fn kind_of(name: &str) -> PyResult<engine::ToleranceKind> {
    let mut kinds = engine::STANDARD_VALUES.iter().map(|row| row.kind);
    kinds.find(|&kind| kind_name(kind) == name).ok_or_else(|| {
        let known: Vec<&str> = engine::STANDARD_VALUES.iter().map(|row| kind_name(row.kind)).collect();
        PyValueError::new_err(format!(
            "no kind of tolerance is called {name:?}; choose from {}",
            known.join(", ")
        ))
    })
}

/// How one callout, or every callout of a kind, takes part in a budget.
#[pyclass(module = "taffeta", name = "BudgetRule", frozen)]
#[derive(Clone, Copy)]
pub struct Rule {
    /// The engine's rule.
    inner: engine::BudgetRule,
}

#[pymethods]
impl Rule {
    /// Choose a standard value from `loosest` down to `tightest`.
    #[new]
    #[pyo3(signature = (loosest = None, tightest = None, *, cost = 1.0))]
    fn new(loosest: Option<f64>, tightest: Option<f64>, cost: f64) -> Self {
        let action = engine::BudgetAction::Vary { loosest, tightest };
        Self {
            inner: engine::BudgetRule { action, cost },
        }
    }

    /// Write this value, simulate it, and never change it.
    #[staticmethod]
    fn fixed(value: f64) -> Self {
        Self {
            inner: engine::BudgetRule::fixed(value),
        }
    }

    /// Do not touch the callout.
    #[staticmethod]
    fn leave_out() -> Self {
        Self {
            inner: engine::BudgetRule::leave_out(),
        }
    }

    /// `"vary"`, `"fixed"` or `"leave_out"`.
    #[getter]
    fn action(&self) -> &'static str {
        match self.inner.action {
            engine::BudgetAction::Vary { .. } => "vary",
            engine::BudgetAction::Fixed(_) => "fixed",
            engine::BudgetAction::LeaveOut => "leave_out",
        }
    }

    /// The loosest value allowed, or `None` for the default.
    #[getter]
    fn loosest(&self) -> Option<f64> {
        match self.inner.action {
            engine::BudgetAction::Vary { loosest, .. } => loosest,
            _ => None,
        }
    }

    /// The tightest value allowed, or `None` for the default.
    #[getter]
    fn tightest(&self) -> Option<f64> {
        match self.inner.action {
            engine::BudgetAction::Vary { tightest, .. } => tightest,
            _ => None,
        }
    }

    /// The value of a fixed one.
    #[getter]
    fn value(&self) -> Option<f64> {
        match self.inner.action {
            engine::BudgetAction::Fixed(value) => Some(value),
            _ => None,
        }
    }

    /// What it costs at the reference value of its ladder.
    #[getter]
    fn cost(&self) -> f64 {
        self.inner.cost
    }

    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        let end = |value: Option<f64>| value.map_or_else(|| "default".to_string(), |value| value.to_string());
        match self.inner.action {
            engine::BudgetAction::Vary { loosest, tightest } => format!(
                "<BudgetRule vary, loosest {}, tightest {}, cost {}>",
                end(loosest),
                end(tightest),
                self.inner.cost
            ),
            engine::BudgetAction::Fixed(value) => format!("<BudgetRule fixed {value}>"),
            engine::BudgetAction::LeaveOut => "<BudgetRule leave out>".to_string(),
        }
    }
}

/// The search for a tolerance budget.
#[pyclass(module = "taffeta", name = "InverseTolerancing", frozen)]
pub struct Search {
    /// The engine's search.
    inner: engine::InverseTolerancing,
}

#[pymethods]
impl Search {
    /// `kinds` has rules by kind, `callouts` by path. A path goes before a kind.
    ///
    /// # Errors
    /// `ValueError` for a kind that does not exist.
    #[new]
    #[pyo3(signature = (run, required_yield, *, kinds = None, callouts = None, max_rounds = 64, max_trials = None))]
    fn new(
        run: &MonteCarlo,
        required_yield: f64,
        kinds: Option<BTreeMap<String, PyRef<'_, Rule>>>,
        callouts: Option<BTreeMap<String, PyRef<'_, Rule>>>,
        max_rounds: usize,
        max_trials: Option<usize>,
    ) -> PyResult<Self> {
        let mut inner = engine::InverseTolerancing::new(run.inner.clone(), required_yield);
        inner.max_rounds = max_rounds;
        inner.max_trials = max_trials.unwrap_or(usize::MAX);
        for (name, rule) in kinds.into_iter().flatten() {
            inner.kinds.push((kind_of(&name)?, rule.inner));
        }
        for (path, rule) in callouts.into_iter().flatten() {
            inner.callouts.push((path, rule.inner));
        }
        Ok(Self { inner })
    }

    /// The run that confirms a budget.
    #[getter]
    fn run(&self) -> MonteCarlo {
        MonteCarlo {
            inner: self.inner.run.clone(),
        }
    }

    /// The share of builds that must meet every requirement.
    #[getter]
    fn required_yield(&self) -> f64 {
        self.inner.required_yield
    }

    /// The largest number of Monte Carlo runs.
    #[getter]
    fn max_rounds(&self) -> usize {
        self.inner.max_rounds
    }

    /// The largest number of trials over all rounds, or `None` for no limit.
    #[getter]
    fn max_trials(&self) -> Option<usize> {
        (self.inner.max_trials != usize::MAX).then_some(self.inner.max_trials)
    }

    /// Finds the budget of a document.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for settings that cannot be
    /// used and for a document that cannot be built or measured;
    /// [`FormatError`][crate::error::FormatError] for a component that is
    /// missing. A target out of reach is not an error.
    #[pyo3(signature = (document, catalogue = None, options = None, components = None))]
    fn solve(
        &self,
        py: Python<'_>,
        document: DocumentArgument<'_>,
        catalogue: Option<&Library>,
        options: Option<&Options>,
        components: Option<HashMap<String, PyRef<'_, format1::Component>>>,
    ) -> PyResult<Budget> {
        let library: MaterialLibrary = catalogue.map_or_else(shared_presets, Library::inner_clone);
        let options = options.map(|options| options.inner.clone()).unwrap_or_default();
        let given = format1::given_components(components);
        let design = match document {
            DocumentArgument::Component(component) => engine::Design::Component(Box::new(component.inner.clone())),
            DocumentArgument::Assembly(assembly) => {
                let components = assembly.components(&given, None, true)?;
                engine::Design::from_assembly(assembly.inner.clone(), &format1::loader(&components))
                    .map_err(error::taffeta)?
            }
        };
        let (inner, model) = py
            .detach(|| {
                let budget = self.inner.solve(&design, &library, &options)?;
                let model = budget.design.model(&library, &options)?;
                Ok((budget, Model { inner: model }))
            })
            .map_err(error::taffeta)?;
        let components = named_components(&inner.design)?;
        let confirmation = Py::new(
            py,
            Outcome {
                inner: inner.confirmation.clone(),
                components: model.inner.components(),
                findings: model.all_findings(),
            },
        )?;
        Ok(Budget {
            inner,
            model,
            components,
            confirmation,
        })
    }

    fn __repr__(&self) -> String {
        format!(
            "<InverseTolerancing yield {}, {} trials a round, {} at most, {}>",
            self.inner.required_yield,
            self.inner.run.trials,
            count_of(self.inner.max_rounds, "round"),
            count_of(self.inner.kinds.len() + self.inner.callouts.len(), "rule"),
        )
    }
}

/// The components an assembly names and does not hold inline.
fn named_components(design: &engine::Design) -> PyResult<BTreeMap<String, ComponentDocument>> {
    let mut named = BTreeMap::new();
    let engine::Design::Assembly { parts, .. } = design else {
        return Ok(named);
    };
    for (reference, component) in parts {
        if let ComponentRef::Path { path: name } | ComponentRef::Ref { r#ref: name } = reference
            && let Some(other) = named.insert(name.clone(), component.clone())
            && other != *component
        {
            return Err(error::format(format!(
                "the assembly uses {name:?} both as a path and as a ref, and the budget differs between them"
            )));
        }
    }
    Ok(named)
}

/// One simulated tolerance of a budget.
#[pyclass(module = "taffeta", name = "BudgetEntry", frozen, get_all)]
pub struct Entry {
    /// The kind of error.
    kind: &'static str,
    /// The callout.
    path: String,
    /// Further callouts with the same value.
    shared_with: Vec<String>,
    /// Where the value comes from.
    status: &'static str,
    /// The ± limit in `unit`.
    value: f64,
    /// The unit of `value`.
    unit: &'static str,
    /// What the document stated before.
    replaced: Option<f64>,
    /// The loosest and tightest value it could take.
    allowed: Option<(f64, f64)>,
    /// Its cost weight.
    cost: Option<f64>,
    /// Its share of the change near the 90 % point.
    share: f64,
    /// Per metric, the largest change it makes alone at either limit.
    sensitivity: Vec<f64>,
}

#[pymethods]
impl Entry {
    fn __repr__(&self) -> String {
        format!(
            "<BudgetEntry {} ± {} {}, {:.1} %, {}, {}>",
            self.kind,
            self.value,
            self.unit,
            100.0 * self.share,
            self.status,
            self.path
        )
    }
}

/// One Monte Carlo run of the search.
#[pyclass(module = "taffeta", name = "BudgetRound", frozen, get_all)]
pub struct Round {
    /// The place on the path from loose to tight.
    position: usize,
    /// The yield the first pass expected there.
    expected: f64,
    /// The yield of the run.
    yielded: Yield,
    /// Whether it reached the target.
    passed: bool,
}

#[pymethods]
impl Round {
    fn __repr__(&self) -> String {
        format!(
            "<BudgetRound at {}, yield {:.4} (expected {:.4}), {}>",
            self.position,
            self.yielded.share.value,
            self.expected,
            if self.passed { "passed" } else { "missed" }
        )
    }
}

/// A budget and the evidence for it.
#[pyclass(module = "taffeta", name = "ToleranceBudget", frozen)]
pub struct Budget {
    /// The engine's budget.
    inner: engine::ToleranceBudget,
    /// The model of its document.
    model: Model,
    /// The components its assembly names.
    components: BTreeMap<String, ComponentDocument>,
    /// The confirming run.
    confirmation: Py<Outcome>,
}

#[pymethods]
impl Budget {
    /// What the search ended with.
    #[getter]
    fn outcome(&self) -> &'static str {
        match self.inner.outcome {
            engine::BudgetOutcome::Reached => "reached",
            engine::BudgetOutcome::NominalMisses => "nominal_misses",
            engine::BudgetOutcome::TightestMisses => "tightest_misses",
            engine::BudgetOutcome::OutOfRounds => "out_of_rounds",
            engine::BudgetOutcome::OutOfTrials => "out_of_trials",
            engine::BudgetOutcome::TooFewTrials => "too_few_trials",
        }
    }

    /// Whether the budget reaches the target.
    #[getter]
    fn is_reached(&self) -> bool {
        self.inner.outcome.is_reached()
    }

    /// Whether the target is out of reach with the allowed values.
    #[getter]
    fn is_unreachable(&self) -> bool {
        self.inner.outcome.is_unreachable()
    }

    /// Whether the search stopped without an answer.
    #[getter]
    fn is_unfinished(&self) -> bool {
        self.inner.outcome.is_unfinished()
    }

    /// The outcome in words, with its numbers.
    #[getter]
    fn reason(&self) -> String {
        self.inner.reason.clone()
    }

    /// The document with the budget written in.
    #[getter]
    fn document(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        match &self.inner.design {
            engine::Design::Component(component) => format1::Component {
                inner: (**component).clone(),
            }
            .into_py_any(py),
            // Without a folder: the files there do not hold the budget.
            engine::Design::Assembly { assembly, .. } => format1::Assembly {
                inner: (**assembly).clone(),
                folder: None,
            }
            .into_py_any(py),
        }
    }

    /// The components that the assembly names, with the budget written in.
    #[getter]
    fn components(&self) -> BTreeMap<String, format1::Component> {
        self.components
            .iter()
            .map(|(name, component)| {
                let inner = component.clone();
                (name.clone(), format1::Component { inner })
            })
            .collect()
    }

    /// The model of `document`, as the confirming run used it.
    #[getter]
    fn model(&self) -> Model {
        self.model.clone()
    }

    /// Every tolerance that was simulated.
    #[getter]
    fn entries(&self) -> Vec<Entry> {
        self.inner
            .entries
            .iter()
            .map(|entry| Entry {
                kind: kind_name(entry.kind),
                path: entry.path.clone(),
                shared_with: entry.shared_with.clone(),
                status: match entry.status {
                    engine::BudgetStatus::Budgeted => "budgeted",
                    engine::BudgetStatus::Fixed => "fixed",
                    engine::BudgetStatus::Stated => "stated",
                },
                value: entry.value,
                unit: entry.unit,
                replaced: entry.replaced,
                allowed: entry.allowed.map(|[loosest, tightest]| (loosest, tightest)),
                cost: entry.cost,
                share: entry.share,
                sensitivity: entry.sensitivity.clone(),
            })
            .collect()
    }

    /// Everything that was not budgeted or not simulated as written.
    #[getter]
    fn findings(&self) -> Vec<ToleranceFinding> {
        self.inner.findings.iter().map(ToleranceFinding::of_callout).collect()
    }

    /// The Monte Carlo run at the values of `document`.
    #[getter]
    fn confirmation(&self, py: Python<'_>) -> Py<Outcome> {
        self.confirmation.clone_ref(py)
    }

    /// The confirmed yield.
    #[getter]
    fn yielded(&self) -> Yield {
        Yield::wrap(self.inner.yielded())
    }

    /// The yield that was asked for.
    #[getter]
    fn required_yield(&self) -> f64 {
        self.inner.required_yield
    }

    /// Seed of every run.
    #[getter]
    fn seed(&self) -> u64 {
        self.inner.seed
    }

    /// Every run of the search, in order.
    #[getter]
    fn rounds(&self) -> Vec<Round> {
        self.inner
            .rounds
            .iter()
            .map(|round| Round {
                position: round.position,
                expected: round.expected,
                yielded: Yield::wrap(round.yielded),
                passed: round.passed,
            })
            .collect()
    }

    /// Trials over all rounds.
    #[getter]
    fn trials(&self) -> usize {
        self.inner.trials
    }

    /// The place of this budget on the path, and the path's last place.
    #[getter]
    fn position(&self) -> (usize, usize) {
        let [place, end] = self.inner.position;
        (place, end)
    }

    /// The place the first pass chose.
    #[getter]
    fn first_pass(&self) -> usize {
        self.inner.first_pass
    }

    /// The total cost of the budgeted values, by the cost weights.
    #[getter]
    fn cost(&self) -> f64 {
        self.inner.cost()
    }

    fn __repr__(&self) -> String {
        let share = self.inner.yielded().share;
        format!(
            "<ToleranceBudget {}, yield {:.4} [{:.4}, {:.4}] for {}, {}, {}>",
            self.inner.outcome,
            share.value,
            share.low,
            share.high,
            self.inner.required_yield,
            count_of(self.inner.entries.len(), "tolerance"),
            count_of(self.inner.findings.len(), "finding")
        )
    }
}

/// Registers the budget's classes.
///
/// # Errors
/// Propagates a failed `add_class` or `add_function`.
pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Ladder>()?;
    m.add_class::<Rule>()?;
    m.add_class::<Search>()?;
    m.add_class::<Entry>()?;
    m.add_class::<Round>()?;
    m.add_class::<Budget>()?;
    m.add_function(wrap_pyfunction!(standard_values, m)?)?;
    Ok(())
}
