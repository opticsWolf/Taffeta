//! What manufacturing errors do to a lens.
//!
//! A Format 1 document states ISO 10110 tolerances next to the prescription.
//! This module turns them into random builds of the traced system:
//!
//! 1. [`ToleranceModel`] reads the document. Every callout becomes a
//!    [`Tolerance`] or a [`ToleranceFinding`] that says why not. The errors of
//!    an assembly, which move whole parts, are among them.
//! 2. An [`Evaluation`] says what is measured on a build, and which
//!    [`Compensator`] refocuses it first.
//! 3. [`SensitivityReport`] applies one error at a time and ranks them.
//! 4. [`MonteCarlo`] draws all of them at once, many times, and reports
//!    percentiles and the yield with confidence intervals.
//! 5. [`InverseTolerancing`] goes the other way: from a requirement and a yield
//!    to the tolerances, written into the document.
//!
//! ```no_run
//! use taffeta::tolerance::{Evaluation, Metric, MonteCarlo, Requirement, ToleranceModel, ToleranceOptions};
//! use taffeta_core::types::lines;
//! use taffeta_materials::presets;
//! use taffeta_seq::Field;
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! let component = serde_json::from_str(&std::fs::read_to_string("lens.component.json")?)?;
//! let model = ToleranceModel::from_component(&component, &presets(), &ToleranceOptions::default())?;
//! for finding in model.findings() {
//!     println!("{finding}");
//! }
//! let spot = Metric::RmsSpot { field: Field::on_axis(), wavelengths_nm: vec![lines::D] };
//! let run = MonteCarlo::new(Evaluation::new(vec![spot], lines::D), vec![Some(Requirement::AtMost(0.01))]);
//! let share = run.run(&model)?.yielded.share;
//! println!("yield {:.3} ({:.3} to {:.3})", share.value, share.low, share.high);
//! # Ok(())
//! # }
//! ```

mod distribution;
mod inverse;
mod metric;
mod model;
mod monte_carlo;
mod sensitivity;
mod shape;
mod statistics;

pub use distribution::Distribution;
pub use inverse::{
    BudgetAction, BudgetEntry, BudgetOutcome, BudgetRound, BudgetRule, BudgetStatus, Design, InverseTolerancing,
    STANDARD_VALUES, StandardValues, ToleranceBudget, standard_values,
};
pub use metric::{BackFocus, Compensator, Evaluation, Measured, Metric, MetricRays, MtfDirection, NoCompensation};
pub use model::{
    CenteringSampling, IrregularityModel, MeltCorrelation, MountingErrors, PowerRule, Tolerance, ToleranceFinding,
    ToleranceFindingKind, ToleranceKind, ToleranceModel, ToleranceOptions,
};
pub use monte_carlo::{MetricSummary, MonteCarlo, MonteCarloResult, MonteCarloRun, Requirement, Trial, Yield};
pub use sensitivity::{RssPrediction, Sensitivity, SensitivityReport};
pub use statistics::{Interval, percentile_interval, wilson_interval};
