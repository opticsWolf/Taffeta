//! Finds the tolerances a Cooke triplet needs for a yield, and writes them into
//! its Format 1 document.
//!
//! ```text
//! cargo run --release -p taffeta --example inverse_tolerancing [-- --out budget.json]
//! ```
//!
//! `--seeds`, `--ladder`, `--margin` and `--timing` print the measurements of
//! `docs/t6-inverse-tolerancing-report.md` instead.

use std::error::Error;
use std::time::Instant;

use taffeta::tolerance::{
    BackFocus, BudgetStatus, Design, Evaluation, InverseTolerancing, Metric, MonteCarlo, Requirement, ToleranceBudget,
    ToleranceOptions,
};
use taffeta_core::material::{MaterialLibrary, lines};
use taffeta_io::document::AssemblyDocument;
use taffeta_materials::presets::presets;
use taffeta_seq::Field;

type Outcome<T> = Result<T, Box<dyn Error>>;

/// The off-axis field, in degrees.
const FIELD_DEG: f64 = 5.0;
/// The largest RMS wavefront error on axis and off axis, in waves. They are
/// chosen for the example and are not a specification.
const LIMITS: [f64; 2] = [0.15, 0.26];

/// The triplet of the Python examples. The budget replaces the tolerances it states.
fn cooke() -> Outcome<Design> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../taffeta-py/examples/data/cooke_toleranced.assembly.json"
    );
    let assembly: AssemblyDocument = serde_json::from_str(&std::fs::read_to_string(path)?)?;
    Ok(Design::from_assembly(assembly, &|_| None)?)
}

/// RMS wavefront on axis and off axis, at the best axial focus.
fn search(limits: [f64; 2], required_yield: f64) -> InverseTolerancing {
    let wavefront = |field| Metric::RmsWavefront {
        field,
        wavelength_nm: lines::D,
    };
    let axis = wavefront(Field::on_axis());
    let evaluation = Evaluation::new(vec![axis.clone(), wavefront(Field::angle_y(FIELD_DEG))], lines::D)
        .with_compensator(BackFocus::best(axis));
    let run = MonteCarlo {
        seed: 1,
        ..MonteCarlo::new(
            evaluation,
            limits.map(|limit| Some(Requirement::AtMost(limit))).to_vec(),
        )
    };
    InverseTolerancing::new(run, required_yield)
}

/// The same limits as a multiple of the nominal values.
fn times_nominal(factor: f64) -> [f64; 2] {
    [0.140_24, 0.239_00].map(|nominal| nominal * factor)
}

fn print_budget(budget: &ToleranceBudget) {
    println!("{}: {}", budget.outcome, budget.reason);
    println!(
        "{} rounds of {} trials, seed {}; place {} of {} on the path, first pass {}; cost {:.1}",
        budget.rounds.len(),
        budget.confirmation.trials.len(),
        budget.seed,
        budget.position[0],
        budget.position[1],
        budget.first_pass,
        budget.cost()
    );
    println!("  value             share  change on axis, off axis   callout");
    for entry in &budget.entries {
        println!(
            "  ± {:<7} {:<7} {:5.1} %   {:.5}   {:.5}   {}{}",
            entry.value,
            entry.unit,
            100.0 * entry.share,
            entry.sensitivity[0],
            entry.sensitivity[1],
            entry.path,
            match entry.status {
                BudgetStatus::Budgeted => "",
                BudgetStatus::Fixed => " (fixed)",
                BudgetStatus::Stated => " (as stated)",
            }
        );
    }
    for finding in &budget.findings {
        println!("  {:?}: {finding}", finding.kind);
    }
}

/// The budget of the example, tried with other seeds.
fn seeds(design: &Design, catalogue: &MaterialLibrary, options: &ToleranceOptions) -> Outcome<()> {
    for required_yield in [0.8, 0.9, 0.95] {
        let search = search(LIMITS, required_yield);
        let budget = search.solve(design, catalogue, options)?;
        println!("\nrequired {required_yield}: {}", budget.reason);
        let model = budget.design.model(catalogue, options)?;
        let mut run = search.run.clone();
        let mut shares = Vec::new();
        for seed in 101..=116 {
            run.seed = seed;
            shares.push(run.run(&model)?.yielded.share.value);
        }
        println!("seeds 101 to 116: {shares:.4?}");
        println!(
            "lowest {:.4}, mean {:.4}, below target {}",
            shares.iter().copied().fold(1.0, f64::min),
            shares.iter().sum::<f64>() / shares.len() as f64,
            shares.iter().filter(|share| **share < required_yield).count()
        );
    }
    Ok(())
}

/// Targets from tight to loose.
fn ladder(design: &Design, catalogue: &MaterialLibrary, options: &ToleranceOptions) -> Outcome<()> {
    for required_yield in [0.8, 0.95] {
        println!("\nrequired {required_yield}: limit / nominal, outcome, place, first pass, rounds, yield, cost");
        let mut before: Option<ToleranceBudget> = None;
        for factor in [1.01, 1.03, 1.04, 1.05, 1.07, 1.1, 1.15, 1.2, 1.3, 1.5, 1.8] {
            let budget = search(times_nominal(factor), required_yield).solve(design, catalogue, options)?;
            let tighter = before.as_ref().map_or(0, |before| {
                let pairs = budget.entries.iter().zip(&before.entries);
                pairs.filter(|(now, before)| now.value < before.value).count()
            });
            let share = budget.yielded().share;
            println!(
                "{factor:<5} {:<58} {:>3}/{} {:>3} {:>2}  {:.4} [{:.4}, {:.4}]  {:6.1}  tighter than before: {tighter}",
                budget.outcome.to_string(),
                budget.position[0],
                budget.position[1],
                budget.first_pass,
                budget.rounds.len(),
                share.value,
                share.low,
                share.high,
                budget.cost()
            );
            before = Some(budget);
        }
    }
    Ok(())
}

/// What the lower end of the interval costs against the estimate itself.
fn margin(design: &Design, catalogue: &MaterialLibrary, options: &ToleranceOptions) -> Outcome<()> {
    for trials in [256, 1024, 4096] {
        for (rule, confidence) in [("lower end, 95 %", 0.95), ("estimate alone", 1e-9)] {
            let mut search = search(LIMITS, 0.9);
            search.run.trials = trials;
            search.run.confidence = confidence;
            let budget = search.solve(design, catalogue, options)?;
            println!(
                "{trials} trials, {rule}: place {}, yield {:.4}, cost {:.1}",
                budget.position[0],
                budget.yielded().share.value,
                budget.cost()
            );
        }
    }
    Ok(())
}

fn timing(design: &Design, catalogue: &MaterialLibrary, options: &ToleranceOptions) -> Outcome<()> {
    for run in 1..=3 {
        let started = Instant::now();
        let budget = search(LIMITS, 0.9).solve(design, catalogue, options)?;
        println!(
            "run {run}: {:.2} s for {} rounds, {} trials",
            started.elapsed().as_secs_f64(),
            budget.rounds.len(),
            budget.trials
        );
    }
    Ok(())
}

fn main() -> Outcome<()> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let (design, catalogue, options) = (cooke()?, presets(), ToleranceOptions::default());
    match arguments.first().map(String::as_str) {
        Some("--seeds") => return seeds(&design, &catalogue, &options),
        Some("--ladder") => return ladder(&design, &catalogue, &options),
        Some("--margin") => return margin(&design, &catalogue, &options),
        Some("--timing") => return timing(&design, &catalogue, &options),
        _ => {}
    }
    let budget = search(LIMITS, 0.9).solve(&design, &catalogue, &options)?;
    print_budget(&budget);
    println!("  place, expected yield, yield of each round:");
    for round in &budget.rounds {
        println!(
            "  {:>4}  {:.4}  {:.4}",
            round.position, round.expected, round.yielded.share.value
        );
    }

    // The document is what was simulated: read it back and run it forward.
    let Design::Assembly { assembly, .. } = &budget.design else {
        return Err("the triplet is an assembly".into());
    };
    let text = serde_json::to_string_pretty(assembly)?;
    let read = Design::from_assembly(serde_json::from_str(&text)?, &|_| None)?;
    let forward = search(LIMITS, 0.9).run.run(&read.model(&catalogue, &options)?)?;
    println!(
        "forward run from the document: equal {}",
        forward == budget.confirmation
    );
    if let [flag, path] = arguments.as_slice()
        && flag == "--out"
    {
        std::fs::write(path, text)?;
        println!("wrote {path}");
    }
    Ok(())
}
