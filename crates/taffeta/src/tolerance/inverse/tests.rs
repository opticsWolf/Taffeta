//! What needs the inside of the search: the prediction models and the walk.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use taffeta_io::document::{AssemblyDocument, ComponentRef};
use taffeta_materials::presets::presets;
use taffeta_seq::Field;

use super::path::{Figure, Path, factors, figures_on, scale_of};
use super::*;
use crate::tolerance::sensitivity::Scale;
use crate::tolerance::{BackFocus, Evaluation, Metric, Requirement};

fn cooke() -> Design {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../taffeta-py/examples/data/cooke_toleranced.assembly.json"
    );
    let assembly: AssemblyDocument = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    Design::from_assembly(assembly, &|_: &ComponentRef| None).unwrap()
}

fn wavefront(field: Field) -> Metric {
    Metric::RmsWavefront {
        field,
        wavelength_nm: lines::D,
    }
}

/// The first pass against the Monte Carlo at places along the path, for four
/// models. Each predicts the 90th percentile of the metric. The error is given
/// as a share of the true change from nominal, which is what a budget divides.
///
/// A debug build is slow, so it tries three places with 256 trials. A release
/// build tries five with 512; the report quotes those numbers.
#[test]
fn the_squared_scale_predicts_an_rms_figure_best() {
    let catalogue = presets();
    let options = ToleranceOptions::default();
    let (trials, step) = if cfg!(debug_assertions) { (256, 4) } else { (512, 2) };
    let axis = wavefront(Field::on_axis());
    let edge = wavefront(Field::angle_y(5.0));
    let spot = Metric::RmsSpot {
        field: Field::angle_y(5.0),
        wavelengths_nm: vec![lines::D],
    };
    let mut squares = [0.0_f64; 4];
    let mut count_of = 0.0;
    for (name, metric) in [("axis", axis.clone()), ("edge", edge), ("spot", spot)] {
        let evaluation =
            Evaluation::new(vec![metric.clone()], lines::D).with_compensator(BackFocus::best(axis.clone()));
        let run = MonteCarlo {
            trials,
            ..MonteCarlo::new(evaluation.clone(), vec![Some(Requirement::AtMost(1.0))])
        };
        let search = InverseTolerancing::new(run.clone(), 0.9);
        let (setup, model) = search.set_up(&cooke(), &catalogue, &options).unwrap();
        let count = model.tolerances().len();
        let report = SensitivityReport::run(&model, &evaluation).unwrap();
        let rungs: Vec<Rung> = setup.varied.iter().map(|(_, rung)| rung.clone()).collect();
        assert_eq!(scale_of(&metric), Scale::Squared);
        let figure = |scale: Scale| -> Figure {
            let requirement = [Some(Requirement::AtMost(1.0))];
            figures_on(
                &report,
                std::slice::from_ref(&metric),
                &requirement,
                model.tolerances(),
                |_| scale,
            )
            .remove(0)
        };
        let path = Path::new(&rungs, &[figure(Scale::Squared)], count);
        for eighths in (0..=8).step_by(step) {
            let position = path.end() * eighths / 8;
            let budget = setup.design(&path.levels(rungs.len(), position));
            let result = run.run(&budget.model(&catalogue, &options).unwrap()).unwrap();
            let truth = result.metrics[0].percentiles[1].1.value;
            let nominal = result.metrics[0].nominal;
            let factors = factors(&rungs, &path.levels(rungs.len(), position), count);
            let plain = figure(Scale::Plain);
            let mut linear = plain.clone();
            linear.drop_shift();
            let squared = figure(Scale::Squared);
            // The 90 % point of a normal distribution, back on the metric's scale.
            let point = |(mean, variance): (f64, f64)| mean + 1.281_552 * variance.sqrt();
            let (mean, variance) = squared.moments(&factors);
            let without = (mean, variance - squared.squares(&factors));
            let predicted = [
                point(linear.moments(&factors)),
                point(plain.moments(&factors)),
                point(without).sqrt(),
                point((mean, variance)).sqrt(),
            ];
            let errors = predicted.map(|value| (value - truth) / (truth - nominal));
            println!(
                "{name} at {position}/{}: nominal {nominal:.5}, 90 % {truth:.5}; error of linear {:+.2}, parabola {:+.2}, \
                 squared {:+.2}, squared with coherent spread {:+.2}",
                path.end(),
                errors[0],
                errors[1],
                errors[2],
                errors[3]
            );
            count_of += 1.0;
            for (sum, error) in squares.iter_mut().zip(errors) {
                *sum += error * error;
            }
        }
    }
    let rms = squares.map(|sum| (sum / count_of).sqrt());
    println!("RMS error, as a share of the change: {rms:.3?}");
    assert!(rms[..3].iter().all(|other| rms[3] < *other), "{rms:?}");
    assert!(rms[3] < 0.2, "{rms:?}");
}

/// Every pair of targets on made-up pass patterns: passes of the tighter one are
/// a subset of the looser one's, and its start is no earlier.
#[test]
fn a_looser_target_never_ends_later_on_any_pattern() {
    const END: usize = 5;
    for loose in 0..1_u32 << END {
        for tight in (0..1_u32 << END).filter(|tight| tight & !loose == 0) {
            let run = |pattern: u32, start: usize, limit: usize| {
                // The end of the path always passes; it is checked before a walk.
                let mut passes = |place: usize| Ok(place == END || pattern >> place & 1 == 1);
                walk(start, END, limit, &mut passes).unwrap()
            };
            for limit in 1..=END + 1 {
                for later in 0..=END {
                    for earlier in 0..=later {
                        let (tight, loose) = (run(tight, later, limit), run(loose, earlier, limit));
                        assert!(loose.1 <= tight.1, "{loose:?} after {tight:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn the_needed_passes_are_the_fewest_that_clear_the_target() {
    for (trials, required) in [(1024, 0.9), (512, 0.95), (64, 0.5)] {
        let needed = passes_needed(trials, required, 0.95).unwrap();
        assert!(wilson_interval(needed, trials, 0.95).low >= required);
        assert!(wilson_interval(needed - 1, trials, 0.95).low < required);
    }
    assert_eq!(passes_needed(64, 0.95, 0.95), None);
}
