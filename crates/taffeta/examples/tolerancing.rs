//! Tolerances a Cooke triplet and prints its sensitivities, yield and run times.
//!
//! ```text
//! cargo run --release -p taffeta --example tolerancing [trials]
//! ```

use std::error::Error;
use std::time::Instant;

use serde_json::json;
use taffeta::tolerance::{
    BackFocus, Evaluation, Metric, MonteCarlo, NoCompensation, Requirement, SensitivityReport, ToleranceModel,
    ToleranceOptions,
};
use taffeta::{ExportOptions, export_system};
use taffeta_core::Aperture;
use taffeta_core::material::lines;
use taffeta_io::document::{ComponentDocument, ComponentRef};
use taffeta_materials::presets::presets;
use taffeta_seq::analysis::Sequence;
use taffeta_seq::{Field, Pupil};

/// Stop radius in mm.
const STOP_MM: f64 = 4.0;
/// The off-axis field, in degrees.
const FIELD_DEG: f64 = 5.0;

/// The preset triplet as documents, with one set of tolerances on every lens.
fn cooke(irregularity: bool, centering: bool) -> Result<ToleranceModel, Box<dyn Error>> {
    let catalogue = presets();
    let mut system = taffeta_seq::presets::cooke_triplet_50mm(&catalogue)?;
    system.surfaces[3].surface.aperture = Some(Aperture::circular(STOP_MM));
    let export = export_system(&system, &catalogue, &ExportOptions::new("cooke"))?;
    let mut parts: Vec<(String, ComponentDocument)> = Vec::new();
    for part in export.components {
        let mut document = serde_json::to_value(&part.document)?;
        document["datums"] = json!({ "C": { "kind": "outer_cylinder" } });
        document["surfaces"][0]["medium_after"]["tolerances"] = json!({ "delta_n": 0.0005, "delta_vd_pct": 0.5 });
        for face in 0..2 {
            let mut tolerances = json!({ "form": { "power_fringes": 3.0 } });
            if centering {
                tolerances["centering"] = json!({ "tilt_arcmin": 1.0, "datum_ref": "C" });
            }
            if irregularity {
                tolerances["form"]["irregularity_fringes"] = json!(0.5);
            }
            if face == 0 {
                tolerances["to_next_mm"] = json!({ "plus": 0.03 });
            }
            document["surfaces"][face]["tolerances"] = tolerances;
        }
        parts.push((part.file, serde_json::from_value(document)?));
    }
    let load = |reference: &ComponentRef| match reference {
        ComponentRef::Path { path } => parts
            .iter()
            .find(|(file, _)| file == path)
            .map(|(_, document)| document.clone()),
        _ => None,
    };
    let assembly = export.assembly.ok_or("a triplet is an assembly")?;
    Ok(ToleranceModel::from_assembly(
        &assembly,
        &load,
        &catalogue,
        &ToleranceOptions::default(),
    )?)
}

fn evaluation_pupil(evaluation: &Evaluation) -> Vec<Pupil> {
    evaluation.rays.pupil.points()
}

fn wavefront(field: Field) -> Metric {
    Metric::RmsWavefront {
        field,
        wavelength_nm: lines::D,
    }
}

fn main() -> Result<(), Box<dyn Error>> {
    let argument = std::env::args().nth(1);
    let off_axis = Field::angle_y(FIELD_DEG);
    if argument.as_deref() == Some("--sobol-15") {
        let model = cooke(false, false)?;
        let evaluation = Evaluation::new(vec![wavefront(Field::on_axis()), wavefront(off_axis)], lines::D)
            .with_compensator(BackFocus::Paraxial {
                wavelength_nm: lines::D,
            });
        return percentile_spread(&evaluation, &[&model]);
    }
    let trials: usize = argument.map_or(Ok(4096), |n| n.parse())?;
    let model = cooke(true, true)?;
    println!(
        "{} tolerances, {} dimensions, {} findings",
        model.tolerances().len(),
        model.dimensions(),
        model.findings().len()
    );

    // Uncompensated single-tolerance changes, for a comparison with other programs.
    let nominal = model.nominal();
    println!("\n# prescription: curvature, thickness, d index after, semi-diameter");
    for surface in &nominal.surfaces {
        println!(
            "{:?} {:?} {:?} {:?}",
            surface.surface.geometry.paraxial_curvature(),
            surface.thickness_mm,
            surface.medium_after.n(lines::D),
            surface.semi_diameter_mm().unwrap_or(0.0)
        );
    }
    let spot = |field| Metric::RmsSpot {
        field,
        wavelengths_nm: vec![lines::D],
    };
    let plain = Evaluation::new(
        vec![
            Metric::FocalLength {
                wavelength_nm: lines::D,
            },
            spot(Field::on_axis()),
            spot(off_axis),
        ],
        lines::D,
    )
    .with_compensator(NoCompensation);
    let report = SensitivityReport::run(&model, &plain)?;
    println!(
        "# nominal {:?}, transmitted {}",
        report.nominal.values, report.nominal.transmitted
    );
    for pupil in evaluation_pupil(&plain) {
        println!("PUPIL {:?} {:?}", pupil.px, pupil.py);
    }
    println!("# kind component surface limit: change of each metric at minus and plus");
    for entry in &report.entries {
        let tolerance = &model.tolerances()[entry.tolerance];
        print!(
            "SENS {:?} {} {} {:?}",
            tolerance.kind, entry.component, tolerance.surfaces[0], tolerance.plus
        );
        for measured in [&entry.at_minus, &entry.at_plus] {
            let values = &measured.as_ref().ok_or("every single error can be measured")?.values;
            for (value, nominal) in values.iter().zip(&report.nominal.values) {
                print!(" {:e}", value - nominal);
            }
        }
        println!();
    }

    println!("\n# Monte Carlo of the same uncompensated metrics: percentile and 95 % interval");
    let run = MonteCarlo {
        trials,
        seed: 2,
        ..MonteCarlo::new(plain, vec![None; 3])
    };
    for metric in &run.run(&model)?.metrics {
        print!("MC");
        for (_, interval) in &metric.percentiles {
            print!(" {:.6} {:.6} {:.6}", interval.value, interval.low, interval.high);
        }
        println!();
    }

    println!("\n# ranking by compensated change of the off-axis RMS wavefront, waves");
    let evaluation = Evaluation::new(vec![wavefront(Field::on_axis()), wavefront(off_axis)], lines::D);
    let started = Instant::now();
    let report = SensitivityReport::run(&model, &evaluation)?;
    println!(
        "{} entries in {:.1} ms",
        report.entries.len(),
        started.elapsed().as_secs_f64() * 1e3
    );
    for (tolerance, change) in report.ranking(1).into_iter().take(8) {
        println!("{change:.5} {}", model.tolerances()[tolerance].path);
    }

    println!("\n# RSS against Monte Carlo, off-axis RMS wavefront");
    for scale in [0.1, 1.0] {
        let scaled = model.scaled(scale);
        let rss = SensitivityReport::run(&scaled, &evaluation)?.rss(1);
        let run = MonteCarlo {
            trials,
            seed: 1,
            ..MonteCarlo::new(evaluation.clone(), vec![None; 2])
        };
        let summary = &run.run(&scaled)?.metrics[1];
        println!(
            "scale {scale}: Monte Carlo {:.6} ± {:.6}, RSS {:.6} ± {:.6}",
            summary.mean, summary.std_dev, rss.mean, rss.std_dev
        );
    }

    println!("\n# yield: RMS wavefront on axis and at {FIELD_DEG}°, {trials} trials");
    let limits = vec![Some(Requirement::AtMost(0.15)), Some(Requirement::AtMost(0.26))];
    let best = BackFocus::best(wavefront(Field::on_axis()));
    for (name, evaluation) in [
        ("none", evaluation.clone().with_compensator(NoCompensation)),
        ("paraxial", evaluation.clone()),
        ("best", evaluation.clone().with_compensator(best)),
    ] {
        let run = MonteCarlo {
            trials,
            seed: 1,
            ..MonteCarlo::new(evaluation, limits.clone())
        };
        let started = Instant::now();
        let result = run.run(&model)?;
        let elapsed = started.elapsed().as_secs_f64();
        let share = result.yielded.share;
        println!(
            "{name}: yield {:.4} [{:.4}, {:.4}], batch standard error {:.4}, failed {}, {:.0} trials/s",
            share.value,
            share.low,
            share.high,
            result.yielded.standard_error,
            result.failed,
            trials as f64 / elapsed
        );
        for metric in &result.metrics {
            print!(
                "  nominal {:.4}, mean {:.4}, sd {:.4}",
                metric.nominal, metric.mean, metric.std_dev
            );
            for (share, interval) in &metric.percentiles {
                print!(
                    ", p{:.0} {:.4} [{:.4}, {:.4}]",
                    share * 100.0,
                    interval.value,
                    interval.low,
                    interval.high
                );
            }
            println!();
        }
    }

    println!("\n# time per trial on one thread");
    let one = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    for (name, model) in [
        ("without irregularity", cooke(false, true)?),
        ("with irregularity", cooke(true, true)?),
    ] {
        let run = MonteCarlo {
            trials: 512,
            ..MonteCarlo::new(evaluation.clone(), vec![None; 2])
        };
        let prepared = run.prepare(&model)?;
        one.install(|| (0..64).for_each(|index| drop(prepared.trial(index))));
        let started = Instant::now();
        one.install(|| (0..512).for_each(|index| drop(prepared.trial(index))));
        println!("{name}: {:.1} µs", started.elapsed().as_secs_f64() * 1e6 / 512.0);
    }

    let few = cooke(false, true)?;
    percentile_spread(&evaluation, &[&few, &model])
}

fn percentile_spread(evaluation: &Evaluation, models: &[&ToleranceModel]) -> Result<(), Box<dyn Error>> {
    println!("\n# spread of the 90th percentile over 64 seeds, off-axis RMS wavefront");
    for &model in models {
        let name = format!("{} dimensions", model.dimensions());
        for trials in [128, 256, 512] {
            let mut spread = Vec::new();
            for sequence in [Sequence::Pseudo, Sequence::Sobol] {
                let mut values = Vec::new();
                for seed in 0..64 {
                    let run = MonteCarlo {
                        trials,
                        batches: 2,
                        sequence,
                        seed,
                        percentiles: vec![0.9],
                        ..MonteCarlo::new(evaluation.clone(), vec![None; 2])
                    };
                    values.push(run.run(model)?.metrics[1].percentiles[0].1.value);
                }
                let mean = values.iter().sum::<f64>() / 64.0;
                spread.push((values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / 63.0).sqrt());
            }
            println!(
                "{name}, {trials} trials: pseudo {:.6}, Sobol {:.6}, variance ratio {:.2}",
                spread[0],
                spread[1],
                (spread[0] / spread[1]).powi(2)
            );
        }
    }
    Ok(())
}
