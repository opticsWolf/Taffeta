//! Prints tolerancing results as JSON, for the Python tests to compare with.
//!
//! ```text
//! cargo run --release -p taffeta --example tolerancing_reference -- lens.assembly.json
//! ```
//!
//! `crates/taffeta-py/tests/test_tolerance.py` runs this on the same document
//! with the same settings and expects every number to be equal. A float is
//! printed as text in its shortest exact form, because JSON has no infinity.

use std::error::Error;

use serde_json::{Value, json};
use taffeta::tolerance::{
    BackFocus, CenteringSampling, Distribution, Evaluation, IrregularityModel, Measured, MeltCorrelation, Metric,
    MetricRays, MonteCarlo, MtfDirection, NoCompensation, PowerRule, Requirement, SensitivityReport, Tolerance,
    ToleranceModel, ToleranceOptions, Yield,
};
use taffeta_core::material::lines;
use taffeta_io::document::{AssemblyDocument, ComponentRef};
use taffeta_materials::presets::presets;
use taffeta_seq::Field;
use taffeta_seq::aiming::AimingMode;
use taffeta_seq::analysis::{PupilPattern, SampledMtf, Sequence};

fn number(value: f64) -> Value {
    json!(format!("{value:?}"))
}

fn numbers(values: &[f64]) -> Value {
    values.iter().copied().map(number).collect()
}

fn measured(measured: &Measured) -> Value {
    json!({
        "values": numbers(&measured.values),
        "adjustment_mm": number(measured.adjustment_mm),
        "transmitted": number(measured.transmitted),
    })
}

fn yielded(yielded: &Yield) -> Value {
    let share = yielded.share;
    numbers(&[share.value, share.low, share.high, yielded.standard_error])
}

fn tolerance(tolerance: &Tolerance) -> Value {
    json!({
        "path": tolerance.path,
        "surfaces": tolerance.surfaces,
        "unit": tolerance.unit,
        "components": tolerance.components(),
        "dimensions": tolerance.dimensions(),
        "numbers": numbers(&[tolerance.minus, tolerance.plus, tolerance.centre(), tolerance.half_width()]),
        "std_devs": numbers(&tolerance.std_devs()),
    })
}

/// Everything one model and one run report.
fn case(model: &ToleranceModel, run: &MonteCarlo) -> Result<Value, Box<dyn Error>> {
    let report = SensitivityReport::run(model, &run.evaluation)?;
    let result = run.run(model)?;
    let metrics = 0..run.evaluation.metrics.len();
    Ok(json!({
        "tolerances": model.tolerances().iter().map(tolerance).collect::<Vec<_>>(),
        "findings": model.findings().iter().map(|f| [&f.path, &f.detail]).collect::<Vec<_>>(),
        "build_findings": model.build_findings().iter().map(|f| [&f.path, &f.detail]).collect::<Vec<_>>(),
        "sensitivity": {
            "nominal": measured(&report.nominal),
            "entries": report.entries.iter().map(|entry| json!({
                "tolerance": entry.tolerance,
                "component": entry.component,
                "at_minus": entry.at_minus.as_ref().map(measured),
                "at_plus": entry.at_plus.as_ref().map(measured),
            })).collect::<Vec<_>>(),
            "ranking": metrics.clone().map(|metric| {
                report.ranking(metric).into_iter().map(|(index, change)| json!([index, number(change)]))
                    .collect::<Vec<_>>()
            }).collect::<Vec<_>>(),
            "order": report.order(),
            "rss": metrics.map(|metric| {
                let rss = report.rss(metric);
                numbers(&[rss.mean, rss.std_dev, rss.change_at_limits])
            }).collect::<Vec<_>>(),
        },
        "monte_carlo": {
            "nominal": measured(&result.nominal),
            "yielded": yielded(&result.yielded),
            "failed": result.failed,
            "sobol_dimensions": result.sobol_dimensions,
            "pseudo_dimensions": result.pseudo_dimensions,
            "metrics": result.metrics.iter().map(|metric| json!({
                "moments": numbers(&[metric.nominal, metric.mean, metric.std_dev]),
                "percentiles": metric.percentiles.iter().map(|&(share, interval)| {
                    numbers(&[share, interval.value, interval.low, interval.high])
                }).collect::<Vec<_>>(),
                "yielded": metric.yielded.as_ref().map(yielded),
            })).collect::<Vec<_>>(),
            "trials": result.trials.iter().map(|trial| json!({
                "errors": numbers(&trial.errors),
                "measured": trial.outcome.as_ref().ok().map(measured),
                "failure": trial.outcome.as_ref().err(),
            })).collect::<Vec<_>>(),
        },
    }))
}

fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("the path of an assembly document is missing")?;
    let assembly: AssemblyDocument = serde_json::from_str(&std::fs::read_to_string(path)?)?;
    let catalogue = presets();
    let build = |options: &ToleranceOptions| {
        ToleranceModel::from_assembly(&assembly, &|_: &ComponentRef| None, &catalogue, options)
    };
    let (axis, edge) = (Field::on_axis(), Field::angle_y(5.0));
    let wavefront = |field| Metric::RmsWavefront {
        field,
        wavelength_nm: lines::D,
    };

    // Every default, with more dimensions than Sobol points have.
    let default = build(&ToleranceOptions::default())?;
    let paraxial = MonteCarlo {
        trials: 128,
        seed: 1,
        ..MonteCarlo::new(
            Evaluation::new(vec![wavefront(axis), wavefront(edge)], lines::D),
            vec![None, Some(Requirement::AtMost(0.66))],
        )
    };

    // Every option away from its default, and the best focus.
    let options = ToleranceOptions {
        radius: Distribution::Uniform,
        thickness: Distribution::Uniform,
        form: Distribution::Parabolic,
        material: Distribution::TruncatedNormal { sigmas: 3.0 },
        centering: CenteringSampling::PerAxis(Distribution::Uniform),
        irregularity: IrregularityModel::LowOrderZernike,
        power: PowerRule::SurfaceNormal,
        melt: MeltCorrelation::PerGlass,
        ..ToleranceOptions::default()
    };
    let changed = build(&options)?;
    let best = MonteCarlo {
        trials: 32,
        batches: 4,
        sequence: Sequence::Pseudo,
        seed: 7,
        percentiles: vec![0.25, 0.75],
        confidence: 0.8,
        ..MonteCarlo::new(
            Evaluation::new(vec![wavefront(axis), wavefront(edge)], lines::D).with_compensator(BackFocus::Best {
                metric: wavefront(axis),
                range_mm: 0.2,
            }),
            vec![Some(Requirement::AtMost(0.15)), Some(Requirement::Between(0.2, 0.26))],
        )
    };

    // Every metric, other rays, no compensation, and errors so large that some
    // builds cannot be measured.
    let half = build(&ToleranceOptions {
        irregularity: IrregularityModel::HalfAstigmatismHalfSpherical,
        ..ToleranceOptions::default()
    })?;
    let mut plain = Evaluation::new(
        vec![
            Metric::RmsSpot {
                field: edge,
                wavelengths_nm: vec![lines::F, lines::D, lines::C],
            },
            Metric::Mtf {
                field: edge,
                wavelength_nm: lines::D,
                frequency_cpmm: 20.0,
                direction: MtfDirection::Tangential,
            },
            Metric::Mtf {
                field: edge,
                wavelength_nm: lines::D,
                frequency_cpmm: 20.0,
                direction: MtfDirection::Sagittal,
            },
            Metric::Mtf {
                field: edge,
                wavelength_nm: lines::D,
                frequency_cpmm: 20.0,
                direction: MtfDirection::Lowest,
            },
            Metric::FocalLength {
                wavelength_nm: lines::D,
            },
            Metric::BackFocus {
                wavelength_nm: lines::D,
            },
            Metric::Boresight {
                field: axis,
                wavelength_nm: lines::D,
            },
        ],
        lines::D,
    )
    .with_compensator(NoCompensation);
    plain.rays = MetricRays {
        pupil: PupilPattern::Sobol { points: 64, seed: 3 },
        aiming: AimingMode::RealIterative,
        mtf: SampledMtf {
            points: 64,
            scrambles: 2,
            sequence: Sequence::Sobol,
        },
    };
    let plain = MonteCarlo {
        trials: 16,
        batches: 2,
        seed: 3,
        ..MonteCarlo::new(
            plain,
            vec![
                None,
                Some(Requirement::AtLeast(0.3)),
                None,
                None,
                Some(Requirement::Between(49.9, 50.1)),
                None,
                None,
            ],
        )
    };

    // Trial 5 of the first run, rebuilt alone and refocused.
    let prepared = paraxial.prepare(&default)?;
    let trial = default.system(&prepared.errors(5))?;
    let evaluation = &paraxial.evaluation;
    let (_, adjustment_mm) = evaluation
        .compensator
        .compensate(default.nominal(), trial.clone(), &evaluation.rays)?;

    let output = json!({
        "default": case(&default, &paraxial)?,
        "changed": case(&changed, &best)?,
        "plain": case(&half.scaled(1000.0), &plain)?,
        "rebuilt": {
            "measured": measured(&evaluation.measure(&trial)?),
            "adjustment_mm": number(adjustment_mm),
        },
    });
    println!("{output}");
    Ok(())
}
