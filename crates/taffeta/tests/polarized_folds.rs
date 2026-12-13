// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Polarized traces through the three imported folded prescriptions.
//!
//! `fold_mirror_90deg` (this crate's own fixture), `one_mirror_up_45deg` and
//! `simple_fold_mirror_up` (from `taffeta-io`) are the layouts a folded design
//! is written in: a coordinate break turns the frame, a mirror folds the axis,
//! and a return leg is written with a negative gap or a folded one. They import
//! (`import`) and their geometry is pinned in `tests/import.rs`; what this file
//! adds is that the same systems **trace polarized** — the field follows the
//! folded axes, the readout pair is carried through both folds, and the energy
//! ledger closes.
//!
//! The mirrors are given a coating with a known s/p phase split, so the trace has
//! something to read out: a bare `GLAS MIRROR` between two equal media is the
//! non-polarizing `√weight` fallback of `taffeta-core`'s amplitude rule, and
//! every number below would be trivially one.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use taffeta::import::{self, ImportedSystem};
use taffeta_core::coating::Coating;
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::material::lines;
use taffeta_core::polarization::{AmplitudeSource, JonesVector};
use taffeta_core::types::{Ray, Vec3};
use taffeta_materials::presets;
use taffeta_seq::system::ResolvedSystem;
use taffeta_seq::trace_polarized;

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The `taffeta-io` fixture directory: two of the three folds live there.
fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../taffeta-io/tests/fixtures")
        .join(name)
}

/// A fixture of this crate's own.
fn own_fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name)
}

/// A mirror coating with a known split: `r_s` at 0.9 and 0.3 rad, `r_p` at 0.5
/// and 1.1 rad. Nothing about it is a bare interface — that is the point.
#[derive(Debug, Clone, Copy)]
struct Silvered;

impl Coating for Silvered {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        let (rs, rp) = (phased(0.9, 0.3), phased(0.5, 1.1));
        Power {
            rs: rs.norm_sqr(),
            rp: rp.norm_sqr(),
            ts: 0.0,
            tp: 0.0,
        }
    }

    fn amplitudes(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Option<Amplitudes> {
        Some(Amplitudes {
            rs: phased(0.9, 0.3),
            rp: phased(0.5, 1.1),
            ts: Index::new(0.0, 0.0),
            tp: Index::new(0.0, 0.0),
            cos_t: Index::new(1.0, 0.0),
        })
    }
}

/// `mag·e^{i·phase}`.
fn phased(mag: f64, phase: f64) -> Index {
    Index::new(mag, 0.0) * Index::new(0.0, phase).exp()
}

/// A resolved fixture and how many mirrors it folds with.
type Resolved = core::result::Result<(ResolvedSystem, usize), Box<dyn std::error::Error>>;

/// Imports one of the three folds and coats every mirror with [`Silvered`].
fn folded_fixture(name: &str) -> Resolved {
    let path = if name == "fold_mirror_90deg.zmx" {
        own_fixture(name)
    } else {
        fixture(name)
    };
    let mut imported: ImportedSystem = import::from_zmx_file(path, &presets())?;
    let mut mirrors = 0;
    for row in &mut imported.system.surfaces {
        if row.surface.interaction.is_reflective() {
            row.surface.coating = Some(Arc::new(Silvered));
            mirrors += 1;
        }
    }
    let resolved = imported.system.resolve()?;
    Ok((resolved, mirrors))
}

/// The energy ledger of one polarized trace: every step's power is the one the
/// previous step left, the field ends at the last step's power, and the power
/// the surfaces removed is exactly `|E_in|² − |E_out|²`.
fn assert_ledger_closes(traced: &taffeta_seq::PolarizedTrace, what: &str) {
    let mut running = traced.power_in();
    assert!(running > 0.0, "{what}: the launch power must be positive");
    for step in &traced.steps {
        let slack = 1e-12 * running.max(1.0);
        assert!(
            (step.power_before - running).abs() <= slack,
            "{what}: surface {} starts at {} of {running}",
            step.surface,
            step.power_before
        );
        assert!(
            step.power_after <= step.power_before + slack,
            "{what}: surface {} gained power, {} to {}",
            step.surface,
            step.power_before,
            step.power_after
        );
        running = step.power_after;
    }
    let lost: f64 = traced
        .steps
        .iter()
        .map(|step| step.power_before - step.power_after)
        .sum();
    assert!(
        (traced.power_in() - traced.power() - lost).abs() <= 1e-12 * traced.power_in().max(1.0),
        "{what}: {} in, {} out, {lost} lost",
        traced.power_in(),
        traced.power()
    );
    assert!(
        (traced.power() - running).abs() <= 1e-12 * running.max(1.0),
        "{what}: the field ends at {} of the last step's {running}",
        traced.power()
    );
    assert!(
        (traced.scalar_power() - traced.power_in() * traced.trace.throughput).abs() <= 1e-12,
        "{what}: the scalar ledger"
    );
}

#[test]
fn the_three_imported_folds_trace_polarized_with_a_closed_ledger() -> TestResult {
    // Heights inside the 10 mm apertures, off axis so the two channels differ:
    // a ray down the middle would meet every mirror at the same angle and hide
    // a basis mistake.
    let launches = [(0.0, 0.0), (1.0, 1.0), (-1.0, 1.5), (2.0, -1.0), (-2.0, -0.5)];
    let states = [JonesVector::linear_45(), JonesVector::circular_right()];

    for (name, expected_mirrors) in [
        ("fold_mirror_90deg.zmx", 1_usize),
        ("one_mirror_up_45deg.zmx", 1),
        ("simple_fold_mirror_up.zmx", 2),
    ] {
        let (resolved, mirrors) = folded_fixture(name)?;
        assert_eq!(mirrors, expected_mirrors, "{name}: the file's own mirrors");
        for (x, y) in launches {
            let ray = Ray::new(Vec3::new(x, y, -30.0), Vec3::z(), lines::D, 1.0)?;
            for state in states {
                let traced = trace_polarized(&resolved, &ray, &state)?;
                assert!(
                    !traced.steps.is_empty(),
                    "{name} at ({x}, {y}): no surface was reached ({:?})",
                    traced.trace.blocked
                );
                assert!(
                    traced.trace.blocked.is_none(),
                    "{name} at ({x}, {y}): {:?}",
                    traced.trace.blocked
                );
                // The field followed the folds: at least one surface turned the
                // beam well off the launch axis in every fixture here.
                let exit = traced.trace.exit.direction;
                assert!((exit.norm() - 1.0).abs() < 1e-12, "{name}: the exit direction {exit:?}");
                assert!(
                    traced.trace.records.iter().any(|record| record.direction.z < 0.5),
                    "{name} at ({x}, {y}): no surface turned the beam off the axis"
                );
                // Every axis of the carried pair is finite, unit and transverse,
                // and so is the field it describes.
                let (s_hat, p_hat) = traced.output_basis.unwrap_or_else(|| panic!("{name}: a readout pair"));
                for (axis, label) in [(s_hat, "s"), (p_hat, "p")] {
                    assert!((axis.norm() - 1.0).abs() < 1e-12, "{name}: {label} is {axis:?}");
                    assert!(axis.dot(&exit).abs() < 1e-12, "{name}: {label} is not transverse");
                }
                assert!(s_hat.dot(&p_hat).abs() < 1e-12, "{name}: the pair is not orthogonal");
                assert!(
                    traced.field.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
                    "{name} at ({x}, {y}): the field is not finite"
                );
                assert!(
                    traced.power() > 0.0 && traced.power().is_finite(),
                    "{name}: power {}",
                    traced.power()
                );
                assert_ledger_closes(&traced, name);
                // The readout is defined, finite and inside Chipman's range: the
                // fold did not leave it without an axis to report against.
                if let Some(retardance) = traced.retardance() {
                    assert!(retardance.is_finite() && (0.0..=core::f64::consts::PI + 1e-12).contains(&retardance));
                    assert!(traced.signed_retardance().is_some(), "{name}: the signed readout");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn the_imported_double_pass_adds_the_two_mirrors_phase_splits() -> TestResult {
    // The hand-built check in `taffeta-seq` compares a folded path with its
    // unfolded twin to 1e-12; this is the same property on an imported layout.
    let (folded, _) = folded_fixture("simple_fold_mirror_up.zmx")?;
    let ray = Ray::new(Vec3::new(2.0, 1.0, -30.0), Vec3::z(), lines::D, 1.0)?;
    let traced = trace_polarized(&folded, &ray, &JonesVector::linear_45())?;
    let steps = traced
        .steps
        .iter()
        .filter(|step| step.source == AmplitudeSource::Coating)
        .count();
    assert_eq!(steps, 2, "two mirrors carry the coating");
    // The two coating splits add: `arg(r_p/r_s)` per mirror, in the plane the
    // folds leave the state in.
    let per_mirror = 1.1_f64 - 0.3;
    let retardance = traced
        .retardance()
        .unwrap_or_else(|| panic!("a coated fold has retardance"));
    let expected = (2.0 * per_mirror).min(core::f64::consts::PI);
    assert!(
        (retardance - expected).abs() < 1e-12,
        "retardance {retardance} vs {expected}"
    );
    // The diattenuation is the coating's own, applied twice: (|r_s|² − |r_p|²)
    // over their sum is unchanged by applying it twice.
    let (rs, rp) = (0.9_f64 * 0.9, 0.5 * 0.5);
    let want_d = (rs * rs - rp * rp).abs() / (rs * rs + rp * rp);
    assert!((traced.diattenuation().unwrap_or_default() - want_d).abs() < 1e-12);
    Ok(())
}
