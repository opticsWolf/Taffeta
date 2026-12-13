// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The polarization invariants of an imported `DGRATING`, checked through
//! `taffeta-core`'s shared checker.
//!
//! The fixture is the one `tests/grating.rs` traces: a 5 µm period grating written
//! as a `DGRATING` surface on the back of an N-BK7 plate, order −1, image 30 mm
//! behind it. The grating has no s/p **power** model — an order's efficiency is a
//! power and the amplitudes behind it are equal on both channels — so this is the
//! sequential fixture where invariant (c) can be asked of an *imported* system:
//! on axis, where the plate's own faces are also blind to the state
//! (`T_s = T_p` at normal incidence), each of the two orthogonal input states must
//! book exactly the scalar throughput.
//!
//! Off axis the plate's refraction is an s/p power split, so (c) does not apply
//! and only (a) is checked: the field is transverse after every surface, which is
//! the property the F review's defect broke for a layer whose order leaves the
//! plane of incidence. The grating vector here is along y, so a ray launched in x
//! gives exactly that: a conical order.
//!
//! This file lives in the umbrella crate because the import does. The physics is
//! `taffeta-seq`'s and the checker is `taffeta-core`'s.

use std::path::{Path, PathBuf};

use taffeta::import;
use taffeta::import::ImportedSystem;
use taffeta_core::polarization::JonesVector;
use taffeta_core::polarization::invariants::Checker;
use taffeta_core::types::Ray;
use taffeta_materials::presets;
use taffeta_seq::aiming::Launcher;
use taffeta_seq::polarized::trace_polarized_recording;
use taffeta_seq::{Field, Pupil, trace, trace_polarized};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The directory the `taffeta-io` fixtures live in.
fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../taffeta-io/tests/fixtures")
}

/// The grating fixture, imported and ready to trace.
fn grating_system() -> ImportedSystem {
    import::from_zmx_file(fixtures().join("flat_transmission_grating.zmx"), &presets())
        .expect("the flat transmission grating imports")
}

/// The primary wavelength the file declares, nm.
fn primary_wavelength(imported: &ImportedSystem) -> f64 {
    imported.wavelengths[imported.primary_wavelength_index].nanometres
}

/// The chief ray of `field`, aimed at the stop the way an analysis launches it.
fn chief_ray(imported: &ImportedSystem, field: Field) -> Ray {
    let resolved = imported.system.resolve().expect("the system resolves");
    let launcher = Launcher::new(&resolved, primary_wavelength(imported)).expect("the launcher builds");
    launcher
        .launch(field, Pupil::on_axis())
        .expect("the chief ray launches")
}

/// **Invariant (a)** for one recorded trace: every surface's field against the
/// direction that surface left in (or the one it arrived in, when nothing left
/// it), plus **(b)** in its sequential form: `|E|²` is what the step booked, and
/// the field the chain of recorded amplitudes rebuilds is the field the trace
/// recorded.
fn sweep(checker: &mut Checker, name: &str, traced: &taffeta_seq::PolarizedTrace) {
    assert_eq!(traced.fields.len(), traced.steps.len(), "{name}: one field per step");
    assert_eq!(
        traced.trace.records.len(),
        traced.steps.len(),
        "{name}: one record per step"
    );
    for ((step, record), field) in traced.steps.iter().zip(&traced.trace.records).zip(&traced.fields) {
        let what = format!("{name}, surface {} ({:?})", step.surface, step.kind);
        let direction = if step.kind.is_some() {
            record.direction
        } else {
            record.incoming
        };
        checker.transverse(&what, field, &direction);
        checker.deposit(&what, field, step.power_after);
    }
}

/// **Invariants (a) and (b)** over the imported grating, on axis and off it.
#[test]
fn an_imported_grating_keeps_its_field_transverse() -> TestResult {
    let imported = grating_system();
    // x is out of the plane of incidence and the grating vector is along y, so
    // the order this field produces is conical: the case the F review's defect was
    // about. y keeps the order in the plane and is the control.
    let fields = [Field::on_axis(), Field::angle(4.0, 0.0), Field::angle(0.0, 6.0)];
    let mut checker = Checker::new("the imported DGRATING");
    let mut conical = 0;
    for field in fields {
        let ray = chief_ray(&imported, field);
        let resolved = imported.system.resolve()?;
        for state in JonesVector::orthogonal_pair() {
            let traced = trace_polarized_recording(&resolved, &ray, &state)?;
            sweep(&mut checker, &format!("{field:?}, {state:?}"), &traced);
            // A conical order is one whose direction is not perpendicular to the
            // `ŝ` the hit itself names: the thing `turning_pair` exists for.
            for record in &traced.trace.records {
                if !matches!(record.kind, Some(taffeta_core::BranchKind::Diffracted { .. })) {
                    continue;
                }
                let (s_hat, _) = taffeta_core::polarization::sp_basis_of_unit(&record.incoming, &record.normal);
                conical += usize::from(s_hat.dot(&record.direction).abs() > 1e-3);
            }
        }
    }
    checker.assert_clean();
    assert!(conical >= 2, "a conical order has to be in the sweep: {conical}");
    Ok(())
}

/// **Invariant (c)** on the imported grating, on axis: the plate's faces are
/// met at normal incidence (`T_s = T_p`) and the order's efficiency has no
/// polarization model, so neither state may book a different ledger from the
/// scalar trace.
#[test]
fn the_imported_grating_books_the_scalar_ledger_on_axis() -> TestResult {
    let imported = grating_system();
    let resolved = imported.system.resolve()?;
    let ray = chief_ray(&imported, Field::on_axis());
    let scalar = trace::trace(&resolved, &ray)?;
    let mut checker = Checker::new("the imported DGRATING, on axis");
    for state in JonesVector::orthogonal_pair() {
        let traced = trace_polarized(&resolved, &ray, &state)?;
        let power = traced.power() / traced.power_in();
        checker.ledger(
            &format!("{state:?}"),
            &[("throughput", power)],
            &[("throughput", scalar.throughput)],
            1.0,
        );
    }
    checker.assert_clean();
    Ok(())
}
