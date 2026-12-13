//! Tabulated materials: interpolation, the out-of-range policy, and the
//! extinction attached to a formula.
//!
//! Moved here from `taffeta-core/src/material/table.rs`; `Tabulated` is now
//! [`Table`], a navette model that a [`NavetteMaterial`] gives a name and a
//! declared range.

use std::sync::Arc;

use taffeta_core::material::Material;
use taffeta_materials::NavetteMaterial;
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::table::{Absorbing, Interpolation, OutOfRange, SampleTable, Table, TableError};

fn table(points: &[(f64, f64)], interp: Interpolation, policy: OutOfRange) -> SampleTable {
    match SampleTable::from_points(points, interp, policy) {
        Ok(table) => table,
        Err(error) => panic!("the test table must be valid: {error}"),
    }
}

#[test]
fn cubic_spline_interpolates_smoothly() {
    // Sample sin at one-degree steps; the spline recovers the midpoints.
    let pairs: Vec<(f64, f64)> = (0..=90)
        .map(|d| (f64::from(d), (f64::from(d) * core::f64::consts::PI / 180.0).sin()))
        .collect();
    let samples = table(&pairs, Interpolation::Cubic, OutOfRange::Clamp);
    let mid = samples.value(45.5);
    let expected = (45.5 * core::f64::consts::PI / 180.0).sin();
    assert!((mid - expected).abs() < 1e-6, "got {mid}, want {expected}");
}

#[test]
fn linear_interpolation_is_exact_at_the_samples() {
    let samples = table(
        &[(400.0, 1.5), (600.0, 1.6), (800.0, 1.7)],
        Interpolation::Linear,
        OutOfRange::Clamp,
    );
    assert!((samples.value(600.0) - 1.6).abs() < 1e-15);
    assert!((samples.value(500.0) - 1.55).abs() < 1e-15);
    assert!((samples.value(700.0) - 1.65).abs() < 1e-15);
}

#[test]
fn tables_need_two_points() {
    assert_eq!(
        SampleTable::from_points(&[], Interpolation::Linear, OutOfRange::Error),
        Err(TableError::TooFewPoints)
    );
    assert_eq!(
        SampleTable::from_points(&[(500.0, 1.5)], Interpolation::Cubic, OutOfRange::Error),
        Err(TableError::TooFewPoints)
    );
}

#[test]
fn duplicate_wavelengths_are_rejected() {
    let points = [(500.0, 1.5), (500.0, 1.6), (600.0, 1.4)];
    assert_eq!(
        SampleTable::from_points(&points, Interpolation::Linear, OutOfRange::Error),
        Err(TableError::DuplicateWavelength)
    );
}

#[test]
fn non_finite_values_are_rejected() {
    let points = [(500.0, f64::NAN), (600.0, 1.4)];
    assert_eq!(
        SampleTable::from_points(&points, Interpolation::Linear, OutOfRange::Error),
        Err(TableError::NonFinite)
    );
}

#[test]
fn out_of_range_error_leaves_the_index_undefined() {
    let samples = table(&[(400.0, 1.5), (800.0, 1.6)], Interpolation::Linear, OutOfRange::Error);
    assert!(samples.value(300.0).is_nan());
    assert!(samples.value(900.0).is_nan());
    assert!((samples.value(600.0) - 1.55).abs() < 1e-12);
}

#[test]
fn out_of_range_clamp_holds_the_endpoints() {
    let samples = table(&[(400.0, 1.5), (800.0, 1.6)], Interpolation::Linear, OutOfRange::Clamp);
    assert!((samples.value(100.0) - 1.5).abs() < 1e-15);
    assert!((samples.value(1000.0) - 1.6).abs() < 1e-15);
}

#[test]
fn out_of_range_extrapolate_continues_the_end_segments() {
    let samples = table(
        &[(400.0, 1.5), (800.0, 1.6)],
        Interpolation::Cubic,
        OutOfRange::Extrapolate,
    );
    // 2.5e-4 nm⁻¹, so 200 nm past the red end adds 0.05.
    assert!((samples.value(1000.0) - 1.65).abs() < 1e-12);
    // And 200 nm below the blue end subtracts 0.05.
    assert!((samples.value(200.0) - 1.45).abs() < 1e-12);
}

#[test]
fn tabulated_material_reports_its_range_and_values() {
    let Ok(table) = Table::from_nk(
        &[(400.0, 1.6, 0.1), (600.0, 1.5, 0.2), (800.0, 1.45, 0.3)],
        Interpolation::Cubic,
        OutOfRange::Error,
    ) else {
        panic!("the test table must be valid");
    };
    assert_eq!(table.grid_nm().len(), 3);
    assert_eq!(table.range_nm(), (400.0, 800.0));
    let material = table.named("metal");
    assert_eq!(material.validity_nm(), Some((400.0, 800.0)));
    assert_eq!(material.name(), "metal");
    let at_sample = material.nk(600.0);
    assert!((at_sample.re - 1.5).abs() < 1e-15);
    assert!((at_sample.im - 0.2).abs() < 1e-15);
    // Between samples the interpolation stays inside the neighbours.
    let between = material.nk(500.0);
    assert!(between.re > 1.5 && between.re < 1.6, "{}", between.re);
    assert!(between.im > 0.1 && between.im < 0.2, "{}", between.im);
    // Outside them it is undefined, and the checked form says so.
    assert!(material.nk(900.0).re.is_nan());
    assert!(material.nk_checked(900.0).is_err());
    assert!(material.nk_checked(500.0).is_ok());
}

#[test]
fn tabulated_n_only_has_no_absorption() {
    let Ok(table) = Table::from_n(&[(400.0, 1.51), (700.0, 1.5)], Interpolation::Linear, OutOfRange::Clamp) else {
        panic!("the test table must be valid");
    };
    assert!(table.extinction_table().is_none());
    assert_eq!(table.index_table().interpolation(), Interpolation::Linear);
    assert_eq!(table.index_table().out_of_range(), OutOfRange::Clamp);
    assert_eq!(table.index_table().xs(), &[400.0, 700.0]);
    assert_eq!(table.index_table().ys(), &[1.51, 1.5]);
    assert_eq!(table.named("glass").nk(550.0).im, 0.0);
}

#[test]
fn absorbing_combines_a_formula_with_a_measured_k() {
    let Ok(extinction) = SampleTable::from_points(
        &[(400.0, 1e-7), (700.0, 1e-8)],
        Interpolation::Linear,
        OutOfRange::Clamp,
    ) else {
        panic!("the test table must be valid");
    };
    let glass: Arc<dyn Material> =
        Arc::new(NavetteMaterial::new("N-BK7", SellmeierN::bk7()).with_validity(300.0, 2500.0));
    let absorbing = Absorbing::new(glass, extinction);
    assert_eq!(absorbing.name(), "N-BK7");
    assert_eq!(absorbing.validity_nm(), Some((300.0, 2500.0)));
    let index = absorbing.nk(550.0);
    assert!(index.re > 1.5 && index.re < 1.53, "n = {}", index.re);
    assert!(index.im > 0.0 && index.im < 1e-7, "k = {}", index.im);
    // A transparent material keeps a small k outside the measured tail.
    assert!(absorbing.nk(300.0).im > 0.0);
    assert_eq!(absorbing.refractive().name(), "N-BK7");
    assert_eq!(absorbing.extinction().ys().len(), 2);
    assert_eq!(absorbing.clone().with_name("alias").name(), "alias");
}

#[test]
fn the_batch_path_matches_the_single_lookups() {
    // A linear table goes through navette's kernel for the whole grid and
    // through `interp` for one point; both must land on the same numbers.
    let Ok(table) = Table::from_nk(
        &[(400.0, 1.6, 0.1), (600.0, 1.5, 0.2), (800.0, 1.45, 0.3)],
        Interpolation::Linear,
        OutOfRange::Clamp,
    ) else {
        panic!("the test table must be valid");
    };
    let material = table.named("metal");
    let grid: Vec<f64> = (0..221).map(|step| 300.0 + f64::from(step) * 3.0).collect();
    let batch = material.nk_on(&grid);
    for (index, wavelength_nm) in batch.iter().zip(&grid) {
        let single = material.nk(*wavelength_nm);
        assert_eq!(*index, single, "{wavelength_nm} nm");
    }
    // Clamped outside, so the ends are the endpoint samples.
    assert!((batch[0].re - 1.6).abs() < 1e-15);
    assert!((batch[batch.len() - 1].re - 1.45).abs() < 1e-15);
}
