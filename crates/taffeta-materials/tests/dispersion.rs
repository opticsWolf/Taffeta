//! The dispersion formulas: the ones navette evaluates, and the ones Taffeta
//! adds on top.
//!
//! Moved here from `taffeta-core/src/material/dispersion.rs` when the formulas
//! became navette models; every golden value and every behaviour is the same
//! one, evaluated on the same published coefficients (Schott, Malitson, Peter
//! and the refractiveindex.info database, as the comments on each test say).

use core::f64::consts::TAU;

use navette::materials::{Dispersion, Model};
use ndarray::Array1;
use taffeta_core::fresnel::Index;
use taffeta_core::material::Material;
use taffeta_core::material::lines;
use taffeta_materials::dispersion::{
    Cauchy, Conrady, DrudeLorentz, Extended1, Extended2, ExtendedCauchy, Handbook1, Handbook2, Herzberger, PowerSeries,
    RefindexFormula, Schott, SellmeierN, angular_frequency,
};
use taffeta_materials::{BoxedDispersion, NavetteMaterial};

fn nk_at(model: &impl Dispersion, wavelength_nm: f64) -> Index {
    model
        .nk(Array1::from_vec(vec![wavelength_nm]).view())
        .first()
        .copied()
        .unwrap_or(Index::new(f64::NAN, 0.0))
}

fn n_at(model: &impl Dispersion, wavelength_nm: f64) -> f64 {
    nk_at(model, wavelength_nm).re
}

fn near(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() < tolerance
}

#[test]
fn sellmeier_bk7_d_line() {
    let bk7 = SellmeierN::bk7();
    // Catalog: n_d(587.6 nm) = 1.51680.
    let n = n_at(&bk7, 587.6);
    assert!(near(n, 1.5168, 2e-5), "n = {n}");
    // F line 486.1 nm: 1.52238; C line 656.3 nm: 1.51432.
    assert!(near(n_at(&bk7, 486.1), 1.52238, 2e-5));
    assert!(near(n_at(&bk7, 656.3), 1.51432, 2e-5));
    let v = (n - 1.0) / (n_at(&bk7, 486.1) - n_at(&bk7, 656.3));
    assert!(near(v, 64.17, 0.2), "V_d = {v}");
}

#[test]
fn sellmeier_fused_silica() {
    let silica = SellmeierN::fused_silica();
    // Malitson: n(587.6 nm) = 1.45846, n(1550 nm) = 1.44402.
    assert!(near(n_at(&silica, 587.6), 1.45846, 5e-5));
    assert!(near(n_at(&silica, 1550.0), 1.44402, 5e-5));
}

#[test]
fn sellmeier_s_fpl53_anomalous_glass() {
    let fpl53 = SellmeierN::s_fpl53();
    // OHARA catalog: n_d(587.6 nm) = 1.43875, V_d = 94.91.
    let n = n_at(&fpl53, 587.6);
    assert!(near(n, 1.43875, 2e-5), "n = {n}");
    let v = (n - 1.0) / (n_at(&fpl53, 486.1) - n_at(&fpl53, 656.3));
    assert!(near(v, 94.91, 0.2), "V_d = {v}");
}

#[test]
fn sellmeier_diamond_has_two_terms() {
    let diamond = SellmeierN::diamond();
    assert_eq!(diamond.terms(), 2);
    assert!(near(n_at(&diamond, 589.0), 2.417, 5e-3));
}

#[test]
fn golden_n_bk7_d_index() {
    // Task golden value: N-BK7 n_d = 1.5168 at 587.56 nm to 1e-4, straight
    // from the Schott Sellmeier coefficients.
    let material = NavetteMaterial::new("N-BK7", SellmeierN::bk7()).with_validity(300.0, 2500.0);
    let n = material.n(lines::D);
    assert!(near(n, 1.5168, 1e-4), "n_d = {n}");
}

#[test]
fn golden_fused_silica_at_1064_nm() {
    // Malitson's fit at the Nd:YAG line.
    let material = NavetteMaterial::new("fused silica", SellmeierN::fused_silica());
    assert!(near(material.n(1064.0), 1.4496, 1e-4), "n = {}", material.n(1064.0));
}

#[test]
fn sellmeier_offset_matches_refindex_formula_2() {
    // The database's N-BK7 record carries a leading zero.
    let formula = RefindexFormula::new(
        2,
        &[
            0.0,
            1.039_612_12,
            0.006_000_698_67,
            0.231_792_344,
            0.020_017_914_4,
            1.010_469_45,
            103.560_653,
        ],
    );
    let Ok(formula) = formula else {
        panic!("formula 2 with seven coefficients must load");
    };
    let sellmeier = SellmeierN::bk7();
    assert!(near(n_at(&formula, 500.0), n_at(&sellmeier, 500.0), 1e-15));
}

#[test]
fn cauchy_reproduces_its_quadratic() {
    let c = Cauchy::new(1.5, 0.004, 0.0001);
    let l = 0.5;
    let expected = 1.5 + 0.004 / (l * l) + 0.0001 / (l * l * l * l);
    assert!(near(n_at(&c, l * 1e3), expected, 1e-14));
}

#[test]
fn schott_reproduces_quadratic_form() {
    let s = Schott::new([2.3, 0.01, 0.01, 0.0, 0.0, 0.0]);
    assert!(near(n_at(&s, 1000.0).powi(2), 2.32, 1e-12));
}

#[test]
fn schott_dispersion_falls_with_wavelength() {
    // OpticsLab's SF11-like sample coefficients.
    let a = [2.87, -0.01, 0.03, 0.002, 0.0001, 0.0];
    let schott = Schott::new(a);
    let n_550 = n_at(&schott, 550.0);
    assert!(n_550 > 1.6 && n_550 < 1.9, "n = {n_550}");
    assert!(n_at(&schott, 400.0) > n_550);
    assert!(n_at(&schott, 700.0) < n_550);
}

#[test]
fn schott_negative_n_squared_is_nan_not_a_panic() {
    // n² = −1 has no real index; the model must say so instead of NaN via
    // sqrt of a negative number that nobody checks (tpt returned it).
    let s = Schott::new([-1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!(n_at(&s, 500.0).is_nan());
}

#[test]
fn herzberger_and_conrady() {
    let h = Herzberger::new([1.5, -0.001, 0.00001, 0.01, 0.0001]);
    let n_h = n_at(&h, 600.0);
    assert!(n_h > 1.4 && n_h < 1.7, "n = {n_h}");
    let c = Conrady::new(1.5, 0.005, 0.0002);
    assert!(n_at(&c, 587.0) > 1.5);
}

#[test]
fn herzberger_reads_the_refindex_coefficient_order() {
    // Silicon, Edwards & Ochoa: [A, D, E, B, C].
    let silicon = Herzberger::from_refindex(&[3.41983, 0.159906, -0.123109, 1.26878e-6, -1.95104e-9]);
    let Ok(silicon) = silicon else {
        panic!("five coefficients must load");
    };
    // n(10 µm) ≈ 3.42 for silicon.
    assert!(
        near(n_at(&silicon, 10_000.0), 3.42, 5e-3),
        "n = {}",
        n_at(&silicon, 10_000.0)
    );
}

#[test]
fn extended_cauchy_is_exact() {
    let n = n_at(&ExtendedCauchy::new(1.5, 0.004, 0.0001, 0.0), 500.0);
    let expected = 1.5 + 0.004 / 0.25 + 0.0001 / 0.0625;
    assert!(near(n, expected, 1e-10));
}

#[test]
fn handbook_forms_give_a_plausible_index() {
    let h1 = Handbook1::new(2.5, 0.01, 0.05, 0.001);
    let h2 = Handbook2::new(2.5, 0.01, 0.05, 0.001);
    for n in [n_at(&h1, 500.0), n_at(&h2, 500.0)] {
        assert!(n > 1.4 && n < 2.0, "n = {n}");
    }
}

#[test]
fn extended_forms_give_a_plausible_index() {
    let e1 = Extended1::new([5.0, -0.01, 0.02, 0.001, 0.0, 0.0, 0.0, 0.0]);
    let e2 = Extended2::new([5.0, -0.01, 0.02, 0.001, 0.0, 0.0, 0.0]);
    for n in [n_at(&e1, 2000.0), n_at(&e2, 2000.0)] {
        assert!(n > 2.0 && n < 2.5, "n = {n}");
    }
}

#[test]
fn power_series_matches_the_schott_polynomial() {
    // Schott's six coefficients are a formula-3 power series.
    let schott = Schott::new([2.3, 0.01, 0.01, 0.0, 0.0, 0.0]);
    let series = PowerSeries::new(true)
        .with_constant(2.3)
        .with_term(0.01, 2.0)
        .with_term(0.01, -2.0);
    assert!(near(n_at(&series, 1000.0), n_at(&schott, 1000.0), 1e-15));
}

#[test]
fn refindex_formula_3_matches_schott() {
    let coefficients = [2.3, 0.01, 2.0, 0.01, -2.0, 0.0, -4.0, 0.0, -6.0, 0.0, -8.0];
    let Ok(formula) = RefindexFormula::new(3, &coefficients) else {
        panic!("formula 3 arity is odd");
    };
    let schott = Schott::new([2.3, 0.01, 0.01, 0.0, 0.0, 0.0]);
    assert!(near(n_at(&formula, 600.0), n_at(&schott, 600.0), 1e-12));
}

#[test]
fn refindex_formula_1_squares_its_resonances() {
    // [offset, S1, λ1, S2, λ2] = [0, 1.03961212, 0.00600069867 → λ1², …]
    let coefficients = [
        0.0,
        1.039_612_12,
        0.006_000_698_67_f64.sqrt(),
        0.231_792_344,
        0.020_017_914_4_f64.sqrt(),
        1.010_469_45,
        103.560_653_f64.sqrt(),
    ];
    let Ok(formula) = RefindexFormula::new(1, &coefficients) else {
        panic!("formula 1 arity is odd");
    };
    assert!(near(n_at(&formula, 587.56), 1.5168, 1e-4));
}

#[test]
fn refindex_formula_5_is_a_power_series_in_n() {
    // Soda-lime sample: [c0, c1, p1, c2, p2].
    let coefficients = [1.5062, -0.0018, 2.0, 0.0057, -2.0];
    let Ok(formula) = RefindexFormula::new(5, &coefficients) else {
        panic!("formula 5 arity is odd");
    };
    let expected = 1.5062 - 0.0018 * 1.2_f64.powi(2) + 0.0057 / 1.2_f64.powi(2);
    assert!(near(n_at(&formula, 1200.0), expected, 1e-12));
}

#[test]
fn refindex_formula_6_gives_argon_like_refractivity() {
    // Argon, Bideau-Mehu: [c0, c1, C1, c2, C2, c3, C3].
    let coefficients = [0.0, 2.50141e-3, 91.012, 5.00283e-4, 87.892, 5.22343e-2, 214.02];
    let Ok(formula) = RefindexFormula::new(6, &coefficients) else {
        panic!("formula 6 arity is odd");
    };
    let n = n_at(&formula, 500.0);
    assert!(near(n, 1.000_284, 1e-5), "n = {n}");
    assert!(n > 1.0);
}

#[test]
fn refindex_formula_8_gives_silver_bromide() {
    let Ok(formula) = RefindexFormula::new(8, &[0.452_505, 0.099_39, 0.070_537, -0.000_15]) else {
        panic!("formula 8 takes four coefficients");
    };
    let n = n_at(&formula, 600.0);
    assert!(near(n, 2.253, 5e-3), "n = {n}");
}

#[test]
fn refindex_formula_9_gives_urea() {
    let Ok(formula) = RefindexFormula::new(9, &[2.51527, 0.024, 0.03, 0.02, 1.52, 0.8771]) else {
        panic!("formula 9 takes six coefficients");
    };
    let n = n_at(&formula, 500.0);
    assert!(near(n, 1.6167, 5e-4), "n = {n}");
}

#[test]
fn refindex_formula_4_handles_the_polynomial_tail() {
    // Proustite, Hulme: eleven coefficients.
    let coefficients = [6.346, 0.342, 0.0, 0.09, 1.0, 0.0, 0.0, 0.0, 1.0, -0.0011, 2.0];
    let Ok(formula) = RefindexFormula::new(4, &coefficients) else {
        panic!("formula 4 takes nine or more");
    };
    let n = n_at(&formula, 1000.0);
    // n² = 6.346 + 0.342·1/(1 − 0.09) + 0 − 0.0011·1
    let expected = (6.346_f64 + 0.342 / 0.91 - 0.0011).sqrt();
    assert!(near(n, expected, 1e-12), "n = {n}");
}

#[test]
fn refindex_formula_rejects_bad_input() {
    assert!(RefindexFormula::new(0, &[1.0]).is_err());
    assert!(RefindexFormula::new(10, &[1.0]).is_err());
    assert!(RefindexFormula::new(2, &[1.0, 2.0]).is_err(), "even arity");
    assert!(RefindexFormula::new(4, &[1.0, 2.0, 3.0]).is_err(), "too short");
    assert!(RefindexFormula::new(8, &[1.0, 2.0, 3.0]).is_err(), "three of four");
    assert!(RefindexFormula::new(9, &[f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0]).is_err());
}

#[test]
fn drude_metal_has_strong_extinction_above_the_plasma_frequency() {
    let metal = DrudeLorentz::new(1.0, Vec::new()).drude(2.0e16, 5.0e13);
    let index = nk_at(&metal, 500.0);
    assert!(index.re < 1.0, "n = {}", index.re);
    assert!(index.im > 0.5, "k = {}", index.im);
}

#[test]
fn lorentz_resonance_absorbs() {
    // An oscillator at the probe frequency must produce absorption.
    let wavelength_nm = 500.0;
    let omega = TAU * taffeta_materials::dispersion::SPEED_OF_LIGHT / (wavelength_nm * 1e-9);
    assert!((omega - angular_frequency(wavelength_nm)).abs() < 1.0);
    let metal = DrudeLorentz::new(1.0, Vec::new()).lorentz(0.5, omega, 0.05 * omega);
    let index = nk_at(&metal, wavelength_nm);
    assert!(index.im > 0.01, "k = {}", index.im);
    assert!(index.re > 0.0, "n = {}", index.re);
}

#[test]
fn negative_n_squared_is_nan_not_an_imaginary_index() {
    // Just below the BK7 resonance (λ ≈ √C₃ ≈ 10.2 µm) n² is negative.
    // tpt continued it as n = 0, k = √(−n²), which hides an index the fit
    // cannot give; here it is undefined and nk_checked reports it.
    let index = NavetteMaterial::new("N-BK7", SellmeierN::bk7()).nk(10_100.0);
    assert!(index.re.is_nan(), "{index:?}");
    // The model is lossless, so there is still no absorption to report.
    assert_eq!(index.im, 0.0);
}

#[test]
fn a_wrapped_model_reports_its_validity() {
    let material = NavetteMaterial::new("N-BK7", SellmeierN::bk7()).with_validity(300.0, 2500.0);
    assert_eq!(material.validity_nm(), Some((300.0, 2500.0)));
    assert_eq!(material.name(), "N-BK7");
    assert_eq!(material.model().terms(), 3);
    assert!(material.nk_checked(587.56).is_ok());
    assert!(material.nk_checked(3000.0).is_err());
    assert!(
        material
            .nk_checked_env(500.0, &taffeta_core::material::Environment::default())
            .is_ok()
    );
}

#[test]
fn a_boxed_model_still_evaluates() {
    let material = NavetteMaterial::new("cauchy", BoxedDispersion::new(Cauchy::new(1.5, 0.004, 0.0)));
    assert!(near(material.n(500.0), 1.516, 1e-12));
    assert!(near(n_at(&Cauchy::new(1.5, 0.004, 0.0), 500.0), 1.516, 1e-12));
}

#[test]
fn navette_sellmeier_agrees_with_three_term_sellmeier_n_on_n_bk7() {
    // The task's parity check: navette's own Model::Sellmeier against the
    // adapter-wrapped SellmeierN on the same N-BK7 coefficients, 1e-12.
    let reference = Model::Sellmeier {
        b: [1.039_612_12, 0.231_792_344, 1.010_469_45],
        c: [0.006_000_698_67, 0.020_017_914_4, 103.560_653],
    };
    let taffeta = NavetteMaterial::new("N-BK7", SellmeierN::bk7());
    let grid: Vec<f64> = (0..1000).map(|step| 300.0 + f64::from(step) * 2.0).collect();
    let expected = reference.nk(Array1::from_vec(grid.clone()).view());
    let got = taffeta.nk_on(&grid);
    assert_eq!(got.len(), expected.len());
    let mut worst: f64 = 0.0;
    for (index, want) in got.iter().zip(expected.iter()) {
        let error = ((index.re - want.re).abs()).max((index.im - want.im).abs());
        worst = worst.max(error);
        assert!(error < 1e-12, "{} nm: {index:?} vs {want:?}", grid[0]);
    }
    assert!(worst < 1e-12, "worst deviation {worst}");
}
