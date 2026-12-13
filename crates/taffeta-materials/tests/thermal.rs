//! Thermal change of the index: Schott's TIE-19 model over any dispersion
//! model, and the linear `dn/dT` form.
//!
//! Moved here from `taffeta-core/src/material/thermal.rs`; the decorator now
//! wraps a dispersion model instead of a boxed material, so the base is
//! evaluated through navette and the temperature lives on the material side.

use taffeta_core::material::{Environment, Material};
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::thermal::{SchottThermal, Thermal, ThermalModel};

/// N-BK7's datasheet thermal coefficients.
const N_BK7_THERMAL: SchottThermal = SchottThermal {
    d0: 1.86e-6,
    d1: 1.31e-8,
    d2: -1.37e-11,
    e0: 4.34e-7,
    e1: 6.27e-10,
    lambda_tk_um: 0.17,
};

fn n_bk7(model: ThermalModel) -> Thermal<SellmeierN> {
    Thermal::new("N-BK7", SellmeierN::bk7(), model).with_validity(300.0, 2500.0)
}

#[test]
fn schott_model_matches_the_n_bk7_datasheet() {
    let thermal = N_BK7_THERMAL;
    // +20 K at the d line: a few 1e-6 upward.
    let delta = thermal.delta_n_abs(1.5168, 0.587_56, 20.0);
    assert!(delta > 0.0, "Δn = {delta}");
    assert!(delta < 1e-3, "Δn = {delta}");
    assert!((delta - 3.0e-6 * 20.0).abs() < 5e-5, "Δn = {delta}");
    // The shift is undefined at the thermal resonance.
    assert!(thermal.delta_n_abs(1.5, N_BK7_THERMAL.lambda_tk_um, 10.0).is_nan());
}

#[test]
fn thermal_material_heats_through_nk_env_only() {
    let material = n_bk7(ThermalModel::Schott(N_BK7_THERMAL));
    assert_eq!(material.name(), "N-BK7");
    assert_eq!(material.reference_c(), 20.0);
    assert_eq!(material.validity_nm(), Some((300.0, 2500.0)));
    let cold = Environment {
        temperature_c: 20.0,
        pressure_pa: 101_325.0,
    };
    let warm = Environment {
        temperature_c: 40.0,
        pressure_pa: 101_325.0,
    };
    assert_eq!(material.nk_env(587.6, &cold), material.nk(587.6));
    let shift = material.nk_env(587.6, &warm).re - material.n(587.6);
    assert!(shift > 0.0 && shift < 1e-4, "shift = {shift}");
    assert!(material.nk_checked_env(587.6, &warm).is_ok());
}

#[test]
fn linear_model_is_dn_dt_times_delta_t() {
    let material = n_bk7(ThermalModel::Linear { dn_dt_per_k: 3.0e-6 });
    let warm = Environment {
        temperature_c: 40.0,
        pressure_pa: 101_325.0,
    };
    let shift = material.nk_env(587.6, &warm).re - material.n(587.6);
    assert!((shift - 6.0e-5).abs() < 1e-12, "shift = {shift}");
    assert!(matches!(material.model(), ThermalModel::Linear { .. }));
    assert_eq!(material.base().terms(), 3);
    assert_eq!(material.clone().with_name("hot N-BK7").name(), "hot N-BK7");
}

#[test]
fn reference_temperature_can_move() {
    let material = n_bk7(ThermalModel::Linear { dn_dt_per_k: 1e-6 }).with_reference_c(0.0);
    let at_zero = Environment {
        temperature_c: 0.0,
        pressure_pa: 101_325.0,
    };
    assert_eq!(material.nk_env(600.0, &at_zero), material.nk(600.0));
    assert_eq!(material.model().delta_n(1.5, 600.0, 0.0), 0.0);
}

/// N-SF5 from the Schott datasheet (2007): Sellmeier constants and the
/// `dn/dT` coefficients printed with them. The expected slopes are the
/// datasheet's, so this checks the TIE-19 form against its source.
#[test]
fn thermo_optic_slope_matches_the_n_sf5_datasheet() {
    let base = SellmeierN::from_pairs([
        (1.524_818_89, 0.011_254_756),
        (0.187_085_527, 0.058_899_539_2),
        (1.427_290_15, 129.141_675),
    ]);
    let material = Thermal::new(
        "N-SF5",
        base,
        ThermalModel::Schott(SchottThermal {
            d0: -2.51e-7,
            d1: 1.07e-8,
            d2: -2.40e-11,
            e0: 7.85e-7,
            e1: 1.15e-9,
            lambda_tk_um: 0.278,
        }),
    );
    let slope = |nm: f64, lo: f64, hi: f64| {
        let cold = Environment {
            temperature_c: lo,
            pressure_pa: 101_325.0,
        };
        let warm = Environment {
            temperature_c: hi,
            pressure_pa: 101_325.0,
        };
        (material.nk_env(nm, &warm).re - material.nk_env(nm, &cold).re) / (hi - lo)
    };
    // Absolute dn/dT in units of 1e-6/K: 0.4 at 1060 nm, 2.0 at the e line.
    let at_1060 = slope(1060.0, 20.0, 40.0) * 1e6;
    let at_e = slope(546.1, 20.0, 40.0) * 1e6;
    assert!((at_1060 - 0.4).abs() < 0.2, "1060 nm slope {at_1060} vs 0.4");
    assert!((at_e - 2.0).abs() < 0.3, "e-line slope {at_e} vs 2.0");
    // And −40/−20 °C at 1060 nm: −0.5e-6/K.
    let cold_slope = slope(1060.0, -40.0, -20.0) * 1e6;
    assert!(
        (cold_slope + 0.5).abs() < 0.3,
        "cold 1060 nm slope {cold_slope} vs -0.5"
    );
}
