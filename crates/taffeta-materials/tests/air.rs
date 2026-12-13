//! Air: the Edlén/Birch–Downs refractivity, as a model at fixed conditions and
//! as the material that rebuilds it per [`Environment`].
//!
//! Moved here from `taffeta-core/src/material/air.rs`.

use ndarray::Array1;
use taffeta_core::fresnel::Index;
use taffeta_core::material::{Environment, Material};
use taffeta_materials::NavetteMaterial;
use taffeta_materials::air::{
    Air, AirMaterial, REFRACTIVITY_REFERENCE, VALIDITY_NM, air_from_vacuum_index, air_index, vacuum_from_air_index,
};

fn near(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() < tolerance
}

/// The real index of a navette model at one wavelength in nm.
///
/// The trait is named in full so that it does not shadow [`Material::nk`],
/// which takes a wavelength rather than a grid.
fn model_n(model: &impl navette::materials::Dispersion, wavelength_nm: f64) -> f64 {
    model
        .nk(Array1::from_vec(vec![wavelength_nm]).view())
        .first()
        .map(|index| index.re)
        .unwrap_or(f64::NAN)
}

#[test]
fn golden_air_at_20_c_and_one_atmosphere() {
    // Task golden value: 1.000271 at 633 nm, 20 °C, 101 325 Pa.
    let n = air_index(633.0, &Environment::default());
    assert!(near(n, 1.000_271, 1e-6), "n = {n}");
    assert!(near(n, 1.000_271_814, 1e-9), "n = {n}");
}

#[test]
fn edlen_standard_conditions_at_the_d_line() {
    // 15 °C, one atmosphere, 589 nm: n − 1 ≈ 2.7727e-4.
    let n = air_index(589.0, &REFRACTIVITY_REFERENCE);
    assert!(near(n, 1.000_277, 1e-5), "n = {n}");
    assert!(near(n, 1.000_277_152, 1e-9), "n = {n}");
}

#[test]
fn air_is_dispersive_and_rarer_when_hot() {
    let d_line = air_index(589.0, &Environment::default());
    let blue = air_index(450.0, &Environment::default());
    assert!(blue > d_line, "{blue} vs {d_line}");
    let hot = Environment {
        temperature_c: 40.0,
        pressure_pa: 101_325.0,
    };
    assert!(air_index(589.0, &hot) < d_line);
    let low_pressure = Environment {
        temperature_c: 20.0,
        pressure_pa: 80_000.0,
    };
    assert!(air_index(589.0, &low_pressure) < d_line);
}

#[test]
fn air_is_undefined_outside_its_fit() {
    let air = AirMaterial::standard();
    assert!(air_index(100.0, &Environment::default()).is_nan());
    assert!(air_index(3000.0, &Environment::default()).is_nan());
    assert!(
        air_index(
            500.0,
            &Environment {
                temperature_c: -300.0,
                pressure_pa: 101_325.0
            }
        )
        .is_nan()
    );
    assert!(
        air_index(
            500.0,
            &Environment {
                temperature_c: 20.0,
                pressure_pa: -1.0
            }
        )
        .is_nan()
    );
    assert!(air.nk_checked(3000.0).is_err());
    assert!(air.nk_checked(600.0).is_ok());
}

#[test]
fn material_form_reaches_the_same_numbers() {
    let air = AirMaterial::standard();
    assert_eq!(air.name(), "air");
    assert_eq!(air.validity_nm(), Some(VALIDITY_NM));
    assert_eq!(
        air.nk(633.0),
        Index::new(air_index(633.0, &Environment::default()), 0.0)
    );
    let cold = Environment {
        temperature_c: 0.0,
        pressure_pa: 101_325.0,
    };
    assert!(air.nk_env(633.0, &cold).re > air.nk(633.0).re);
    assert_eq!(AirMaterial::default(), air);
    assert_eq!(air.environment(), &Environment::GLASS_REFERENCE);
}

#[test]
fn the_model_view_matches_the_material_view() {
    let air = Air::standard();
    let material = air.named("air");
    assert_eq!(material.nk(633.0).re, model_n(&air, 633.0));
    assert_eq!(material.nk(633.0).im, 0.0);
    assert_eq!(material.validity_nm(), Some(VALIDITY_NM));
    let grid = [400.0, 550.0, 633.0];
    let batch = material.nk_on(&grid);
    for (index, wavelength_nm) in batch.iter().zip(grid) {
        assert_eq!(*index, material.nk(wavelength_nm));
    }
    // A rebuilt model sees the other conditions.
    let hot = Air::at(&Environment {
        temperature_c: 40.0,
        pressure_pa: 101_325.0,
    });
    assert!(model_n(&hot, 633.0) < model_n(&air, 633.0));
    assert_eq!(hot.environment().temperature_c, 40.0);
    let wrapped = NavetteMaterial::new("air", air);
    assert!((wrapped.n(633.0) - air_index(633.0, &Environment::GLASS_REFERENCE)).abs() < 1e-15);
}

#[test]
fn catalogue_indices_are_about_4e4_below_vacuum_ones() {
    let wavelength_nm = 587.6;
    let vacuum = vacuum_from_air_index(1.5168, wavelength_nm, &Environment::default());
    let difference = vacuum - 1.5168;
    assert!(difference > 4.0e-4 && difference < 4.4e-4, "difference {difference}");
    assert!(near(
        air_from_vacuum_index(vacuum, wavelength_nm, &Environment::default()),
        1.5168,
        1e-12
    ));
}
