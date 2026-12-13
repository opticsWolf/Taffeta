//! Model glasses: a dispersion fitted from `n_d` and `V_d` alone.
//!
//! Moved here from `taffeta-core/src/material/model_glass.rs`.

use taffeta_core::material::Material;
use taffeta_core::material::lines;
use taffeta_materials::NavetteMaterial;
use taffeta_materials::model_glass::ModelGlass;

fn model_glass(nd: f64, vd: f64) -> ModelGlass {
    match ModelGlass::new(nd, vd) {
        Ok(model) => model,
        Err(error) => panic!("n_d = {nd}, V_d = {vd} must be a valid model glass: {error}"),
    }
}

/// A model glass as the material a tracer holds.
fn material(model: ModelGlass) -> NavetteMaterial<ModelGlass> {
    NavetteMaterial::new("model glass", model)
}

#[test]
fn model_glass_reproduces_the_numbers_it_was_given() {
    let model = model_glass(1.5168, 64.17);
    let fitted = material(model);
    assert!(
        (fitted.n(lines::D) - 1.5168).abs() < 1e-9,
        "n_d = {}",
        fitted.n(lines::D)
    );
    let vd = taffeta_core::material::lines::abbe_number(&fitted);
    assert!((vd - 64.17).abs() < 0.05, "V_d = {vd}");
    assert_eq!(model.nd(), 1.5168);
    assert_eq!(model.vd(), 64.17);
    assert_eq!(model.d_pgf(), 0.0);
    assert_eq!(fitted.name(), "model glass");
}

#[test]
fn partial_dispersion_moves_the_g_line_only() {
    let normal = model_glass(1.6, 40.0);
    let Ok(anomalous) = ModelGlass::with_partial_dispersion(1.6, 40.0, 0.01) else {
        panic!("n_d = 1.6, V_d = 40 must be a valid model glass");
    };
    assert!(material(anomalous).n(lines::G) > material(normal).n(lines::G));
    assert!((material(anomalous).n(lines::D) - material(normal).n(lines::D)).abs() < 1e-12);
    assert_eq!(anomalous.d_pgf(), 0.01);
    assert!(anomalous.fit().a.is_finite());
    assert!((taffeta_core::material::lines::abbe_number(&material(normal)) - 40.0).abs() < 0.05);
}

#[test]
fn impossible_model_glasses_are_reported() {
    assert!(ModelGlass::new(1.0, 60.0).is_err());
    assert!(ModelGlass::new(0.9, 60.0).is_err());
    assert!(ModelGlass::new(1.5, 0.0).is_err());
    assert!(ModelGlass::new(1.5, -10.0).is_err());
    assert!(ModelGlass::with_partial_dispersion(1.5, 60.0, f64::NAN).is_err());
    assert!(ModelGlass::new(f64::NAN, 60.0).is_err());
}

#[test]
fn a_model_glass_wraps_in_a_named_material() {
    let fitted = NavetteMaterial::new("MODEL F2", model_glass(1.6204, 36.37)).with_validity(400.0, 700.0);
    assert_eq!(fitted.name(), "MODEL F2");
    assert_eq!(fitted.validity_nm(), Some((400.0, 700.0)));
    assert!((fitted.n(lines::D) - 1.6204).abs() < 1e-9);
    assert!(fitted.nk_checked(550.0).is_ok());
    assert!(fitted.nk_checked(900.0).is_err());
}

#[test]
fn the_fit_is_well_behaved_across_the_visible() {
    let model = model_glass(1.5168, 64.17);
    let fitted = material(model);
    // Above the F line and below the C line the index stays ordered.
    assert!(fitted.n(486.0) > fitted.n(587.0));
    assert!(fitted.n(656.0) < fitted.n(587.0));
    // The fit is a four-term Cauchy with finite coefficients.
    let coefficients = *model.fit();
    assert!(
        coefficients.a.is_finite()
            && coefficients.b.is_finite()
            && coefficients.c.is_finite()
            && coefficients.d.is_finite()
    );
}
