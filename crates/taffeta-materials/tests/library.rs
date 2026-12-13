//! The preset library, the Abbe number and the glass code.
//!
//! Moved here from `taffeta-core/src/material/{library.rs, lines.rs}`: the
//! presets need a dispersion model, so `MaterialLibrary::presets()` became
//! [`taffeta_materials::presets`] and these checks moved with it.

use std::sync::Arc;

use taffeta_core::material::lines::{Abbe, C, D, E, F, G, I, abbe_number, abbe_number_e, glass_code};
use taffeta_core::material::{Material, MaterialLibrary};
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::{NavetteMaterial, presets};

fn n_bk7() -> NavetteMaterial<SellmeierN> {
    NavetteMaterial::new("N-BK7", SellmeierN::bk7()).with_validity(300.0, 2500.0)
}

fn require(library: &MaterialLibrary, name: &str) -> std::sync::Arc<dyn Material> {
    match library.require(name) {
        Ok(material) => material,
        Err(error) => panic!("{name} must be registered: {error}"),
    }
}

#[test]
fn n_bk7_abbe_number_and_glass_code_match_the_datasheet() {
    let bk7 = n_bk7();
    assert!((abbe_number(&bk7) - 64.17).abs() < 0.1, "{}", abbe_number(&bk7));
    let code = glass_code(&bk7);
    assert!(code.starts_with("517"), "{code}");
    assert_eq!(code.len(), 6, "{code}");
    let vd_digits: i64 = code[3..].parse().unwrap_or(-1);
    assert!((vd_digits - 642).abs() <= 1, "{code}");
    assert!((abbe_number_e(&bk7) - 64.0).abs() < 0.5, "{}", abbe_number_e(&bk7));
}

#[test]
fn abbe_samples_every_line_and_reports_partial_dispersion() {
    let bk7 = n_bk7();
    let abbe = Abbe::of(&bk7);
    assert!((abbe.n_d - bk7.n(D)).abs() < 1e-15);
    assert!((abbe.n_i - bk7.n(I)).abs() < 1e-15);
    assert!((abbe.n_e - bk7.n(E)).abs() < 1e-15);
    assert!((abbe.vd() - abbe_number(&bk7)).abs() < 1e-15);
    assert!((abbe.ve() - abbe_number_e(&bk7)).abs() < 1e-15);
    // P_gF of a crown glass sits around 0.55.
    let partial = abbe.partial_dispersion_gf();
    assert!(partial > 0.4 && partial < 0.7, "P_gF = {partial}");
    assert!(bk7.n(G) > bk7.n(F));
}

#[test]
fn a_flint_has_a_low_abbe_number() {
    let sf11 = NavetteMaterial::new("N-SF11", SellmeierN::n_sf11());
    assert!((abbe_number(&sf11) - 25.7).abs() < 0.2, "{}", abbe_number(&sf11));
    assert!(abbe_number(&sf11) < abbe_number(&n_bk7()));
}

#[test]
fn presets_resolve_and_answer() {
    let library = presets();
    assert!(library.len() >= 8, "{}", library.len());
    assert_eq!(library.require("vacuum").map(|m| m.n(500.0)), Ok(1.0));
    let air = require(&library, "air");
    assert!((air.n(633.0) - 1.000_271).abs() < 1e-6);
    let bk7 = require(&library, "N-BK7");
    assert!((bk7.n(D) - 1.5168).abs() < 1e-4);
    assert_eq!(bk7.validity_nm(), Some((300.0, 2500.0)));
    assert!(library.require("fused silica").is_ok());
    assert!(library.require("sio2").is_ok());
    assert!(library.names().contains(&"N-BK7"));
    assert!(library.get("diamond").is_some());
}

#[test]
fn presets_agree_with_their_own_abbe_numbers() {
    let library = presets();
    let Some(bk7) = library.get("n-bk7") else {
        panic!("the preset library must hold N-BK7");
    };
    assert!((bk7.n(D) - 1.5168).abs() < 1e-4);
    assert!((abbe_number(bk7.as_ref()) - 64.17).abs() < 0.1);
}

#[test]
fn presets_keep_the_published_fits() {
    // The presets are the Schott and Malitson coefficients, quoted to 1e-4.
    let library = presets();
    assert!((require(&library, "N-SF11").n(D) - 1.7847).abs() < 1e-3);
    assert!((require(&library, "F2").n(D) - 1.6200).abs() < 1e-3);
    assert!((require(&library, "fused silica").n(1064.0) - 1.4496).abs() < 1e-4);
    assert!((require(&library, "diamond").n(589.0) - 2.417).abs() < 1e-2);
    // BK7 is an alias of N-BK7, not a second material.
    let alias = require(&library, "bk7");
    assert_eq!(alias.name(), "N-BK7");
}

/// The reference glasses the published prescriptions ask for: the name a
/// prescription uses, the catalog's `n_d` and the catalog's `V_d`.
const REFERENCE_GLASSES: [(&str, f64, f64); 4] = [
    ("SK16", 1.62041, 60.32),
    ("N-SF5", 1.67271, 32.25),
    ("S-LAM3", 1.71700, 47.927969),
    ("S-BAH11", 1.66672, 48.325247),
];

#[test]
fn the_reference_glasses_match_their_catalogues() {
    let library = presets();
    for (name, n_d, v_d) in REFERENCE_GLASSES {
        let glass = require(&library, name);
        let measured = glass.n(D);
        assert!(
            (measured - n_d).abs() < 1e-5,
            "{name}: n_d = {measured}, catalogued {n_d}"
        );
        let abbe = abbe_number(glass.as_ref());
        assert!((abbe - v_d).abs() < 0.1, "{name}: V_d = {abbe}, catalogued {v_d}");
        // The lines both numbers are quoted for sit inside the fitted range.
        let (lo, hi) = match glass.validity_nm() {
            Some(range) => range,
            None => panic!("{name} must declare the range its fit was measured over"),
        };
        assert!(lo < C && F < hi, "{name}: {lo}–{hi} nm does not cover C to F");
    }
}

#[test]
fn sk16_is_the_schott_crown_under_its_catalogue_name() {
    // refractiveindex.info has no `schott/SK16.yml`: Schott publishes this
    // 620603 crown as N-SK16, and SK16 is the name a prescription uses, as BK7
    // is for N-BK7.
    let library = presets();
    let sk16 = require(&library, "SK16");
    assert_eq!(sk16.name(), "N-SK16");
    assert!(Arc::ptr_eq(&sk16, &require(&library, "n-sk16")));
    assert_eq!(sk16.validity_nm(), Some((310.0, 2500.0)));
}
