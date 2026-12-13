// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-design/tests/cooke_triplet_reference.rs and
// double_gauss_reference.rs (MIT OR Apache-2.0).
//!
//! Paraxial gates against published prescriptions.

mod common;

use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::presets;

#[test]
fn the_cooke_triplet_has_the_published_focal_length() {
    let catalogue = common::catalogue();
    let system = presets::cooke_triplet_50mm(&catalogue).expect("the prescription builds");
    let resolved = system.resolve().expect("the prescription resolves");
    let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    let efl = paraxial.efl().expect("the triplet focuses");
    println!("Cooke triplet EFL = {efl:.6} mm (published 50.002)");
    println!("Cooke triplet BFL = {:.6} mm", paraxial.bfl().unwrap_or(f64::NAN));
    println!(
        "Cooke triplet F/# = {:?}",
        paraxial.f_number().map(|f| (f * 1e4).round() / 1e4)
    );
    println!("Cooke triplet entrance pupil = {:?}", paraxial.entrance_pupil());
    println!("Cooke triplet exit pupil = {:?}", paraxial.exit_pupil());
    // The Optiland "Tutorial 3d" case study reports a final focal length of
    // 50.002 mm; the collected tpt reference test allows ±0.01 mm.
    common::assert_close(efl, 50.002, 0.01, "Cooke triplet EFL");
}

#[test]
fn the_double_gauss_has_the_published_focal_length_and_back_focus() {
    let catalogue = common::catalogue();
    let system = presets::double_gauss_100mm(&catalogue).expect("the prescription builds");
    let resolved = system.resolve().expect("the prescription resolves");
    let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    let efl = paraxial.efl().expect("the lens focuses");
    let bfl = paraxial.bfl().expect("the lens focuses");
    println!("Double Gauss EFL = {efl:.6} mm (published 100.2), BFL = {bfl:.6} mm (published 61.418)");
    // COMSOL model 1095781, table 1: f = 100.2 mm, back focal distance 61.418 mm.
    common::assert_close(efl, 100.2, 0.02, "Double Gauss EFL");
    common::assert_close(bfl, 61.418, 0.01, "Double Gauss BFL");
}

#[test]
fn the_glass_indices_match_their_datasheets() {
    let catalogue = common::catalogue();
    for (name, nd, abbe) in [
        ("n-sf5", 1.672_71, 32.25),
        ("s-lam3", 1.717_00, 47.92),
        ("s-bah11", 1.666_72, 48.32),
        ("F2", 1.620_04, 36.37),
    ] {
        let n = common::index_of(&catalogue, name, 587.5618);
        let n_f = common::index_of(&catalogue, name, 486.1327);
        let n_c = common::index_of(&catalogue, name, 656.2725);
        common::assert_close(n, nd, 2e-5, name);
        common::assert_close((n - 1.0) / (n_f - n_c), abbe, 0.5, name);
    }
}

#[test]
fn the_abcd_matrix_agrees_with_the_y_nu_trace() {
    let catalogue = common::catalogue();
    let system = presets::cooke_triplet_50mm(&catalogue).expect("the prescription builds");
    let resolved = system.resolve().expect("the prescription resolves");
    let paraxial = ParaxialSystem::new(&resolved, common::D_LINE).expect("the paraxial model builds");
    let matrix = paraxial.abcd().expect("the matrix exists");
    // A matrix-column trace equals the y–nu trace for both seed rays.
    for (y0, u0) in [(1.0, 0.0), (0.0, 1.0), (0.3, -0.02)] {
        let expected = paraxial.trace(y0, u0);
        let (y_expected, u_expected) = *expected.last().expect("states");
        let seed = taffeta_core::nalgebra::Vector2::new(y0, u0);
        let out = matrix * seed;
        common::assert_close(out[0], y_expected, 1e-10, "ABCD y");
        common::assert_close(out[1], u_expected, 1e-14, "ABCD u");
    }
    // det = n₁/n₂ for a system that ends in air.
    let n_last = paraxial.surfaces().last().map(|s| s.n_after).unwrap_or(1.0);
    common::assert_close(matrix.determinant(), paraxial.object_index() / n_last, 1e-12, "det");
}
