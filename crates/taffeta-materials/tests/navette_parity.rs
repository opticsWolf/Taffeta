//! What the navette seam has to guarantee: one formula, one answer, whether it
//! is asked for one wavelength or for a grid.
//!
//! The batch path (`nk_on`, one grid handed to navette) and the single path
//! (`nk`, a one-point grid) must not drift apart, and a Taffeta model must
//! agree with the navette model it stands for to round-off.

use std::time::Instant;

use navette::materials::{Dispersion, Model};
use ndarray::Array1;
use taffeta_core::material::Material;
use taffeta_materials::NavetteMaterial;
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::table::{Interpolation, OutOfRange, Table};

/// The same complex index, treating the undefined value as equal to itself.
fn same(a: taffeta_core::fresnel::Index, b: taffeta_core::fresnel::Index) -> bool {
    let nan_safe = |x: f64, y: f64| x == y || (x.is_nan() && y.is_nan());
    nan_safe(a.re, b.re) && nan_safe(a.im, b.im)
}

/// The Sellmeier-3 arithmetic as it was before the move: one direct evaluation
/// per wavelength, which is what the old `Material::nk_on` looped over.
///
/// Kept only for the timing comparison below; the formula itself is navette's
/// (`Model::Sellmeier`) and this crate does not carry a copy.
fn old_sellmeier_nk(wavelength_nm: f64) -> taffeta_core::fresnel::Index {
    const TERMS: [(f64, f64); 3] = [
        (1.039_612_12, 0.006_000_698_67),
        (0.231_792_344, 0.020_017_914_4),
        (1.010_469_45, 103.560_653),
    ];
    let um = wavelength_nm * 1e-3;
    let l2 = um * um;
    let mut n_squared = 1.0;
    for (coefficient, resonance_squared) in TERMS {
        n_squared += coefficient * l2 / (l2 - resonance_squared);
    }
    taffeta_core::fresnel::Index::new(n_squared.sqrt(), 0.0)
}

/// A 1000-point visible-to-near-infrared grid, the size a thin-film solve uses.
fn thousand_points() -> Vec<f64> {
    (0..1000).map(|step| 300.0 + f64::from(step) * 2.0).collect()
}

#[test]
fn nk_on_over_a_thousand_points_equals_a_thousand_nk_calls() {
    let grid = thousand_points();
    let material = NavetteMaterial::new("N-BK7", SellmeierN::bk7());
    let batch = material.nk_on(&grid);
    assert_eq!(batch.len(), grid.len());
    for (index, wavelength_nm) in batch.iter().zip(&grid) {
        assert_eq!(*index, material.nk(*wavelength_nm), "{wavelength_nm} nm");
    }

    // The same through navette's own model, and through a table.
    let model = Model::Sellmeier {
        b: [1.039_612_12, 0.231_792_344, 1.010_469_45],
        c: [0.006_000_698_67, 0.020_017_914_4, 103.560_653],
    };
    let expected = model.nk(Array1::from_vec(grid.clone()).view());
    let wrapped = NavetteMaterial::new("N-BK7", SellmeierN::bk7());
    for (index, want) in wrapped.nk_on(&grid).iter().zip(expected.iter()) {
        assert!((index.re - want.re).abs() < 1e-12, "{index:?} vs {want:?}");
        assert!((index.im - want.im).abs() < 1e-12, "{index:?} vs {want:?}");
    }

    let Ok(table) = Table::from_nk(
        &[(400.0, 1.6, 0.1), (600.0, 1.5, 0.2), (800.0, 1.45, 0.3)],
        Interpolation::Linear,
        OutOfRange::Clamp,
    ) else {
        panic!("the test table must be valid");
    };
    let table = table.named("metal");
    for (index, wavelength_nm) in table.nk_on(&grid).iter().zip(&grid) {
        assert_eq!(*index, table.nk(*wavelength_nm), "{wavelength_nm} nm");
    }
}

#[test]
fn a_cubic_table_and_air_agree_between_the_two_paths() {
    let grid = thousand_points();
    let Ok(table) = Table::from_n(
        &[
            (400.0, 1.51),
            (500.0, 1.505),
            (600.0, 1.5),
            (700.0, 1.497),
            (800.0, 1.495),
        ],
        Interpolation::Cubic,
        OutOfRange::Clamp,
    ) else {
        panic!("the test table must be valid");
    };
    let cubic = table.named("glass");
    for (index, wavelength_nm) in cubic.nk_on(&grid).iter().zip(&grid) {
        assert_eq!(*index, cubic.nk(*wavelength_nm), "{wavelength_nm} nm");
    }

    // Air is undefined above 2 µm, where both paths answer NaN; the
    // comparison has to accept that.
    let air = taffeta_materials::air::AirMaterial::standard();
    for (index, wavelength_nm) in air.nk_on(&grid).iter().zip(&grid) {
        assert!(same(*index, air.nk(*wavelength_nm)), "{wavelength_nm} nm");
    }
}

#[test]
#[ignore = "timing report, not an assertion: run with --release --nocapture"]
fn a_release_timing_of_the_single_and_batch_paths() {
    // The report number: 1000 one-point calls against one grid call. Ignored
    // by default because a timing on a shared machine is not an assertion;
    // run `cargo test --release --test navette_parity -- --ignored --nocapture`.
    let grid = thousand_points();
    let material = NavetteMaterial::new("N-BK7", SellmeierN::bk7());

    // Before the move: `Material::nk_on`'s default, one direct evaluation per
    // wavelength.
    let old_start = Instant::now();
    let old: Vec<_> = grid
        .iter()
        .map(|&wavelength_nm| std::hint::black_box(old_sellmeier_nk(wavelength_nm)))
        .collect();
    let old_time = old_start.elapsed();

    let single_start = Instant::now();
    let mut singles = Vec::with_capacity(grid.len());
    for &wavelength_nm in &grid {
        singles.push(std::hint::black_box(material.nk(wavelength_nm)));
    }
    let single = single_start.elapsed();

    let batch_start = Instant::now();
    let batch = std::hint::black_box(material.nk_on(&grid));
    let batched = batch_start.elapsed();

    assert_eq!(singles.len(), batch.len());
    assert_eq!(old.len(), batch.len());
    println!(
        "nk_on over {} points: old one-point arithmetic {:?}, adapter one-point calls {:?}, one grid call {:?}          ({:.1}x the old path)",
        grid.len(),
        old_time,
        single,
        batched,
        old_time.as_secs_f64() / batched.as_secs_f64().max(f64::MIN_POSITIVE)
    );
}
