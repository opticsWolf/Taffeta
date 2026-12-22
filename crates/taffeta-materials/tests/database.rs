//! The real refractiveindex.info tree, when it is on this machine.
//!
//! The database is CC0 1.0 and is not shipped in this crate; these tests read
//! it from the vendored `.references/Optiland/optiland/database` checkout by relative path
//! and skip cleanly when it is absent, so they pass on a machine without the
//! upstream sources.

use std::path::{Path, PathBuf};

use taffeta_core::material::Material;
use taffeta_core::material::lines::{D, abbe_number};
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::table::{Interpolation, OutOfRange, Table};
use taffeta_materials::{NavetteMaterial, load_refindex, load_refindex_dir};

/// The CC0 data tree, or `None` when the Optiland sources are not checked out
/// beside this crate.
fn database() -> Option<PathBuf> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.references/Optiland/optiland/database/data-nk");
    if root.is_dir() { Some(root) } else { None }
}

/// Take the database root, or end the test when it is absent.
macro_rules! database {
    () => {
        match database() {
            Some(root) => root,
            None => {
                eprintln!("skipping: .references/Optiland/optiland/database is not on this machine");
                return;
            }
        }
    };
}

#[test]
fn the_n_bk7_file_matches_the_sellmeier_built_in_code() {
    let root = database!();
    let path = root.join("glass").join("schott").join("N-BK7.yml");
    let source = match load_refindex(&path) {
        Ok(source) => source,
        Err(error) => panic!("{}: {error}", path.display()),
    };

    // The golden index and the two numbers a catalog quotes for this glass.
    let n_d = source.material.n(D);
    assert!((n_d - 1.5168).abs() < 1e-4, "n_d = {n_d}");
    let vd = abbe_number(source.material.as_ref());
    assert!((vd - 64.17).abs() < 0.1, "V_d = {vd}");
    assert_eq!(source.name, "N-BK7");
    assert_eq!(source.material.validity_nm(), Some((300.0, 2500.0)));
    assert!(source.references.unwrap_or_default().contains("SCHOTT"));

    // The file's `formula 2` coefficients and `Sellmeier::bk7()` are the same
    // fit written two ways, so they must agree to round-off at every line.
    let reference = NavetteMaterial::new("N-BK7", SellmeierN::bk7()).with_validity(300.0, 2500.0);
    for wavelength_nm in [365.0, 400.0, 486.1327, 546.074, 587.5618, 656.2725, 1000.0, 2000.0] {
        let from_file = source.material.n(wavelength_nm);
        let from_code = reference.n(wavelength_nm);
        assert!(
            (from_file - from_code).abs() < 1e-9,
            "{wavelength_nm} nm: file {from_file}, code {from_code}"
        );
    }

    // And the measured extinction tail travels with the formula.
    let index = source.material.nk(400.0);
    assert!(index.im > 0.0 && index.im < 1e-4, "k(400 nm) = {}", index.im);
}

/// The preset glasses the reference prescriptions need, and the database file
/// with the same fit: an independent check of the converted catalogue files.
const PRESET_GLASSES: [(&str, &str, &str); 4] = [
    ("N-SK16", "glass/schott/N-SK16.yml", "SCHOTT"),
    ("N-SF5", "glass/schott/N-SF5.yml", "SCHOTT"),
    ("S-LAM3", "glass/ohara/S-LAM3.yml", "OHARA"),
    ("S-BAH11", "glass/ohara/S-BAH11.yml", "OHARA"),
];

#[test]
fn the_reference_presets_are_their_database_fits() {
    let root = database!();
    let library = taffeta_materials::presets();
    for (name, file, publisher) in PRESET_GLASSES {
        let path = root.join(file);
        let source = match load_refindex(&path) {
            Ok(source) => source,
            Err(error) => panic!("{}: {error}", path.display()),
        };
        assert!(
            source.references.unwrap_or_default().contains(publisher),
            "{name}: the file must cite {publisher}"
        );
        let preset = match library.require(name) {
            Ok(material) => material,
            Err(error) => panic!("{name} must be a preset: {error}"),
        };

        // The preset's range is the vendor's own, from its catalogue file; the
        // database states a slightly different one for the Ohara glasses.
        assert!(preset.validity_nm().is_some(), "{name}: the preset declares a range");
        let (lo, hi) = match source.material.validity_nm() {
            Some(range) => range,
            None => panic!("{name}: the formula block declares a range"),
        };

        // Five wavelengths spread across the range, and no drift at all: the
        // preset is the same coefficients, not a refit.
        for step in 0..5 {
            let wavelength_nm = lo + (0.05 + 0.225 * f64::from(step)) * (hi - lo);
            let from_preset = preset.n(wavelength_nm);
            let from_file = source.material.n(wavelength_nm);
            assert!(
                (from_preset - from_file).abs() < 1e-12,
                "{name} at {wavelength_nm} nm: preset {from_preset}, file {from_file}"
            );
        }
    }
}

#[test]
fn the_source_water_mtrl_uses_the_published_daimon_masumura_fit() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../literature/lens-designs/sources/OpticsDatabase/Materials/Common/Water.mtrl");
    if !root.is_file() {
        return;
    }
    let source = match load_refindex(&root) {
        Ok(source) => source,
        Err(error) => panic!("{}: {error}", root.display()),
    };
    assert_eq!(source.material.validity_nm(), Some((182.0, 1129.0)));
    let references = source.references.unwrap_or_default();
    assert!(
        references.contains("Daimon")
            && references.contains("Masumura")
            && references.contains("Appl. Opt.")
            && references.contains("3811"),
        "the source citation must travel with the water model: {references}"
    );
    let nd = source.material.n(D);
    assert!((nd - 1.3330).abs() < 2e-3, "distilled water n_d = {nd}");
}

#[test]
fn n_bk7_through_an_attached_extinction_is_continuous() {
    let root = database!();
    let path = root.join("glass").join("schott").join("N-BK7.yml");
    let source = match load_refindex(&path) {
        Ok(source) => source,
        Err(error) => panic!("{}: {error}", path.display()),
    };
    let mut previous = source.material.nk(380.0);
    let mut wavelength_nm = 380.5;
    while wavelength_nm < 1600.0 {
        let index = source.material.nk(wavelength_nm);
        assert!(index.re.is_finite() && index.im.is_finite(), "{wavelength_nm} nm");
        assert!(index.im >= 0.0, "{wavelength_nm} nm: k = {}", index.im);
        // 0.5 nm steps through a glass cannot move the index by 1e-3.
        assert!((index.re - previous.re).abs() < 1e-3, "{wavelength_nm} nm");
        previous = index;
        wavelength_nm += 0.5;
    }
}

#[test]
fn silver_is_a_tabulated_metal_with_a_positive_extinction() {
    let root = database!();
    let path = root.join("main").join("Ag").join("Johnson.yml");
    let source = match load_refindex(&path) {
        Ok(source) => source,
        Err(error) => panic!("{}: {error}", path.display()),
    };
    let material = source.material;
    let at_500 = material.nk(500.0);
    assert!(at_500.re.is_finite() && at_500.re > 0.0, "n = {}", at_500.re);
    assert!(at_500.im > 0.1, "silver must absorb: k = {}", at_500.im);
    assert!(source.references.unwrap_or_default().contains("noble metals"));

    // Linear interpolation is continuous and stays non-negative across the
    // measured band.
    let (lo, hi) = match material.validity_nm() {
        Some(range) => range,
        None => panic!("a tabulated material declares its range"),
    };
    let mut previous: Option<f64> = None;
    let mut wavelength_nm = lo;
    while wavelength_nm <= hi {
        let index = material.nk(wavelength_nm);
        assert!(index.re.is_finite() && index.im.is_finite(), "{wavelength_nm} nm");
        assert!(index.im >= 0.0, "{wavelength_nm} nm: k = {}", index.im);
        if let Some(before) = previous {
            assert!((index.re - before).abs() < 0.5, "a jump in n at {wavelength_nm} nm");
        }
        previous = Some(index.re);
        wavelength_nm += 0.5;
    }

    // The same first samples built in code give the same numbers, so the
    // loader is not adding a model of its own.
    let rows = [(187.9, 1.07, 1.212), (191.6, 1.10, 1.232), (195.3, 1.12, 1.255)];
    let Ok(rebuilt) = Table::from_nk(&rows, Interpolation::Linear, OutOfRange::Error) else {
        panic!("the three-row sample is a valid table");
    };
    let rebuilt = rebuilt.named("Ag");
    for (wavelength_nm, n, k) in rows {
        let from_file = material.nk(wavelength_nm);
        let from_code = rebuilt.nk(wavelength_nm);
        assert!((from_file.re - from_code.re).abs() < 1e-12, "{wavelength_nm} nm: n");
        assert!((from_file.im - from_code.im).abs() < 1e-12, "{wavelength_nm} nm: k");
        assert!((from_file.re - n).abs() < 1e-12 && (from_file.im - k).abs() < 1e-12);
    }
    // And between two samples both interpolate to the same place.
    assert!((material.nk(190.0).re - rebuilt.nk(190.0).re).abs() < 1e-12);
}

#[test]
fn a_schott_directory_loads_nearly_every_glass() {
    let root = database!();
    let directory = match load_refindex_dir(&root.join("glass").join("schott")) {
        Ok(directory) => directory,
        Err(error) => panic!("glass/schott must load: {error}"),
    };
    assert!(
        directory.len() >= 150,
        "only {} of the Schott glasses loaded",
        directory.len()
    );
    assert!(
        directory.skipped.len() <= 12,
        "{} files were rejected",
        directory.skipped.len()
    );
    for (path, error) in &directory.skipped {
        eprintln!("skipped {}: {error}", path.display());
    }

    // Every glass that loaded answers inside the band it declares. Some Schott
    // records are infrared tables (BK7/Lane covers 5–33 µm), so asking each one
    // for the d line would be wrong: a table outside its samples is undefined
    // on purpose.
    for name in directory.library.names() {
        let Some(material) = directory.library.get(name) else {
            panic!("{name} was listed but does not resolve");
        };
        let (lo, hi) = material.validity_nm().unwrap_or((400.0, 700.0));
        let wavelength_nm = 0.5 * (lo + hi);
        let n = material.n(wavelength_nm);
        assert!(n.is_finite() && n > 1.0, "{name} at {wavelength_nm} nm: n = {n}");
        assert!(n < 5.0, "{name} at {wavelength_nm} nm: n = {n} is not a glass");
    }
    let Some(n_bk7) = directory.library.get("N-BK7") else {
        panic!("N-BK7 must be in the Schott catalog");
    };
    assert!((n_bk7.n(D) - 1.5168).abs() < 1e-4);
}

#[test]
fn a_split_n_and_k_table_keeps_its_extinction() {
    let root = database!();
    // `main/SiO/Hass.yml` has a `tabulated n` block and, separately, a
    // `tabulated k` block; both must reach the material.
    let path = root.join("main").join("SiO").join("Hass.yml");
    let source = match load_refindex(&path) {
        Ok(source) => source,
        Err(error) => panic!("{}: {error}", path.display()),
    };
    let at_300 = source.material.nk(300.0);
    assert!(at_300.re.is_finite() && at_300.re > 2.0, "n = {}", at_300.re);
    assert!(at_300.im > 0.0, "silicon monoxide absorbs at 300 nm: k = {}", at_300.im);
}

#[test]
fn a_gold_directory_loads_and_finds_the_classic_reference() {
    let root = database!();
    let directory = match load_refindex_dir(&root.join("main").join("Au")) {
        Ok(directory) => directory,
        Err(error) => panic!("main/Au must load: {error}"),
    };
    assert!(directory.len() >= 30, "only {} gold records loaded", directory.len());
    let Some(johnson) = directory.library.get("Johnson") else {
        panic!("Johnson's gold measurement must be registered under its file name");
    };
    let index = johnson.nk(500.0);
    assert!(index.re.is_finite(), "n = {}", index.re);
    assert!(index.im > 1.0, "gold must be strongly absorbing: k = {}", index.im);
}
