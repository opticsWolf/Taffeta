//! The converted catalogues in `literature/glass`, which is local and
//! git-ignored. Without them the test passes with a note.

use std::collections::BTreeMap;
use std::path::Path;

use taffeta_core::material::Environment;

#[test]
fn every_converted_glass_loads_and_matches_the_printed_dn_dt() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../literature/glass");
    if !root.is_dir() {
        eprintln!("skipped: {} does not exist", root.display());
        return;
    }
    let loaded = taffeta_materials::load_glass_dir(&root).unwrap_or_else(|error| panic!("{error}"));
    assert!(loaded.skipped.is_empty(), "{:?}", loaded.skipped);

    // Schott prints the absolute coefficients its six constants give, to
    // 0.1e-6/K. P-SF68 at 60..80 °C is the one exception: its constants give
    // 37.7 at the g line where 39.2 is printed, in the workbook and the AGF alike.
    // The other vendors fit their constants to the measured table, so there the
    // two differ more, and by a lot for a few glasses.
    let mut vendors: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    for record in &loaded.records {
        if record.thermo_optic.schott().is_none() {
            continue;
        }
        let material = record.material().unwrap_or_else(|error| panic!("{error}"));
        for table in &record.thermo_optic.dn_dt {
            if table.reference != taffeta_materials::glass_record::DnDtReference::Absolute {
                continue;
            }
            for [lo, hi, printed] in &table.values_1e6_per_k {
                if record.name == "P-SF68" && *lo == 60.0 {
                    continue;
                }
                let n = |temperature_c: f64| {
                    let environment = Environment {
                        temperature_c,
                        pressure_pa: 101_325.0,
                    };
                    material.nk_env(table.wavelength_nm, &environment).re
                };
                let slope = (n(*hi) - n(*lo)) / (hi - lo) * 1e6;
                let (compared, close) = vendors.entry(&record.vendor).or_default();
                *compared += 1;
                *close += usize::from((slope - printed).abs() < 0.4);
                assert!(
                    record.vendor != "SCHOTT" || (slope - printed).abs() < 0.1,
                    "{} {} [{lo}, {hi}]: {slope} vs {printed}",
                    record.name,
                    table.line
                );
            }
        }
    }
    eprintln!(
        "{} glasses; dn/dT values compared, close: {vendors:?}",
        loaded.records.len()
    );
    for (vendor, (compared, close)) in vendors {
        let share = close as f64 / compared as f64;
        assert!(share > 0.97, "{vendor}: only {close} of {compared} dn/dT values fit");
    }
}
