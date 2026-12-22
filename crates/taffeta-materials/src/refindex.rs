// Adapted from OpticsLab @ c17e08a, crates/optics-glass/src/yaml_loader.rs (MIT OR Apache-2.0);
// the block schema follows Optiland @ 031cca3, optiland/materials/{rii.py, material_file.py,
// spectral.py} (MIT), translated rather than copied.
//! refractiveindex.info YAML: one material file, or a whole database tree.
//!
//! The schema is small: a `REFERENCES` string, a `COMMENTS` string and a
//! `DATA` list of blocks. A block is
//!
//! ```text
//! - type: formula 2                 # one of formulas 1–9
//!   wavelength_range: 0.3 2.5       # µm, optional (`range` in .mtrl exports)
//!   coefficients: 0 1.03961212 0.00600069867 …
//!
//! - type: tabulated nk              # n, nk or k
//!   data: |
//!     0.1879 1.28 1.188
//! ```
//!
//! Wavelengths in the file are µm; every material this loader builds answers
//! in nm. A file usually pairs an analytic formula with a `tabulated k` block
//! (a transparent glass's absorption tail), which becomes one
//! [`Absorbing`] material; a `tabulated nk` file (metals, organics) becomes a
//! [`Table`] material.
//!
//! Conventions made here, and why:
//! - The first index block and the first extinction block win. A second block
//!   describes another polarization or another measurement, and silently
//!   averaging them would be worse than using the first.
//! - Tabulated data is interpolated **linearly**. Measured metal tables are
//!   dense but irregular, and a natural cubic rings between samples; a
//!   negative `k` from an overshoot is not physical.
//! - Rows that share a wavelength are merged by averaging. A handful of
//!   published tables quote two measurements at one rounded wavelength, and
//!   an interpolant is undefined where two samples coincide.
//! - A tabulated index table refuses wavelengths outside its samples
//!   ([`OutOfRange::Error`]): the table says nothing there, and
//!   [`Material::validity_nm`] reports the range so a caller can check once.
//!   The extinction attached to a formula clamps instead, because a glass's
//!   measured `k` band rarely covers the formula's whole range and "no more
//!   than the nearest measured absorption" is the useful answer inside it.
//! - `SPECS` (nd, Vd, density, thermal dispersion, …) is not read: it is
//!   documentation of the same data, and the AGF loader is the catalog path
//!   for thermal coefficients. `REFERENCES` is kept for provenance.

use std::ffi::OsStr;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use serde_yaml_ng::Value;
use taffeta_core::material::{Material, MaterialLibrary};

use crate::NavetteMaterial;
use crate::dispersion::RefindexFormula;
use crate::table::{Absorbing, Interpolation, OutOfRange, SampleTable, Table, TableError};
use crate::{Error, Result};

/// The database publishes wavelengths in µm; Taffeta answers in nm.
const MICROMETRES_TO_NANOMETRES: f64 = 1e3;

/// One material parsed from a refractiveindex.info file.
#[derive(Debug)]
pub struct RefindexSource {
    /// The name the material was loaded under (a file stem or a relative
    /// path).
    pub name: String,
    /// The file's `REFERENCES` string, for provenance.
    pub references: Option<String>,
    /// The material.
    pub material: Arc<dyn Material>,
}

impl RefindexSource {
    /// Registers this loaded material under its source name in a catalogue.
    pub fn register(self, library: &mut MaterialLibrary, catalogue: &str) {
        library.insert_as_in(catalogue, &self.name, self.material);
    }
}

/// What a directory load produced.
#[derive(Debug, Default)]
pub struct Directory {
    /// The materials that loaded, keyed by their path relative to the root
    /// (without the extension), so `glass/schott/N-BK7`.
    pub library: MaterialLibrary,
    /// The files that could not be loaded, with the reason.
    pub skipped: Vec<(PathBuf, Error)>,
}

impl Directory {
    /// The number of materials that loaded.
    #[must_use]
    pub fn len(&self) -> usize {
        self.library.len()
    }

    /// True when no file loaded.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.library.is_empty()
    }
}

/// Parse one refractiveindex.info file, whose display name is `name`.
///
/// ```no_run
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// use taffeta_materials::parse_refindex;
///
/// let yaml = "\
/// DATA:
///   - type: formula 2
///     wavelength_range: 0.3 2.5
///     coefficients: 0 1.03961212 0.00600069867 0.231792344 0.0200179144 1.01046945 103.560653
/// ";
/// let source = parse_refindex("N-BK7", yaml)?;
/// assert!((source.material.n(587.56) - 1.5168).abs() < 1e-4);
/// # Ok(())
/// # }
/// ```
///
/// # Errors
/// [`Error::Yaml`] if the text is not YAML, [`Error::MissingField`] if `DATA`
/// or a block's `type`/`coefficients`/`data` is absent, and
/// [`Error::Invalid`] for an unknown formula number, the wrong number of
/// coefficients, or a table row or wavelength range that does not parse.
pub fn parse_refindex(name: &str, yaml: &str) -> Result<RefindexSource> {
    let document: Value =
        serde_yaml_ng::from_str(yaml.trim_start_matches('\u{feff}')).map_err(|error| Error::Yaml {
            origin: name.to_owned(),
            message: error.to_string(),
        })?;
    let references = document.get("REFERENCES").and_then(Value::as_str).map(str::to_owned);
    let Some(blocks) = document.get("DATA").and_then(Value::as_sequence) else {
        return Err(Error::MissingField {
            origin: name.to_owned(),
            field: "DATA".to_owned(),
        });
    };

    let mut formula: Option<(RefindexFormula, Option<(f64, f64)>)> = None;
    let mut tabulated: Option<Table> = None;
    let mut extinction: Option<SampleTable> = None;

    for block in blocks {
        let kind = block
            .get("type")
            .and_then(Value::as_str)
            .ok_or_else(|| Error::MissingField {
                origin: name.to_owned(),
                field: "DATA[].type".to_owned(),
            })?
            .trim();
        if let Some(number) = kind.strip_prefix("formula") {
            if formula.is_some() {
                continue;
            }
            let code: u8 = number.trim().parse().map_err(|_| Error::Invalid {
                origin: name.to_owned(),
                message: format!("`{kind}` does not name a formula"),
            })?;
            let coefficients = numbers_of(block, "coefficients", name)?;
            let model = RefindexFormula::new(code, &coefficients).map_err(|error| Error::Invalid {
                origin: name.to_owned(),
                message: error.to_string(),
            })?;
            formula = Some((model, wavelength_range(block, name)?));
        } else if kind == "tabulated n" || kind == "tabulated nk" {
            if tabulated.is_some() {
                continue;
            }
            tabulated = Some(tabulated_material(
                name,
                &table_rows(block, name)?,
                kind == "tabulated nk",
            )?);
        } else if kind == "tabulated k" {
            if extinction.is_some() {
                continue;
            }
            extinction = Some(extinction_table(name, &table_rows(block, name)?)?);
        }
    }

    let material: Arc<dyn Material> = if let Some(table) = tabulated {
        // A `tabulated n` block often carries its extinction as a separate
        // `tabulated k` block; a `tabulated nk` block has both columns and
        // keeps its own.
        match (table.extinction_table().is_some(), extinction) {
            (false, Some(extinction)) => Arc::new(Absorbing::new(Arc::new(table.named(name)), extinction)),
            _ => Arc::new(table.named(name)),
        }
    } else if let Some((model, validity)) = formula {
        let base: Arc<dyn Material> = match validity {
            Some((lo, hi)) => Arc::new(NavetteMaterial::new(name, model).with_validity(lo, hi)),
            None => Arc::new(NavetteMaterial::new(name, model)),
        };
        match extinction {
            Some(extinction) => Arc::new(Absorbing::new(base, extinction)),
            None => base,
        }
    } else {
        return Err(Error::MissingField {
            origin: name.to_owned(),
            field: "DATA block with an index (a formula or a tabulated n/nk table)".to_owned(),
        });
    };

    Ok(RefindexSource {
        name: name.to_owned(),
        references,
        material,
    })
}

/// Load one refractiveindex.info file from disk, named after the file stem.
///
/// # Errors
/// [`Error::Io`] if the file cannot be read, and everything
/// [`parse_refindex`] reports.
pub fn load_refindex(path: &Path) -> Result<RefindexSource> {
    let name = path
        .file_stem()
        .and_then(OsStr::to_str)
        .unwrap_or("material")
        .to_owned();
    let text = fs::read_to_string(path).map_err(|error| Error::Io {
        path: path.to_path_buf(),
        message: error.to_string(),
    })?;
    parse_refindex(&name, &text)
}

/// Load every `.yml`/`.yaml` file under `root`, recursively.
///
/// Each material is registered under its path relative to `root` without the
/// extension, so two `Johnson.yml` files do not collide: `main/Ag/Johnson`
/// and `main/Au/Johnson`. A file that fails to load is recorded in
/// [`Directory::skipped`] instead of failing the whole tree — one broken
/// record in three thousand must not stop a catalog from loading.
///
/// # Errors
/// [`Error::Io`] if `root` cannot be read.
pub fn load_refindex_dir(root: &Path) -> Result<Directory> {
    load_refindex_dir_in(root, "refindex")
}

/// Loads a refractiveindex.info directory under a caller-supplied catalogue name.
///
/// # Errors
/// Returns the directory traversal errors described by [`load_refindex_dir`].
pub fn load_refindex_dir_in(root: &Path, catalogue: &str) -> Result<Directory> {
    let mut files = Vec::new();
    collect_files(root, &mut files)?;
    files.sort();
    let mut directory = Directory::default();
    for path in &files {
        let name = relative_name(root, path);
        let text = match fs::read_to_string(path) {
            Ok(text) => text,
            Err(error) => {
                directory.skipped.push((
                    path.clone(),
                    Error::Io {
                        path: path.clone(),
                        message: error.to_string(),
                    },
                ));
                continue;
            }
        };
        match parse_refindex(&name, &text) {
            Ok(source) => source.register(&mut directory.library, catalogue),
            Err(error) => directory.skipped.push((path.clone(), error)),
        }
    }
    Ok(directory)
}

/// The key a file is registered under: its path relative to `root`, with `/`
/// separators and without the extension.
fn relative_name(root: &Path, path: &Path) -> String {
    let relative = path.strip_prefix(root).unwrap_or(path);
    let with_separators = relative.to_string_lossy().replace('\\', "/");
    with_separators
        .rsplit_once('.')
        .map(|(stem, _extension)| stem.to_owned())
        .unwrap_or(with_separators)
}

/// Collect the database files under `dir`, recursively.
fn collect_files(dir: &Path, files: &mut Vec<PathBuf>) -> Result<()> {
    let entries = fs::read_dir(dir).map_err(|error| Error::Io {
        path: dir.to_path_buf(),
        message: error.to_string(),
    })?;
    for entry in entries {
        let entry = entry.map_err(|error| Error::Io {
            path: dir.to_path_buf(),
            message: error.to_string(),
        })?;
        let path = entry.path();
        if path.is_dir() {
            collect_files(&path, files)?;
        } else if matches!(path.extension().and_then(OsStr::to_str), Some("yml" | "yaml")) {
            files.push(path);
        }
    }
    Ok(())
}

/// The numbers in a field: a space-separated string in the published files,
/// but also a single number or a YAML list is accepted.
fn numbers_of(block: &Value, field: &str, name: &str) -> Result<Vec<f64>> {
    let value = block.get(field).ok_or_else(|| Error::MissingField {
        origin: name.to_owned(),
        field: format!("DATA[].{field}"),
    })?;
    numbers(value).ok_or_else(|| Error::Invalid {
        origin: name.to_owned(),
        message: format!("`{field}` is not a list of numbers"),
    })
}

/// Read a YAML scalar or sequence as numbers.
fn numbers(value: &Value) -> Option<Vec<f64>> {
    match value {
        Value::String(text) => text.split_whitespace().map(|token| token.parse().ok()).collect(),
        Value::Number(number) => number.as_f64().map(|value| vec![value]),
        Value::Sequence(items) => items.iter().map(Value::as_f64).collect::<Option<Vec<f64>>>(),
        _ => None,
    }
}

/// The block's wavelength range, in µm, converted to nm.
///
/// refractiveindex.info YAML uses `wavelength_range`; the `.mtrl` exports in
/// OpticsDatabase use the shorter `range` for the same field.
fn wavelength_range(block: &Value, name: &str) -> Result<Option<(f64, f64)>> {
    let Some((key, value)) = block
        .get("wavelength_range")
        .map(|value| ("wavelength_range", value))
        .or_else(|| block.get("range").map(|value| ("range", value)))
    else {
        return Ok(None);
    };
    let limits = numbers(value).ok_or_else(|| Error::Invalid {
        origin: name.to_owned(),
        message: format!("`{key}` is not a pair of numbers in µm"),
    })?;
    if limits.len() != 2 || !(limits[0] > 0.0 && limits[1] > limits[0]) {
        return Err(Error::Invalid {
            origin: name.to_owned(),
            message: format!("`{key}` must be two increasing positive wavelengths, got {limits:?}"),
        });
    }
    Ok(Some((
        limits[0] * MICROMETRES_TO_NANOMETRES,
        limits[1] * MICROMETRES_TO_NANOMETRES,
    )))
}

/// The rows of a `data:` block scalar, one `Vec<f64>` per line.
fn table_rows(block: &Value, name: &str) -> Result<Vec<Vec<f64>>> {
    let text = block
        .get("data")
        .and_then(Value::as_str)
        .ok_or_else(|| Error::MissingField {
            origin: name.to_owned(),
            field: "DATA[].data".to_owned(),
        })?;
    let mut rows = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let row = line
            .split_whitespace()
            .map(|token| {
                token.parse::<f64>().map_err(|_| Error::Invalid {
                    origin: name.to_owned(),
                    message: format!("table row {}: `{token}` is not a number", index + 1),
                })
            })
            .collect::<Result<Vec<f64>>>()?;
        rows.push(row);
    }
    Ok(rows)
}

/// Merge rows that share a wavelength, averaging their columns.
///
/// A few published tables quote two measurements at the same rounded
/// wavelength (`main/Al2O3/Querry.yml` has two at 2.9499 µm). The core
/// [`SampleTable`] refuses duplicates because an interpolant is undefined
/// there, so the loader averages them: at one wavelength, the mean of two
/// measurements is the best estimate, and choosing one would silently prefer
/// an instrument.
fn merged_rows(rows: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut sorted: Vec<&Vec<f64>> = rows.iter().collect();
    sorted.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut groups: Vec<(f64, Vec<f64>, usize)> = Vec::new();
    for row in sorted {
        match groups.last_mut() {
            Some((wavelength, sums, count)) if *wavelength == row[0] && sums.len() == row.len() => {
                for (slot, value) in sums.iter_mut().zip(row) {
                    *slot += value;
                }
                *count += 1;
            }
            _ => groups.push((row[0], row.clone(), 1)),
        }
    }
    groups
        .into_iter()
        .map(|(_, sums, count)| sums.iter().map(|sum| sum / count as f64).collect())
        .collect()
}

/// A `tabulated n` or `tabulated nk` block as a table.
fn tabulated_material(name: &str, rows: &[Vec<f64>], with_extinction: bool) -> Result<Table> {
    let needed = if with_extinction { 3 } else { 2 };
    for (index, row) in rows.iter().enumerate() {
        if row.len() < needed {
            return Err(Error::Invalid {
                origin: name.to_owned(),
                message: format!("table row {} has {} columns, expected {needed}", index + 1, row.len()),
            });
        }
    }
    let table_error = |error: TableError| Error::Invalid {
        origin: name.to_owned(),
        message: error.to_string(),
    };
    let rows = merged_rows(rows);
    if with_extinction {
        let points: Vec<(f64, f64, f64)> = rows
            .iter()
            .map(|row| (row[0] * MICROMETRES_TO_NANOMETRES, row[1], row[2]))
            .collect();
        Table::from_nk(&points, Interpolation::Linear, OutOfRange::Error).map_err(table_error)
    } else {
        let points: Vec<(f64, f64)> = rows
            .iter()
            .map(|row| (row[0] * MICROMETRES_TO_NANOMETRES, row[1]))
            .collect();
        Table::from_n(&points, Interpolation::Linear, OutOfRange::Error).map_err(table_error)
    }
}

/// A `tabulated k` block as an extinction table.
fn extinction_table(name: &str, rows: &[Vec<f64>]) -> Result<SampleTable> {
    for (index, row) in rows.iter().enumerate() {
        if row.len() < 2 {
            return Err(Error::Invalid {
                origin: name.to_owned(),
                message: format!("extinction row {} has {} columns, expected 2", index + 1, row.len()),
            });
        }
    }
    let rows = merged_rows(rows);
    let points: Vec<(f64, f64)> = rows
        .iter()
        .map(|row| (row[0] * MICROMETRES_TO_NANOMETRES, row[1]))
        .collect();
    SampleTable::from_points(&points, Interpolation::Linear, OutOfRange::Clamp).map_err(|error| Error::Invalid {
        origin: name.to_owned(),
        message: error.to_string(),
    })
}

#[cfg(test)]
mod tests {
    use taffeta_core::material::lines;

    use super::*;

    /// Schott N-BK7 as the database publishes it: a formula-2 index block and
    /// a measured extinction tail.
    const N_BK7: &str = "\
REFERENCES: \"SCHOTT optical glass catalog 2017\"
COMMENTS: \"step 0.5 available\"
DATA:
  - type: formula 2
    wavelength_range: 0.3 2.5
    coefficients: 0 1.03961212 0.00600069867 0.231792344 0.0200179144 1.01046945 103.560653
  - type: tabulated k
    data: |
        0.300 2.8607E-06
        0.400 1.0227E-08
        0.550 6.9658E-09
        0.700 8.9305E-09
";

    /// A metal, as `main/Ag/Johnson.yml` publishes it.
    const METAL: &str = "\
REFERENCES: \"P. B. Johnson and R. W. Christy. Optical constants of the noble metals (1972)\"
DATA:
  - type: tabulated nk
    data: |
        0.400 1.60 0.10
        0.500 1.55 0.20
        0.600 1.50 0.30
";

    fn source(yaml: &str) -> RefindexSource {
        match parse_refindex("test", yaml) {
            Ok(source) => source,
            Err(error) => panic!("the sample must parse: {error}"),
        }
    }

    /// The message of the error a parse is expected to raise, for assertions
    /// on the diagnosis rather than on the variant.
    fn failure(yaml: &str) -> String {
        match parse_refindex("x", yaml) {
            Ok(source) => panic!("`{}` must be rejected, not loaded as {}", yaml, source.name),
            Err(error) => error.to_string(),
        }
    }

    #[test]
    fn a_formula_and_its_extinction_become_one_material() {
        let source = source(N_BK7);
        assert_eq!(source.name, "test");
        assert!(source.references.unwrap_or_default().contains("SCHOTT"));
        assert!(
            (source.material.n(lines::D) - 1.5168).abs() < 1e-4,
            "n_d = {}",
            source.material.n(lines::D)
        );
        // The validity comes from the formula block, in nm.
        assert_eq!(source.material.validity_nm(), Some((300.0, 2500.0)));
        // The extinction table is attached, not lost.
        let index = source.material.nk(400.0);
        assert!((index.re - 1.5312).abs() < 1e-3, "n = {}", index.re);
        assert!((index.im - 1.0227e-8).abs() < 1e-15, "k = {}", index.im);
        // Inside the declared range the material is usable; outside it, loud.
        assert!(source.material.nk_checked(587.56).is_ok());
        assert!(source.material.nk_checked(100.0).is_err());
    }

    #[test]
    fn an_mtrl_range_key_is_accepted_as_the_published_wavelength_range() {
        let yaml = "\
DATA:
  - type: formula 2
    range: 0.182 1.129
    coefficients: 0 5.684027565E-1 5.101829712E-3 1.726177391E-1 1.821153936E-2 2.086189578E-2 2.620722293E-2 1.130748688E-1 1.069792721E1
";
        let material = source(yaml).material;
        assert_eq!(material.validity_nm(), Some((182.0, 1129.0)));
        let nd = material.n(lines::D);
        assert!((nd - 1.3330).abs() < 2e-3, "distilled water n_d = {nd}");
    }

    #[test]
    fn a_tabulated_nk_block_is_linear_and_refuses_to_extrapolate() {
        let material = source(METAL).material;
        let at_sample = material.nk(400.0);
        assert!((at_sample.re - 1.60).abs() < 1e-15);
        assert!((at_sample.im - 0.10).abs() < 1e-15);
        // Halfway between two samples.
        let halfway = material.nk(450.0);
        assert!((halfway.re - 1.575).abs() < 1e-12, "n = {}", halfway.re);
        assert!((halfway.im - 0.15).abs() < 1e-12, "k = {}", halfway.im);
        // A metal: k grows towards the red in this sample.
        assert!(material.nk(600.0).im > material.nk(400.0).im);
        assert_eq!(material.validity_nm(), Some((400.0, 600.0)));
        assert!(material.nk(700.0).re.is_nan());
        assert!(material.nk_checked(700.0).is_err());
    }

    #[test]
    fn interpolation_of_a_tabulated_block_is_continuous() {
        let material = source(METAL).material;
        let mut previous = material.nk(400.0);
        for step in 1..=200 {
            let wavelength_nm = 400.0 + f64::from(step);
            let index = material.nk(wavelength_nm);
            assert!(index.re.is_finite() && index.im.is_finite(), "{wavelength_nm} nm");
            // The samples sit 100 nm apart and differ by at most 0.1 in n and
            // 0.1 in k, so no 1 nm step may move further than that.
            assert!((index.re - previous.re).abs() < 0.1, "{wavelength_nm} nm");
            assert!((index.im - previous.im).abs() < 0.1, "{wavelength_nm} nm");
            previous = index;
        }
    }

    #[test]
    fn a_tabulated_n_block_has_no_absorption() {
        let yaml = "\
DATA:
  - type: tabulated n
    data: |
        0.4 1.51
        0.7 1.50
";
        let material = source(yaml).material;
        assert_eq!(material.nk(500.0).im, 0.0);
        assert!((material.n(550.0) - 1.505).abs() < 1e-12);
        assert!(material.validity_nm().is_some());
    }

    #[test]
    fn every_published_formula_number_loads() {
        #[rustfmt::skip]
        let samples: [(u8, &str); 9] = [
            (1, "0 1.03961212 0.077 0.231792344 0.141 1.01046945 10.176"),
            (2, "0 1.03961212 0.00600069867 0.231792344 0.0200179144 1.01046945 103.560653"),
            (3, "2.41667247 -0.00746725517 2 0.0168668464 -2 -1.29697272e-05 -4 5.15992602e-05 -6"),
            (4, "6.346 0.342 0 0.09 1 0 0 0 1 -0.0011 2"),
            (5, "1.5062 -0.0018 2 0.0057 -2"),
            (6, "0 2.50141e-3 91.012 5.00283e-4 87.892 5.22343e-2 214.02"),
            (7, "3.41983 0.159906 -0.123109 1.26878E-6 -1.95104E-9"),
            (8, "0.452505 0.09939 0.070537 -0.000150"),
            (9, "2.51527 0.0240 0.0300 0.020 1.52 0.8771"),
        ];
        for (code, coefficients) in samples {
            let yaml = format!("DATA:\n  - type: formula {code}\n    coefficients: {coefficients}\n");
            let material = source(&yaml).material;
            let n = material.n(600.0);
            assert!(n.is_finite() && n > 1.0, "formula {code} gives n = {n}");
        }
    }

    #[test]
    fn a_quoted_type_and_a_yaml_list_of_coefficients_still_load() {
        let yaml = "\
DATA:
  - type: \"formula 3\"
    coefficients: [2.4, -0.007, 2, 0.016, -2]
";
        let material = source(yaml).material;
        assert!(material.n(600.0) > 1.0);
    }

    #[test]
    fn missing_data_is_reported_by_name() {
        assert!(failure("REFERENCES: \"none\"\n").contains("DATA"));
        assert!(failure("DATA:\n  - wavelength_range: 1 2\n").contains("type"));
        assert!(
            failure("DATA:\n  - type: tabulated k\n    data: |\n        0.4 0.1\n        0.5 0.2\n").contains("index")
        );
        assert!(parse_refindex("x", "DATA: [").is_err());
    }

    #[test]
    fn a_malformed_formula_block_names_the_problem() {
        assert!(failure("DATA:\n  - type: formula 10\n    coefficients: 1 2\n").contains("formula 10"));
        assert!(failure("DATA:\n  - type: formula 2\n    coefficients: 1 2\n").contains("coefficients"));
        assert!(
            failure("DATA:\n  - type: formula 2\n    coefficients: 0 1 0.1\n    wavelength_range: 2.5 0.3\n")
                .contains("wavelength_range")
        );
        assert!(failure("DATA:\n  - type: formula 2\n").contains("coefficients"));
    }

    #[test]
    fn a_malformed_table_names_the_row() {
        assert!(
            failure("DATA:\n  - type: tabulated nk\n    data: |\n        0.4 1.6 0.1\n        0.5 1.5\n")
                .contains("row 2")
        );
        assert!(
            failure("DATA:\n  - type: tabulated n\n    data: |\n        0.4 1.6\n        0.5 abc\n").contains("abc")
        );
        // A table with a single row has nothing to interpolate.
        assert!(failure("DATA:\n  - type: tabulated n\n    data: |\n        0.4 1.6\n").contains("two points"));
    }

    #[test]
    fn a_directory_loads_every_file_and_reports_the_broken_ones() {
        let root = std::env::temp_dir().join(format!("taffeta-materials-{}", std::process::id()));
        let glass = root.join("glass");
        if fs::create_dir_all(&glass).is_err() {
            return; // no writable temporary directory: nothing to check here
        }
        if fs::write(glass.join("N-BK7.yml"), N_BK7).is_err() || fs::write(glass.join("broken.yml"), "DATA: [").is_err()
        {
            let _ = fs::remove_dir_all(&root);
            return;
        }
        let directory = match load_refindex_dir(&root) {
            Ok(directory) => directory,
            Err(error) => {
                let _ = fs::remove_dir_all(&root);
                panic!("the temporary tree must load: {error}");
            }
        };
        // Registered by relative path, so two `Johnson.yml` files cannot collide.
        assert!(
            directory.library.get("glass/N-BK7").is_some(),
            "glass/N-BK7 must be registered"
        );
        assert_eq!(directory.len(), 1);
        assert_eq!(directory.skipped.len(), 1);
        assert!(directory.skipped[0].0.ends_with("broken.yml"));
        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn relative_names_strip_the_extension_and_use_forward_slashes() {
        let root = Path::new("database");
        let path = Path::new("database").join("glass").join("schott").join("N-BK7.yml");
        assert_eq!(relative_name(root, &path), "glass/schott/N-BK7");
    }
}
