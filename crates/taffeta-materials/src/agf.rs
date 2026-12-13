// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-io/src/glass.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-glass/src/agf.rs (MIT OR Apache-2.0).
//! Zemax AGF glass catalogs.
//!
//! The `.agf` subset Taffeta reads:
//!
//! | line | meaning |
//! |---|---|
//! | `NM <name> <formula> <status> <n_d> <V_d> …` | a glass record starts here |
//! | `CD <coefficients>` | dispersion coefficients, may wrap over several lines |
//! | `TD <D0> <D1> <D2> <E0> <E1> <λ_TK>` | Schott thermal constants |
//! | `LD <lo> <hi>` | validity range, µm |
//! | `IT <λ µm> <τ_i> [thickness mm]` | internal transmittance |
//! | `ED`, `CC`, `GC`, `!` | extended data, concatenation, comments: skipped |
//!
//! The dispersion formula number is the second field of `NM`; [`FORMULA_CODES`]
//! lists the twelve and the model each selects. A record that cannot be built
//! — an unknown formula number, coefficients of the wrong arity, no
//! dispersion data at all — is left out and listed in
//! [`AgfCatalog::skipped`] with its `NM` line; a malformed *line* (a
//! non-numeric token, too many coefficients for the formula) is an error for
//! the whole file. Glasses that do load become materials with their `LD`
//! validity and, when `TD` is present, a
//! [`Thermal`] wrapper, so the
//! temperature dependence is available through
//! [`Material::nk_env`].
//!
//! Changes from the sources:
//! - All twelve formula codes are dispatched (tpt understood 1 and 2 and
//!   skipped the rest); the table is OpticsLab's `map_agf_formula`, with its
//!   silent fallback to `Constant { n: nd }` turned into a reported skip.
//! - `TD` is read as the six published constants in AGF's units
//!   (D₀ 10⁻⁶ K⁻¹, D₁ 10⁻⁸ K⁻², D₂ 10⁻¹¹ K⁻³, E₀ 10⁻⁷ K⁻¹, E₁ 10⁻¹⁰ K⁻²,
//!   λ_TK µm), not as its first value alone.
//! - `IT` is kept (tpt dropped it), and `nd`/`V_d` are read from `NM` instead
//!   of being defaulted to 1.5/50.

use std::path::Path;
use std::sync::Arc;

use taffeta_core::material::{Material, MaterialLibrary};

use crate::NavetteMaterial;
use crate::adapter::BoxedDispersion;
use crate::dispersion::{Conrady, Extended1, Extended2, Handbook1, Handbook2, Herzberger, Schott, SellmeierN};
use crate::thermal::{SchottThermal, Thermal, ThermalModel};

/// The AGF/Zemax dispersion formula codes and the model each selects.
///
/// | code | model | coefficients |
/// |---|---|---|
/// | 1 | [`Schott`] polynomial | `A₀ … A₅` |
/// | 2 | [`SellmeierN`], 3 terms | `K₁ L₁ K₂ L₂ K₃ L₃` |
/// | 3 | [`Herzberger`] | `A B C D E` |
/// | 4 | [`SellmeierN`] with an offset, 2 terms | `A B₁ C₁ B₂ C₂` |
/// | 5 | [`Conrady`] | `n₀ A B` |
/// | 6 | [`SellmeierN`], 4 terms | `K₁ L₁ … K₄ L₄` |
/// | 7 | [`Handbook1`] | `A B C D` |
/// | 8 | [`Handbook2`] | `A B C D` |
/// | 9 | [`SellmeierN`] with an offset, 2 terms | `A B₁ C₁ B₂ C₂` |
/// | 10 | [`Extended1`] | `A₀ … A₇` |
/// | 11 | [`SellmeierN`], 5 terms | `K₁ L₁ … K₅ L₅` |
/// | 12 | [`Extended2`] | `A₀ … A₆` |
///
/// Codes 4 and 9 are the same equation in the same order (Zemax calls them
/// Sellmeier 2 and Sellmeier 4); both are kept because catalogs use both
/// numbers.
pub const FORMULA_CODES: [u32; 12] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12];

/// Unit scale of the six `TD` constants: D₀, D₁, D₂, E₀, E₁, λ_TK.
const THERMAL_SCALES: [f64; 6] = [1e-6, 1e-8, 1e-11, 1e-7, 1e-10, 1.0];

/// A parse error with a line number.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[error("AGF line {line}: {message}")]
pub struct AgfError {
    /// The 1-based line number.
    pub line: usize,
    /// What is wrong with it.
    pub message: String,
}

/// One glass read from a catalog.
#[derive(Debug, Clone)]
pub struct AgfGlass {
    /// The glass name from the `NM` line.
    pub name: String,
    /// `n_d` as printed on the `NM` line, if it was printed.
    pub nd: Option<f64>,
    /// `V_d` as printed on the `NM` line, if it was printed.
    pub vd: Option<f64>,
    /// The dispersion formula code the record used.
    pub formula: u32,
    /// The material: the named dispersion model, wrapped for temperature when
    /// the record carried `TD`.
    pub material: Arc<dyn Material>,
    /// Internal transmittance samples `(wavelength nm, τ_i)`.
    pub internal_transmittance: Vec<(f64, f64)>,
    /// The thickness the internal transmittance applies to, mm.
    pub test_thickness_mm: f64,
}

/// A catalog: the glasses that loaded and the records that were skipped.
#[derive(Debug, Default)]
pub struct AgfCatalog {
    /// Catalogue name for registering the loaded glasses.
    pub name: Option<String>,
    /// The glasses that loaded, in file order.
    pub glasses: Vec<AgfGlass>,
    /// The records left out, one error each, naming the record's `NM` line.
    pub skipped: Vec<AgfError>,
}

impl AgfCatalog {
    /// A registry of the loaded glasses.
    #[must_use]
    pub fn library(&self) -> MaterialLibrary {
        let mut library = MaterialLibrary::new();
        for glass in &self.glasses {
            library.insert_as_in(
                self.name.as_deref().unwrap_or("default"),
                &glass.name,
                Arc::clone(&glass.material),
            );
        }
        library
    }

    /// The number of glasses that loaded.
    #[must_use]
    pub fn len(&self) -> usize {
        self.glasses.len()
    }

    /// True when nothing loaded.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.glasses.is_empty()
    }
}

/// Reads an AGF file and gives its catalogue the file stem.
///
/// # Errors
/// Returns an I/O or AGF parse error.
pub fn load_agf(path: &Path) -> crate::Result<AgfCatalog> {
    let text = std::fs::read_to_string(path).map_err(|error| crate::Error::Io {
        path: path.to_owned(),
        message: error.to_string(),
    })?;
    let name = path.file_stem().map(|name| name.to_string_lossy()).unwrap_or_default();
    parse_agf_named(&name, &text).map_err(|error| crate::Error::Invalid {
        origin: path.display().to_string(),
        message: error.to_string(),
    })
}

/// Parses an AGF catalogue from text with a caller-supplied catalogue name.
///
/// # Errors
/// Returns the parse errors described by [`parse_agf`].
pub fn parse_agf_named(name: &str, text: &str) -> Result<AgfCatalog, AgfError> {
    let mut catalog = parse_agf(text)?;
    catalog.name = Some(name.to_owned());
    Ok(catalog)
}

/// One record under construction.
#[derive(Default, Clone, Debug)]
struct Record {
    name: String,
    line: usize,
    formula: Option<u32>,
    coefficients: Vec<f64>,
    thermal: Option<SchottThermal>,
    validity_nm: Option<(f64, f64)>,
    transmittance: Vec<(f64, f64)>,
    test_thickness_mm: f64,
    nd: Option<f64>,
    vd: Option<f64>,
}

impl Record {
    /// The valid thickness default: catalogs measure τ_i at 10 mm.
    const DEFAULT_THICKNESS_MM: f64 = 10.0;
}

/// Parse AGF text into a catalog.
///
/// # Errors
/// [`AgfError`] on a malformed line: a non-numeric coefficient, a `CD` line
/// that overruns the formula's coefficient count, a bad formula number or a
/// `CD` before any `NM`. A record that cannot be *built* is skipped, not an
/// error; see [`AgfCatalog::skipped`].
pub fn parse_agf(text: &str) -> Result<AgfCatalog, AgfError> {
    let text = text.trim_start_matches('\u{feff}');
    let mut catalog = AgfCatalog::default();
    let mut current: Option<Record> = None;
    for (index, raw) in text.lines().enumerate() {
        let line_number = index + 1;
        let line = raw.trim();
        if line.is_empty() || line.starts_with('!') || line.starts_with('#') {
            continue;
        }
        let mut tokens = line.split_whitespace();
        let key = tokens.next().unwrap_or_default().to_ascii_uppercase();
        let args: Vec<&str> = tokens.collect();
        let number = |position: usize| -> Result<f64, AgfError> {
            args.get(position)
                .and_then(|token| token.parse::<f64>().ok())
                .filter(|value| value.is_finite())
                .ok_or_else(|| AgfError {
                    line: line_number,
                    message: format!("'{key}' expected a finite number at position {position}"),
                })
        };
        match key.as_str() {
            "NM" => {
                if let Some(record) = current.take() {
                    store(&mut catalog, &record);
                }
                let name = args.first().copied().unwrap_or("unnamed").to_owned();
                let formula = match args.get(1) {
                    None => None,
                    Some(token) => Some(token.parse::<u32>().map_err(|_| AgfError {
                        line: line_number,
                        message: format!("glass '{name}' has a bad dispersion formula '{token}'"),
                    })?),
                };
                let nd = args
                    .get(3)
                    .and_then(|token| token.parse::<f64>().ok())
                    .filter(|v| v.is_finite());
                let vd = args
                    .get(4)
                    .and_then(|token| token.parse::<f64>().ok())
                    .filter(|v| v.is_finite());
                current = Some(Record {
                    name,
                    line: line_number,
                    formula,
                    test_thickness_mm: Record::DEFAULT_THICKNESS_MM,
                    nd,
                    vd,
                    ..Record::default()
                });
            }
            "TD" => {
                let values = [number(0)?, number(1)?, number(2)?, number(3)?, number(4)?, number(5)?];
                let scaled: Vec<f64> = values
                    .iter()
                    .zip(THERMAL_SCALES)
                    .map(|(value, scale)| value * scale)
                    .collect();
                if let Some(record) = current.as_mut() {
                    record.thermal = Some(SchottThermal {
                        d0: scaled[0],
                        d1: scaled[1],
                        d2: scaled[2],
                        e0: scaled[3],
                        e1: scaled[4],
                        lambda_tk_um: scaled[5],
                    });
                }
            }
            "LD" => {
                let (lo, hi) = (number(0)?, number(1)?);
                if let Some(record) = current.as_mut() {
                    record.validity_nm = Some((lo * 1e3, hi * 1e3));
                }
            }
            "IT" => {
                let wavelength_nm = number(0)? * 1e3;
                let transmittance = number(1)?;
                if let Some(record) = current.as_mut() {
                    record.transmittance.push((wavelength_nm, transmittance));
                    if let Some(thickness) = args.get(2).and_then(|token| token.parse::<f64>().ok())
                        && thickness.is_finite()
                        && thickness > 0.0
                    {
                        record.test_thickness_mm = thickness;
                    }
                }
            }
            "CD" => {
                let Some(record) = current.as_mut() else {
                    return Err(AgfError {
                        line: line_number,
                        message: "CD before NM".to_owned(),
                    });
                };
                for token in &args {
                    let value = token
                        .parse::<f64>()
                        .ok()
                        .filter(|value| value.is_finite())
                        .ok_or_else(|| AgfError {
                            line: line_number,
                            message: format!("'CD' value '{token}' is not a finite number"),
                        })?;
                    // Too many coefficients for the formula is not a line
                    // error: catalogs pad with trailing zeros, and one such
                    // record must not take the file down. `build` reports the
                    // arity mismatch as a skipped record.
                    record.coefficients.push(value);
                }
            }
            // CE (comment), ED (extended data), CC (concatenation) and the
            // rest are recognised and skipped.
            _ => {}
        }
    }
    if let Some(record) = current.take() {
        store(&mut catalog, &record);
    }
    Ok(catalog)
}

/// The number of `CD` coefficients the formula takes, if it is supported.
fn coefficient_count(formula: u32) -> Option<usize> {
    match formula {
        1 => Some(6),
        2 => Some(6),
        3 => Some(5),
        4 => Some(5),
        5 => Some(3),
        6 => Some(8),
        7 => Some(4),
        8 => Some(4),
        9 => Some(5),
        10 => Some(8),
        11 => Some(10),
        12 => Some(7),
        _ => None,
    }
}

/// Add a finished record to the catalog, or note why it was skipped.
fn store(catalog: &mut AgfCatalog, record: &Record) {
    match build(record) {
        Ok(glass) => catalog.glasses.push(glass),
        Err(error) => catalog.skipped.push(error),
    }
}

/// Build the material for one record, or say why the record cannot be used.
fn build(record: &Record) -> Result<AgfGlass, AgfError> {
    let fail = |message: String| AgfError {
        line: record.line,
        message,
    };
    if record.name.is_empty() {
        return Err(fail("glass without a name".to_owned()));
    }
    let formula = record
        .formula
        .ok_or_else(|| fail(format!("glass '{}' has no dispersion formula", record.name)))?;
    if coefficient_count(formula).is_none() {
        return Err(fail(format!(
            "glass '{}' uses dispersion formula {formula}; supported codes are 1–12",
            record.name
        )));
    }
    if record.coefficients.iter().all(|value| *value == 0.0) {
        return Err(fail(format!("glass '{}' has no dispersion data", record.name)));
    }
    let model = dispersion(formula, &record.coefficients)
        .map_err(|message| fail(format!("glass '{}': {message}", record.name)))?;
    let material: Arc<dyn Material> = match record.thermal {
        Some(thermal) => {
            let mut material = Thermal::new(record.name.as_str(), model, ThermalModel::Schott(thermal));
            if let Some((lo, hi)) = record.validity_nm {
                material = material.with_validity(lo, hi);
            }
            Arc::new(material)
        }
        None => {
            let mut material = NavetteMaterial::new(record.name.as_str(), model);
            if let Some((lo, hi)) = record.validity_nm {
                material = material.with_validity(lo, hi);
            }
            Arc::new(material)
        }
    };
    Ok(AgfGlass {
        name: record.name.clone(),
        nd: record.nd,
        vd: record.vd,
        formula,
        material,
        internal_transmittance: record.transmittance.clone(),
        test_thickness_mm: record.test_thickness_mm,
    })
}

/// The dispersion model for a formula code and its coefficients.
fn dispersion(formula: u32, coefficients: &[f64]) -> Result<BoxedDispersion, String> {
    let model = match formula {
        1 => BoxedDispersion::new(Schott::new(take::<6>(formula, coefficients)?)),
        2 => BoxedDispersion::new(SellmeierN::from_interleaved(&take::<6>(formula, coefficients)?)),
        3 => BoxedDispersion::new(Herzberger::new(take::<5>(formula, coefficients)?)),
        4 | 9 => BoxedDispersion::new(offset_sellmeier(formula, coefficients)?),
        5 => {
            let [n0, a, b] = take::<3>(formula, coefficients)?;
            BoxedDispersion::new(Conrady::new(n0, a, b))
        }
        6 => BoxedDispersion::new(SellmeierN::from_interleaved(&take::<8>(formula, coefficients)?)),
        7 => {
            let [a, b, c, d] = take::<4>(formula, coefficients)?;
            BoxedDispersion::new(Handbook1::new(a, b, c, d))
        }
        8 => {
            let [a, b, c, d] = take::<4>(formula, coefficients)?;
            BoxedDispersion::new(Handbook2::new(a, b, c, d))
        }
        10 => BoxedDispersion::new(Extended1::new(take::<8>(formula, coefficients)?)),
        11 => BoxedDispersion::new(SellmeierN::from_interleaved(&take::<10>(formula, coefficients)?)),
        12 => BoxedDispersion::new(Extended2::new(take::<7>(formula, coefficients)?)),
        other => return Err(format!("dispersion formula {other} is not supported")),
    };
    Ok(model)
}

/// `A B₁ C₁ B₂ C₂`: a Sellmeier with an offset and two oscillator terms.
fn offset_sellmeier(formula: u32, coefficients: &[f64]) -> Result<SellmeierN, String> {
    let [a, b1, c1, b2, c2] = take::<5>(formula, coefficients)?;
    Ok(SellmeierN::new().with_offset(a).with_term(b1, c1).with_term(b2, c2))
}

/// Exactly `N` coefficients, or a message naming the count.
fn take<const N: usize>(formula: u32, coefficients: &[f64]) -> Result<[f64; N], String> {
    if coefficients.len() != N {
        return Err(format!(
            "formula {formula} takes {N} CD coefficients, got {}",
            coefficients.len()
        ));
    }
    let mut values = [0.0; N];
    values.copy_from_slice(&coefficients[..N]);
    Ok(values)
}

#[cfg(test)]
mod tests {
    use taffeta_core::material::Environment;
    use taffeta_core::material::lines;

    use crate::testkit::n_at;

    use super::*;

    const N_BK7: &str = "\
! reference glasses
CC
NM N-BK7 2 0 1.51680 64.17 0 3 3 0
ED 1.51680 64.17 0.0 0.0 0.0 3.0E-6 0.0 0
CD 1.03961212 0.00600069867 0.231792344 0.0200179144 1.01046945 103.560653
TD 1.86 1.31 -1.37 4.34 6.27 0.17
IT 0.400 0.992 10.0
IT 0.550 0.998 10.0
";

    fn catalogue(text: &str) -> AgfCatalog {
        match parse_agf(text) {
            Ok(catalogue) => catalogue,
            Err(error) => panic!("the sample catalog must parse: {error}"),
        }
    }

    fn glass<'a>(catalogue: &'a AgfCatalog, name: &str) -> &'a AgfGlass {
        match catalogue.glasses.iter().find(|glass| glass.name == name) {
            Some(glass) => glass,
            None => panic!("{name} must have loaded"),
        }
    }

    #[test]
    fn parses_a_sellmeier_glass() {
        let catalogue = catalogue(N_BK7);
        assert_eq!(catalogue.len(), 1);
        assert!(catalogue.skipped.is_empty());
        let bk7 = glass(&catalogue, "N-BK7");
        assert_eq!(bk7.formula, 2);
        assert_eq!(bk7.nd, Some(1.5168));
        assert_eq!(bk7.vd, Some(64.17));
        assert!(
            (bk7.material.n(lines::D) - 1.5168).abs() < 1e-4,
            "n_d = {}",
            bk7.material.n(lines::D)
        );
        assert_eq!(
            catalogue
                .library()
                .get("n-bk7")
                .map(|material| material.name().to_string()),
            Some("N-BK7".to_owned())
        );
    }

    #[test]
    fn a_named_agf_catalogue_merges_without_losing_its_spelling() {
        let schott = parse_agf_named("SCHOTT", N_BK7).unwrap_or_else(|error| panic!("{error}"));
        let other =
            parse_agf_named("other", &N_BK7.replace("N-BK7", "N-bk7")).unwrap_or_else(|error| panic!("{error}"));
        let mut library = schott.library();
        library.extend(other.library());
        let exact = library
            .resolve("N-BK7", &["other", "SCHOTT"])
            .unwrap_or_else(|| panic!("SCHOTT entry missing"));
        let folded = library
            .resolve("n-bk7", &["other", "SCHOTT"])
            .unwrap_or_else(|| panic!("folded lookup missed"));
        assert_eq!(exact.winner.catalogue, "SCHOTT");
        assert_eq!(folded.winner.name, "N-bk7");
        assert_eq!(folded.alternatives.len(), 1);
    }

    #[test]
    fn bk7_matches_the_published_line_indices() {
        let catalogue = catalogue(N_BK7);
        let bk7 = glass(&catalogue, "N-BK7");
        assert!(
            (bk7.material.n(486.1) - 1.52238).abs() < 2e-4,
            "n_F = {}",
            bk7.material.n(486.1)
        );
        assert!(
            (bk7.material.n(656.3) - 1.51432).abs() < 2e-4,
            "n_C = {}",
            bk7.material.n(656.3)
        );
    }

    #[test]
    fn internal_transmittance_and_thickness_are_kept() {
        let catalogue = catalogue(N_BK7);
        let bk7 = glass(&catalogue, "N-BK7");
        assert_eq!(bk7.internal_transmittance, vec![(400.0, 0.992), (550.0, 0.998)]);
        assert!((bk7.test_thickness_mm - 10.0).abs() < 1e-12);
    }

    #[test]
    fn a_bom_is_not_part_of_the_first_keyword() {
        let text = format!("\u{feff}{N_BK7}");
        assert_eq!(catalogue(&text).len(), 1);
    }

    #[test]
    fn glass_without_data_is_skipped_with_a_reason() {
        let catalogue = catalogue("NM EMPTY 1 1 1 1 0 0 0\n");
        assert!(catalogue.is_empty());
        assert!(
            catalogue.skipped[0].message.contains("no dispersion"),
            "{}",
            catalogue.skipped[0]
        );
    }

    #[test]
    fn split_cd_lines_match_a_single_line() {
        let single = catalogue("NM X 2 0 1.5 60\nCD 1.0 0.01 0.2 0.02 1.0 100.0\n");
        let split = catalogue("NM X 2 0 1.5 60\nCD 1.0 0.01 0.2 0.02\nCD 1.0 100.0\n");
        let a = glass(&single, "X").material.n(587.6);
        let b = glass(&split, "X").material.n(587.6);
        assert!((a - b).abs() < 1e-12, "single {a} vs split {b}");
    }

    #[test]
    fn too_many_coefficients_are_a_skip_not_a_panic() {
        // A second six-coefficient CD line used to index past the three
        // Sellmeier slots and panic; now the record is left out with a reason.
        let text = "NM X 2 0 1.5 60\nCD 1 0.01 0.2 0.02 1 100\nCD 1 0.01 0.2 0.02 1 100\n";
        let catalogue = catalogue(text);
        assert!(catalogue.is_empty());
        assert_eq!(catalogue.skipped.len(), 1);
        assert!(
            catalogue.skipped[0].message.contains("takes 6 CD coefficients"),
            "{}",
            catalogue.skipped[0]
        );
    }

    #[test]
    fn a_non_numeric_token_names_its_line() {
        let text = "NM X 2 0 1.5 60\nCD 1 0.01 abc 0.02 1 100\n";
        assert_eq!(parse_agf(text).err().map(|error| error.line), Some(2));
    }

    #[test]
    fn non_finite_coefficients_are_rejected() {
        for bad in ["nan", "inf", "-inf"] {
            let text = format!("NM X 2 0 1.5 60\nCD {bad} 0.01 0.2 0.02 1 100\n");
            assert!(parse_agf(&text).is_err(), "accepted {bad}");
        }
    }

    #[test]
    fn an_unknown_formula_skips_only_that_glass() {
        // Formula 13 is not in the table. It must not be read as Sellmeier,
        // and it must not take the rest of the catalog down with it.
        let text = "NM X 13 0 1.5 60\nCD 1 0.01 0.2 0.02 1 100\n\
                    NM S 1 0 1.5 60\nCD 2.3 0.01 0 0 0 0\n";
        let catalogue = catalogue(text);
        assert_eq!(catalogue.len(), 1);
        assert!(catalogue.skipped.len() == 1);
        assert!(
            catalogue.skipped[0].message.contains("formula"),
            "{}",
            catalogue.skipped[0]
        );
        assert_eq!(glass(&catalogue, "S").formula, 1);
    }

    #[test]
    fn a_skipped_glass_names_its_own_nm_line() {
        let text = "NM S 1 0 1.5 60\nCD 2.3 0.01 0 0 0 0\nNM X 7\nCD 1 2 3 4 5 6\n";
        let catalogue = catalogue(text);
        assert_eq!(catalogue.skipped.len(), 1);
        assert_eq!(catalogue.skipped[0].line, 3, "{}", catalogue.skipped[0]);
        assert!(
            catalogue.skipped[0].message.contains("formula 7 takes 4"),
            "{}",
            catalogue.skipped[0]
        );
    }

    #[test]
    fn a_glass_with_the_wrong_coefficient_count_is_skipped_not_reinterpreted() {
        // OpticsLab degraded this to a constant index of nd.
        let catalogue = catalogue("NM X 2 0 1.5 60\nCD 1 0.01 0.2 0.02\n");
        assert!(catalogue.is_empty());
        assert!(
            catalogue.skipped[0].message.contains("takes 6 CD coefficients"),
            "{}",
            catalogue.skipped[0]
        );
    }

    #[test]
    fn the_td_line_gives_the_schott_thermal_model() {
        let catalogue = catalogue(N_BK7);
        let bk7 = glass(&catalogue, "N-BK7");
        let cold = Environment {
            temperature_c: 20.0,
            pressure_pa: 101_325.0,
        };
        let warm = Environment {
            temperature_c: 40.0,
            pressure_pa: 101_325.0,
        };
        assert_eq!(bk7.material.nk_env(587.6, &cold), bk7.material.nk(587.6));
        let shift = bk7.material.nk_env(587.6, &warm).re - bk7.material.n(587.6);
        // D₀ = 1.86 in 10⁻⁶ K⁻¹: about +4e-5 over 20 K at the d line.
        assert!(shift > 1e-5 && shift < 1e-4, "shift = {shift}");
    }

    #[test]
    fn the_ed_line_is_not_read_as_a_thermal_coefficient() {
        let catalogue = catalogue("NM S 1 0 1.5 60\nCD 2.3 0.01 0 0 0 0\nED 1 2 3 4 9 6\n");
        let material = &glass(&catalogue, "S").material;
        let hot = Environment {
            temperature_c: 60.0,
            pressure_pa: 101_325.0,
        };
        assert_eq!(material.nk_env(500.0, &hot), material.nk(500.0));
    }

    #[test]
    fn the_ld_line_sets_the_validity_range() {
        let catalogue = catalogue("NM S 1 0 1.5 60\nCD 2.3 0.01 0 0 0 0\nLD 0.3 2.5\n");
        let material = &glass(&catalogue, "S").material;
        let Some((lo, hi)) = material.validity_nm() else {
            panic!("LD must declare a range");
        };
        assert!((lo - 300.0).abs() < 1e-9 && (hi - 2500.0).abs() < 1e-9, "{lo} {hi}");
        assert!(material.nk_checked(587.6).is_ok());
        assert!(material.nk_checked(3000.0).is_err());
    }

    #[test]
    fn formula_one_is_the_schott_polynomial() {
        let catalogue = catalogue("NM S 1 0 1.5 60\nCD 2.3 0.01 0 0 0 0\n");
        let n = glass(&catalogue, "S").material.n(500.0);
        let expected = (2.3_f64 + 0.01 * 0.25).sqrt();
        assert!((n - expected).abs() < 1e-12, "n = {n}, expected {expected}");
    }

    #[test]
    fn every_formula_code_dispatches() {
        // A well-posed coefficient set for each code, in the units each
        // equation expects (µm).
        #[rustfmt::skip]
        let samples: [(u32, Vec<f64>); 12] = [
            (1, vec![2.3, 0.01, 0.01, 0.0, 0.0, 0.0]),
            (2, vec![1.039_612_12, 0.006_000_698_67, 0.231_792_344, 0.020_017_914_4, 1.010_469_45, 103.560_653]),
            (3, vec![1.5, -0.001, 0.000_01, 0.01, 0.000_1]),
            (4, vec![2.5, 0.1, 0.05, 0.01, 0.5]),
            (5, vec![1.5, 0.005, 0.000_2]),
            (6, vec![1.0, 0.01, 0.2, 0.02, 1.0, 100.0, 0.0, 1.0]),
            (7, vec![2.5, 0.01, 0.05, 0.001]),
            (8, vec![2.5, 0.01, 0.05, 0.001]),
            (9, vec![2.5, 0.1, 0.05, 0.01, 0.5]),
            (10, vec![5.0, -0.01, 0.02, 0.001, 0.0, 0.0, 0.0, 0.0]),
            (11, vec![1.0, 0.01, 0.2, 0.02, 1.0, 100.0, 0.0, 1.0, 0.0, 2.0]),
            (12, vec![5.0, -0.01, 0.02, 0.001, 0.0, 0.0, 0.0]),
        ];
        for (code, coefficients) in samples {
            let model = match dispersion(code, &coefficients) {
                Ok(model) => model,
                Err(message) => panic!("formula {code} must dispatch: {message}"),
            };
            let n = n_at(&model, 600.0);
            assert!(n.is_finite() && n > 1.0, "formula {code} gives n = {n}");
            assert!(FORMULA_CODES.contains(&code));
        }
    }

    #[test]
    fn codes_four_and_nine_are_the_same_equation() {
        let coefficients = [2.5, 0.1, 0.05, 0.01, 0.5];
        let four = dispersion(4, &coefficients);
        let nine = dispersion(9, &coefficients);
        match (four, nine) {
            (Ok(four), Ok(nine)) => {
                assert!((n_at(&four, 550.0) - n_at(&nine, 550.0)).abs() < 1e-15);
            }
            _ => panic!("both codes must dispatch"),
        }
    }

    #[test]
    fn a_second_catalog_shape_parses() {
        // OpticsLab's sample, with the temperature constants in AGF's units.
        let text = "\
# Sample AGF Catalog
NM TEST_CROWN 2 123456 1.5168 64.17 0.0 0.0
CD 1.03961212 0.00600069867 0.231792344 0.0200179144 1.01046945 103.560653
TD 1.86 1.31 -1.37 4.34 6.27 0.170
IT 0.400 0.992 10.0
IT 0.550 0.998 10.0

NM TEST_FLINT 1 654321 1.6200 36.37 0.0 0.0
CD 2.60 0.01 0.02 0.001 0.0 0.0
";
        let catalogue = catalogue(text);
        assert_eq!(catalogue.len(), 2);
        let crown = glass(&catalogue, "TEST_CROWN");
        assert_eq!(crown.nd, Some(1.5168));
        assert_eq!(crown.internal_transmittance.len(), 2);
        assert!((crown.material.n(587.56) - 1.5168).abs() < 1e-3);
        let flint = glass(&catalogue, "TEST_FLINT");
        assert_eq!(flint.formula, 1);
        assert!(flint.material.n(550.0) > 1.4);
    }

    #[test]
    fn a_glass_without_nd_and_vd_still_loads() {
        let catalogue = catalogue("NM PLAIN 2 0\nCD 1.0 0.01 0.2 0.02 1.0 100.0\n");
        let plain = glass(&catalogue, "PLAIN");
        assert_eq!(plain.nd, None);
        assert_eq!(plain.vd, None);
        assert!(plain.material.n(587.6) > 1.0);
    }

    #[test]
    fn library_names_are_case_insensitive() {
        let catalogue = catalogue(N_BK7);
        let library = catalogue.library();
        assert!(library.get("n-bk7").is_some());
        assert!(catalogue.library().get("N-BK7").is_some());
        assert_eq!(catalogue.skipped.len(), 0);
    }
}
