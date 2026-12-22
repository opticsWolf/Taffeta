//! Convert vendor glass catalogues into Taffeta's glass format, one JSON file
//! per glass in one folder per vendor.
//!
//! Inputs are Zemax AGF catalogues ([`agf`]) and the Excel overviews of Schott,
//! Ohara, HOYA, CDGM, NHG, Hikari and Sumita ([`sheets`]). Files of one vendor
//! are combined glass by glass ([`mod@merge`]): workbooks come first, then the
//! first AGF file. Further AGF files are older editions, which only add the
//! glasses that are missing by then. The output format is
//! [`taffeta_materials::glass_record`]; `docs/glass-format.md` describes it.
//!
//! No vendor data ships with Taffeta. The files are the vendors' and carry no
//! licence to redistribute them, so the converted files stay local too.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use serde::Serialize;
use taffeta_materials::GlassRecord;

pub mod agf;
pub mod merge;
pub mod sheets;
mod vendors;

/// How far the dispersion formula may be from a printed index before it is
/// reported, in units of the last printed digit: one, plus half for rounding.
const INDEX_TOLERANCE: f64 = 1.5;
/// Digits after which vendors' fits stop following the printed indices.
const INDEX_DECIMALS: i32 = 5;

/// A failed conversion.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// A file could not be read or written.
    #[error("{path}: {source}")]
    Io {
        /// The file.
        path: PathBuf,
        /// The operating-system error.
        source: std::io::Error,
    },
    /// A text file could not be decoded.
    #[error("{path}: {message}")]
    Decode {
        /// The file.
        path: PathBuf,
        /// What is wrong with it.
        message: String,
    },
    /// A workbook could not be read.
    #[error("{path}: {message}")]
    Workbook {
        /// The file.
        path: PathBuf,
        /// What is wrong with it.
        message: String,
    },
    /// The vendor of an AGF file is neither given nor in its name.
    #[error("{0}: cannot tell the vendor from the file name; write it as VENDOR=FILE")]
    UnknownVendor(PathBuf),
    /// A record could not be represented as JSON.
    #[error(transparent)]
    Json(#[from] serde_json::Error),
    /// Two glasses would be written to one file.
    #[error("{vendor}: `{first}` and `{second}` would both be written to {file}")]
    NameCollision {
        /// The vendor.
        vendor: String,
        /// The glass that has the file.
        first: String,
        /// The glass that wants it too.
        second: String,
        /// The file name.
        file: String,
    },
}

/// One input file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Input {
    /// The vendor, if not to be taken from the file.
    pub vendor: Option<String>,
    /// The file.
    pub path: PathBuf,
}

/// What a conversion produced.
#[derive(Debug, Default)]
pub struct Conversion {
    /// The glasses by vendor, in the order the inputs list them.
    pub vendors: BTreeMap<String, Vec<GlassRecord>>,
    /// Everything that was not read, or does not add up.
    pub findings: Vec<String>,
}

/// Read and combine the inputs.
///
/// # Errors
/// [`Error`] if an input cannot be read at all. A record that is only partly
/// readable is kept, with the problem in [`Conversion::findings`].
pub fn convert(inputs: &[Input]) -> Result<Conversion, Error> {
    let mut out = Conversion::default();
    let mut have_catalogue = BTreeSet::new();
    let (workbooks, catalogues): (Vec<_>, Vec<_>) = inputs.iter().partition(|input| {
        let extension = input.path.extension().map(|extension| extension.to_ascii_lowercase());
        extension.is_some_and(|extension| extension != "agf")
    });
    for input in workbooks.into_iter().chain(catalogues) {
        let file = input.path.file_name().unwrap_or_default().to_string_lossy();
        let is_agf = input
            .path
            .extension()
            .is_none_or(|extension| extension.eq_ignore_ascii_case("agf"));
        let (vendor, glasses, findings) = if is_agf {
            let vendor = input
                .vendor
                .clone()
                .or_else(|| vendor_of(&file))
                .ok_or_else(|| Error::UnknownVendor(input.path.clone()))?;
            let bytes = std::fs::read(&input.path).map_err(|source| Error::Io {
                path: input.path.clone(),
                source,
            })?;
            let text = taffeta_io::text::decode(&bytes).map_err(|error| Error::Decode {
                path: input.path.clone(),
                message: error.to_string(),
            })?;
            let read = agf::read_agf(&vendor, &file, &text);
            (vendor, read.glasses, read.findings)
        } else {
            let read = sheets::read_workbook(&input.path, &file)?;
            (read.vendor, read.glasses, read.findings)
        };
        out.findings.extend(findings);
        let how = match (is_agf, is_agf && !have_catalogue.insert(vendor.clone())) {
            (false, _) => Combine::Workbook,
            (true, false) => Combine::Catalogue,
            (true, true) => Combine::OlderCatalogue,
        };
        combine(out.vendors.entry(vendor).or_default(), glasses, how)?;
    }
    for glass in out.vendors.values().flatten() {
        out.findings.extend(check(glass));
    }
    Ok(out)
}

/// What a file adds to its vendor's glasses.
#[derive(Clone, Copy, PartialEq)]
enum Combine {
    /// Everything.
    Workbook,
    /// Everything, and the names: lens files use the spelling of the AGF.
    Catalogue,
    /// Only glasses that are not there yet. Vendors refit their glasses, so the
    /// values of an older edition would only contradict the newer ones.
    OlderCatalogue,
}

/// Merge the glasses of one file into the vendor's list.
///
/// Names match exactly, or else without regard to case and blanks: workbooks
/// print `D-LaF50` where the AGF has `D-LAF50`. A glass takes at most one record
/// from the file, so two glasses the file tells apart stay apart.
fn combine(list: &mut Vec<GlassRecord>, glasses: Vec<GlassRecord>, how: Combine) -> Result<(), Error> {
    let loose = |name: &str| name.replace(' ', "").to_uppercase();
    let known = list.len();
    let exact: BTreeMap<String, usize> = list.iter().enumerate().map(|(i, g)| (g.name.clone(), i)).collect();
    let folded: BTreeMap<String, usize> = list.iter().enumerate().map(|(i, g)| (loose(&g.name), i)).collect();
    let mut taken: BTreeSet<usize> = glasses
        .iter()
        .filter_map(|glass| exact.get(&glass.name).copied())
        .collect();
    let mut added: BTreeMap<String, usize> = BTreeMap::new();
    for mut glass in glasses {
        let at = exact.get(&glass.name).or_else(|| added.get(&glass.name)).copied();
        let at = at.or_else(|| {
            let at = *folded.get(&loose(&glass.name))?;
            taken.insert(at).then_some(at)
        });
        let Some(at) = at else {
            added.insert(glass.name.clone(), list.len());
            list.push(glass);
            continue;
        };
        if how == Combine::OlderCatalogue && at < known {
            continue;
        }
        let record = &mut list[at];
        if record.name != glass.name {
            if how == Combine::Catalogue {
                std::mem::swap(&mut record.name, &mut glass.name);
            }
            glass.aliases.push(glass.name.clone());
        }
        merge::merge(record, glass)?;
    }
    Ok(())
}

/// Compare the dispersion formula with the printed indices.
fn check(glass: &GlassRecord) -> Vec<String> {
    let label = format!("{} {}", glass.vendor, glass.name);
    let material = match glass.material() {
        Ok(material) => material,
        Err(error) => return vec![format!("{label}: no index model: {error}")],
    };
    let mut findings = Vec::new();
    let printed = glass.optical.indices.iter().map(|index| index.n);
    let decimals = printed.map(merge::decimals).max().unwrap_or(0).min(INDEX_DECIMALS);
    // One or two values may end in zeros that the number no longer shows.
    let few = glass.optical.indices.len() < 3;
    let decimals = if few { INDEX_DECIMALS } else { decimals };
    let tolerance = INDEX_TOLERANCE * 10f64.powi(-decimals);
    let printed_d = glass.optical.n_d.map(|n| ("d", 587.5618, n));
    let lines = glass
        .optical
        .indices
        .iter()
        .map(|index| (index.line.as_str(), index.wavelength_nm, index.n));
    for (line, wavelength_nm, printed) in printed_d.into_iter().chain(lines) {
        let n = material.n(wavelength_nm);
        let difference = (n - printed).abs();
        if difference.is_nan() || difference > tolerance {
            findings.push(format!("{label}: formula gives n_{line} = {n:.6}, printed {printed}"));
        }
    }
    findings
}

/// The vendor an AGF file name mentions.
fn vendor_of(file: &str) -> Option<String> {
    let file = file.to_uppercase();
    let vendors = ["SCHOTT", "OHARA", "HOYA", "CDGM", "NHG", "HIKARI", "SUMITA"];
    vendors
        .into_iter()
        .find(|vendor| file.contains(vendor))
        .map(str::to_owned)
}

/// The summary written beside the vendor folders.
#[derive(Serialize)]
struct Index<'a> {
    format: &'static str,
    version: u32,
    glasses: BTreeMap<&'a str, usize>,
    findings: &'a [String],
}

/// Write `<root>/<vendor>/<glass>.json` and `<root>/index.json`.
///
/// Existing files of the same name are replaced. Other files stay; the ones in
/// the vendors' folders that this conversion did not write are returned.
///
/// # Errors
/// [`Error::Io`] on a failed write, [`Error::NameCollision`] if two glasses
/// need the same file on a case-insensitive file system. Nothing is written
/// in the second case.
pub fn write(conversion: &Conversion, root: &Path) -> Result<Vec<PathBuf>, Error> {
    let io = |path: &Path| {
        let path = path.to_owned();
        move |source| Error::Io { path, source }
    };
    let mut planned = Vec::new();
    for (vendor, glasses) in &conversion.vendors {
        let mut files: BTreeMap<String, &GlassRecord> = BTreeMap::new();
        for glass in glasses {
            let file = file_name(&glass.name);
            if let Some(first) = files.insert(file.to_lowercase(), glass) {
                return Err(Error::NameCollision {
                    vendor: vendor.clone(),
                    first: first.name.clone(),
                    second: glass.name.clone(),
                    file,
                });
            }
        }
        planned.push((root.join(file_stem(&vendor.to_lowercase())), files));
    }
    let mut stale = Vec::new();
    for (directory, files) in planned {
        std::fs::create_dir_all(&directory).map_err(io(&directory))?;
        for glass in files.values() {
            let path = directory.join(file_name(&glass.name));
            std::fs::write(&path, to_json(glass)?).map_err(io(&path))?;
        }
        for entry in std::fs::read_dir(&directory).map_err(io(&directory))? {
            let path = entry.map_err(io(&directory))?.path();
            let name = path.file_name().unwrap_or_default().to_string_lossy().to_lowercase();
            if !files.contains_key(&name) {
                stale.push(path);
            }
        }
    }
    let index = Index {
        format: "taffeta-glass-index",
        version: 1,
        glasses: conversion
            .vendors
            .iter()
            .map(|(vendor, glasses)| (vendor.as_str(), glasses.len()))
            .collect(),
        findings: &conversion.findings,
    };
    let path = root.join("index.json");
    std::fs::write(&path, to_json(&index)?).map_err(io(&path))?;
    stale.sort();
    Ok(stale)
}

fn file_name(glass: &str) -> String {
    format!("{}.json", file_stem(glass))
}

/// A name valid on every file system: anything but ASCII letters, digits and
/// `-+.()_` becomes `_`. The record inside keeps the real name.
fn file_stem(name: &str) -> String {
    name.trim()
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || "-+.()_".contains(c) {
                c
            } else {
                '_'
            }
        })
        .collect()
}

/// Indented JSON with short innermost arrays and objects on one line.
///
/// # Errors
/// A serialization error.
pub fn to_json(value: &impl Serialize) -> Result<String, serde_json::Error> {
    const WIDTH: usize = 110;
    let pretty = serde_json::to_string_pretty(value)?;
    let mut out = String::with_capacity(pretty.len());
    let mut rest = pretty.as_str();
    while let Some(open) = rest.find(['[', '{', '"']) {
        let (before, tail) = rest.split_at(open);
        out.push_str(before);
        let taken = if tail.starts_with('"') {
            let end = string_end(tail);
            out.push_str(&tail[..end]);
            end
        } else if let Some((line, end)) = innermost(tail).filter(|(line, _)| line.chars().count() <= WIDTH) {
            out.push_str(&line);
            end
        } else {
            out.push_str(&tail[..1]);
            1
        };
        rest = &tail[taken..];
    }
    out.push_str(rest);
    out.push('\n');
    Ok(out)
}

/// The length of the JSON string `text` starts with, quotes included.
fn string_end(text: &str) -> usize {
    let mut escaped = false;
    for (at, c) in text.char_indices().skip(1) {
        match c {
            _ if escaped => escaped = false,
            '\\' => escaped = true,
            '"' => return at + 1,
            _ => {}
        }
    }
    text.len()
}

/// If `text` starts with a bracket pair that contains no other, that pair on
/// one line and its length in `text`.
fn innermost(text: &str) -> Option<(String, usize)> {
    let mut line = String::from(&text[..1]);
    let mut at = 1;
    while at < text.len() {
        let c = text[at..].chars().next()?;
        match c {
            '[' | '{' => return None,
            ']' | '}' => {
                line.push(c);
                return Some((line, at + 1));
            }
            '"' => {
                let end = at + string_end(&text[at..]);
                line.push_str(&text[at..end]);
                at = end;
                continue;
            }
            '\n' => {
                // The indentation goes; a break after a comma becomes a blank.
                if line.ends_with(',') {
                    line.push(' ');
                }
                at += text[at..].len() - text[at..].trim_start().len();
                continue;
            }
            _ => line.push(c),
        }
        at += c.len_utf8();
    }
    None
}

/// Round to 12 significant digits: removes the noise of a unit conversion,
/// `0.1 · 133 = 13.3`, without touching published digits.
pub(crate) fn round_sig(value: f64) -> f64 {
    format!("{value:.11e}").parse().unwrap_or(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    const AGF: &str = "\
NM H-K9L* 2 517642 1.516797 64.212351 0 1 1
CD 1.03961212E+00 6.00069867E-03 2.31792344E-01 2.00179144E-02 1.01046945E+00 1.03560653E+02 0 0
LD 0.31 2.5
IT 0.4 0.99 10
";

    fn conversion(text: &str) -> Conversion {
        let mut out = Conversion::default();
        let read = agf::read_agf("CDGM", "cdgm.agf", text);
        combine(
            out.vendors.entry("CDGM".to_owned()).or_default(),
            read.glasses,
            Combine::Catalogue,
        )
        .unwrap_or_else(|e| panic!("{e}"));
        out
    }

    #[test]
    fn names_match_without_case_and_the_catalogue_spelling_wins() {
        let glass = |name: &str| GlassRecord::new("CDGM", name);
        let run = |list: &mut Vec<GlassRecord>, names: &[&str], how| {
            let glasses = names.iter().map(|name| glass(name)).collect();
            combine(list, glasses, how).unwrap_or_else(|error| panic!("{error}"));
        };
        let names = |list: &[GlassRecord]| list.iter().map(|glass| glass.name.clone()).collect::<Vec<_>>();
        let mut list = Vec::new();
        run(&mut list, &["D-LaF50", "H-K9L", "H-K9L*"], Combine::Workbook);
        run(&mut list, &["D-LAF50", "H-K9L", "H-K9L*"], Combine::Catalogue);
        assert_eq!(names(&list), ["D-LAF50", "H-K9L", "H-K9L*"]);
        assert_eq!(list[0].aliases, ["D-LaF50"]);
        // The file tells these apart, so only one is the glass already listed.
        run(&mut list, &["d-laf50", "D-LAF50"], Combine::Workbook);
        assert_eq!(names(&list), ["D-LAF50", "H-K9L", "H-K9L*", "d-laf50"]);
    }

    #[test]
    fn an_older_catalogue_only_adds_glasses() {
        let mut out = conversion(AGF);
        let old = AGF.replace("1.516797", "1.5") + "NM OLD 2 1 1.6 40\n";
        let read = agf::read_agf("CDGM", "old.agf", &old);
        let list = out.vendors.entry("CDGM".to_owned()).or_default();
        combine(list, read.glasses, Combine::OlderCatalogue).unwrap_or_else(|error| panic!("{error}"));
        assert_eq!(list.len(), 2);
        assert_eq!((list[0].optical.n_d, list[0].sources.len()), (Some(1.516797), 1));
    }

    fn scratch(name: &str) -> PathBuf {
        let root = std::env::temp_dir().join(format!("taffeta-glasscat-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        root
    }

    #[test]
    fn written_files_load_as_materials_under_the_vendor() {
        let root = scratch("roundtrip");
        let stale = write(&conversion(AGF), &root).unwrap_or_else(|error| panic!("{error}"));
        assert!(stale.is_empty());
        assert!(root.join("cdgm").join("H-K9L_.json").is_file());
        let loaded = taffeta_materials::load_glass_dir(&root).unwrap_or_else(|error| panic!("{error}"));
        assert!(loaded.skipped.is_empty(), "{:?}", loaded.skipped);
        assert_eq!(loaded.records, conversion(AGF).vendors["CDGM"]);
        let found = loaded.library.resolve("H-K9L*", &["CDGM"]);
        let found = found.unwrap_or_else(|| panic!("the glass keeps its real name"));
        assert_eq!(found.winner.catalogue, "CDGM");
        // A file from an earlier run is pointed out, not deleted.
        std::fs::write(root.join("cdgm/OLD.json"), "{}").unwrap_or_else(|error| panic!("{error}"));
        let stale = write(&conversion(AGF), &root).unwrap_or_else(|error| panic!("{error}"));
        assert_eq!(stale, [root.join("cdgm").join("OLD.json")]);
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn colliding_file_names_are_an_error() {
        let text = format!("{AGF}{}", AGF.replace("H-K9L*", "h-k9l_"));
        let root = scratch("collision");
        assert!(matches!(
            write(&conversion(&text), &root),
            Err(Error::NameCollision { .. })
        ));
        assert!(!root.exists());
    }

    #[test]
    fn a_formula_that_misses_the_printed_index_is_reported() {
        let glass = |text: &str| conversion(text).vendors["CDGM"][0].clone();
        assert!(check(&glass(AGF)).is_empty(), "{:?}", check(&glass(AGF)));
        let findings = check(&glass(&AGF.replace("1.516797", "1.5169")));
        assert_eq!(findings.len(), 1);
        assert!(findings[0].contains("printed 1.5169"), "{}", findings[0]);
        assert_eq!(check(&glass("NM X 2 1 1.5 60\n")).len(), 1);
    }

    #[test]
    fn compact_json_is_the_same_document() {
        let value = serde_json::json!({
            "text": "a [b] {c}, \"d\"\\",
            "rows": [[1.0, 2.0], [3.0, 4.0]],
            "long": (0..80).collect::<Vec<_>>(),
            "empty": [],
            "object": {"α": "x, y", "z": null},
        });
        let text = to_json(&value).unwrap_or_else(|error| panic!("{error}"));
        assert!(
            text.contains("[1.0, 2.0]") && text.contains("{\"z\": null, \"α\": \"x, y\"}"),
            "{text}"
        );
        assert_eq!(serde_json::from_str::<serde_json::Value>(&text).ok(), Some(value));
    }

    #[test]
    fn vendors_come_from_file_names() {
        assert_eq!(vendor_of("NIKON_HIKARI_Opt.agf").as_deref(), Some("HIKARI"));
        assert_eq!(vendor_of("Schott_Opt.AGF").as_deref(), Some("SCHOTT"));
        assert_eq!(vendor_of("misc.agf"), None);
    }
}
