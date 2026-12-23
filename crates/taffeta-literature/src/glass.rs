//! Loading the glass catalogues the source repositories carry.
//!
//! The base is Taffeta's own presets, extended by the AGF catalogs in
//! `ZemaxSims/_Presets/AGF`. The `.abbe` material maps in `OpticsDatabase` come next and fill
//! names the AGF files do not define, then the source's `.mtrl` material files
//! (`Materials/**/*.mtrl`) supply the materials the `.optc` files name, and the small `CATALOG`
//! table in `lensed/core/glass.js` fills any remaining names. Last come Taffeta's own older glasses
//! (LZOS, Corning, IRphotonics and discontinued CDGM) and its plastics, crystals, fused silicas, adhesives and liquids, again only for
//! names that nothing before them defines. Each catalog keeps its own scope
//! in the [`MaterialLibrary`], so a glass token is still recorded with its source catalogue.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use taffeta_core::fresnel::Index;
use taffeta_core::material::{Material, MaterialLibrary};
use taffeta_io::text::decode;
use taffeta_materials::dispersion::SellmeierN;
use taffeta_materials::{ModelGlass, NavetteMaterial, load_glass, optical_materials, parse_refindex};

use crate::error::{Error, Result};

/// Legacy `.mtrl` spellings used by `.optc` files and the source material file
/// they name. `Capsule.optc` uses `Materials/water`; the only water material in
/// `OpticsDatabase/Materials` is `Common/Water.mtrl` (Daimon & Masumura 2007).
const MTRL_SOURCE_ALIASES: &[(&str, &str)] = &[("Materials/water", "Common/Water")];

/// Folders of `taffeta-materials/data/glass` with glasses that no source catalogue has.
const TAFFETA_GLASS_FOLDERS: &[&str] = &["lzos", "cdgm-old", "corning", "irphotonics"];

/// What the catalog loader read.
#[derive(Debug, Clone)]
pub struct CatalogueLoad {
    /// The combined catalog.
    pub library: MaterialLibrary,
    /// Number of AGF files parsed.
    pub agf_files: usize,
    /// Number of glasses loaded from AGF files.
    pub agf_glasses: usize,
    /// Number of AGF records skipped by the parser.
    pub agf_skipped: usize,
    /// AGF files that failed to parse, with the reason.
    pub agf_errors: Vec<String>,
    /// Entries read from `.abbe` material maps.
    pub abbe_glasses: usize,
    /// `.mtrl` material source files found under `OpticsDatabase/Materials`.
    pub mtrl_files: usize,
    /// Materials loaded from `.mtrl` files (including the documented `.optc` alias).
    pub mtrl_materials: usize,
    /// `.mtrl` files whose schema was not readable; the conversion continues.
    pub mtrl_skipped: usize,
    /// Alias entries added on top of the `.mtrl` files.
    pub mtrl_aliases: usize,
    /// Reasons for skipped `.mtrl` files.
    pub mtrl_errors: Vec<String>,
    /// Entries read from `lensed/core/glass.js`.
    pub lensed_glasses: usize,
    /// Names filled from Taffeta's own glasses and optical materials.
    pub taffeta_materials: usize,
}

/// Load the combined glass catalog for a literature data root (the directory holding `sources/`).
///
/// # Errors
/// Returns an error only when the data root has no `sources` directory at all or a catalog
/// path cannot be listed. Malformed individual AGF files are reported in
/// [`CatalogueLoad::agf_errors`] rather than aborting the whole conversion.
pub fn load_catalogue(data_root: &Path) -> Result<CatalogueLoad> {
    let sources = data_root.join("sources");
    if !sources.is_dir() {
        return Err(Error::io(&sources, "the literature data root has no sources directory"));
    }
    let mut library = taffeta_materials::presets();
    let mut load = CatalogueLoad {
        library: MaterialLibrary::new(),
        agf_files: 0,
        agf_glasses: 0,
        agf_skipped: 0,
        agf_errors: Vec::new(),
        abbe_glasses: 0,
        mtrl_files: 0,
        mtrl_materials: 0,
        mtrl_skipped: 0,
        mtrl_aliases: 0,
        mtrl_errors: Vec::new(),
        lensed_glasses: 0,
        taffeta_materials: 0,
    };

    let agf_dir = sources.join("ZemaxSims/_Presets/AGF");
    if agf_dir.is_dir() {
        let mut files = std::fs::read_dir(&agf_dir)
            .map_err(|error| Error::io(&agf_dir, error))?
            .filter_map(|entry| entry.ok())
            .map(|entry| entry.path())
            .filter(|path| {
                path.extension()
                    .and_then(|ext| ext.to_str())
                    .is_some_and(|ext| ext.eq_ignore_ascii_case("agf"))
            })
            .collect::<Vec<_>>();
        files.sort();
        for path in files {
            load.agf_files += 1;
            let bytes = std::fs::read(&path).map_err(|error| Error::io(&path, error))?;
            match decode(&bytes) {
                Ok(text) => {
                    let stem = path.file_stem().and_then(|stem| stem.to_str()).unwrap_or("agf");
                    let (glasses, skipped) = parse_agf_catalog(&text);
                    load.agf_glasses += glasses.len();
                    load.agf_skipped += skipped;
                    for glass in glasses {
                        let name = glass.name.clone();
                        library.insert_as_in(stem, &name, Arc::new(glass));
                    }
                }
                Err(error) => load.agf_errors.push(format!("{}: {error}", path.display())),
            }
        }
    }

    let abbe_dir = sources.join("OpticsDatabase/Material Maps");
    if abbe_dir.is_dir() {
        let mut files = std::fs::read_dir(&abbe_dir)
            .map_err(|error| Error::io(&abbe_dir, error))?
            .filter_map(|entry| entry.ok())
            .map(|entry| entry.path())
            .filter(|path| {
                path.extension()
                    .and_then(|ext| ext.to_str())
                    .is_some_and(|ext| ext.eq_ignore_ascii_case("abbe"))
            })
            .collect::<Vec<_>>();
        files.sort();
        for path in files {
            let bytes = std::fs::read(&path).map_err(|error| Error::io(&path, error))?;
            let text = decode(&bytes).map_err(|error| Error::io(&path, error))?;
            let catalogue = path
                .file_stem()
                .and_then(|stem| stem.to_str())
                .unwrap_or("OpticsDatabase");
            for (name, nd, vd) in parse_abbe_map(&text) {
                if library.get(&name).is_some() {
                    continue;
                }
                if let Ok(model) = ModelGlass::new(nd, vd) {
                    let material: Arc<dyn Material> =
                        Arc::new(NavetteMaterial::new(name.clone(), model).with_validity(400.0, 700.0));
                    library.insert_as_in(catalogue, &name, material);
                    load.abbe_glasses += 1;
                }
            }
        }
    }

    let mtrl_root = sources.join("OpticsDatabase/Materials");
    if mtrl_root.is_dir() {
        let mut files = Vec::new();
        collect_mtrl_files(&mtrl_root, &mut files)?;
        files.sort();
        let mut paths_by_name: std::collections::BTreeMap<String, PathBuf> = std::collections::BTreeMap::new();
        for path in files {
            load.mtrl_files += 1;
            let name = mtrl_name(&mtrl_root, &path);
            let text = match std::fs::read(&path)
                .map_err(|error| Error::io(&path, error))
                .and_then(|bytes| decode(&bytes).map_err(|error| Error::io(&path, error)))
            {
                Ok(text) => text,
                Err(error) => {
                    load.mtrl_skipped += 1;
                    load.mtrl_errors.push(format!("{}: {error}", path.display()));
                    continue;
                }
            };
            match parse_refindex(&name, &text) {
                Ok(source) => {
                    paths_by_name.insert(name.clone(), path);
                    library.insert_as_in("OpticsDatabase", &name, source.material);
                    load.mtrl_materials += 1;
                }
                Err(error) => {
                    load.mtrl_skipped += 1;
                    load.mtrl_errors.push(format!("{}: {error}", path.display()));
                }
            }
        }
        for (alias, target) in MTRL_SOURCE_ALIASES {
            let Some(path) = paths_by_name.get(*target) else {
                continue;
            };
            let bytes = std::fs::read(path).map_err(|error| Error::io(path, error))?;
            let text = decode(&bytes).map_err(|error| Error::io(path, error))?;
            match parse_refindex(alias, &text) {
                Ok(source) => {
                    library.insert_as_in("OpticsDatabase", alias, source.material);
                    load.mtrl_aliases += 1;
                    load.mtrl_materials += 1;
                }
                Err(error) => {
                    load.mtrl_skipped += 1;
                    load.mtrl_errors.push(format!("{} ({alias}): {error}", path.display()));
                }
            }
        }
    }

    let glass_js = sources.join("lensed/core/glass.js");
    if glass_js.is_file() {
        let bytes = std::fs::read(&glass_js).map_err(|error| Error::io(&glass_js, error))?;
        let text = decode(&bytes).map_err(|error| Error::io(&glass_js, error))?;
        for (name, sellmeier) in parse_lensed_glass_js(&text) {
            if library.get(&name).is_some() {
                continue;
            }
            let model = SellmeierN::from_interleaved(&sellmeier);
            let material: Arc<dyn Material> =
                Arc::new(NavetteMaterial::new(name.clone(), model).with_validity(300.0, 2500.0));
            library.insert_as_in("lensed", &name, material);
            load.lensed_glasses += 1;
        }
    }

    load.taffeta_materials = fill_from_taffeta(&mut library)?;

    load.library = library;
    Ok(load)
}

/// Adds Taffeta's own glasses and optical materials under names `library` does
/// not have yet, and returns how many names were added.
fn fill_from_taffeta(library: &mut MaterialLibrary) -> Result<usize> {
    let mut added = 0;
    let mut fill = |catalogue: &str, names: &mut dyn Iterator<Item = &String>, material: &Arc<dyn Material>| {
        for name in names {
            if library.get(name).is_none() {
                library.insert_as_in(catalogue, name, Arc::clone(material));
                added += 1;
            }
        }
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../taffeta-materials/data/glass");
    for folder in TAFFETA_GLASS_FOLDERS {
        let directory = root.join(folder);
        let mut files = std::fs::read_dir(&directory)
            .and_then(|entries| {
                entries
                    .map(|entry| entry.map(|entry| entry.path()))
                    .collect::<std::io::Result<Vec<_>>>()
            })
            .map_err(|error| Error::io(&directory, error))?;
        files.sort();
        for path in files {
            let read = |error: taffeta_materials::Error| Error::Invalid(format!("{}: {error}", path.display()));
            let record = load_glass(&path).map_err(read)?;
            let material = record.material().map_err(read)?;
            let mut names = std::iter::once(&record.name).chain(&record.aliases);
            fill(&record.vendor, &mut names, &material);
        }
    }
    for record in optical_materials().iter().filter(|record| record.dispersion.is_some()) {
        let material = record
            .material()
            .map_err(|error| Error::Invalid(format!("{}: {error}", record.name)))?;
        let mut names = std::iter::once(&record.name).chain(&record.aliases);
        fill(record.class.catalogue(), &mut names, &material);
    }
    Ok(added)
}

fn collect_mtrl_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    let entries = std::fs::read_dir(dir).map_err(|error| Error::io(dir, error))?;
    for entry in entries {
        let entry = entry.map_err(|error| Error::io(dir, error))?;
        let path = entry.path();
        if path.is_dir() {
            collect_mtrl_files(&path, out)?;
        } else if path
            .extension()
            .and_then(|extension| extension.to_str())
            .is_some_and(|extension| extension.eq_ignore_ascii_case("mtrl"))
        {
            out.push(path);
        }
    }
    Ok(())
}

fn mtrl_name(root: &Path, path: &Path) -> String {
    let relative = path.strip_prefix(root).unwrap_or(path);
    relative.with_extension("").to_string_lossy().replace('\\', "/")
}

/// A glass read from an AGF catalogue, with its catalog-formula index.
///
/// The catalogue's `CD` lines are always ten space-separated slots, padded with zeros past the
/// formula's arity, and a few manufacturers write the formula number as a decimal (`2.00000E+00`).
/// This reader keeps the first coefficients each formula uses and evaluates the equations the
/// Zemax manual publishes, including Extended 2 (formula 12) and Extended 3 (formula 13), which
/// the smaller `taffeta-materials` AGF subset does not cover.
#[derive(Debug)]
struct AgfMaterial {
    name: String,
    formula: u8,
    coefficients: Vec<f64>,
    validity_nm: Option<(f64, f64)>,
}

impl Material for AgfMaterial {
    fn nk(&self, wavelength_nm: f64) -> Index {
        let um = wavelength_nm * 1e-3;
        if !(um.is_finite() && um > 0.0) {
            return Index::new(f64::NAN, 0.0);
        }
        let l2 = um * um;
        let c = &self.coefficients;
        let value = match self.formula {
            // Schott: n² = a0 + a1λ² + a2λ⁻² + a3λ⁻⁴ + a4λ⁻⁶ + a5λ⁻⁸.
            1 => {
                let inv = 1.0 / l2;
                (c[0] + c[1] * l2 + c[2] * inv + c[3] * inv.powi(2) + c[4] * inv.powi(3) + c[5] * inv.powi(4)).sqrt()
            }
            // Sellmeier 1 and Sellmeier 3, three or four terms.
            2 | 6 => {
                let terms = if self.formula == 2 { 3 } else { 4 };
                let mut n2 = 1.0;
                for i in 0..terms {
                    n2 += c[2 * i] * l2 / (l2 - c[2 * i + 1]);
                }
                n2.sqrt()
            }
            // Herzberger: n = a0 + a1/(λ²-0.028) + a2/(λ²-0.028)² + a3λ² + a4λ⁴ + a5λ⁶.
            3 => {
                let l = 1.0 / (l2 - 0.028);
                c[0] + c[1] * l + c[2] * l * l + c[3] * l2 + c[4] * l2 * l2 + c[5] * l2 * l2 * l2
            }
            // Sellmeier 2: n² = 1 + a0 + a1λ²/(λ²-a2²) + a3/(λ²-a4²).
            4 => (1.0 + c[0] + c[1] * l2 / (l2 - c[2] * c[2]) + c[3] / (l2 - c[4] * c[4])).sqrt(),
            // Conrady: n = a0 + a1/λ + a2/λ³·⁵.
            5 => c[0] + c[1] / um + c[2] / um.powf(3.5),
            // Handbook of Optics 1 and 2.
            7 => (c[0] + c[1] / (l2 - c[2]) - c[3] * l2).sqrt(),
            8 => (c[0] + c[1] * l2 / (l2 - c[2]) - c[3] * l2).sqrt(),
            // Sellmeier 4: n² = a0 + a1λ²/(λ²-a2) + a3λ²/(λ²-a4).
            9 => (c[0] + c[1] * l2 / (l2 - c[2]) + c[3] * l2 / (l2 - c[4])).sqrt(),
            // Extended: n² = a0 + a1λ² + a2λ⁻² + a3λ⁻⁴ + a4λ⁻⁶ + a5λ⁻⁸ + a6λ⁻¹⁰ + a7λ⁻¹².
            10 => {
                let inv = 1.0 / l2;
                let n2 = c[0]
                    + c[1] * l2
                    + c[2] * inv
                    + c[3] * inv.powi(2)
                    + c[4] * inv.powi(3)
                    + c[5] * inv.powi(4)
                    + c[6] * inv.powi(5)
                    + c[7] * inv.powi(6);
                n2.sqrt()
            }
            // Sellmeier 5: five terms.
            11 => {
                let mut n2 = 1.0;
                for i in 0..5 {
                    n2 += c[2 * i] * l2 / (l2 - c[2 * i + 1]);
                }
                n2.sqrt()
            }
            // Extended 2: a0 + a1λ² + a2λ⁻² + a3λ⁻⁴ + a4λ⁻⁶ + a5λ⁻⁸ + a6λ⁴ + a7λ⁶.
            12 => {
                let inv = 1.0 / l2;
                let n2 = c[0]
                    + c[1] * l2
                    + c[2] * inv
                    + c[3] * inv.powi(2)
                    + c[4] * inv.powi(3)
                    + c[5] * inv.powi(4)
                    + c[6] * l2 * l2
                    + c[7] * l2 * l2 * l2;
                n2.sqrt()
            }
            // Extended 3: a0 + a1λ² + a2λ⁴ + a3λ⁻² + a4λ⁻⁴ + a5λ⁻⁶ + a6λ⁻⁸ + a7λ⁻¹⁰ + a8λ⁻¹².
            13 => {
                let inv = 1.0 / l2;
                let n2 = c[0]
                    + c[1] * l2
                    + c[2] * l2 * l2
                    + c[3] * inv
                    + c[4] * inv.powi(2)
                    + c[5] * inv.powi(3)
                    + c[6] * inv.powi(4)
                    + c[7] * inv.powi(5)
                    + c[8] * inv.powi(6);
                n2.sqrt()
            }
            _ => f64::NAN,
        };
        if value.is_finite() {
            Index::new(value, 0.0)
        } else {
            Index::new(f64::NAN, 0.0)
        }
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        self.validity_nm
    }
}

/// The number of `CD` slots each Zemax AGF dispersion formula reads.
fn agf_coefficient_count(formula: u8) -> Option<usize> {
    match formula {
        1 => Some(6),
        2 => Some(6),
        3 => Some(6),
        4 => Some(5),
        5 => Some(3),
        6 => Some(8),
        7 => Some(4),
        8 => Some(4),
        9 => Some(5),
        10 => Some(8),
        11 => Some(10),
        12 => Some(8),
        13 => Some(9),
        _ => None,
    }
}

/// Parse an AGF file into usable glasses, returning also the number of records skipped.
///
/// Padding zeros on `CD` lines are ignored beyond the formula's arity. A malformed coefficient
/// token (such as the leading `_` on one Schott record) drops only that record; it does not abort
/// the catalogue.
fn parse_agf_catalog(text: &str) -> (Vec<AgfMaterial>, usize) {
    struct Pending {
        name: String,
        formula: Option<u8>,
        coefficients: Vec<f64>,
        validity_nm: Option<(f64, f64)>,
        bad: bool,
    }

    fn finish(pending: Pending, out: &mut Vec<AgfMaterial>, skipped: &mut usize) {
        let Some(formula) = pending.formula else {
            *skipped += 1;
            return;
        };
        let Some(required) = agf_coefficient_count(formula) else {
            *skipped += 1;
            return;
        };
        if pending.bad
            || pending.name.is_empty()
            || pending.coefficients.len() < required
            || pending.coefficients[..required].iter().all(|value| *value == 0.0)
        {
            *skipped += 1;
            return;
        }
        out.push(AgfMaterial {
            name: pending.name,
            formula,
            coefficients: pending.coefficients[..required].to_vec(),
            validity_nm: pending.validity_nm,
        });
    }

    let text = text.trim_start_matches('\u{feff}');
    let mut glasses = Vec::new();
    let mut skipped = 0usize;
    let mut pending: Option<Pending> = None;

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('!') || line.starts_with('#') {
            continue;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();
        let key = tokens.first().copied().unwrap_or_default().to_ascii_uppercase();
        match key.as_str() {
            "NM" => {
                if let Some(previous) = pending.take() {
                    finish(previous, &mut glasses, &mut skipped);
                }
                let name = tokens.get(1).copied().unwrap_or_default().to_string();
                let formula = tokens.get(2).and_then(|token| {
                    token
                        .parse::<u32>()
                        .ok()
                        .or_else(|| {
                            token
                                .parse::<f64>()
                                .ok()
                                .filter(|value| value.is_finite() && *value >= 0.0 && value.fract() == 0.0)
                                .map(|value| value as u32)
                        })
                        .and_then(|value| u8::try_from(value).ok())
                });
                pending = Some(Pending {
                    name,
                    formula,
                    coefficients: Vec::new(),
                    validity_nm: None,
                    bad: false,
                });
            }
            "CD" => {
                let Some(record) = pending.as_mut() else {
                    continue;
                };
                for token in tokens.iter().skip(1) {
                    match token.parse::<f64>().ok().filter(|value| value.is_finite()) {
                        Some(value) => record.coefficients.push(value),
                        None => {
                            record.bad = true;
                            break;
                        }
                    }
                }
            }
            "LD" => {
                if let Some(record) = pending.as_mut()
                    && let (Some(lo), Some(hi)) = (
                        tokens.get(1).and_then(|token| token.parse::<f64>().ok()),
                        tokens.get(2).and_then(|token| token.parse::<f64>().ok()),
                    )
                    && lo.is_finite()
                    && hi.is_finite()
                    && hi > lo
                {
                    record.validity_nm = Some((lo * 1e3, hi * 1e3));
                }
            }
            _ => {}
        }
    }
    if let Some(previous) = pending.take() {
        finish(previous, &mut glasses, &mut skipped);
    }
    (glasses, skipped)
}

/// Parse the small YAML-like `.abbe` material maps: `- name: X`, `n: ...`, `v: ...`.
fn parse_abbe_map(text: &str) -> Vec<(String, f64, f64)> {
    let mut out = Vec::new();
    let mut current: Option<(String, Option<f64>, Option<f64>)> = None;
    let flush = |out: &mut Vec<(String, f64, f64)>, current: &mut Option<(String, Option<f64>, Option<f64>)>| {
        if let Some((name, Some(nd), Some(vd))) = current.take() {
            out.push((name, nd, vd));
        }
    };
    for raw in text.lines() {
        let line = raw.trim();
        if let Some(rest) = line.strip_prefix("- name:") {
            flush(&mut out, &mut current);
            let name = rest.trim().to_string();
            if !name.is_empty() {
                current = Some((name, None, None));
            }
        } else if let Some(rest) = line.strip_prefix("n:")
            && let Some((_, nd, _)) = current.as_mut()
        {
            *nd = rest.trim().parse().ok();
        } else if let Some(rest) = line.strip_prefix("v:")
            && let Some((_, _, vd)) = current.as_mut()
        {
            *vd = rest.trim().parse().ok();
        }
    }
    flush(&mut out, &mut current);
    out
}

/// Parse the Sellmeier entries from `lensed/core/glass.js`.
///
/// The JS table stores `sellmeier: [B1, B2, B3, C1, C2, C3]`; the returned list is six
/// numbers in that order so [`SellmeierN::from_interleaved`] can consume it after interleaving.
fn parse_lensed_glass_js(text: &str) -> Vec<(String, [f64; 6])> {
    let mut out = Vec::new();
    for raw in text.lines() {
        let line = raw.trim();
        let Some(rest) = line.strip_prefix('\'') else {
            continue;
        };
        let Some(end) = rest.find('\'') else {
            continue;
        };
        let name = rest[..end].trim();
        let tail = &rest[end + 1..];
        let Some(index) = tail.find("sellmeier:") else {
            continue;
        };
        let after = &tail[index + "sellmeier:".len()..];
        let Some(open) = after.find('[') else {
            continue;
        };
        let Some(close) = after[open + 1..].find(']') else {
            continue;
        };
        let values: Vec<f64> = after[open + 1..open + 1 + close]
            .split(',')
            .filter_map(|token| token.trim().parse::<f64>().ok())
            .collect();
        if values.len() != 6 {
            continue;
        }
        // The JS array is [B1, B2, B3, C1, C2, C3]; interleave to [B1, C1, B2, C2, B3, C3].
        let interleaved = [values[0], values[3], values[1], values[4], values[2], values[5]];
        out.push((name.to_string(), interleaved));
    }
    out
}
