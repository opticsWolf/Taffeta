//! Walk `overview.json`, convert every readable prescription and write the generated index.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use serde::Serialize;
use serde_json::{Map, Value, json};

use crate::error::{Error, Result};
use crate::generator;
use crate::glass;
use crate::mapping::{RESTORED, UNRESOLVED};
use crate::source::{self, Prescription};

/// Where the conversion reads and writes.
#[derive(Debug, Clone)]
pub struct ConvertOptions {
    /// The literature data root (the directory holding `overview.json` and `sources/`).
    pub data_root: PathBuf,
    /// Where Format 1 documents and `index.json` are written.
    pub out_root: PathBuf,
}

impl ConvertOptions {
    /// Options with the default generated-output directory `data_root/format1`.
    #[must_use]
    pub fn new(data_root: impl Into<PathBuf>) -> Self {
        let data_root = data_root.into();
        let out_root = data_root.join("format1");
        Self { data_root, out_root }
    }
}

/// Counts from one conversion pass.
#[derive(Debug, Clone, Serialize, Default)]
pub struct IndexCounts {
    /// Number of overview design entries examined.
    pub total_designs: usize,
    /// Entries with at least one written Format 1 document set.
    pub converted: usize,
    /// Entries with a prescription file but no successful output.
    pub failed: usize,
    /// Entries with no machine-readable prescription.
    pub skipped: usize,
    /// Number of written Format 1 document sets (one per converted variant).
    pub outputs: usize,
    /// Count of each generator used across outputs.
    pub generator_counts: BTreeMap<String, usize>,
}

/// Per-source counts.
#[derive(Debug, Clone, Serialize, Default)]
pub struct SourceCounts {
    /// Design entries from the source.
    pub total: usize,
    /// Converted design entries.
    pub converted: usize,
    /// Failed design entries.
    pub failed: usize,
    /// Skipped design entries.
    pub skipped: usize,
    /// Outputs written.
    pub outputs: usize,
}

/// The result of a conversion pass.
#[derive(Debug, Clone)]
pub struct IndexSummary {
    /// Counts for the whole pass.
    pub counts: IndexCounts,
    /// Counts per source.
    pub sources: BTreeMap<String, SourceCounts>,
    /// Where `index.json` was written.
    pub index_path: PathBuf,
}

#[derive(Debug, Serialize)]
struct IndexDocument {
    schema: &'static str,
    data_root: String,
    summary: IndexCounts,
    sources: BTreeMap<String, SourceCounts>,
    catalog: CatalogReport,
    designs: Vec<DesignRecord>,
}

#[derive(Debug, Serialize)]
struct CatalogReport {
    agf_files: usize,
    agf_glasses: usize,
    agf_skipped: usize,
    agf_errors: Vec<String>,
    abbe_glasses: usize,
    mtrl_files: usize,
    mtrl_materials: usize,
    mtrl_skipped: usize,
    mtrl_aliases: usize,
    mtrl_errors: Vec<String>,
    lensed_glasses: usize,
    taffeta_materials: usize,
}

#[derive(Debug, Serialize)]
struct DesignRecord {
    id: String,
    source: String,
    format: Option<String>,
    name: String,
    /// The source's name, if the converter corrected it.
    #[serde(skip_serializing_if = "Option::is_none")]
    source_name: Option<String>,
    status: String,
    reason: Option<String>,
    directory: Option<String>,
    generator: Option<String>,
    generator_detail: Option<Value>,
    outputs: Vec<OutputRecord>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    variant_errors: Vec<String>,
    patent_refs: Vec<String>,
    primary_patent: Option<String>,
    findings: Vec<String>,
    warning_count: usize,
    warnings: Vec<String>,
    warnings_truncated: bool,
}

#[derive(Debug, Clone, Serialize)]
struct OutputRecord {
    /// Replaces the design's name if set.
    #[serde(skip)]
    corrected_name: Option<String>,
    path: String,
    kind: String,
    surface_count: usize,
    component_count: usize,
    generator: Option<String>,
    generator_detail: Option<Value>,
    files: Vec<String>,
    findings: Vec<String>,
    warning_count: usize,
    warnings: Vec<String>,
    warnings_truncated: bool,
}

struct FileVariant {
    path: PathBuf,
    label: String,
    format: String,
}

const MAX_WARNINGS: usize = 40;

fn string_field(entry: &Value, key: &str) -> Option<String> {
    entry.get(key).and_then(Value::as_str).map(str::to_string)
}

fn path_list(entry: &Value, key: &str) -> Vec<String> {
    entry
        .get(key)
        .and_then(Value::as_array)
        .map(|items| items.iter().filter_map(Value::as_str).map(str::to_string).collect())
        .unwrap_or_default()
}

fn variants_for(entry: &Value, source: &str, format: &str) -> Vec<FileVariant> {
    let mut variants = Vec::new();
    match source {
        "LensLibrary" => {
            let zmx = path_list(entry, "zmx_files");
            if !zmx.is_empty() {
                for file in zmx {
                    variants.push(FileVariant {
                        path: PathBuf::from(&file),
                        label: file,
                        format: "zmx".to_string(),
                    });
                }
            } else {
                for file in path_list(entry, "prescription_files") {
                    variants.push(FileVariant {
                        path: PathBuf::from(&file),
                        label: file,
                        format: "txt".to_string(),
                    });
                }
            }
        }
        "ZemaxSims" => {
            for file in path_list(entry, "zmx_files") {
                variants.push(FileVariant {
                    path: PathBuf::from(&file),
                    label: file,
                    format: "zmx".to_string(),
                });
            }
        }
        "OpticsDatabase" => {
            if let Some(file) = string_field(entry, "file") {
                variants.push(FileVariant {
                    path: PathBuf::from(&file),
                    label: file,
                    format: format.to_string(),
                });
            }
        }
        "lensed" => {
            if let Some(file) = string_field(entry, "file") {
                variants.push(FileVariant {
                    path: PathBuf::from(&file),
                    label: file,
                    format: "lensed-rig-json".to_string(),
                });
            }
        }
        "os-optics-lens" => {
            if let Some(file) = string_field(entry, "project_file") {
                variants.push(FileVariant {
                    path: PathBuf::from(&file),
                    label: file,
                    format: "opensci-json".to_string(),
                });
            }
        }
        _ => {}
    }
    variants
}

fn fnv1a64(bytes: &[u8]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    for byte in bytes {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

fn slug_of(id: &str) -> String {
    let tail = id.rsplit(':').next().unwrap_or(id);
    let tail = tail.rsplit('/').next().unwrap_or(tail);
    let stem = tail.rsplit_once('.').map_or(tail, |(left, _)| left);
    let mut slug = String::new();
    let mut last_underscore = false;
    for character in stem.chars() {
        let mapped = if character.is_ascii_alphanumeric() || character == '-' {
            character
        } else {
            '_'
        };
        if mapped == '_' {
            if last_underscore {
                continue;
            }
            last_underscore = true;
        } else {
            last_underscore = false;
        }
        slug.push(mapped);
        if slug.len() >= 48 {
            break;
        }
    }
    let slug = slug.trim_matches('_').to_string();
    if slug.is_empty() { "design".to_string() } else { slug }
}

fn relative_slash(root: &Path, path: &Path) -> String {
    path.strip_prefix(root)
        .unwrap_or(path)
        .to_string_lossy()
        .replace('\\', "/")
}

fn write_json<T: Serialize>(path: &Path, value: &T) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(|error| Error::io(parent, error))?;
    }
    let mut text = serde_json::to_string_pretty(value).map_err(|error| Error::json(path, error))?;
    text.push('\n');
    std::fs::write(path, text).map_err(|error| Error::io(path, error))
}

fn cap_warnings(warnings: &[String]) -> (Vec<String>, bool) {
    let truncated = warnings.len() > MAX_WARNINGS;
    let mut capped = warnings.to_vec();
    capped.truncate(MAX_WARNINGS);
    (capped, truncated)
}

/// `name` with the focal length replaced. `os-optics-lens` names a design by the
/// focal length it computed, `Camera lens 662.5 mm f/2.8`; negative ones read `--342 mm`.
fn with_focal_length(name: &str, replacement: &str) -> Option<String> {
    let end = name.find(" mm")?;
    let start = name[..end].rfind(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))? + 1;
    name[start..end]
        .ends_with(|c: char| c.is_ascii_digit())
        .then(|| format!("{}{replacement}{}", &name[..start], &name[end + 3..]))
}

/// Four significant digits, like the source's own names.
fn format_focal_length(mm: f64) -> String {
    let digits = (3 - mm.abs().log10().floor() as i32).max(0) as usize;
    let text = format!("{mm:.digits$}");
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        text
    }
}

/// The name of a design whose filler glasses were all restored: its source
/// computed the focal length in the name with the filler. `None` keeps the name.
fn corrected_name(
    name: &str,
    system: &taffeta_seq::SequentialSystem,
    wavelength_nm: f64,
    findings: &mut Vec<String>,
) -> Option<String> {
    let has = |prefix: &str| findings.iter().any(|finding| finding.starts_with(prefix));
    if !has(RESTORED) || has(UNRESOLVED) {
        return None;
    }
    let efl = generator::efl_at(system, wavelength_nm)?;
    let length: f64 = system
        .surfaces
        .iter()
        .map(|row| row.thickness_mm)
        .filter(|t| t.is_finite())
        .sum();
    let text = if efl.abs() > 20.0 * length {
        "(afocal)".to_string()
    } else {
        format!("{} mm", format_focal_length(efl))
    };
    let corrected = with_focal_length(name, &text)?;
    if corrected == name {
        return None;
    }
    findings.push(format!(
        "name corrected: the source computed the focal length in `{name}` with filler glass; \
         it is {efl:.4} mm at {wavelength_nm:.1} nm"
    ));
    Some(corrected)
}

#[allow(clippy::too_many_arguments)]
fn export_variant(
    data_root: &Path,
    out_root: &Path,
    source: &str,
    design_id: &str,
    display_name: &str,
    variant: &FileVariant,
    multi_variant: bool,
    variant_index: usize,
    catalogue: &taffeta_core::material::MaterialLibrary,
) -> std::result::Result<OutputRecord, String> {
    let absolute = data_root.join(&variant.path);
    let Prescription {
        system: parsed_system,
        reference_wavelength_nm,
        findings: mut source_findings,
        warnings,
    } = source::convert_design_file(source, &variant.format, &absolute, catalogue)
        .map_err(|error| format!("{}: {error}", variant.label))?;
    let (system, generator_name, generator_detail) = match generator::try_generate(&parsed_system, catalogue) {
        Some(found) => (found.system, Some(found.generator.name), Some(found.generator.detail)),
        None => (parsed_system, None, None),
    };

    let reference_wavelength_nm = reference_wavelength_nm
        .filter(|value| value.is_finite() && *value > 0.0)
        .unwrap_or(source::DEFAULT_REFERENCE_WAVELENGTH_NM);
    let corrected_name = corrected_name(display_name, &system, reference_wavelength_nm, &mut source_findings);

    let mut meta = Map::new();
    meta.insert("source".to_string(), json!(source));
    meta.insert("design_id".to_string(), json!(design_id));
    meta.insert("source_format".to_string(), json!(variant.format));
    meta.insert("source_file".to_string(), json!(relative_slash(data_root, &absolute)));
    if let Some(generator) = &generator_name {
        meta.insert("generator".to_string(), json!(generator));
    }
    if let Some(detail) = &generator_detail {
        meta.insert("generator_detail".to_string(), detail.clone());
    }
    let options = taffeta::format1::ExportOptions {
        name: corrected_name.clone().unwrap_or_else(|| display_name.to_string()),
        description: Some(format!(
            "Converted from {source} record `{design_id}` ({})",
            relative_slash(data_root, &absolute)
        )),
        meta: Some(meta),
        reference_wavelength_nm: Some(reference_wavelength_nm),
        meta_on_components: false,
    };
    let export = taffeta::format1::export_system(&system, catalogue, &options)
        .map_err(|error| format!("{}: export: {error}", variant.label))?;

    let design_dir =
        out_root
            .join(source)
            .join(format!("{}_{:016x}", slug_of(design_id), fnv1a64(design_id.as_bytes())));
    let target_dir = if multi_variant {
        design_dir.join(format!("v{}", variant_index + 1))
    } else {
        design_dir
    };
    std::fs::create_dir_all(&target_dir).map_err(|error| format!("{}: {error}", target_dir.display()))?;

    let mut files = Vec::new();
    let (primary_path, kind, component_count) = if let Some(component) = &export.component {
        let path = target_dir.join("component.json");
        write_json(&path, component).map_err(|error| error.to_string())?;
        files.push(relative_slash(out_root, &path));
        (path, "component".to_string(), 1usize)
    } else if let Some(assembly) = &export.assembly {
        let path = target_dir.join("assembly.json");
        write_json(&path, assembly).map_err(|error| error.to_string())?;
        files.push(relative_slash(out_root, &path));
        for component in &export.components {
            let component_path = target_dir.join(&component.file);
            write_json(&component_path, &component.document).map_err(|error| error.to_string())?;
            files.push(relative_slash(out_root, &component_path));
        }
        (path, "assembly".to_string(), export.components.len())
    } else {
        return Err(format!("{}: exporter produced no document", variant.label));
    };

    let mut findings = source_findings;
    findings.extend(export.findings);
    let (capped_warnings, warnings_truncated) = cap_warnings(&warnings);
    let warning_count = warnings.len();
    Ok(OutputRecord {
        corrected_name,
        path: relative_slash(out_root, &primary_path),
        kind,
        surface_count: system.surfaces.len(),
        component_count,
        generator: generator_name,
        generator_detail,
        files,
        findings,
        warning_count,
        warnings: capped_warnings,
        warnings_truncated,
    })
}

/// Convert every design entry in `overview.json` and write `index.json` under `out_root`.
///
/// # Errors
/// Returns an error when the catalogues, overview or output directory cannot be read/written.
/// Per-design parse/export failures are recorded in the index rather than aborting the pass.
pub fn convert_overview(options: &ConvertOptions) -> Result<IndexSummary> {
    let overview_path = options.data_root.join("overview.json");
    let overview_text = std::fs::read_to_string(&overview_path).map_err(|error| Error::io(&overview_path, error))?;
    let overview: Value = serde_json::from_str(&overview_text).map_err(|error| Error::json(&overview_path, error))?;
    let designs = overview
        .get("designs")
        .and_then(Value::as_array)
        .ok_or_else(|| Error::Invalid("overview.json has no designs array".to_string()))?;

    let loaded = glass::load_catalogue(&options.data_root)?;
    let catalogue = loaded.library;
    std::fs::create_dir_all(&options.out_root).map_err(|error| Error::io(&options.out_root, error))?;

    let mut counts = IndexCounts::default();
    let mut source_counts: BTreeMap<String, SourceCounts> = BTreeMap::new();
    let mut records = Vec::with_capacity(designs.len());

    for entry in designs {
        counts.total_designs += 1;
        let id = string_field(entry, "id").unwrap_or_else(|| "unknown".to_string());
        let source = string_field(entry, "source").unwrap_or_else(|| "unknown".to_string());
        let format = string_field(entry, "format");
        let name = string_field(entry, "name").unwrap_or_else(|| id.clone());
        let patent_refs: Vec<String> = entry
            .get("patent_refs")
            .and_then(Value::as_array)
            .map(|refs| {
                refs.iter()
                    .filter_map(|reference| reference.get("raw").and_then(Value::as_str).map(str::to_string))
                    .collect()
            })
            .unwrap_or_default();
        let primary_patent = string_field(entry, "primary_patent");
        let source_stat = source_counts.entry(source.clone()).or_default();
        source_stat.total += 1;

        let variants = variants_for(entry, &source, format.as_deref().unwrap_or(""));
        if variants.is_empty() {
            counts.skipped += 1;
            source_stat.skipped += 1;
            let reason = match (source.as_str(), format.as_deref()) {
                ("LensLibrary", Some("properties-only")) => {
                    "no machine-readable prescription (LensLibrary properties-only entry)".to_string()
                }
                ("ZemaxSims", _) => "no .zmx file was found for this README entry".to_string(),
                _ => "overview entry has no convertible prescription file".to_string(),
            };
            records.push(DesignRecord {
                id,
                source,
                format,
                name,
                source_name: None,
                status: "skipped".to_string(),
                reason: Some(reason),
                directory: None,
                generator: None,
                generator_detail: None,
                outputs: Vec::new(),
                variant_errors: Vec::new(),
                patent_refs,
                primary_patent,
                findings: Vec::new(),
                warning_count: 0,
                warnings: Vec::new(),
                warnings_truncated: false,
            });
            continue;
        }

        let multi_variant = variants.len() > 1;
        let mut outputs = Vec::new();
        let mut variant_errors = Vec::new();
        for (variant_index, variant) in variants.iter().enumerate() {
            match export_variant(
                &options.data_root,
                &options.out_root,
                &source,
                &id,
                &name,
                variant,
                multi_variant,
                variant_index,
                &catalogue,
            ) {
                Ok(output) => {
                    if let Some(generator) = &output.generator {
                        *counts.generator_counts.entry(generator.clone()).or_default() += 1;
                    }
                    outputs.push(output);
                }
                Err(error) => variant_errors.push(error),
            }
        }

        let source_stat = source_counts.entry(source.clone()).or_default();
        if outputs.is_empty() {
            counts.failed += 1;
            source_stat.failed += 1;
            let reason = if variant_errors.is_empty() {
                "no prescription could be converted".to_string()
            } else {
                variant_errors.join("; ")
            };
            records.push(DesignRecord {
                id,
                source,
                format,
                name,
                source_name: None,
                status: "failed".to_string(),
                reason: Some(reason),
                directory: None,
                generator: None,
                generator_detail: None,
                outputs,
                variant_errors,
                patent_refs,
                primary_patent,
                findings: Vec::new(),
                warning_count: 0,
                warnings: Vec::new(),
                warnings_truncated: false,
            });
            continue;
        }

        let (name, source_name) = match outputs[0].corrected_name.take() {
            Some(corrected) => (corrected, Some(name)),
            None => (name, None),
        };
        counts.converted += 1;
        source_stat.converted += 1;
        counts.outputs += outputs.len();
        source_stat.outputs += outputs.len();
        let directory = out_root_relative_design_dir(&options.out_root, &source, &id, multi_variant);
        let generator = if outputs.iter().all(|output| output.generator == outputs[0].generator) {
            outputs[0].generator.clone()
        } else {
            None
        };
        let generator_detail = if outputs.len() == 1 {
            outputs[0].generator_detail.clone()
        } else {
            None
        };
        let mut findings = Vec::new();
        for output in &outputs {
            findings.extend(output.findings.clone());
        }
        findings.sort();
        findings.dedup();
        let warning_count: usize = outputs.iter().map(|output| output.warning_count).sum();
        let mut warnings = Vec::new();
        for output in &outputs {
            warnings.extend(output.warnings.clone());
            if warnings.len() >= MAX_WARNINGS {
                break;
            }
        }
        warnings.truncate(MAX_WARNINGS);
        let warnings_truncated = warning_count > warnings.len();
        records.push(DesignRecord {
            id,
            source,
            format,
            name,
            source_name,
            status: "converted".to_string(),
            reason: None,
            directory: Some(directory),
            generator,
            generator_detail,
            outputs,
            variant_errors,
            patent_refs,
            primary_patent,
            findings,
            warning_count,
            warnings,
            warnings_truncated,
        });
    }

    let index_path = options.out_root.join("index.json");
    let index = IndexDocument {
        schema: "taffeta.literature-index/1",
        data_root: options.data_root.display().to_string().replace('\\', "/"),
        summary: counts.clone(),
        sources: source_counts.clone(),
        catalog: CatalogReport {
            agf_files: loaded.agf_files,
            agf_glasses: loaded.agf_glasses,
            agf_skipped: loaded.agf_skipped,
            agf_errors: loaded.agf_errors,
            abbe_glasses: loaded.abbe_glasses,
            mtrl_files: loaded.mtrl_files,
            mtrl_materials: loaded.mtrl_materials,
            mtrl_skipped: loaded.mtrl_skipped,
            mtrl_aliases: loaded.mtrl_aliases,
            mtrl_errors: loaded.mtrl_errors,
            lensed_glasses: loaded.lensed_glasses,
            taffeta_materials: loaded.taffeta_materials,
        },
        designs: records,
    };
    write_json(&index_path, &index)?;
    Ok(IndexSummary {
        counts,
        sources: source_counts,
        index_path,
    })
}

fn out_root_relative_design_dir(out_root: &Path, source: &str, id: &str, multi_variant: bool) -> String {
    let path = out_root
        .join(source)
        .join(format!("{}_{:016x}", slug_of(id), fnv1a64(id.as_bytes())));
    let _ = multi_variant;
    relative_slash(out_root, &path)
}

/// Look up a design's directory in an already written index, for callers/tests.
///
/// # Errors
/// Returns an error when the index cannot be read or has no matching design.
pub fn output_directory_for(out_root: &Path, design_id: &str) -> Result<Option<String>> {
    let index_path = out_root.join("index.json");
    let text = std::fs::read_to_string(&index_path).map_err(|error| Error::io(&index_path, error))?;
    let index: Value = serde_json::from_str(&text).map_err(|error| Error::json(&index_path, error))?;
    Ok(index
        .get("designs")
        .and_then(Value::as_array)
        .and_then(|designs| {
            designs
                .iter()
                .find(|design| design.get("id").and_then(Value::as_str) == Some(design_id))
        })
        .and_then(|design| design.get("directory").and_then(Value::as_str).map(str::to_string)))
}
