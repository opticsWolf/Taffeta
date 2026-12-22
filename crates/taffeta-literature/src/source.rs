//! Parsers for the downloaded prescription formats.
//!
//! Every parser returns a [`Prescription`]: a built [`SequentialSystem`] plus the source's
//! reference wavelength, findings (things the source states that Format 1 cannot carry) and
//! warnings (data the source reader preserved but did not apply).

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::Arc;

use serde_json::Value;
use taffeta::import::ImportReport;
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::{Asphere, Conic, Geometry};
use taffeta_core::material::{Constant, Environment, Material, MaterialLibrary, lines};
use taffeta_materials::dispersion::{PowerSeries, SellmeierN};
use taffeta_materials::{ModelGlass, NavetteMaterial, air};
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::{Conjugate, SequentialSystem, SurfaceRole};

use crate::error::{Error, Result};

/// The default helium d-line wavelength when a source declares none.
pub const DEFAULT_REFERENCE_WAVELENGTH_NM: f64 = 587.5618;

/// One source prescription converted to a sequential system.
#[derive(Debug, Clone)]
pub struct Prescription {
    /// The built sequential prescription.
    pub system: SequentialSystem,
    /// Reference wavelength in nm, when the source gives one.
    pub reference_wavelength_nm: Option<f64>,
    /// What the source states that Format 1 does not carry or that this converter approximated.
    pub findings: Vec<String>,
    /// Warnings from the underlying reader/importer.
    pub warnings: Vec<String>,
}

impl Prescription {
    /// Reference wavelength or the helium d line.
    #[must_use]
    pub fn reference_wavelength_or_default(&self) -> f64 {
        self.reference_wavelength_nm
            .filter(|value| value.is_finite() && *value > 0.0)
            .unwrap_or(DEFAULT_REFERENCE_WAVELENGTH_NM)
    }
}

fn read_text(path: &Path) -> Result<String> {
    let bytes = std::fs::read(path).map_err(|error| Error::io(path, error))?;
    taffeta_io::text::decode(&bytes).map_err(|error| Error::io(path, error))
}

fn value_f64(value: &Value) -> Option<f64> {
    value
        .as_f64()
        .or_else(|| value.as_str().and_then(|text| text.trim().parse().ok()))
        .filter(|number: &f64| number.is_finite())
}

fn opt_f64(object: &Value, key: &str) -> Option<f64> {
    object.get(key).and_then(value_f64)
}

fn required_f64(object: &Value, key: &str, context: &str) -> Result<f64> {
    opt_f64(object, key).ok_or_else(|| Error::Invalid(format!("{context}: `{key}` is missing or not numeric")))
}

fn parse_radius_token(token: &str) -> Result<f64> {
    let token = token.trim();
    if token.eq_ignore_ascii_case("infinity")
        || token.eq_ignore_ascii_case("infinite")
        || token.eq_ignore_ascii_case("inf")
        || token == "-"
        || token.is_empty()
    {
        return Ok(0.0);
    }
    let value: f64 = token
        .parse()
        .map_err(|_| Error::Invalid(format!("`{token}` is not a radius or Infinity")))?;
    Ok(if value.is_finite() { value } else { 0.0 })
}

fn parse_length_token(token: &str, context: &str) -> Result<f64> {
    let first = token
        .split_whitespace()
        .next()
        .ok_or_else(|| Error::Invalid(format!("{context}: missing length")))?;
    first
        .parse::<f64>()
        .map_err(|_| Error::Invalid(format!("{context}: `{token}` is not a length")))
}

fn synthetic_glass_name(nd: f64, vd: f64) -> String {
    format!("glass(nd={nd:.6},Vd={vd:.2})")
}

fn model_material(name: &str, nd: f64, vd: f64) -> Result<Arc<dyn Material>> {
    let model = ModelGlass::new(nd, vd).map_err(|error| Error::Invalid(format!("glass `{name}`: {error}")))?;
    Ok(Arc::new(
        NavetteMaterial::new(name.to_string(), model).with_validity(400.0, 700.0),
    ))
}

fn insert_material(local: &mut MaterialLibrary, key: &str, material: Arc<dyn Material>) {
    local.insert_as_in("literature", key, material);
}

fn canonical_catalogue_material(catalogue: &MaterialLibrary, name: &str) -> Result<(String, Arc<dyn Material>)> {
    if let Some(material) = catalogue.get(name) {
        return Ok((material.name().to_string(), material));
    }
    let trimmed = name.rsplit('/').next().unwrap_or(name).trim();
    if let Some(material) = catalogue.get(trimmed) {
        return Ok((material.name().to_string(), material));
    }
    Err(Error::Invalid(match catalogue.closest_name(name) {
        Some(suggestion) => format!("unknown glass `{name}` (did you mean `{suggestion}`?)"),
        None => format!("unknown glass `{name}`"),
    }))
}

// ---- ZMX ---------------------------------------------------------------------------------

#[derive(Debug, Clone, Default)]
struct ExtendedAsphereSurface {
    /// Even coefficients `[A₂, A₄, …]` in mm units.
    even_mm: Vec<f64>,
    /// Odd coefficients `[B₁, B₃, …]` in mm units.
    odd_mm: Vec<f64>,
}

fn trim_coefficients(values: &mut Vec<f64>) {
    while values.last().is_some_and(|value| *value == 0.0) {
        values.pop();
    }
}

fn zmx_unit_mm(lines: &[&str]) -> f64 {
    for line in lines {
        let mut tokens = line.split_whitespace();
        if tokens.next().is_some_and(|token| token.eq_ignore_ascii_case("UNIT")) {
            return match tokens.next().unwrap_or("MM").to_ascii_uppercase().as_str() {
                "CM" => 10.0,
                "IN" | "INCH" => 25.4,
                "M" => 1000.0,
                _ => 1.0,
            };
        }
    }
    1.0
}

/// Rewrite `XOSPHERE` and `XASPHERE` surface blocks into `EVENASPH` blocks the workspace ZMX
/// reader accepts, returning the full coefficients (including odd terms and terms beyond r¹⁶)
/// keyed by the file's `SURF` index.
///
/// `XASPHERE` also appears in two dialects: PARM 1..8 carries the even terms directly, or
/// `XDAT 1..N` stores `N`, normalization radius and the even coefficients. `XOSPHERE` uses
/// `XDAT` and stores every power `r¹, r², …`; both XDAT forms normalize the radius by `Rn` and
/// write coefficients against `(r/Rn)^p`. The line count is preserved so warning line numbers
/// still match the source file.
fn normalize_zmx_extended_aspheres(text: &str) -> (String, BTreeMap<usize, ExtendedAsphereSurface>, usize, usize) {
    let lines: Vec<&str> = text.lines().collect();
    let unit_mm = zmx_unit_mm(&lines);
    let mut output = String::with_capacity(text.len() + 256);
    let mut extended: BTreeMap<usize, ExtendedAsphereSurface> = BTreeMap::new();
    let mut xdat_surfaces = 0usize;
    let mut alias_surfaces = 0usize;
    let is_surf = |line: &str| {
        line.split_whitespace()
            .next()
            .is_some_and(|token| token.eq_ignore_ascii_case("SURF"))
    };

    let mut index = 0usize;
    while index < lines.len() {
        if !is_surf(lines[index]) {
            output.push_str(lines[index]);
            output.push('\n');
            index += 1;
            continue;
        }
        let start = index;
        index += 1;
        while index < lines.len() && !is_surf(lines[index]) {
            index += 1;
        }
        let block = &lines[start..index];
        let surf_index = block[0]
            .split_whitespace()
            .nth(1)
            .and_then(|token| token.parse::<usize>().ok());
        let type_token = block.iter().find_map(|line| {
            let mut tokens = line.split_whitespace();
            if tokens.next()?.eq_ignore_ascii_case("TYPE") {
                tokens.next().map(str::to_ascii_uppercase)
            } else {
                None
            }
        });
        let type_name = type_token.as_deref().unwrap_or_default();
        let is_extended = type_name == "XOSPHERE" || type_name == "XASPHERE";
        let has_xdat = block.iter().any(|line| {
            line.split_whitespace()
                .next()
                .is_some_and(|token| token.eq_ignore_ascii_case("XDAT"))
        });

        if !is_extended {
            for line in block {
                output.push_str(line);
                output.push('\n');
            }
            continue;
        }

        if !has_xdat {
            alias_surfaces += 1;
            for line in block {
                let mut tokens = line.split_whitespace();
                if tokens.next().is_some_and(|token| token.eq_ignore_ascii_case("TYPE")) {
                    let indent = &line[..line.len() - line.trim_start().len()];
                    output.push_str(indent);
                    output.push_str("TYPE EVENASPH\n");
                } else {
                    output.push_str(line);
                    output.push('\n');
                }
            }
            continue;
        }

        let mut xdat: BTreeMap<usize, f64> = BTreeMap::new();
        for line in block {
            let mut tokens = line.split_whitespace();
            if !tokens.next().is_some_and(|token| token.eq_ignore_ascii_case("XDAT")) {
                continue;
            }
            if let (Some(term), Some(value)) = (
                tokens.next().and_then(|token| token.parse::<usize>().ok()),
                tokens.next().and_then(|token| token.parse::<f64>().ok()),
            ) && value.is_finite()
            {
                xdat.insert(term, value);
            }
        }
        let radius = xdat
            .get(&2)
            .copied()
            .filter(|value| value.is_finite() && *value > 0.0)
            .unwrap_or(1.0);
        let normalized_value = |term: usize| -> Option<(usize, f64)> {
            if term < 3 {
                return None;
            }
            let power = if type_name == "XOSPHERE" {
                term - 2
            } else {
                2 * (term - 2)
            };
            if power == 0 {
                return None;
            }
            let raw = *xdat.get(&term)?;
            Some((power, raw / radius.powi(i32::try_from(power).unwrap_or(i32::MAX))))
        };
        let mut even_file: Vec<f64> = Vec::new();
        let mut odd_file: Vec<f64> = Vec::new();
        for &term in xdat.keys() {
            let Some((power, value)) = normalized_value(term) else {
                continue;
            };
            if power.is_multiple_of(2) {
                let slot = power / 2 - 1;
                if even_file.len() <= slot {
                    even_file.resize(slot + 1, 0.0);
                }
                even_file[slot] += value;
            } else {
                let slot = (power - 1) / 2;
                if odd_file.len() <= slot {
                    odd_file.resize(slot + 1, 0.0);
                }
                odd_file[slot] += value;
            }
        }
        trim_coefficients(&mut even_file);
        trim_coefficients(&mut odd_file);
        let mut even_mm = Vec::with_capacity(even_file.len());
        for (slot, &value) in even_file.iter().enumerate() {
            let exponent = 1 - i32::try_from(2 * (slot + 1)).unwrap_or(i32::MAX);
            even_mm.push(value * unit_mm.powi(exponent));
        }
        let mut odd_mm = Vec::with_capacity(odd_file.len());
        for (slot, &value) in odd_file.iter().enumerate() {
            let exponent = 1 - i32::try_from(2 * slot + 1).unwrap_or(i32::MAX);
            odd_mm.push(value * unit_mm.powi(exponent));
        }
        trim_coefficients(&mut even_mm);
        trim_coefficients(&mut odd_mm);
        if let Some(surface_index) = surf_index {
            extended.insert(surface_index, ExtendedAsphereSurface { even_mm, odd_mm });
        }
        xdat_surfaces += 1;

        for line in block {
            let mut tokens = line.split_whitespace();
            let key = tokens.next().unwrap_or_default();
            if key.eq_ignore_ascii_case("TYPE") {
                let indent = &line[..line.len() - line.trim_start().len()];
                output.push_str(indent);
                output.push_str("TYPE EVENASPH\n");
            } else if key.eq_ignore_ascii_case("XDAT") {
                let term = tokens.next().and_then(|token| token.parse::<usize>().ok());
                if let Some(term) = term
                    && let Some((power, value)) = normalized_value(term)
                    && power.is_multiple_of(2)
                    && (2..=16).contains(&power)
                {
                    output.push_str(&format!("  PARM {} {value:.17E}\n", power / 2));
                } else {
                    // Keep the line count unchanged for warning line numbers.
                    output.push('\n');
                }
            } else if key.eq_ignore_ascii_case("PARM") {
                // The XDAT list owns the coefficients on these surfaces; a conflicting PARM line
                // would be rejected or override the normalized terms.
                output.push('\n');
            } else {
                output.push_str(line);
                output.push('\n');
            }
        }
    }
    (output, extended, xdat_surfaces, alias_surfaces)
}

/// Parse a `.zmx` file from bytes.
///
/// The workspace `taffeta-io` model treats `PARM 1` as an r⁴ coefficient and inserts a zero r²
/// term. Real Zemax `EVENASPH` records, and the LensLibrary text transcriptions, put the r²
/// coefficient in `PARM 1`. This converter therefore patches every `EVENASPH` row after the
/// importer builds the system, preserving the exported row order and all other imported data.
///
/// # Errors
/// Returns an error when the bytes do not decode, the ZMX parser refuses the file, or the
/// importer/builders refuse its geometry or glasses.
pub fn parse_zmx_bytes(bytes: &[u8], catalogue: &MaterialLibrary) -> Result<Prescription> {
    let text = taffeta_io::text::decode(bytes).map_err(|error| Error::Invalid(format!("text decode: {error}")))?;
    let (normalized_text, extended_aspheres, xdat_surfaces, alias_surfaces) = normalize_zmx_extended_aspheres(&text);
    let mut model = taffeta_io::zmx::read(&normalized_text).map_err(|error| Error::Invalid(format!("zmx: {error}")))?;
    let mut findings = Vec::new();
    if xdat_surfaces > 0 {
        findings.push(format!(
            "{xdat_surfaces} XOSPHERE/XASPHERE surface(s) with XDAT coefficients were converted to Format 1 even/odd polynomial aspheres"
        ));
    }
    if alias_surfaces > 0 {
        findings.push(format!(
            "{alias_surfaces} XASPHERE surface(s) stored PARM coefficients in even-asphere order and were read as such"
        ));
    }
    // Some older or hand-written ZMX files omit the vacuum object row and start directly with the
    // first glass surface. `taffeta_io::zmx` keeps the rows as written; the sequential importer
    // treats the first row as the object, so restore the missing plane object at infinity here.
    // An object surface itself may carry a glass (immersion) or a finite distance from the first
    // surface; an infinite thickness means the row is already the object at infinity and must not
    // be shifted into an optical surface.
    let first_surface = model.surfaces.first();
    let first_is_optical_row = first_surface.is_some_and(|surface| {
        (surface.glass.is_some() || surface.curvature_per_mm != 0.0) && surface.thickness_mm.is_finite()
    });
    let first_object_medium = first_surface
        .filter(|surface| {
            !first_is_optical_row
                && surface.thickness_mm.is_infinite()
                && surface.glass.as_ref().is_some_and(|glass| !glass.is_mirror())
        })
        .and_then(|surface| surface.glass.as_ref().map(|glass| glass.name.clone()));
    if first_is_optical_row {
        let object = taffeta_io::FormatSurface {
            thickness_mm: f64::INFINITY,
            ..taffeta_io::FormatSurface::default()
        };
        model.surfaces.insert(0, object);
        findings.push(
            "the ZMX file has no separate air object row; the first row was kept as the entrance surface behind a plane object at infinity"
                .to_string(),
        );
        if !model.fields.is_empty() || model.field_type.is_some() {
            let count = model.fields.len();
            model.fields.clear();
            model.field_type = None;
            findings.push(format!(
                "{count} source field point(s) were dropped; a Format 1 stack document does not carry a field list"
            ));
        }
    } else if let Some(medium) = first_object_medium {
        findings.push(format!(
            "the source object sits in medium `{medium}`; Format 1 components are placed in air, so the first row is entered from air"
        ));
    }
    if model.wavelengths.is_empty() {
        model.wavelengths.push(taffeta_io::FormatWavelength {
            nanometres: DEFAULT_REFERENCE_WAVELENGTH_NM,
            weight: 1.0,
        });
        if model.primary_wavelength.is_none() {
            model.primary_wavelength = Some(0);
        }
        findings.push(format!(
            "the ZMX file declares no wavelength; the d-line {DEFAULT_REFERENCE_WAVELENGTH_NM} nm was used as the reference"
        ));
    }
    let imported = taffeta::import::from_model(&model, catalogue)?;
    let reference_wavelength_nm = imported.primary_wavelength_nm();
    let report = imported.report;
    let mut system = imported.system;
    let mut warnings = import_warnings(&report);

    let mut row_surfaces: Vec<Option<&taffeta_io::FormatSurface>> = Vec::new();
    for surface in model.surfaces.iter().skip(1) {
        if surface.surface_type == taffeta_io::SurfaceType::CoordinateBreak {
            if surface.thickness_mm != 0.0 {
                row_surfaces.push(None);
            }
        } else {
            row_surfaces.push(Some(surface));
        }
    }
    if row_surfaces.len() != system.surfaces.len() {
        warnings.push(format!(
            "internal note: ZMX row map has {} entries for {} built rows",
            row_surfaces.len(),
            system.surfaces.len()
        ));
    }
    // A final flat surface with no glass closes the last element when the preceding medium is
    // glass; the importer only sees "flat and air after" and would mark it as the image plane,
    // which the exporter then drops and leaves that element open. Restore its optical-row role.
    if system.surfaces.len() >= 2 {
        let last_index = system.surfaces.len() - 1;
        let previous_is_glass = !material_is_air(&system.surfaces[last_index - 1].medium_after);
        if previous_is_glass && system.surfaces[last_index].role == SurfaceRole::Image {
            system.surfaces[last_index].role = SurfaceRole::Normal;
            findings.push(
                "the final plane closes the last glass element rather than sitting in air; it was kept as the exit surface instead of an image plane"
                    .to_string(),
            );
        }
    }
    let mut corrected_aspheres = 0usize;
    let mut extended_corrected = 0usize;
    for (row_index, maybe_surface) in row_surfaces.iter().enumerate() {
        let Some(surface) = *maybe_surface else {
            continue;
        };
        let Some(row) = system.surfaces.get_mut(row_index) else {
            continue;
        };
        if surface.surface_type != taffeta_io::SurfaceType::EvenAsphere {
            continue;
        }
        if let Some(extended) = surface.index.and_then(|index| extended_aspheres.get(&index)) {
            let asphere = Asphere::from_curvature(
                surface.curvature_per_mm,
                surface.conic_constant,
                extended.even_mm.clone(),
            )
            .map_err(|error| Error::Invalid(format!("ZMX extended asphere: {error}")))?
            .with_odd_terms(extended.odd_mm.clone())
            .map_err(|error| Error::Invalid(format!("ZMX extended odd asphere: {error}")))?;
            row.surface.geometry = Arc::new(asphere);
            extended_corrected += 1;
            continue;
        }
        // In Zemax, EVENASPH PARM 1..8 are the coefficients of r^2, r^4, ... r^16.
        let mut terms: Vec<f64> = (1..=8)
            .map(|parameter| surface.parameters.get(&parameter).copied().unwrap_or(0.0))
            .collect();
        while terms.last().is_some_and(|coefficient| *coefficient == 0.0) {
            terms.pop();
        }
        let geometry: Arc<dyn Geometry> = if terms.is_empty() {
            if surface.curvature_per_mm == 0.0 && surface.conic_constant == 0.0 {
                Arc::new(Conic::plane())
            } else {
                Arc::new(
                    Conic::from_curvature(surface.curvature_per_mm, surface.conic_constant)
                        .map_err(|error| Error::Invalid(format!("ZMX EVENASPH radius: {error}")))?,
                )
            }
        } else {
            Arc::new(
                Asphere::from_curvature(surface.curvature_per_mm, surface.conic_constant, terms)
                    .map_err(|error| Error::Invalid(format!("ZMX EVENASPH: {error}")))?,
            )
        };
        row.surface.geometry = geometry;
        corrected_aspheres += 1;
    }
    if corrected_aspheres > 0 {
        findings.push(format!(
            "{corrected_aspheres} ZMX EVENASPH surface(s): PARM 1..8 carried as the r^2..r^16 \
             coefficients (Zemax convention)"
        ));
    }
    if extended_corrected > 0 {
        findings.push(format!(
            "{extended_corrected} XOSPHERE/XASPHERE surface(s) rebuilt with their complete even \
             and odd coefficients"
        ));
    }

    Ok(Prescription {
        system,
        reference_wavelength_nm,
        findings,
        warnings,
    })
}

/// Parse a `.zmx` file from disk.
///
/// # Errors
/// As [`parse_zmx_bytes`], plus file I/O errors.
pub fn parse_zmx_file(path: &Path, catalogue: &MaterialLibrary) -> Result<Prescription> {
    let bytes = std::fs::read(path).map_err(|error| Error::io(path, error))?;
    parse_zmx_bytes(&bytes, catalogue)
}

fn material_is_air(material: &Arc<dyn Material>) -> bool {
    let name = material.name();
    if name.eq_ignore_ascii_case("vacuum") || name.eq_ignore_ascii_case("air") {
        return true;
    }
    let d = material.n(lines::D);
    let f = material.n(lines::F);
    let c = material.n(lines::C);
    (d - 1.0).abs() < 1e-12 && (f - 1.0).abs() < 1e-12 && (c - 1.0).abs() < 1e-12
}

fn import_warnings(report: &ImportReport) -> Vec<String> {
    report.warnings.iter().map(|warning| warning.to_string()).collect()
}

// ---- OpticsDatabase .optc -----------------------------------------------------------------

#[derive(Debug, Default)]
struct OptcSurface {
    radius_mm: f64,
    diameter_mm: f64,
}

#[derive(Debug, Default)]
struct OptcElement {
    surfaces: Vec<OptcSurface>,
    thickness_mm: f64,
    spacing_mm: f64,
    material_name: Option<String>,
    nd: Option<f64>,
    vd: Option<f64>,
}

impl OptcElement {
    fn add_surface(&mut self, radius_mm: f64) -> Result<()> {
        if self.surfaces.len() >= 2 {
            return Err(Error::Unsupported(
                "optc element has more than two surfaces".to_string(),
            ));
        }
        self.surfaces.push(OptcSurface {
            radius_mm,
            diameter_mm: 0.0,
        });
        Ok(())
    }
}

/// Parse an OpticExplorer `.optc` file.
///
/// `.optc` calls its radius field `curvature` but gives it in millimetres (`59.89822 mm`); the
/// values are radii. `diameter` is the full clear diameter, so each row receives half of it as
/// its semi-diameter. Adjacent elements whose faces share a radius with no gap are cemented into
/// one interface row with a glass-to-glass medium transition.
///
/// # Errors
/// Returns an error for malformed YAML-like records, unsupported surface types, or unknown
/// materials.
pub fn parse_optc(text: &str, catalogue: &MaterialLibrary) -> Result<Prescription> {
    let elements = parse_optc_elements(text)?;
    if elements.is_empty() {
        return Err(Error::Invalid("optc file has no elements".to_string()));
    }
    let mut local = MaterialLibrary::new();
    let mut findings = Vec::new();
    let mut keys = Vec::with_capacity(elements.len());

    for element in &elements {
        if element.surfaces.len() != 2 {
            return Err(Error::Invalid(format!(
                "optc element has {} surfaces, expected 2",
                element.surfaces.len()
            )));
        }
        let key = if let Some(nd) = element.nd {
            let vd = element.vd.unwrap_or(55.0);
            let name = synthetic_glass_name(nd, vd);
            if local.get(&name).is_none() {
                let material = model_material(&name, nd, vd)?;
                insert_material(&mut local, &name, material);
            }
            name
        } else {
            let material_name = element
                .material_name
                .as_deref()
                .ok_or_else(|| Error::Invalid("optc element has no material".to_string()))?;
            let lower = material_name.to_ascii_lowercase();
            if lower.contains("crown") {
                let key = canonical_catalogue_material(catalogue, "N-BK7")
                    .or_else(|_| canonical_catalogue_material(catalogue, "BK7"))?
                    .0;
                let material = catalogue
                    .get(&key)
                    .ok_or_else(|| Error::Invalid("catalogue lost N-BK7".to_string()))?;
                insert_material(&mut local, &key, material);
                findings.push(format!(
                    "OpticExplorer material `{material_name}` mapped to catalogue glass `{key}`"
                ));
                key
            } else if lower.contains("water") {
                let nd = 1.333;
                let vd = 55.0;
                let name = synthetic_glass_name(nd, vd);
                if local.get(&name).is_none() {
                    let material = model_material(&name, nd, vd)?;
                    insert_material(&mut local, &name, material);
                }
                findings.push(format!(
                    "OpticExplorer material `{material_name}` mapped to nd = {nd}, Vd = {vd} \
                     (normal-line model glass)"
                ));
                name
            } else {
                let (key, material) = canonical_catalogue_material(catalogue, material_name)?;
                insert_material(&mut local, &key, material);
                key
            }
        };
        keys.push(key);
    }

    #[derive(Debug)]
    struct PendingRow {
        vertex_z_mm: f64,
        radius_mm: f64,
        diameter_mm: f64,
        material: Option<String>,
    }
    let mut rows: Vec<PendingRow> = Vec::new();
    let mut cursor_z = 0.0_f64;
    let mut previous_spacing = 0.0_f64;
    for (index, element) in elements.iter().enumerate() {
        let front = &element.surfaces[0];
        let back = &element.surfaces[1];
        let key = &keys[index];
        if index == 0 {
            rows.push(PendingRow {
                vertex_z_mm: cursor_z,
                radius_mm: front.radius_mm,
                diameter_mm: front.diameter_mm,
                material: Some(key.clone()),
            });
            cursor_z += element.thickness_mm;
            rows.push(PendingRow {
                vertex_z_mm: cursor_z,
                radius_mm: back.radius_mm,
                diameter_mm: back.diameter_mm,
                material: None,
            });
        } else {
            let front_z = cursor_z + previous_spacing;
            let same_radius = (rows.last().map_or(f64::NAN, |row| row.radius_mm) - front.radius_mm).abs()
                <= 1e-9 * front.radius_mm.abs().max(1.0);
            let merged = previous_spacing.abs() <= 1e-12 && same_radius;
            if merged {
                if let Some(previous) = rows.last_mut() {
                    previous.material = Some(key.clone());
                    if front.diameter_mm > 0.0 {
                        previous.diameter_mm = if previous.diameter_mm > 0.0 {
                            previous.diameter_mm.min(front.diameter_mm)
                        } else {
                            front.diameter_mm
                        };
                    }
                }
            } else {
                rows.push(PendingRow {
                    vertex_z_mm: front_z,
                    radius_mm: front.radius_mm,
                    diameter_mm: front.diameter_mm,
                    material: Some(key.clone()),
                });
                cursor_z = front_z;
            }
            cursor_z += element.thickness_mm;
            rows.push(PendingRow {
                vertex_z_mm: cursor_z,
                radius_mm: back.radius_mm,
                diameter_mm: back.diameter_mm,
                material: None,
            });
        }
        previous_spacing = element.spacing_mm;
    }

    let mut builder = SystemBuilder::new();
    for (index, pending) in rows.iter().enumerate() {
        let thickness = rows
            .get(index + 1)
            .map_or(0.0, |next| next.vertex_z_mm - pending.vertex_z_mm);
        if thickness < -1e-9 {
            return Err(Error::Invalid(format!(
                "optc row {index} has negative thickness {thickness} mm"
            )));
        }
        let mut row = Row::new(pending.radius_mm, thickness.max(0.0));
        if let Some(material) = &pending.material {
            row = row.glass(material.clone());
        }
        if pending.diameter_mm > 0.0 {
            row = row.semi_diameter(pending.diameter_mm / 2.0);
        }
        builder = builder.row(row);
    }
    let system = builder.build(&local)?;
    Ok(Prescription {
        system,
        reference_wavelength_nm: Some(DEFAULT_REFERENCE_WAVELENGTH_NM),
        findings,
        warnings: Vec::new(),
    })
}

fn parse_optc_elements(text: &str) -> Result<Vec<OptcElement>> {
    let mut elements: Vec<OptcElement> = Vec::new();
    let mut in_elements = false;
    let mut in_material = false;
    let mut current: Option<OptcElement> = None;
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line == "ELEMENTS:" {
            in_elements = true;
            continue;
        }
        if !in_elements {
            continue;
        }
        if line == "- type: element" {
            if let Some(element) = current.take() {
                elements.push(element);
            }
            current = Some(OptcElement::default());
            in_material = false;
            continue;
        }
        let Some(element) = current.as_mut() else {
            return Err(Error::Invalid(format!(
                "optc content before the first element: `{line}`"
            )));
        };
        if let Some(rest) = line.strip_prefix("- type:") {
            in_material = false;
            let surface_type = rest.trim();
            match surface_type {
                "spherical" | "planar" => element.add_surface(0.0)?,
                other => {
                    return Err(Error::Unsupported(format!(
                        "optc surface type `{other}` is not a spherical or planar surface"
                    )));
                }
            }
        } else if let Some(rest) = line.strip_prefix("curvature:") {
            let radius = parse_length_token(rest, "optc curvature")?;
            let surface = element
                .surfaces
                .last_mut()
                .ok_or_else(|| Error::Invalid("optc curvature before a surface".to_string()))?;
            surface.radius_mm = radius;
        } else if let Some(rest) = line.strip_prefix("diameter:") {
            let diameter = parse_length_token(rest, "optc diameter")?;
            let surface = element
                .surfaces
                .last_mut()
                .ok_or_else(|| Error::Invalid("optc diameter before a surface".to_string()))?;
            surface.diameter_mm = diameter;
        } else if let Some(rest) = line.strip_prefix("thickness:") {
            element.thickness_mm = parse_length_token(rest, "optc thickness")?;
        } else if let Some(rest) = line.strip_prefix("spacing:") {
            if rest.trim().is_empty() {
                element.spacing_mm = 0.0;
            } else {
                element.spacing_mm = parse_length_token(rest, "optc spacing")?;
            }
        } else if let Some(rest) = line.strip_prefix("material:") {
            if rest.trim().is_empty() {
                in_material = true;
            } else {
                in_material = false;
                element.material_name = Some(rest.trim().to_string());
            }
        } else if in_material {
            if let Some(rest) = line.strip_prefix("n:") {
                element.nd = Some(
                    rest.trim()
                        .parse()
                        .map_err(|_| Error::Invalid(format!("optc n: `{rest}`")))?,
                );
            } else if let Some(rest) = line.strip_prefix("v:") {
                element.vd = Some(
                    rest.trim()
                        .parse()
                        .map_err(|_| Error::Invalid(format!("optc v: `{rest}`")))?,
                );
            }
        }
    }
    if let Some(element) = current.take() {
        elements.push(element);
    }
    Ok(elements)
}

// ---- LensLibrary text prescriptions -------------------------------------------------------

/// Parse a LensLibrary `SURFACE DATA SUMMARY` text prescription.
///
/// The summary table gives diameter (halved to a semi-diameter) and the `SURFACE DATA DETAIL`
/// section gives the even-asphere coefficients `r^2` to `r^16`. `IMA` is the sensor plane and is
/// not an optical row; `STO` is the aperture stop and is kept as its row. The `MIRROR` glass
/// token makes the row reflective.
///
/// # Errors
/// Returns an error for unsupported surface types, malformed rows, or unknown glasses.
pub fn parse_lenslibrary_txt(text: &str, catalogue: &MaterialLibrary) -> Result<Prescription> {
    let lines: Vec<&str> = text.lines().collect();
    let summary_start = lines
        .iter()
        .position(|line| line.trim_start().starts_with("SURFACE DATA SUMMARY:"))
        .ok_or_else(|| Error::Unsupported("LensLibrary text has no SURFACE DATA SUMMARY".to_string()))?;
    let header = lines
        .iter()
        .enumerate()
        .skip(summary_start + 1)
        .find(|(_, line)| line.trim_start().starts_with("Surf"))
        .map(|(index, _)| index)
        .ok_or_else(|| Error::Invalid("LensLibrary summary has no table header".to_string()))?;
    let mut detail_coefficients: BTreeMap<String, Vec<(usize, f64)>> = BTreeMap::new();
    let mut current_detail: Option<String> = None;
    let mut in_detail = false;
    for line in &lines {
        let trimmed = line.trim();
        if trimmed.starts_with("SURFACE DATA DETAIL:") {
            in_detail = true;
            continue;
        }
        if !in_detail {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("Surface") {
            let mut tokens = rest.split_whitespace();
            if let Some(label) = tokens.next() {
                if rest.trim().is_empty() {
                    continue;
                }
                current_detail = Some(label.to_string());
            }
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("Coefficient on r^") {
            let Some(label) = current_detail.as_ref() else {
                continue;
            };
            let rest = rest.trim_start();
            let exponent: String = rest.chars().take_while(char::is_ascii_digit).collect();
            let Ok(exponent) = exponent.parse::<usize>() else {
                continue;
            };
            let Some(colon) = rest.find(':') else {
                continue;
            };
            let value: f64 = rest[colon + 1..]
                .trim()
                .parse()
                .map_err(|_| Error::Invalid(format!("LensLibrary coefficient line: `{trimmed}`")))?;
            detail_coefficients
                .entry(label.clone())
                .or_default()
                .push((exponent, value));
        }
    }

    #[derive(Debug)]
    struct PendingRow {
        radius_mm: f64,
        thickness_mm: f64,
        conic_constant: f64,
        semi_diameter_mm: Option<f64>,
        even_terms: Vec<f64>,
        glass: Option<String>,
        mirror: bool,
        stop: bool,
    }

    let mut pending_rows: Vec<PendingRow> = Vec::new();
    let mut conjugate = Conjugate::Infinite;
    let mut local = MaterialLibrary::new();
    let mut findings = Vec::new();
    let mut builder = SystemBuilder::new();
    let mut stop_row_index = None;

    for raw in lines.iter().skip(header + 1) {
        if raw.trim().is_empty() {
            break;
        }
        let columns: Vec<&str> = raw.split('\t').map(str::trim).collect();
        if columns.len() < 7 {
            return Err(Error::Invalid(format!(
                "LensLibrary summary row has {} tab-separated columns (expected 8): `{raw}`",
                columns.len()
            )));
        }
        let label = columns[0];
        let surface_type = columns[1];
        let radius_token = columns[2];
        let thickness_token = columns[3];
        let glass_token = columns[4];
        let diameter_token = columns[5];
        let conic_token = columns[6];
        if label == "IMA" {
            break;
        }
        if label == "OBJ" {
            if let Ok(distance) = parse_length_token(thickness_token, "LensLibrary object distance")
                && distance.is_finite()
                && distance > 0.0
                && distance < 1.0e12
            {
                conjugate = Conjugate::Finite { distance_mm: distance };
            }
            continue;
        }
        if label.is_empty() {
            continue;
        }
        match surface_type {
            "STANDARD" | "EVENASPH" => {}
            other => {
                return Err(Error::Unsupported(format!(
                    "LensLibrary surface {label}: type `{other}` has no sequential Format 1 row"
                )));
            }
        }
        let radius_mm = parse_radius_token(radius_token)
            .map_err(|error| Error::Invalid(format!("LensLibrary surface {label}: {error}")))?;
        let thickness_mm = thickness_token
            .parse::<f64>()
            .map_err(|_| Error::Invalid(format!("LensLibrary surface {label}: thickness `{thickness_token}`")))?;
        let conic_constant = conic_token
            .parse::<f64>()
            .map_err(|_| Error::Invalid(format!("LensLibrary surface {label}: conic `{conic_token}`")))?;
        let diameter_mm = parse_length_token(diameter_token, "LensLibrary diameter")
            .map_err(|error| Error::Invalid(format!("LensLibrary surface {label}: {error}")))?;
        let semi_diameter_mm = (diameter_mm.is_finite() && diameter_mm > 0.0).then_some(diameter_mm / 2.0);
        let even_terms = if surface_type == "EVENASPH" {
            let mut terms = Vec::new();
            if let Some(entries) = detail_coefficients.get(label) {
                let max_exponent = entries
                    .iter()
                    .filter(|(exponent, _)| *exponent >= 2 && exponent % 2 == 0)
                    .map(|(exponent, _)| *exponent)
                    .max()
                    .unwrap_or(2);
                terms.resize(max_exponent / 2, 0.0);
                for (exponent, value) in entries {
                    if *exponent >= 2 && exponent % 2 == 0 {
                        terms[(exponent - 2) / 2] = *value;
                    }
                }
                while terms.last().is_some_and(|value| *value == 0.0) {
                    terms.pop();
                }
            }
            terms
        } else {
            Vec::new()
        };
        let glass_token = glass_token.trim();
        let mut mirror = false;
        let glass_key = if glass_token.is_empty() {
            None
        } else if glass_token.eq_ignore_ascii_case("MIRROR") {
            mirror = true;
            None
        } else if glass_token.contains(',') {
            let mut parts = glass_token.split(',');
            let nd: f64 = parts
                .next()
                .and_then(|value| value.trim().parse().ok())
                .ok_or_else(|| Error::Invalid(format!("LensLibrary surface {label}: glass `{glass_token}`")))?;
            let vd: f64 = parts
                .next()
                .and_then(|value| value.trim().parse().ok())
                .ok_or_else(|| Error::Invalid(format!("LensLibrary surface {label}: glass `{glass_token}`")))?;
            let name = synthetic_glass_name(nd, vd);
            if local.get(&name).is_none() {
                let material = model_material(&name, nd, vd)?;
                insert_material(&mut local, &name, material);
            }
            Some(name)
        } else if glass_token.eq_ignore_ascii_case("air") || glass_token.eq_ignore_ascii_case("vacuum") {
            None
        } else {
            let (key, material) = canonical_catalogue_material(catalogue, glass_token)?;
            insert_material(&mut local, &key, material);
            Some(key)
        };
        pending_rows.push(PendingRow {
            radius_mm,
            thickness_mm,
            conic_constant,
            semi_diameter_mm,
            even_terms,
            glass: glass_key,
            mirror,
            stop: label == "STO",
        });
        let _ = &mut findings;
    }

    if pending_rows.is_empty() {
        return Err(Error::Unsupported(
            "LensLibrary summary contains no optical rows".to_string(),
        ));
    }
    for (index, pending) in pending_rows.iter().enumerate() {
        let mut row = Row::new(pending.radius_mm, pending.thickness_mm).conic(pending.conic_constant);
        if !pending.even_terms.is_empty() {
            row = row.even_asphere(pending.even_terms.clone());
        }
        if pending.mirror {
            row = row.mirror();
        } else if let Some(glass) = &pending.glass {
            row = row.glass(glass.clone());
        }
        if let Some(semi) = pending.semi_diameter_mm {
            row = row.semi_diameter(semi);
        }
        if pending.stop {
            stop_row_index = Some(index);
        }
        builder = builder.row(row);
    }
    builder = builder.with_conjugate(conjugate);
    if let Some(stop) = stop_row_index {
        builder = builder.with_stop(stop);
    }
    let system = builder.build(&local)?;
    let reference_wavelength_nm = lines
        .iter()
        .find(|line| line.contains("Primary Wavelength") && line.contains(':'))
        .and_then(|line| line.split(':').nth(1))
        .and_then(|rest| rest.split_whitespace().next())
        .and_then(|value| value.parse::<f64>().ok())
        .map(|micrometres| micrometres * 1000.0);
    Ok(Prescription {
        system,
        reference_wavelength_nm,
        findings,
        warnings: Vec::new(),
    })
}

// ---- lensed rig JSON ----------------------------------------------------------------------

/// Parse a `lensed` rig JSON document.
///
/// `lensed` surfaces list `sphere`, `flat`, `stop` and `asphere` types; `coefficients` are
/// `[A4, A6, ...]` and are shifted behind a leading r² zero for the sequential row model.
/// `cylinder` (anamorphic) and `oddCoefficients` are refused because the sequential row bridge
/// carries only rotationally symmetric even aspheres.
///
/// # Errors
/// Returns an error for malformed JSON/fields, an unsupported surface type, an unknown glass or
/// a builder refusal.
pub fn parse_lensed(text: &str, catalogue: &MaterialLibrary) -> Result<Prescription> {
    let root: Value = serde_json::from_str(text).map_err(|error| Error::Invalid(format!("lensed JSON: {error}")))?;
    let surfaces = root
        .get("lens")
        .and_then(|lens| lens.get("surfaces"))
        .and_then(Value::as_array)
        .ok_or_else(|| Error::Invalid("lensed rig has no lens.surfaces array".to_string()))?;
    if surfaces.is_empty() {
        return Err(Error::Invalid("lensed rig has no surfaces".to_string()));
    }
    let mut local = MaterialLibrary::new();
    let mut rows = Vec::with_capacity(surfaces.len());
    let mut stop_index = None;
    let mut findings = Vec::new();
    let mut coating_count = 0usize;

    for (index, surface) in surfaces.iter().enumerate() {
        let surface_type = surface
            .get("type")
            .and_then(Value::as_str)
            .ok_or_else(|| Error::Invalid(format!("lensed surface {index}: missing type")))?;
        match surface_type {
            "sphere" | "flat" | "asphere" | "stop" => {}
            "cylinder" | "biconic" | "toric" => {
                return Err(Error::Unsupported(format!(
                    "lensed surface {index}: `{surface_type}` is not rotationally symmetric and has \
                     no sequential Format 1 row"
                )));
            }
            other => {
                return Err(Error::Unsupported(format!(
                    "lensed surface {index}: type `{other}` is not supported"
                )));
            }
        }
        if let Some(odd) = surface.get("oddCoefficients").and_then(Value::as_array)
            && !odd.is_empty()
        {
            return Err(Error::Unsupported(format!(
                "lensed surface {index}: odd aspheric terms are not supported by the sequential row \
                 builder"
            )));
        }
        let mut radius_mm = opt_f64(surface, "radius").unwrap_or(0.0);
        if surface_type == "flat" {
            radius_mm = 0.0;
        }
        if !radius_mm.is_finite() {
            return Err(Error::Invalid(format!("lensed surface {index}: radius is not finite")));
        }
        let thickness_mm = required_f64(surface, "thickness", &format!("lensed surface {index}"))?;
        let conic = opt_f64(surface, "conic").unwrap_or(0.0);
        let a2 = opt_f64(surface, "a2").unwrap_or(0.0);
        let mut even_terms = vec![a2];
        if let Some(coefficients) = surface.get("coefficients").and_then(Value::as_array) {
            for coefficient in coefficients {
                let value = value_f64(coefficient)
                    .ok_or_else(|| Error::Invalid(format!("lensed surface {index}: bad asphere coefficient")))?;
                even_terms.push(value);
            }
        }
        while even_terms.len() > 1 && even_terms.last().is_some_and(|value| *value == 0.0) {
            even_terms.pop();
        }
        if even_terms.len() == 1 && even_terms[0] == 0.0 {
            even_terms.clear();
        }
        let semi_diameter_mm = opt_f64(surface, "semiDiameter").filter(|value| *value > 0.0);
        let mut mirror = false;
        let glass_key = match surface.get("glass") {
            Some(Value::String(name)) => {
                let name = name.trim();
                if name.is_empty() || name.eq_ignore_ascii_case("air") || name.eq_ignore_ascii_case("vacuum") {
                    None
                } else if name.eq_ignore_ascii_case("MIRROR") {
                    mirror = true;
                    None
                } else {
                    let (key, material) = canonical_catalogue_material(catalogue, name)?;
                    insert_material(&mut local, &key, material);
                    Some(key)
                }
            }
            Some(Value::Object(glass)) => {
                let nd = glass
                    .get("n")
                    .and_then(value_f64)
                    .or_else(|| glass.get("nd").and_then(value_f64))
                    .ok_or_else(|| Error::Invalid(format!("lensed surface {index}: glass object has no n")))?;
                let vd = glass
                    .get("v")
                    .and_then(value_f64)
                    .or_else(|| glass.get("vd").and_then(value_f64));
                if let Some(vd) = vd {
                    let name = synthetic_glass_name(nd, vd);
                    if local.get(&name).is_none() {
                        let material = model_material(&name, nd, vd)?;
                        insert_material(&mut local, &name, material);
                    }
                    Some(name)
                } else {
                    let name = format!("constant(nd={nd:.6})");
                    if local.get(&name).is_none() {
                        insert_material(&mut local, &name, Arc::new(Constant::real(name.clone(), nd)));
                    }
                    Some(name)
                }
            }
            Some(Value::Null) | None => None,
            Some(other) => {
                return Err(Error::Invalid(format!(
                    "lensed surface {index}: glass must be a name or object, got {other}"
                )));
            }
        };
        match surface.get("coating") {
            Some(Value::Object(coating)) => {
                let kind = coating.get("type").and_then(Value::as_str).unwrap_or("none");
                if kind != "none" {
                    coating_count += 1;
                }
            }
            Some(Value::String(name)) if !name.eq_ignore_ascii_case("none") => coating_count += 1,
            _ => {}
        }
        let mut row = Row::new(radius_mm, thickness_mm).conic(conic);
        if !even_terms.is_empty() {
            row = row.even_asphere(even_terms);
        }
        if mirror {
            row = row.mirror();
        } else if let Some(glass) = glass_key {
            row = row.glass(glass);
        }
        if let Some(semi) = semi_diameter_mm {
            row = row.semi_diameter(semi);
        }
        if surface_type == "stop" {
            stop_index = Some(rows.len());
        }
        rows.push(row);
    }
    if coating_count > 0 {
        findings.push(format!(
            "{coating_count} lensed source coating assignment(s) are not carried; Format 1 version 1 \
             leaves coatings off the surface stack"
        ));
    }
    let mut builder = SystemBuilder::new();
    for row in rows {
        builder = builder.row(row);
    }
    if let Some(stop) = stop_index {
        builder = builder.with_stop(stop);
    }
    let system = builder.build(&local)?;
    Ok(Prescription {
        system,
        reference_wavelength_nm: Some(DEFAULT_REFERENCE_WAVELENGTH_NM),
        findings,
        warnings: Vec::new(),
    })
}

// ---- os-optics-lens native projects -------------------------------------------------------

/// A material whose inner model gives a vacuum index but whose catalogue value should be
/// relative to air (the `os-optics-lens` synthetic `M-nd-vd` models).
#[derive(Debug)]
struct AirScaledMaterial {
    inner: Arc<dyn Material>,
    name: String,
    environment: Environment,
}

impl Material for AirScaledMaterial {
    fn nk(&self, wavelength_nm: f64) -> Index {
        let index = self.inner.nk(wavelength_nm);
        let air_index = air::air_index(wavelength_nm, &self.environment);
        if air_index.is_finite() && air_index > 0.0 {
            Index::new(index.re / air_index, index.im / air_index)
        } else {
            index
        }
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn validity_nm(&self) -> Option<(f64, f64)> {
        self.inner.validity_nm()
    }
}

fn printed_nd_from(id: &str, basis: &str) -> Option<f64> {
    if let Some(rest) = id.strip_prefix("M-")
        && let Some(first) = rest.split('-').next()
        && let Ok(value) = first.parse::<f64>()
    {
        return Some(value);
    }
    let tokens: Vec<&str> = basis.split_whitespace().collect();
    for (index, token) in tokens.iter().enumerate() {
        let lower = token.to_ascii_lowercase();
        if lower.starts_with("nd=") && lower.len() > 3 {
            if let Ok(value) = lower[3..]
                .trim_matches(|c: char| !c.is_ascii_digit() && c != '.')
                .parse()
            {
                return Some(value);
            }
        } else if (lower == "nd" || lower == "nd=")
            && let Some(next) = tokens.get(index + 1)
            && let Ok(value) = next
                .trim_matches(|c: char| !c.is_ascii_digit() && c != '.')
                .parse::<f64>()
        {
            return Some(value);
        }
    }
    None
}

fn validity_of(material: &Value) -> Option<(f64, f64)> {
    let band = material.get("valid_band_nm")?;
    let lo = opt_f64(band, "min_nm")?;
    let hi = opt_f64(band, "max_nm")?;
    (lo.is_finite() && hi.is_finite() && lo > 0.0 && hi > 0.0).then_some((lo, hi))
}

fn parse_os_material(material: &Value) -> Result<Arc<dyn Material>> {
    let id = material
        .get("material_id")
        .and_then(Value::as_str)
        .ok_or_else(|| Error::Invalid("os-optics material has no material_id".to_string()))?
        .to_string();
    let basis = material.get("basis").and_then(Value::as_str).unwrap_or("");
    let dispersion = material
        .get("dispersion")
        .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}` has no dispersion")))?;
    let kind = dispersion
        .get("kind")
        .and_then(Value::as_str)
        .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}` has no dispersion.kind")))?;
    let validity = validity_of(material);
    let index_reference = material.get("index_reference");
    let relative_to_air = index_reference
        .and_then(|reference| reference.get("index"))
        .and_then(Value::as_str)
        == Some("RELATIVE_TO_AIR");

    let arc: Arc<dyn Material> = match kind {
        "SELLMEIER" => {
            let b_values = dispersion
                .get("b")
                .and_then(Value::as_array)
                .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: SELLMEIER needs b")))?;
            let c_values = dispersion
                .get("c_um2")
                .and_then(Value::as_array)
                .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: SELLMEIER needs c_um2")))?;
            if b_values.len() != c_values.len() || b_values.is_empty() {
                return Err(Error::Invalid(format!(
                    "os-optics material `{id}`: Sellmeier b and c_um2 lengths differ"
                )));
            }
            let mut model = SellmeierN::new();
            for (b, c) in b_values.iter().zip(c_values) {
                let b = value_f64(b).ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: bad b")))?;
                let c = value_f64(c).ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: bad c_um2")))?;
                model = model.with_term(b, c);
            }
            let inner: Arc<dyn Material> = Arc::new(NavetteMaterial::new(id.clone(), model));
            let divide_by_air = if relative_to_air {
                false
            } else if index_reference.is_none() {
                if let Some(printed_nd) = printed_nd_from(&id, basis) {
                    let d = inner.n(lines::D);
                    let air_index = air::air_index(lines::D, &Environment::GLASS_REFERENCE);
                    d.is_finite()
                        && air_index.is_finite()
                        && air_index > 0.0
                        && ((d / air_index) - printed_nd).abs() < (d - printed_nd).abs()
                } else {
                    false
                }
            } else {
                false
            };
            if divide_by_air {
                Arc::new(AirScaledMaterial {
                    inner,
                    name: id.clone(),
                    environment: Environment::GLASS_REFERENCE,
                })
            } else {
                inner
            }
        }
        "POWER_SERIES" => {
            let coefficients = dispersion
                .get("coefficients")
                .and_then(Value::as_array)
                .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: POWER_SERIES needs coefficients")))?;
            let exponents = dispersion
                .get("exponents")
                .and_then(Value::as_array)
                .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: POWER_SERIES needs exponents")))?;
            if coefficients.len() != exponents.len() {
                return Err(Error::Invalid(format!(
                    "os-optics material `{id}`: power-series coefficient/exponent counts differ"
                )));
            }
            let mut model = PowerSeries::new(false);
            for (coefficient, exponent) in coefficients.iter().zip(exponents) {
                let coefficient = value_f64(coefficient)
                    .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: bad coefficient")))?;
                let exponent = value_f64(exponent)
                    .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: bad exponent")))?;
                model = model.with_term(coefficient, exponent);
            }
            Arc::new(NavetteMaterial::new(id.clone(), model))
        }
        "CONSTANT_INDEX" => {
            let nd = dispersion
                .get("refractive_index")
                .and_then(value_f64)
                .ok_or_else(|| Error::Invalid(format!("os-optics material `{id}`: missing refractive_index")))?;
            Arc::new(Constant::real(id.clone(), nd))
        }
        other => {
            return Err(Error::Unsupported(format!(
                "os-optics material `{id}`: dispersion kind `{other}`"
            )));
        }
    };
    if let Some((lo, hi)) = validity {
        // Validity is checked only by `nk_checked`; the tracer's inner loop calls `nk`.
        let _ = (lo, hi);
    }
    Ok(arc)
}

#[derive(Debug)]
struct OsSurfaceEvent {
    vertex_mm: f64,
    radius_mm: f64,
    conic: f64,
    even_terms: Vec<f64>,
    semi_diameter_mm: Option<f64>,
    glass: Option<String>,
}

#[derive(Debug)]
enum OsEvent {
    Surface(OsSurfaceEvent),
    Stop { vertex_mm: f64, opening_radius_mm: f64 },
}

impl OsEvent {
    fn vertex(&self) -> f64 {
        match self {
            Self::Surface(surface) => surface.vertex_mm,
            Self::Stop { vertex_mm, .. } => *vertex_mm,
        }
    }
}

fn os_value_f64(value: Option<&Value>, context: &str) -> Result<f64> {
    match value {
        Some(value) => {
            if let Some(text) = value.as_str()
                && (text.eq_ignore_ascii_case("Infinity") || text.eq_ignore_ascii_case("infinite"))
            {
                return Err(Error::Invalid(format!("{context}: unexpected Infinity")));
            }
            value_f64(value).ok_or_else(|| Error::Invalid(format!("{context}: not numeric")))
        }
        None => Err(Error::Invalid(format!("{context}: missing"))),
    }
}

fn os_radius(surface: &Value, context: &str) -> Result<f64> {
    let Some(value) = surface.get("radius_mm") else {
        return Ok(0.0);
    };
    if let Some(text) = value.as_str()
        && (text.trim().is_empty()
            || text.eq_ignore_ascii_case("inf")
            || text.eq_ignore_ascii_case("infinity")
            || text.eq_ignore_ascii_case("infinite"))
    {
        return Ok(0.0);
    }
    let radius = value_f64(value).ok_or_else(|| Error::Invalid(format!("{context}: bad radius_mm")))?;
    Ok(if radius.is_finite() { radius } else { 0.0 })
}

fn os_surface_event(
    surface: &Value,
    vertex_z_mm: f64,
    media: &[Value],
    surface_index: usize,
    context: &str,
) -> Result<OsSurfaceEvent> {
    let radius_mm = os_radius(surface, context)?;
    let conic = opt_f64(surface, "conic").unwrap_or(0.0);
    let mut even_terms = Vec::new();
    if let Some(coefficients) = surface.get("aspheric_coefficients").and_then(Value::as_array) {
        // os-optics records say `a4..a18`; the row model expects `[A2, A4, ...]`.
        even_terms.push(0.0);
        for coefficient in coefficients {
            let value =
                value_f64(coefficient).ok_or_else(|| Error::Invalid(format!("{context}: bad aspheric coefficient")))?;
            even_terms.push(value);
        }
        while even_terms.last().is_some_and(|value| *value == 0.0) {
            even_terms.pop();
        }
        if even_terms.is_empty() {
            even_terms.clear();
        }
    }
    let semi_diameter_mm = opt_f64(surface, "clear_radius_mm").filter(|value| *value > 0.0);
    let glass = media.get(surface_index).and_then(|value| {
        value.as_str().and_then(|name| {
            let name = name.trim();
            if name.is_empty() || name.eq_ignore_ascii_case("air") || name.eq_ignore_ascii_case("vacuum") {
                None
            } else {
                Some(name.to_string())
            }
        })
    });
    Ok(OsSurfaceEvent {
        vertex_mm: vertex_z_mm,
        radius_mm,
        conic,
        even_terms,
        semi_diameter_mm,
        glass,
    })
}

fn os_stop_event(model: &Value, base_vertex: f64, context: &str) -> Result<OsEvent> {
    let plane_z = opt_f64(model, "plane_z_mm").unwrap_or(0.0);
    let opening_radius_mm = os_value_f64(model.get("opening_radius_mm"), context)?;
    Ok(OsEvent::Stop {
        vertex_mm: base_vertex + plane_z,
        opening_radius_mm,
    })
}

fn quaternion_approx(quaternion: &[f64], expected: [f64; 4], tolerance: f64) -> bool {
    quaternion.len() == 4
        && quaternion
            .iter()
            .zip(expected)
            .all(|(value, expected)| (value - expected).abs() <= tolerance)
}

/// Parse an `os-optics-lens` native `project.json`, optionally with its sibling `record.json`
/// for the reference wavelength.
///
/// A compound model's members are placed along local z and concatenated with their air gaps; a
/// project without a compound places separate lens parts along global x with the standard
/// `[0.5, 0.5, 0.5, 0.5]` quaternion mapping local z to +x. Clear radii become semi-diameters,
/// `aspheric_coefficients` are shifted behind a zero r² term, and `APERTURE_STOP` members become
/// standalone stop planes.
///
/// # Errors
/// Returns an error for unsupported model/material kinds, inconsistent placements, malformed
/// numbers or builder refusals.
pub fn parse_os_optics(
    project_text: &str,
    record_text: Option<&str>,
    _catalogue: &MaterialLibrary,
) -> Result<Prescription> {
    let project: Value = serde_json::from_str(project_text)
        .map_err(|error| Error::Invalid(format!("os-optics project JSON: {error}")))?;
    let optical_models = project
        .get("optical_models")
        .and_then(Value::as_array)
        .ok_or_else(|| Error::Invalid("os-optics project has no optical_models".to_string()))?;
    let model_map: BTreeMap<String, &Value> = optical_models
        .iter()
        .filter_map(|entry| {
            let id = entry.get("model_id").and_then(Value::as_str)?;
            Some((id.to_string(), entry))
        })
        .collect();
    let material_map: BTreeMap<String, &Value> = project
        .get("model_materials")
        .and_then(Value::as_array)
        .map(|materials| {
            materials
                .iter()
                .filter_map(|entry| {
                    let id = entry.get("material_id").and_then(Value::as_str)?;
                    Some((id.to_string(), entry))
                })
                .collect()
        })
        .unwrap_or_default();

    let mut events: Vec<OsEvent> = Vec::new();
    let compound = optical_models
        .iter()
        .find(|entry| entry.pointer("/model/model_kind").and_then(Value::as_str) == Some("COMPOUND"));
    if let Some(compound) = compound {
        let members = compound
            .pointer("/model/members")
            .and_then(Value::as_array)
            .ok_or_else(|| Error::Invalid("os-optics compound model has no members".to_string()))?;
        let mut ordered: Vec<(&str, f64, Option<f64>)> = Vec::new();
        for member in members {
            let member_id = member.get("member_id").and_then(Value::as_str).unwrap_or("");
            let model_id = member
                .get("model_id")
                .and_then(Value::as_str)
                .ok_or_else(|| Error::Invalid(format!("os-optics member `{member_id}` has no model_id")))?;
            let pose = member
                .get("pose")
                .ok_or_else(|| Error::Invalid(format!("os-optics member `{member_id}` has no pose")))?;
            let position = pose
                .get("position_mm")
                .and_then(Value::as_array)
                .map(|values| values.iter().filter_map(value_f64).collect::<Vec<_>>())
                .unwrap_or_default();
            if position.len() != 3 {
                return Err(Error::Invalid(format!(
                    "os-optics member `{member_id}` pose.position_mm is not length 3"
                )));
            }
            if let Some(quaternion) = pose.get("quaternion_wxyz").and_then(Value::as_array) {
                let quaternion: Vec<f64> = quaternion.iter().filter_map(value_f64).collect();
                if !quaternion_approx(&quaternion, [1.0, 0.0, 0.0, 0.0], 1e-6) {
                    return Err(Error::Unsupported(format!(
                        "os-optics member `{member_id}` is rotated away from identity (quaternion \
                         {quaternion:?})"
                    )));
                }
            }
            let plane_offset = pose
                .get("plane_z_mm")
                .and_then(value_f64)
                .or_else(|| member.get("plane_z_mm").and_then(value_f64));
            let _ = plane_offset;
            ordered.push((model_id, position[2], None));
        }
        ordered.sort_by(|a, b| a.1.total_cmp(&b.1));
        for (model_id, base_vertex, _) in ordered {
            let Some(model_entry) = model_map.get(model_id) else {
                return Err(Error::Invalid(format!(
                    "os-optics compound references missing model `{model_id}`"
                )));
            };
            let model = model_entry
                .get("model")
                .ok_or_else(|| Error::Invalid(format!("os-optics model `{model_id}` has no model body")))?;
            let kind = model.get("model_kind").and_then(Value::as_str).unwrap_or("");
            match kind {
                "SURFACE_SEQUENCE" => {
                    let surfaces = model
                        .get("surfaces")
                        .and_then(Value::as_array)
                        .ok_or_else(|| Error::Invalid(format!("os-optics model `{model_id}` has no surfaces")))?;
                    let media = model
                        .get("media")
                        .and_then(Value::as_array)
                        .cloned()
                        .unwrap_or_default();
                    for (surface_index, surface) in surfaces.iter().enumerate() {
                        let local_z = opt_f64(surface, "vertex_z_mm").ok_or_else(|| {
                            Error::Invalid(format!(
                                "os-optics model `{model_id}` surface {surface_index}: no vertex_z_mm"
                            ))
                        })?;
                        let event = os_surface_event(
                            surface,
                            base_vertex + local_z,
                            &media,
                            surface_index,
                            &format!("os-optics model `{model_id}` surface {surface_index}"),
                        )?;
                        events.push(OsEvent::Surface(event));
                    }
                }
                "APERTURE_STOP" => {
                    events.push(os_stop_event(
                        model,
                        base_vertex,
                        &format!("os-optics model `{model_id}` stop"),
                    )?);
                }
                other => {
                    return Err(Error::Unsupported(format!(
                        "os-optics compound member `{model_id}` has model kind `{other}`"
                    )));
                }
            }
        }
    } else {
        let components = project
            .get("components")
            .and_then(Value::as_array)
            .ok_or_else(|| Error::Invalid("os-optics project has no components".to_string()))?;
        for component in components {
            let role = component.get("optical_role").and_then(Value::as_str).unwrap_or("");
            if role == "source" || role == "detector" || role == "sensor" {
                continue;
            }
            let component_id = component
                .get("instance_id")
                .and_then(Value::as_str)
                .unwrap_or("component");
            let Some(model_id) = component.get("optical_model_id").and_then(Value::as_str) else {
                continue;
            };
            let pose = component
                .get("nominal_pose")
                .ok_or_else(|| Error::Invalid(format!("os-optics component `{component_id}` has no nominal_pose")))?;
            let quaternion: Vec<f64> = pose
                .get("quaternion_wxyz")
                .and_then(Value::as_array)
                .map(|values| values.iter().filter_map(value_f64).collect())
                .unwrap_or_default();
            if !quaternion_approx(&quaternion, [0.5, 0.5, 0.5, 0.5], 1e-6) {
                return Err(Error::Unsupported(format!(
                    "os-optics component `{component_id}` does not use the native [0.5,0.5,0.5,0.5] \
                     z-to-x frame (quaternion {quaternion:?})"
                )));
            }
            let position = pose
                .get("position_mm")
                .and_then(Value::as_array)
                .map(|values| values.iter().filter_map(value_f64).collect::<Vec<_>>())
                .unwrap_or_default();
            if position.len() != 3 {
                return Err(Error::Invalid(format!(
                    "os-optics component `{component_id}` pose.position_mm is not length 3"
                )));
            }
            let base_x = position[0];
            let Some(model_entry) = model_map.get(model_id) else {
                return Err(Error::Invalid(format!(
                    "os-optics component `{component_id}` references missing model `{model_id}`"
                )));
            };
            let model = model_entry
                .get("model")
                .ok_or_else(|| Error::Invalid(format!("os-optics model `{model_id}` has no model body")))?;
            let kind = model.get("model_kind").and_then(Value::as_str).unwrap_or("");
            match kind {
                "SURFACE_SEQUENCE" => {
                    let surfaces = model
                        .get("surfaces")
                        .and_then(Value::as_array)
                        .ok_or_else(|| Error::Invalid(format!("os-optics model `{model_id}` has no surfaces")))?;
                    let media = model
                        .get("media")
                        .and_then(Value::as_array)
                        .cloned()
                        .unwrap_or_default();
                    for (surface_index, surface) in surfaces.iter().enumerate() {
                        let local_z = opt_f64(surface, "vertex_z_mm").ok_or_else(|| {
                            Error::Invalid(format!(
                                "os-optics model `{model_id}` surface {surface_index}: no vertex_z_mm"
                            ))
                        })?;
                        let event = os_surface_event(
                            surface,
                            base_x + local_z,
                            &media,
                            surface_index,
                            &format!("os-optics model `{model_id}` surface {surface_index}"),
                        )?;
                        events.push(OsEvent::Surface(event));
                    }
                }
                "APERTURE_STOP" => {
                    events.push(os_stop_event(
                        model,
                        base_x,
                        &format!("os-optics model `{model_id}` stop"),
                    )?);
                }
                other => {
                    return Err(Error::Unsupported(format!(
                        "os-optics component `{component_id}` model `{model_id}` has kind `{other}`"
                    )));
                }
            }
        }
    }

    if events.is_empty() {
        return Err(Error::Unsupported(
            "os-optics project has no optical surface events".to_string(),
        ));
    }
    events.sort_by(|a, b| a.vertex().total_cmp(&b.vertex()));

    let mut used_glasses: BTreeSet<String> = BTreeSet::new();
    for event in &events {
        if let OsEvent::Surface(surface) = event
            && let Some(glass) = &surface.glass
        {
            used_glasses.insert(glass.clone());
        }
    }
    let mut local = MaterialLibrary::new();
    for glass in &used_glasses {
        let Some(material) = material_map.get(glass) else {
            return Err(Error::Invalid(format!(
                "os-optics project uses glass `{glass}`, which is not in model_materials"
            )));
        };
        let parsed = parse_os_material(material)?;
        insert_material(&mut local, glass, parsed);
    }

    let mut builder = SystemBuilder::new();
    let mut stop_row_index = None;
    for (index, event) in events.iter().enumerate() {
        let vertex = event.vertex();
        let next = events.get(index + 1).map(|next| next.vertex()).unwrap_or(vertex);
        let thickness = next - vertex;
        if thickness < -1e-7 {
            return Err(Error::Invalid(format!(
                "os-optics vertex order is not monotonic at {vertex} mm (next {next} mm)"
            )));
        }
        let thickness = thickness.max(0.0);
        match event {
            OsEvent::Surface(surface) => {
                let mut row = Row::new(surface.radius_mm, thickness).conic(surface.conic);
                if !surface.even_terms.is_empty() {
                    row = row.even_asphere(surface.even_terms.clone());
                }
                if let Some(glass) = &surface.glass {
                    row = row.glass(glass.clone());
                }
                if let Some(semi) = surface.semi_diameter_mm {
                    row = row.semi_diameter(semi);
                }
                builder = builder.row(row);
            }
            OsEvent::Stop { opening_radius_mm, .. } => {
                let mut row = Row::new(0.0, thickness);
                if opening_radius_mm.is_finite() && *opening_radius_mm > 0.0 {
                    row = row.semi_diameter(*opening_radius_mm);
                }
                if stop_row_index.is_none() {
                    stop_row_index = Some(index);
                }
                builder = builder.row(row);
            }
        }
    }
    if let Some(stop) = stop_row_index {
        builder = builder.with_stop(stop);
    }
    let system = builder.build(&local)?;
    let reference_wavelength_nm = record_text.and_then(|text| {
        let record: Value = serde_json::from_str(text).ok()?;
        record
            .pointer("/spectrum/primary_wavelength_nm")
            .and_then(value_f64)
            .or_else(|| {
                record
                    .pointer("/spectrum/sampling_wavelengths_nm/0")
                    .and_then(value_f64)
            })
    });
    Ok(Prescription {
        system,
        reference_wavelength_nm,
        findings: Vec::new(),
        warnings: Vec::new(),
    })
}

/// Parse an `os-optics-lens` project from disk, reading the sibling `record.json` when present.
///
/// # Errors
/// As [`parse_os_optics`], plus file I/O errors.
pub fn parse_os_optics_files(project_path: &Path, catalogue: &MaterialLibrary) -> Result<Prescription> {
    let project_text = read_text(project_path)?;
    let record_path = project_path.with_file_name("record.json");
    let record_text = std::fs::read_to_string(&record_path).ok();
    let record_text = record_text.or_else(|| {
        std::fs::read(&record_path)
            .ok()
            .and_then(|bytes| taffeta_io::text::decode(&bytes).ok())
    });
    parse_os_optics(&project_text, record_text.as_deref(), catalogue)
}

// ---- dispatch -----------------------------------------------------------------------------

/// Convert one source file according to its source name and format.
///
/// # Errors
/// Returns the parser's error for unsupported or malformed input.
pub fn convert_design_file(
    source: &str,
    format: &str,
    path: &Path,
    catalogue: &MaterialLibrary,
) -> Result<Prescription> {
    match (source, format) {
        (_, "zmx") => parse_zmx_file(path, catalogue),
        ("LensLibrary", "txt") => {
            let text = read_text(path)?;
            parse_lenslibrary_txt(&text, catalogue)
        }
        ("OpticsDatabase", "optc") => {
            let text = read_text(path)?;
            parse_optc(&text, catalogue)
        }
        ("lensed", "lensed-rig-json") => {
            let text = read_text(path)?;
            parse_lensed(&text, catalogue)
        }
        ("os-optics-lens", "opensci-json") => parse_os_optics_files(path, catalogue),
        (source, format) => Err(Error::Unsupported(format!(
            "source `{source}` format `{format}` is not handled"
        ))),
    }
}
