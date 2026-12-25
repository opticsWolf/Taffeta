//! The published lenses and glasses the generators work from.

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use rayon::prelude::*;
use serde_json::Value;
use taffeta_core::material::{Abbe, Material, MaterialLibrary};
use taffeta_io::document::{AssemblyDocument, ComponentRef, GeometrySpec};
use taffeta_materials::glass_record::{GlassRecord, GlassStatus};
use taffeta_materials::{load_glass_dir, optical_material_library};

use super::patents::{self, Patent, PatentAge};
use crate::error::{Error, Result};

/// A lens of the library.
#[derive(Debug, Clone)]
pub struct LensEntry {
    /// Name of the lens.
    pub name: String,
    /// File below the lens directory.
    pub file: String,
    /// Category, such as `camera` or `eyepiece`.
    pub category: String,
    /// Designs of one family share this name: the positions of a zoom, or variants of one patent.
    pub family: Option<String>,
    /// Its patents, with their dates as far as known.
    pub patents: Vec<Patent>,
    /// Focal length at the d line, in mm.
    pub efl_mm: Option<f64>,
    /// Focal lengths across and along the picture of a lens with cylinders, in mm.
    pub efl_xy_mm: Option<[f64; 2]>,
    /// F-number the source states.
    pub f_number: Option<f64>,
    /// Half field the source states, in degrees.
    pub half_field_deg: Option<f64>,
    /// Whether the lens has aspheric surfaces.
    pub aspheric: bool,
    /// The zoom this lens is one position of; see [`LensLibrary::zooms`].
    pub zoom: Option<usize>,
    /// The lens itself.
    pub document: AssemblyDocument,
}

impl LensEntry {
    /// How old the newest listed patent is: whether the lens may be protected.
    #[must_use]
    pub fn patent_age(&self) -> PatentAge {
        patents::latest(&self.patents)
    }

    /// How old the first listed patent is: about when the lens was designed.
    #[must_use]
    pub fn design_age(&self) -> PatentAge {
        patents::first(&self.patents)
    }
}

/// The lens catalogue, read into memory.
#[derive(Debug, Clone, Default)]
pub struct LensLibrary {
    entries: Vec<LensEntry>,
    zooms: Vec<Vec<usize>>,
}

/// Two positions of a zoom differ at least this much in focal length; less is focusing.
const ZOOM_RATIO: f64 = 1.15;

impl LensLibrary {
    /// Reads the catalogue in `directory`, the one that holds `index.json`.
    ///
    /// # Errors
    /// [`Error::Io`] for a file that cannot be read, [`Error::InvalidParameter`] for one that is not
    /// a lens.
    pub fn open(directory: &Path) -> Result<Self> {
        let index = read(&directory.join("index.json"))?;
        let index: Value = serde_json::from_str(&index).map_err(|error| not_a_lens("index.json", &error))?;
        let rows = index["lenses"]
            .as_array()
            .ok_or_else(|| Error::InvalidParameter("index.json lists no lenses".to_string()))?;
        let mut entries = rows
            .par_iter()
            .map(|row| read_entry(directory, row))
            .collect::<Result<Vec<_>>>()?;

        // The positions of a zoom have the same surfaces and differ in the gaps between them.
        let mut groups: BTreeMap<(String, String), Vec<usize>> = BTreeMap::new();
        for (index, entry) in entries.iter().enumerate() {
            if let Some(family) = &entry.family
                && entry.efl_mm.is_some_and(|efl| efl > 0.0)
            {
                groups
                    .entry((family.clone(), surfaces_key(&entry.document)))
                    .or_default()
                    .push(index);
            }
        }
        let focal = |index: usize| entries[index].efl_mm.unwrap_or(0.0);
        let mut zooms = Vec::new();
        for mut members in groups.into_values() {
            members.sort_by(|&a, &b| focal(a).total_cmp(&focal(b)));
            if let [first, .., last] = members[..]
                && focal(last) > ZOOM_RATIO * focal(first)
            {
                zooms.push(members);
            }
        }
        for (zoom, members) in zooms.iter().enumerate() {
            for &member in members {
                entries[member].zoom = Some(zoom);
            }
        }
        Ok(Self { entries, zooms })
    }

    /// Every lens.
    #[must_use]
    pub fn entries(&self) -> &[LensEntry] {
        &self.entries
    }

    /// The zooms with two or more positions: indices into [`Self::entries`], short to long.
    #[must_use]
    pub fn zooms(&self) -> &[Vec<usize>] {
        &self.zooms
    }
}

fn read(path: &Path) -> Result<String> {
    std::fs::read_to_string(path).map_err(|error| Error::Io {
        path: path.display().to_string(),
        message: error.to_string(),
    })
}

fn not_a_lens(file: &str, error: &serde_json::Error) -> Error {
    Error::InvalidParameter(format!("{file} is not a lens file: {error}"))
}

fn read_entry(directory: &Path, row: &Value) -> Result<LensEntry> {
    let text = |key: &str| row[key].as_str().map(str::to_string);
    let file = text("file").ok_or_else(|| Error::InvalidParameter("a lens of index.json has no file".to_string()))?;
    let document: AssemblyDocument =
        serde_json::from_str(&read(&directory.join(&file))?).map_err(|error| not_a_lens(&file, &error))?;
    let list = |key: &str| -> Vec<String> {
        let values = row[key].as_array().into_iter().flatten();
        values.filter_map(Value::as_str).map(str::to_string).collect()
    };
    let mut patents = list("patents");
    patents.extend(list("other_patents"));
    let dates = &row["patent_dates"];
    let patents = patents
        .iter()
        .map(|number| Patent::new(number, &dates[number.as_str()]))
        .collect();
    let aspheric = surfaces(&document).any(|surface| match &surface.geometry {
        GeometrySpec::Plane => false,
        GeometrySpec::Conic { conic, .. } => *conic != 0.0,
        GeometrySpec::Biconic { conic_x, conic_y, .. } => *conic_x != 0.0 || *conic_y != 0.0,
        _ => true,
    });
    Ok(LensEntry {
        name: text("name").unwrap_or_else(|| file.clone()),
        category: text("category").unwrap_or_default(),
        family: text("family"),
        patents,
        efl_mm: row["efl_mm"].as_f64(),
        efl_xy_mm: row["efl_x_mm"]
            .as_f64()
            .zip(row["efl_y_mm"].as_f64())
            .map(|(x, y)| [x, y]),
        f_number: row["f_number"].as_f64(),
        half_field_deg: row["half_field_deg"].as_f64(),
        aspheric,
        zoom: None,
        document,
        file,
    })
}

fn surfaces(document: &AssemblyDocument) -> impl Iterator<Item = &taffeta_io::document::SurfaceSpec> {
    document
        .instances
        .iter()
        .filter_map(|instance| match &instance.component {
            ComponentRef::Inline { inline } => Some(&inline.surfaces),
            _ => None,
        })
        .flatten()
}

/// The curved surfaces of a lens as text: equal for the positions of one zoom.
fn surfaces_key(document: &AssemblyDocument) -> String {
    use std::fmt::Write as _;
    let mut key = String::new();
    for surface in surfaces(document) {
        let radius = match &surface.geometry {
            GeometrySpec::Conic { radius_mm, .. } | GeometrySpec::Asphere { radius_mm, .. } => *radius_mm,
            _ => continue,
        };
        let glass = surface.medium_after.as_ref().map_or("", |medium| medium.name());
        let _ = write!(key, "{radius:.4} {glass};");
    }
    key
}

/// A glass with the numbers a colour correction needs.
#[derive(Debug, Clone)]
pub struct Glass {
    /// Maker.
    pub vendor: String,
    /// The maker's name for it.
    pub name: String,
    /// Index at the d line.
    pub nd: f64,
    /// Abbe number at the d line.
    pub vd: f64,
    /// Relative partial dispersion of the g and F lines.
    pub partial_gf: f64,
    /// The dispersion model, the same instance the material library holds.
    pub material: Arc<dyn Material>,
    /// Whether it is a crystal, such as calcium fluoride, that a maker lists among its glasses.
    /// The searches leave crystals out unless asked.
    pub crystal: bool,
}

impl Glass {
    /// Maker and name, as in `OHARA S-FPL53`.
    #[must_use]
    pub fn label(&self) -> String {
        format!("{} {}", self.vendor, self.name)
    }

    /// Whether the name marks a grade for moulding, pressing, wafers or radiation, going by the prefixes and
    /// endings Schott and Hoya use. The searches prefer the standard glass where both fit.
    pub(super) fn is_special_grade(&self) -> bool {
        let name = self.name.as_str();
        ["M-", "MC-", "MP-", "P-"].iter().any(|prefix| name.starts_with(prefix))
            || ["-W", "-SG", "-SGP", "-M20"].iter().any(|ending| name.ends_with(ending))
            || name.contains('(')
            // Schott's glasses for radiation, such as BK7G18.
            || matches!(name.as_bytes(), [.., b'0'..=b'9', b'G', b'0'..=b'9', b'0'..=b'9'])
    }
}

/// Whether a maker lists a material for the infrared; most of these absorb blue light.
fn is_infrared(record: &GlassRecord) -> bool {
    record.availability.lists.iter().any(|list| {
        let list = list.to_ascii_lowercase();
        list.contains("infrared") || list.starts_with("ir ")
    })
}

/// Everything the generators draw on: lenses, glasses and materials.
#[derive(Debug, Clone)]
pub struct DesignLibrary {
    /// The published lenses.
    pub lenses: LensLibrary,
    /// Glasses the makers still offer, or whose catalogue does not say otherwise.
    pub glasses: Vec<Glass>,
    /// Every material by name, for building lens files.
    pub materials: MaterialLibrary,
}

impl DesignLibrary {
    /// Reads the lens catalogue and the glass catalogue.
    ///
    /// In a checkout of Taffeta these are `data/lenses` and `crates/taffeta-materials/data/glass`.
    ///
    /// # Errors
    /// The errors of [`LensLibrary::open`], and [`Error::Io`] when the glasses cannot be read.
    pub fn open(lens_directory: &Path, glass_directory: &Path) -> Result<Self> {
        let directory = load_glass_dir(glass_directory).map_err(|error| Error::Io {
            path: glass_directory.display().to_string(),
            message: error.to_string(),
        })?;
        let glasses = directory
            .records
            .iter()
            .filter(|record| record.availability.status != Some(GlassStatus::Obsolete))
            // RealView is sold as wafers for displays.
            .filter(|record| !is_infrared(record) && !record.name.starts_with("REALVIEW"))
            .filter_map(|record| {
                let found = directory.library.resolve(&record.name, &[&record.vendor])?;
                let material = Arc::clone(&found.winner.value);
                let abbe = Abbe::of(&*material);
                let (vd, partial_gf) = (abbe.vd(), abbe.partial_dispersion_gf());
                // Liquids, cements and semiconductors are no lens glasses.
                let usable = (1.4..2.2).contains(&abbe.n_d) && (15.0..100.0).contains(&vd) && partial_gf.is_finite();
                usable.then(|| Glass {
                    vendor: record.vendor.clone(),
                    name: record.name.clone(),
                    nd: abbe.n_d,
                    vd,
                    partial_gf,
                    material,
                    // Hikari's NICF and Schott's Lithotec CaF2.
                    crystal: record.name.starts_with("NICF") || record.name.contains("CAF2"),
                })
            })
            .collect();
        let mut materials = optical_material_library();
        materials.extend(directory.library);
        Ok(Self {
            lenses: LensLibrary::open(lens_directory)?,
            glasses,
            materials,
        })
    }

    /// The glass a maker sells under a name.
    ///
    /// # Errors
    /// [`Error::UnknownGlass`] when that maker has no such glass; a similar glass is never taken instead.
    pub fn glass(&self, vendor: &str, name: &str) -> Result<&Glass> {
        self.glasses
            .iter()
            .find(|glass| glass.vendor.eq_ignore_ascii_case(vendor) && glass.name.eq_ignore_ascii_case(name))
            .ok_or_else(|| Error::UnknownGlass {
                surface: 0,
                name: format!("{vendor} {name}"),
                suggestion: self.materials.closest_name(name).map(str::to_string),
            })
    }
}
