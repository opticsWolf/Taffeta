//! A finished design, and the search that makes designs out of catalogue lenses.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use serde_json::json;
use taffeta_core::material::{MaterialLibrary, lines};
use taffeta_io::document::{ApertureSpec, AssemblyDocument, ComponentRef, FrameSpec, ObjectSpec, ShapeSpec};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{Conjugate, Field, SequentialSystem};

use super::clear::{lacks_diameters, needed};
use super::library::{DesignLibrary, LensEntry};
use super::makers::use_preferred;
use super::patents::{Patent, PatentAge, Patents, listed};
use super::performance::{Mapping, Performance, Probe, evaluate, without_image};
use super::scale::scale_assembly;
use crate::document::assembly_system;
use crate::error::{Error, Result};
use crate::format1::{ExportOptions, export_system};

/// The catalogue lens a design was made from.
#[derive(Debug, Clone, PartialEq)]
pub struct Origin {
    /// Name of the lens.
    pub name: String,
    /// Its file below the lens directory.
    pub file: String,
    /// The factor its lengths were multiplied by.
    pub scale: f64,
    /// Its patents, with their dates.
    pub patents: Vec<Patent>,
    /// How old they are.
    pub patent_age: PatentAge,
}

/// A generated lens.
#[derive(Debug, Clone)]
pub struct Design {
    /// What it is.
    pub name: String,
    /// The catalogue lens it was scaled from; `None` for a calculated one.
    pub origin: Option<Origin>,
    /// The lens, with an image plane at best focus if that lies behind the last surface.
    pub system: SequentialSystem,
    /// Focal length at the d line, in mm: the vertical one of a lens with cylinders, infinite for a
    /// relay that takes parallel light to parallel light.
    pub efl_mm: f64,
    /// F-number for an object at infinity, or of the image of a relay.
    pub f_number: f64,
    /// First surface to image, or to the last surface if the image lies inside, in mm.
    pub length_mm: f64,
    /// Largest clear diameter, in mm.
    pub diameter_mm: f64,
    /// Number of lens elements, without a flat cover glass in front of the image.
    pub elements: usize,
    /// Traced performance.
    pub performance: Performance,
    /// Remarks, such as a patent that may still be in force.
    pub notes: Vec<String>,
    /// Last lens surface to the last surface of a cover glass behind it, in mm.
    cover_mm: f64,
    document: Option<AssemblyDocument>,
    probe: Probe,
}

impl Design {
    /// Measures a system and wraps it up as a design.
    ///
    /// # Errors
    /// The errors of [`evaluate`].
    pub fn measure(name: impl Into<String>, system: &SequentialSystem, probe: &Probe) -> Result<Self> {
        let performance = evaluate(system, probe)?;
        let mut system = without_image(system);
        let resolved = system.resolve()?;
        let paraxial = ParaxialSystem::new(&resolved, lines::D)?;
        // Mirrors turn the sign of the sequential focal length.
        let efl_mm = paraxial.efl_y().map_or(f64::INFINITY, f64::abs);
        let f_number = entrance_radius(&paraxial).map_or(f64::INFINITY, |radius| efl_mm / (2.0 * radius));
        let diameter_mm = 2.0 * system.semi_diameters_mm().into_iter().flatten().fold(0.0, f64::max);
        let cover = cover_glass(&system);
        let cover_mm = system.surfaces[cover - 1..]
            .iter()
            .map(|surface| surface.thickness_mm)
            .sum();
        let elements = system.surfaces[..cover]
            .iter()
            .filter(|surface| surface.medium_after.n(lines::D) > 1.01)
            .count();
        if performance.focus_mm >= 0.0 {
            system = system.with_image_plane(performance.focus_mm, None)?;
        }
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for surface in system.resolve()?.surfaces() {
            low = low.min(surface.vertex().z);
            high = high.max(surface.vertex().z);
        }
        Ok(Self {
            name: name.into(),
            origin: None,
            system,
            efl_mm,
            f_number,
            length_mm: high - low,
            diameter_mm,
            elements,
            performance,
            notes: Vec::new(),
            cover_mm,
            document: None,
            probe: probe.clone(),
        })
    }

    /// The catalogue lens as scaled; `None` for a calculated design.
    pub(super) fn source_document(&self) -> Option<&AssemblyDocument> {
        self.document.as_ref()
    }

    /// The same design from a changed document, traced again.
    pub(super) fn with_document(&self, library: &DesignLibrary, mut document: AssemblyDocument) -> Option<Self> {
        let built = assembly_system(&document, &|_| None, &library.materials).ok()?;
        let system = without_image(&built.system);
        let mut design = Self::measure(&self.name, &system, &self.probe).ok()?;
        place_image(&mut document, &system, &design)?;
        record_numbers(&mut document, &design);
        design.origin.clone_from(&self.origin);
        design.notes.clone_from(&self.notes);
        design.document = Some(document);
        Some(design)
    }

    /// Distance from the last surface to the image, in mm.
    #[must_use]
    pub fn back_focus_mm(&self) -> f64 {
        self.performance.focus_mm
    }

    /// Distance from the last lens to the image, in mm: the room for a mount, a mirror or a prism.
    ///
    /// Many patents list the flat cover glass of the sensor as the last surfaces. It is not counted as
    /// a lens here, whereas [`Self::back_focus_mm`] starts behind it.
    #[must_use]
    pub fn rear_space_mm(&self) -> f64 {
        self.cover_mm + self.back_focus_mm()
    }

    /// The design as a `taffeta.assembly/1` document with its parts embedded.
    ///
    /// # Errors
    /// The errors of [`export_system`].
    pub fn document(&self, materials: &MaterialLibrary) -> Result<AssemblyDocument> {
        if let Some(document) = &self.document {
            return Ok(document.clone());
        }
        let exported = export_system(&self.system, materials, &ExportOptions::new(&self.name))?;
        let mut document = exported.assembly.ok_or_else(|| {
            Error::InvalidParameter("a single part without an image plane is no assembly".to_string())
        })?;
        for instance in &mut document.instances {
            if let ComponentRef::Path { path } = &instance.component
                && let Some(part) = exported.components.iter().find(|part| part.file == *path)
            {
                instance.component = ComponentRef::Inline {
                    inline: Box::new(part.document.clone()),
                };
            }
        }
        Ok(document)
    }
}

/// Index of the first surface of the flat plates behind the last lens; the number of surfaces if there
/// are none, and never 0.
fn cover_glass(system: &SequentialSystem) -> usize {
    let radii = system.semi_diameters_mm();
    let surfaces = &system.surfaces;
    let flat = |index: usize| {
        let radius = radii.get(index).copied().flatten().unwrap_or(1.0);
        let shape = &surfaces[index].surface.geometry;
        [(radius, 0.0), (0.0, radius)]
            .iter()
            .all(|&(x, y)| shape.sag(x, y).is_some_and(|sag| sag.abs() < 1e-9))
    };
    let mut cover = surfaces.len();
    for index in (1..surfaces.len()).rev().take_while(|&index| flat(index)) {
        // A flat behind glass is the back of a lens or of the plate itself.
        if surfaces[index - 1].medium_after.n(lines::D) < 1.01 {
            cover = index;
        }
    }
    cover.max(1)
}

/// The semi-diameter of the beam that enters, along the vertical meridian if the two differ.
pub(super) fn entrance_radius(paraxial: &ParaxialSystem) -> Result<f64> {
    let stop = paraxial
        .stop_index()
        .ok_or_else(|| Error::InvalidParameter("the lens has no stop".to_string()))?;
    let height = paraxial
        .marginal_ray_y()
        .get(stop)
        .map(|state| state.0.abs())
        .filter(|height| *height > 1e-12)
        .ok_or_else(|| Error::InvalidParameter("no light through the front fills the stop".to_string()))?;
    Ok(paraxial.stop_radius()? / height)
}

/// Where the object is.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum ObjectAt {
    /// Far away: a landscape, the sky.
    #[default]
    Infinity,
    /// Close: the image is this many times the size of the object.
    Magnification(f64),
}

/// What a lens has to do, for any generator that starts from the catalogue.
///
/// Only the first three are targets the lens is scaled and stopped down to. The rest are limits;
/// `None` means no limit.
#[derive(Debug, Clone, PartialEq)]
pub struct Requirements {
    /// Focal length in mm.
    pub focal_length_mm: f64,
    /// F-number for an object at infinity.
    pub f_number: f64,
    /// By which fraction the real focal length and f-number may exceed the wanted ones where a lens
    /// needs it to cover the picture. Makers round what they print on a lens: a 24 mm f/2.8 often is a
    /// 24.7 mm f/2.9.
    pub marking_tolerance: f64,
    /// Half of the picture's diagonal field, in degrees.
    pub half_field_deg: f64,
    /// Where the object is.
    pub object: ObjectAt,
    /// How the image height should grow with the field.
    pub mapping: Mapping,
    /// Categories of the catalogue to start from.
    pub categories: Vec<String>,
    /// Smallest distance from the last lens to the image, in mm; a cover glass may lie between.
    pub min_back_focus_mm: Option<f64>,
    /// Greatest length from the first surface to the image, in mm.
    pub max_length_mm: Option<f64>,
    /// Largest clear diameter, in mm.
    pub max_diameter_mm: Option<f64>,
    /// Most lens elements.
    pub max_elements: Option<usize>,
    /// Whether aspheric surfaces are allowed.
    pub aspheres: bool,
    /// Largest distortion, in percent.
    pub max_distortion_percent: Option<f64>,
    /// Largest angle of the chief ray to the axis at the image, in degrees: small is telecentric.
    pub max_chief_angle_deg: Option<f64>,
    /// Smallest fraction of the light that must reach the corner of the picture.
    pub min_transmitted: f64,
    /// Which lenses are taken, by the age of their patents.
    pub patents: Patents,
    /// Whether a single position of a zoom may serve as a lens of fixed focal length.
    pub zoom_positions: bool,
    /// Whether glasses of other makers than Schott and Hoya, and glasses known only by their
    /// numbers, are exchanged for close ones of those two where the blur allows it.
    pub preferred_glasses: bool,
    /// Wavelengths in nm, the reference first.
    pub wavelengths_nm: Vec<f64>,
    /// Most designs to return.
    pub count: usize,
}

impl Requirements {
    /// Requirements without limits, for camera lenses.
    #[must_use]
    pub fn new(focal_length_mm: f64, f_number: f64, half_field_deg: f64) -> Self {
        Self {
            focal_length_mm,
            f_number,
            marking_tolerance: 0.0,
            half_field_deg,
            object: ObjectAt::Infinity,
            mapping: Mapping::Rectilinear,
            categories: vec!["camera".to_string()],
            min_back_focus_mm: None,
            max_length_mm: None,
            max_diameter_mm: None,
            max_elements: None,
            aspheres: true,
            max_distortion_percent: None,
            max_chief_angle_deg: None,
            min_transmitted: 0.3,
            patents: Patents::Expired,
            zoom_positions: false,
            preferred_glasses: true,
            wavelengths_nm: vec![lines::D, lines::F, lines::C],
            count: 5,
        }
    }

    /// The focal length at which a lens with this half field covers the picture: the wanted one if
    /// possible, a longer one within the tolerance, or none.
    pub(super) fn focal_for(&self, stated_field_deg: f64) -> Option<f64> {
        let reach = stated_field_deg / (1.0 - ROUNDING);
        if reach >= self.half_field_deg {
            return Some(self.focal_length_mm);
        }
        let height = |degrees: f64| match self.mapping {
            Mapping::Rectilinear => degrees.to_radians().tan(),
            Mapping::Equidistant => degrees.to_radians(),
        };
        let factor = height(self.half_field_deg) / height(reach);
        (factor <= 1.0 + self.marking_tolerance).then_some(factor * self.focal_length_mm)
    }

    /// The f-number for a lens that reaches `stated`: the wanted one if possible, `stated` within the
    /// tolerance, or none.
    pub(super) fn f_number_for(&self, stated: f64) -> Option<f64> {
        if stated <= self.f_number * (1.0 + ROUNDING) {
            return Some(self.f_number);
        }
        (stated <= self.f_number * (1.0 + self.marking_tolerance)).then_some(stated)
    }

    /// The same requirements with the focal length and f-number `entry` can really have.
    fn for_lens(&self, entry: &LensEntry) -> std::result::Result<Self, Reason> {
        let field = entry.half_field_deg.ok_or("source states no field")?;
        let mut real = self.clone();
        real.focal_length_mm = self.focal_for(field).ok_or("field too small")?;
        real.f_number = stated_f_number(entry)
            .and_then(|stated| self.f_number_for(stated))
            .ok_or("too slow")?;
        let shorter = self.focal_length_mm / real.focal_length_mm;
        real.half_field_deg = match self.mapping {
            Mapping::Rectilinear => (self.half_field_deg.to_radians().tan() * shorter).atan().to_degrees(),
            Mapping::Equidistant => self.half_field_deg * shorter,
        };
        Ok(real)
    }

    fn check(&self) -> Result<()> {
        let positive = |value: f64, what: &str| {
            if value.is_finite() && value > 0.0 {
                Ok(())
            } else {
                Err(Error::InvalidParameter(format!(
                    "the {what} must be positive, got {value}"
                )))
            }
        };
        positive(self.focal_length_mm, "focal length")?;
        positive(self.f_number, "f-number")?;
        positive(self.half_field_deg, "half field")?;
        if !(0.0..0.5).contains(&self.marking_tolerance) {
            return Err(Error::InvalidParameter(format!(
                "the marking tolerance must lie between 0 and 0.5, got {}",
                self.marking_tolerance
            )));
        }
        if self.half_field_deg >= 90.0 {
            return Err(Error::InvalidParameter(format!(
                "a half field of {}° reaches behind the lens; the ray launch covers less than 90°",
                self.half_field_deg
            )));
        }
        if let ObjectAt::Magnification(magnification) = self.object {
            positive(magnification, "magnification")?;
        }
        Ok(())
    }
}

/// The designs a search found, best first, and what became of the other lenses.
#[derive(Debug, Clone, Default)]
pub struct Selection {
    /// Designs that meet every requirement, smallest mean blur first; see also [`Patents::Modern`].
    pub designs: Vec<Design>,
    /// How many lenses failed, by reason.
    pub rejected: BTreeMap<String, usize>,
    /// When nothing was found: what the catalogue can do instead.
    pub nearest: Option<String>,
}

impl Selection {
    fn reject(&mut self, reason: &str) {
        *self.rejected.entry(reason.to_string()).or_default() += 1;
    }
}

/// Stated values are rounded, so a lens may miss a target by this fraction.
const ROUNDING: f64 = 0.02;

/// Scales every suitable catalogue lens to the requirements, traces it, and returns the best.
///
/// A lens qualifies only if its source states at least the wanted aperture and field: scaling keeps a
/// lens as good as it was, but does not make it faster or wider.
///
/// # Errors
/// [`Error::InvalidParameter`] for requirements that make no sense. Finding nothing is no error; see
/// [`Selection::nearest`].
pub fn select(library: &DesignLibrary, requirements: &Requirements) -> Result<Selection> {
    requirements.check()?;
    let mut selection = Selection::default();
    let pool: Vec<&LensEntry> = library
        .lenses
        .entries()
        .iter()
        .filter(|entry| requirements.categories.contains(&entry.category))
        .collect();
    let mut suitable = Vec::new();
    for entry in &pool {
        match suits(entry, requirements) {
            Ok(()) => suitable.push(*entry),
            Err(reason) => selection.reject(reason),
        }
    }
    let results: Vec<_> = suitable
        .par_iter()
        .map(|entry| (entry.family.clone(), adapt(library, entry, requirements)))
        .collect();
    let mut found = Vec::new();
    for (family, result) in results {
        match result.and_then(|design| within_limits(&design, requirements).map(|()| design)) {
            Ok(design) => found.push((family, design)),
            Err(reason) => selection.reject(reason),
        }
    }
    found.sort_by(|a, b| by_age_and_blur(requirements.patents, &a.1, &b.1));
    // The best member speaks for its family.
    let mut families = BTreeSet::new();
    for (family, design) in found {
        if selection.designs.len() >= requirements.count {
            break;
        }
        if family.is_none_or(|family| families.insert(family)) {
            selection.designs.push(design);
        }
    }
    if requirements.preferred_glasses {
        let limits = std::slice::from_ref(requirements);
        selection.designs = std::mem::take(&mut selection.designs)
            .into_par_iter()
            .flat_map_iter(|design| {
                let mut group = vec![design];
                use_preferred(library, &mut group, limits);
                group
            })
            .collect();
        selection
            .designs
            .sort_by(|a, b| by_age_and_blur(requirements.patents, a, b));
    }
    if selection.designs.is_empty() {
        selection.nearest = nearest(&pool, requirements);
    }
    Ok(selection)
}

/// The order of a result: the smallest blur first, but modern designs from 2007 on before older ones.
pub(super) fn by_age_and_blur(patents: Patents, a: &Design, b: &Design) -> Ordering {
    let rank = |design: &Design| design.origin.as_ref().map_or(0, |origin| patents.rank(&origin.patents));
    let blur = |design: &Design| design.performance.mean_spot_mm();
    rank(a).cmp(&rank(b)).then(blur(a).total_cmp(&blur(b)))
}

pub(super) type Reason = &'static str;

/// What the catalogue's own statements already rule out.
pub(super) fn suits(entry: &LensEntry, requirements: &Requirements) -> std::result::Result<(), Reason> {
    requirements.patents.admit(&entry.patents)?;
    if !requirements.zoom_positions && (entry.zoom.is_some() || entry.name.to_lowercase().contains("zoom")) {
        return Err("one position of a zoom");
    }
    if !requirements.aspheres && entry.aspheric {
        return Err("has aspheres");
    }
    if entry.efl_mm.is_none_or(|efl| efl <= 0.0) {
        return Err("no positive focal length");
    }
    let field = entry.half_field_deg.ok_or("source states no field")?;
    if requirements.focal_for(field).is_none() {
        return Err("field too small");
    }
    let f_number = stated_f_number(entry).ok_or("source states no f-number")?;
    if requirements.f_number_for(f_number).is_none() {
        return Err("too slow");
    }
    Ok(())
}

/// The f-number of the source, or for an eyepiece the one of its exit pupil.
pub(super) fn stated_f_number(entry: &LensEntry) -> Option<f64> {
    entry.f_number.or_else(|| {
        // An eyepiece is stored from the eye: its first surface is the pupil.
        if entry.category != "eyepiece" {
            return None;
        }
        let ComponentRef::Inline { inline } = &entry.document.instances.first()?.component else {
            return None;
        };
        let first = inline.surfaces.first().filter(|surface| surface.stop)?;
        match first.aperture.as_ref()?.outer.as_ref()? {
            ShapeSpec::Circle { radius_mm } => Some(entry.efl_mm? / (2.0 * radius_mm)),
            _ => None,
        }
    })
}

/// Scales, stops down, focuses and traces one lens.
fn adapt(
    library: &DesignLibrary,
    entry: &LensEntry,
    requirements: &Requirements,
) -> std::result::Result<Design, Reason> {
    let efl = entry.efl_mm.ok_or("no positive focal length")?;
    let real = requirements.for_lens(entry)?;
    adapt_scaled(library, entry, &real, real.focal_length_mm / efl, None)
}

/// [`adapt`] with a given scale, and with given fields instead of the half field if there are any.
pub(super) fn adapt_scaled(
    library: &DesignLibrary,
    entry: &LensEntry,
    requirements: &Requirements,
    scale: f64,
    given_fields: Option<&[Field]>,
) -> std::result::Result<Design, Reason> {
    const UNUSABLE: Reason = "cannot be traced";
    let mut document = scale_assembly(&entry.document, scale).map_err(|_| UNUSABLE)?;
    let build = |document: &AssemblyDocument| {
        assembly_system(document, &|_| None, &library.materials)
            .map(|built| without_image(&built.system))
            .map_err(|_| UNUSABLE)
    };
    let mut system = build(&document)?;
    if system.stop_index().is_none() {
        return Err("source marks no stop");
    }
    // A designer of a macro or projection lens may have stored it at its working distance.
    system = system.with_conjugate(Conjugate::Infinite);
    let paraxial = {
        let resolved = system.resolve().map_err(|_| UNUSABLE)?;
        ParaxialSystem::new(&resolved, lines::D).map_err(|_| UNUSABLE)?
    };
    let efl = paraxial.efl_y().ok_or(UNUSABLE)?;
    let entrance = entrance_radius(&paraxial).map_err(|_| UNUSABLE)?;
    let stop_radius = paraxial.stop_radius().map_err(|_| UNUSABLE)?;
    let stop_radius = stop_radius * efl.abs() / (2.0 * requirements.f_number * entrance);
    let undersized = lacks_diameters(&system, &paraxial).map_err(|_| UNUSABLE)?;
    set_stop(&mut document, stop_radius)?;

    // Even steps in the image.
    let field = |h: f64| match requirements.mapping {
        Mapping::Rectilinear => (h * requirements.half_field_deg.to_radians().tan()).atan().to_degrees(),
        Mapping::Equidistant => h * requirements.half_field_deg,
    };
    let mut fields = [0.0, 0.5, 0.7, 1.0].map(|h| Field::angle_y(field(h))).to_vec();
    if let ObjectAt::Magnification(magnification) = requirements.object {
        let matrix = paraxial.abcd().map_err(|_| UNUSABLE)?;
        // The image is inverted: 1/(C·s + D) = −m gives the object distance s.
        let distance_mm = (-1.0 / magnification - matrix[(1, 1)]) / matrix[(1, 0)];
        if distance_mm <= 0.0 {
            return Err("object would lie inside the lens");
        }
        let height = efl * requirements.half_field_deg.to_radians().tan() / magnification;
        fields = [0.0, 0.5, 0.7, 1.0].map(|h| Field::height(0.0, h * height)).to_vec();
        document.object.get_or_insert_with(ObjectSpec::default).distance_mm = Some(distance_mm);
    } else if let Some(object) = &mut document.object {
        object.distance_mm = None;
    }
    if let Some(given) = given_fields {
        fields = given.to_vec();
    }
    if undersized {
        set_clear_radii(library, &mut document, &fields).map_err(|_| UNUSABLE)?;
    }
    let mut system = build(&document)?;
    let probe = Probe::new(fields.clone())
        .wavelengths(&requirements.wavelengths_nm)
        .rings(3)
        .mapping(requirements.mapping);
    let name = format!("{} scaled to {:.4} mm", entry.name, efl);
    let blocked = |_| "no light at the edge of the field";
    let mut design = Design::measure(name.clone(), &system, &probe).map_err(blocked);
    // The field is within the one the source states, so its diameters are wrong if they block it.
    let widened = design.is_err() && !undersized;
    if widened {
        set_clear_radii(library, &mut document, &fields).map_err(blocked)?;
        system = build(&document)?;
        design = Design::measure(name, &system, &probe).map_err(blocked);
    }
    let mut design = design?;

    place_image(&mut document, &system, &design).ok_or(UNUSABLE)?;
    if cover_glass(&system) < system.surfaces.len() {
        design
            .notes
            .push("the flat cover glass in front of the image was scaled with the lens".to_string());
    }
    if undersized {
        design
            .notes
            .push("the source gives no clear diameters; these were calculated from the light".to_string());
    } else if widened {
        design.notes.push(
            "the clear diameters of the source block the edge of its own field; these were calculated from the light"
                .to_string(),
        );
    }
    let patent_age = entry.patent_age();
    describe(&mut document, entry, &design, scale);
    if patent_age == PatentAge::Recent {
        design
            .notes
            .push(format!("patent may still be in force: {}", listed(&entry.patents)));
    } else if patent_age == PatentAge::Unknown {
        design
            .notes
            .push("the age of the patent, if there is one, is not known".to_string());
    }
    let model_glass = requirements.wavelengths_nm.iter().any(|w| !(400.0..=700.0).contains(w))
        && system
            .surfaces
            .iter()
            .any(|surface| surface.medium_after.name().contains('/'));
    if model_glass {
        design.notes.push(
            "some glasses are known only by index and Abbe number, which says little outside the visible".to_string(),
        );
    }
    design.origin = Some(Origin {
        name: entry.name.clone(),
        file: entry.file.clone(),
        scale,
        patents: entry.patents.clone(),
        patent_age,
    });
    design.document = Some(document);
    Ok(design)
}

/// Puts the image plane of `document` at the best focus of `design`.
fn place_image(document: &mut AssemblyDocument, system: &SequentialSystem, design: &Design) -> Option<()> {
    let resolved = system.resolve().ok()?;
    let last = resolved.last_optical_index()?;
    let image = document.image.get_or_insert_default();
    image.frame = Some(FrameSpec {
        decenter_mm: [0.0, 0.0, resolved.surfaces()[last].vertex().z + design.back_focus_mm()],
        tilt_deg: [0.0; 3],
    });
    image.aperture = None;
    Some(())
}

/// Records the first-order numbers of `design`.
fn record_numbers(document: &mut AssemblyDocument, design: &Design) {
    let meta = document.meta.get_or_insert_default();
    meta.insert("efl_mm".to_string(), json!(design.efl_mm));
    meta.insert("bfl_mm".to_string(), json!(design.back_focus_mm()));
    meta.insert("f_number".to_string(), json!(design.f_number));
}

/// Sets the radius of the surface marked as the stop.
fn set_stop(document: &mut AssemblyDocument, radius_mm: f64) -> std::result::Result<(), Reason> {
    for instance in &mut document.instances {
        let ComponentRef::Inline { inline } = &mut instance.component else {
            continue;
        };
        if let Some(surface) = inline.surfaces.iter_mut().find(|surface| surface.stop) {
            surface.aperture = Some(ApertureSpec {
                outer: Some(ShapeSpec::Circle { radius_mm }),
                obscurations: Vec::new(),
                decenter_mm: None,
            });
            return Ok(());
        }
    }
    Err("source marks no stop")
}

/// Gives every surface but the stop the diameter that `fields` need.
fn set_clear_radii(library: &DesignLibrary, document: &mut AssemblyDocument, fields: &[Field]) -> Result<()> {
    let built = assembly_system(document, &|_| None, &library.materials)?;
    let radii = needed(&without_image(&built.system), fields)?;
    for (face, radius) in built.faces.iter().zip(radii) {
        let (Some(face), Some(radius_mm)) = (face, radius) else {
            continue;
        };
        let part = document.instances.iter_mut().find(|part| part.id == face.instance);
        if let Some(ComponentRef::Inline { inline }) = part.map(|part| &mut part.component)
            && let Some(surface) = face.index.and_then(|index| inline.surfaces.get_mut(index))
        {
            surface.aperture = Some(ApertureSpec {
                outer: Some(ShapeSpec::Circle { radius_mm }),
                obscurations: Vec::new(),
                decenter_mm: None,
            });
        }
    }
    Ok(())
}

/// Names the document and records where it comes from; the source and its licence stay.
fn describe(document: &mut AssemblyDocument, entry: &LensEntry, design: &Design, scale: f64) {
    document.name.clone_from(&design.name);
    let meta = document.meta.get_or_insert_default();
    let source = meta.get("source").cloned();
    meta.clear();
    meta.insert(
        "generated".to_string(),
        json!({"from": entry.file, "name": entry.name, "scale": scale}),
    );
    if let Some(source) = source {
        meta.insert("source".to_string(), source);
    }
    if !entry.patents.is_empty() {
        let numbers: Vec<&String> = entry.patents.iter().map(|patent| &patent.number).collect();
        meta.insert("patents".to_string(), json!(numbers));
        let dates: serde_json::Map<String, serde_json::Value> = entry
            .patents
            .iter()
            .filter_map(|patent| Some((patent.number.clone(), patent.dates()?)))
            .collect();
        if !dates.is_empty() {
            meta.insert("patent_dates".to_string(), json!(dates));
        }
    }
    record_numbers(document, design);
}

pub(super) fn within_limits(design: &Design, requirements: &Requirements) -> std::result::Result<(), Reason> {
    let above = |limit: Option<f64>, value: f64| limit.is_some_and(|limit| value > limit);
    let performance = &design.performance;
    let blur = performance.mean_spot_mm();
    if !blur.is_finite() {
        return Err("cannot be traced");
    }
    if requirements
        .min_back_focus_mm
        .is_some_and(|limit| design.rear_space_mm() < limit)
    {
        return Err("back focus too short");
    }
    if above(requirements.max_length_mm, design.length_mm) {
        return Err("too long");
    }
    if above(requirements.max_diameter_mm, design.diameter_mm) {
        return Err("too wide");
    }
    if requirements.max_elements.is_some_and(|limit| design.elements > limit) {
        return Err("too many elements");
    }
    if above(requirements.max_distortion_percent, performance.distortion_percent()) {
        return Err("distortion too large");
    }
    if above(requirements.max_chief_angle_deg, performance.chief_angle_deg()) {
        return Err("not telecentric enough");
    }
    if performance.transmitted() < requirements.min_transmitted {
        return Err("too dark in the corner");
    }
    Ok(())
}

/// The closest offers of the catalogue when no lens fits.
fn nearest(pool: &[&LensEntry], requirements: &Requirements) -> Option<String> {
    let known: Vec<(f64, f64)> = pool
        .iter()
        .filter(|entry| requirements.patents.admit(&entry.patents).is_ok())
        .filter(|entry| requirements.zoom_positions || entry.zoom.is_none())
        .filter_map(|entry| Some((stated_f_number(entry)?, entry.half_field_deg?)))
        .collect();
    let fastest = known
        .iter()
        .filter(|(_, field)| requirements.focal_for(*field).is_some())
        .map(|(f_number, _)| *f_number)
        .fold(f64::INFINITY, f64::min);
    let widest = known
        .iter()
        .filter(|(f_number, _)| requirements.f_number_for(*f_number).is_some())
        .map(|(_, field)| *field)
        .fold(0.0, f64::max);
    if requirements.f_number_for(fastest).is_some() {
        return Some("lenses with this aperture and field exist, but none stays within the other limits".to_string());
    }
    let mut parts = Vec::new();
    if fastest.is_finite() {
        parts.push(format!(
            "the fastest lens that covers ±{:.1}° is f/{fastest:.2}",
            requirements.half_field_deg
        ));
    }
    if widest > 0.0 {
        parts.push(format!(
            "the widest at f/{:.2} covers ±{widest:.1}°",
            requirements.f_number
        ));
    }
    (!parts.is_empty()).then(|| parts.join("; "))
}

/// `first` followed by `second`, `gap_mm` apart. The stop of `first` stays the stop.
pub(super) fn join(first: &SequentialSystem, second: &SequentialSystem, gap_mm: f64) -> SequentialSystem {
    use taffeta_seq::SurfaceRole;
    let mut joined = without_image(first);
    if let Some(last) = joined.surfaces.last_mut() {
        last.thickness_mm = gap_mm;
    }
    for mut surface in without_image(second).surfaces {
        if surface.role == SurfaceRole::Stop && joined.stop_index().is_some() {
            surface.role = SurfaceRole::Normal;
        }
        joined.push(surface);
    }
    joined
}
