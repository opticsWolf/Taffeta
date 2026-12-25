//! Export a sequential prescription to Taffeta Format 1 documents.
//!
//! This is the reverse of [`crate::document`]: a built [`SequentialSystem`] becomes either one
//! `taffeta.component/1` document (a singlet, a cemented achromat, any single manufactured stack)
//! or a `taffeta.assembly/1` document plus one component per part in air. Components are split
//! where the prescription has an air gap between surfaces; cemented groups stay together as one
//! stack whose surfaces carry their own `medium_after` transitions.
//!
//! The exporter keeps every built-in surface shape, the interaction (refraction, reflection,
//! gratings, diffractive lenses, ideal thin lenses), clear apertures, gradient media,
//! catalogue-scoped glass references with `nd`/`Vd` fallbacks, and the spacing.
//!
//! A straight stack is written by its gaps. A system with mirrors on the way, coordinate breaks or
//! negative gaps is written by position: each part gets its frame in space, each tilted or
//! decentered surface its own frame inside its part, and the assembly's `light_path` the order the
//! light meets them in. A part the light passes twice is written once and listed twice.
//!
//! The object, the image and what they lie in belong to the assembly document. A single part with
//! its object at infinity, in air on both sides, is written as a bare component, which has no place
//! for an image; that is reported as a finding.

use std::collections::BTreeMap;
use std::sync::Arc;

use taffeta_core::material::{Material, MaterialLibrary, lines};
use taffeta_core::types::Vec3;
use taffeta_core::{Aperture, Frame, InteractionKind, Surface};
use taffeta_io::document::validate::{Severity, validate_assembly_with, validate_component};
use taffeta_io::document::{
    ApertureSpec, AssemblyDocument, AssemblyFormat, ComponentDocument, ComponentFormat, ComponentKind, ComponentRef,
    Conventions, FrameSpec, GeometrySpec, GradientSpec, ImageSpec, InlineMedium, InstanceSpec, MediumRef, Meta,
    ObjectSpec, RefractiveFallback, ShapeSpec, SurfaceSpec,
};
use taffeta_seq::{Conjugate, SeqSurface, SequentialSystem, SurfaceRole};

use crate::spec::{self, interaction_of};

/// One component file written next to the main document.
#[derive(Debug, Clone, PartialEq)]
pub struct NamedComponent {
    /// File name the assembly's `path` reference uses.
    pub file: String,
    /// The component document.
    pub document: ComponentDocument,
}

/// Options for [`export_system`].
#[derive(Debug, Clone, Default)]
pub struct ExportOptions {
    /// Document name.
    pub name: String,
    /// Optional free-text description.
    pub description: Option<String>,
    /// Reserved `meta` on the main document.
    pub meta: Option<Meta>,
    /// Design/reference wavelength in nm, when the caller knows it.
    pub reference_wavelength_nm: Option<f64>,
    /// Whether to also attach `meta` to every component of an assembly.
    pub meta_on_components: bool,
}

impl ExportOptions {
    /// Options with the given document name.
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            ..Self::default()
        }
    }
}

/// The Format 1 documents produced from one sequential system.
#[derive(Debug, Clone, PartialEq)]
pub struct Format1Export {
    /// The single component when the design needs no assembly.
    pub component: Option<ComponentDocument>,
    /// The assembly document when the design has more than one part.
    pub assembly: Option<AssemblyDocument>,
    /// Component files the assembly refers to by relative path.
    pub components: Vec<NamedComponent>,
    /// What the export approximated or could not express natively.
    pub findings: Vec<String>,
}

impl Format1Export {
    /// Validate the produced documents with the same structural checks a loader runs.
    ///
    /// # Errors
    /// [`crate::Error::InvalidParameter`] when a validation error is reported.
    pub fn validate(&self) -> crate::Result<()> {
        if let Some(component) = &self.component {
            let diagnostics = validate_component(component);
            if let Some(error) = diagnostics.iter().find(|d| d.severity == Severity::Error) {
                return Err(crate::Error::InvalidParameter(format!(
                    "{} at {}: {}",
                    error.code, error.path, error.message
                )));
            }
        }
        if let Some(assembly) = &self.assembly {
            let load = |reference: &ComponentRef| match reference {
                ComponentRef::Inline { inline } => Some((**inline).clone()),
                ComponentRef::Path { path } => self
                    .components
                    .iter()
                    .find(|component| component.file == *path)
                    .map(|component| component.document.clone()),
                ComponentRef::Ref { .. } => None,
            };
            let diagnostics = validate_assembly_with(assembly, &load);
            if let Some(error) = diagnostics.iter().find(|d| d.severity == Severity::Error) {
                return Err(crate::Error::InvalidParameter(format!(
                    "{} at {}: {}",
                    error.code, error.path, error.message
                )));
            }
        }
        Ok(())
    }
}

/// Rows that become one component.
struct Run {
    indices: Vec<usize>,
}

fn is_air(material: &Arc<dyn Material>) -> bool {
    if material.gradient().is_some() {
        return false;
    }
    let name = material.name();
    if name.eq_ignore_ascii_case("vacuum") || name.eq_ignore_ascii_case("air") {
        return true;
    }
    let d = material.n(lines::D);
    let f = material.n(lines::F);
    let c = material.n(lines::C);
    (d - 1.0).abs() < 1e-12 && (f - 1.0).abs() < 1e-12 && (c - 1.0).abs() < 1e-12
}

fn abbe_of(material: &dyn Material) -> Option<f64> {
    let nd = material.n(lines::D);
    let nf = material.n(lines::F);
    let nc = material.n(lines::C);
    if !(nd.is_finite() && nf.is_finite() && nc.is_finite()) || nd <= 1.0 || nf <= nc {
        return None;
    }
    let vd = (nd - 1.0) / (nf - nc);
    (vd.is_finite() && vd > 0.0).then_some(vd)
}

fn medium_ref(material: &Arc<dyn Material>, catalogue: &MaterialLibrary) -> MediumRef {
    // A gradient is written beside its medium; the medium itself is the base.
    let material = base_of(material);
    let name = material.name().trim().to_string();
    let (nd, vd) = match material.stated_nd_vd() {
        Some((nd, vd)) => (nd, Some(vd)),
        None => (material.n(lines::D), abbe_of(material.as_ref())),
    };
    let fallback = RefractiveFallback { nd, vd };
    if let Some((catalogue_id, entry_name)) = catalogue.locate(material) {
        return MediumRef::ScopedRef {
            r#ref: entry_name.to_string(),
            catalogue: catalogue_id.to_string(),
            fallback: Some(fallback),
            tolerances: None,
        };
    }
    let inline_name = if name.is_empty() {
        match vd {
            Some(vd) => format!("glass(nd={nd:.6},Vd={vd:.2})"),
            None => format!("glass(nd={nd:.6})"),
        }
    } else {
        name
    };
    MediumRef::Inline {
        inline: InlineMedium {
            name: inline_name,
            nd,
            vd,
        },
        tolerances: None,
    }
}

/// The medium a gradient departs from, or the medium itself.
fn base_of(material: &Arc<dyn Material>) -> &Arc<dyn Material> {
    material.gradient_base().unwrap_or(material)
}

fn gradient_after(material: &Arc<dyn Material>) -> Option<GradientSpec> {
    material.gradient().map(spec::gradient_spec_of)
}

fn air_medium() -> MediumRef {
    MediumRef::Inline {
        inline: InlineMedium {
            name: "vacuum".to_string(),
            nd: 1.0,
            vd: None,
        },
        tolerances: None,
    }
}

fn geometry_of(surface: &Surface, index: usize) -> crate::Result<GeometrySpec> {
    surface.geometry.shape().as_ref().map(spec::geometry_of).ok_or_else(|| {
        crate::Error::InvalidParameter(format!(
            "surface {index}: the geometry is not one of the built-in shapes, which is all \
             taffeta.component/1 carries"
        ))
    })
}

fn shape_of(aperture: &Aperture, index: usize) -> crate::Result<ShapeSpec> {
    use taffeta_core::aperture::ApertureShape;
    match &aperture.shape {
        ApertureShape::Circular { radius_mm } => {
            if !(radius_mm.is_finite() && *radius_mm > 0.0) {
                return Err(crate::Error::InvalidParameter(format!(
                    "surface {index}: aperture radius {radius_mm} is not positive and finite"
                )));
            }
            Ok(ShapeSpec::Circle { radius_mm: *radius_mm })
        }
        ApertureShape::Rectangular {
            half_width_mm,
            half_height_mm,
        } => {
            if !(half_width_mm.is_finite()
                && *half_width_mm > 0.0
                && half_height_mm.is_finite()
                && *half_height_mm > 0.0)
            {
                return Err(crate::Error::InvalidParameter(format!(
                    "surface {index}: rectangular aperture dimensions are not positive and finite"
                )));
            }
            Ok(ShapeSpec::Rectangle {
                half_width_mm: *half_width_mm,
                half_height_mm: *half_height_mm,
            })
        }
        ApertureShape::Elliptical {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => {
            if !(semi_axis_x_mm.is_finite()
                && *semi_axis_x_mm > 0.0
                && semi_axis_y_mm.is_finite()
                && *semi_axis_y_mm > 0.0)
            {
                return Err(crate::Error::InvalidParameter(format!(
                    "surface {index}: elliptical aperture dimensions are not positive and finite"
                )));
            }
            Ok(ShapeSpec::Ellipse {
                semi_axis_x_mm: *semi_axis_x_mm,
                semi_axis_y_mm: *semi_axis_y_mm,
            })
        }
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => {
            if !(outer_radius_mm.is_finite()
                && *outer_radius_mm > 0.0
                && inner_radius_mm.is_finite()
                && *inner_radius_mm >= 0.0)
            {
                return Err(crate::Error::InvalidParameter(format!(
                    "surface {index}: annular aperture radii are not finite and ordered"
                )));
            }
            Ok(ShapeSpec::Circle {
                radius_mm: *outer_radius_mm,
            })
        }
        ApertureShape::Polygonal { vertices } => {
            if vertices.len() < 3 {
                return Err(crate::Error::InvalidParameter(format!(
                    "surface {index}: polygonal aperture needs at least three vertices"
                )));
            }
            Ok(ShapeSpec::Polygon {
                vertices_mm: vertices.iter().map(|(x, y)| [*x, *y]).collect(),
            })
        }
    }
}

fn aperture_of(aperture: &Aperture, index: usize) -> crate::Result<ApertureSpec> {
    let mut outer = Some(shape_of(aperture, index)?);
    let mut obscurations = Vec::new();
    if aperture.is_obscuration {
        if matches!(aperture.shape, taffeta_core::aperture::ApertureShape::Annular { .. }) {
            return Err(crate::Error::InvalidParameter(format!(
                "surface {index}: an obscuring ring cannot be written as a Format 1 clear aperture"
            )));
        }
        obscurations.extend(outer.take());
    }
    if let taffeta_core::aperture::ApertureShape::Annular { inner_radius_mm, .. } = &aperture.shape
        && *inner_radius_mm > 0.0
    {
        obscurations.push(ShapeSpec::Circle {
            radius_mm: *inner_radius_mm,
        });
    }
    let decenter_mm = if aperture.decenter_x_mm.abs() > 0.0 || aperture.decenter_y_mm.abs() > 0.0 {
        Some([aperture.decenter_x_mm, aperture.decenter_y_mm])
    } else {
        None
    };
    Ok(ApertureSpec {
        outer,
        obscurations,
        decenter_mm,
    })
}

/// Exports a built sequential system as Format 1 documents.
///
/// # Errors
/// Returns [`crate::Error::InvalidParameter`] when the system uses a feature Format 1 version 1
/// cannot express (a geometry that is not built in, absorbing faces, efficiency models, inverted
/// apertures), when the system has no optical surface, or when validation of the produced document
/// reports an error.
pub fn export_system(
    system: &SequentialSystem,
    catalogue: &MaterialLibrary,
    options: &ExportOptions,
) -> crate::Result<Format1Export> {
    if system.surfaces.is_empty() {
        return Err(crate::Error::InvalidParameter(
            "a sequential system needs at least one surface to export".to_string(),
        ));
    }
    let name = if options.name.trim().is_empty() {
        "unnamed lens".to_string()
    } else {
        options.name.trim().to_string()
    };
    let mut findings = Vec::new();

    // Rows after dropping the trailing image surface, if there is one.
    let mut rows = system.surfaces.as_slice();
    let mut image_index = None;
    for (index, row) in rows.iter().enumerate() {
        if row.role == SurfaceRole::Image {
            if index != rows.len() - 1 {
                return Err(crate::Error::InvalidParameter(format!(
                    "surface {index}: the image plane is not the last surface"
                )));
            }
            image_index = Some(index);
        }
    }
    if let Some(index) = image_index {
        rows = &rows[..index];
    }
    if rows.is_empty() {
        return Err(crate::Error::InvalidParameter(
            "the system has only an image plane, with no optical part to export".to_string(),
        ));
    }

    let ends = Ends::of(system, rows, image_index, catalogue, &mut findings)?;
    if !is_straight(rows) {
        return export_placed(system, rows, catalogue, options, &name, ends, findings);
    }

    // Whether each row is entered from air and followed by air.
    let mut air_before = vec![false; rows.len()];
    let mut air_after = vec![false; rows.len()];
    let mut previous_air = is_air(&system.object);
    for (index, row) in rows.iter().enumerate() {
        air_before[index] = previous_air;
        air_after[index] = is_air(&row.medium_after);
        previous_air = air_after[index];
    }

    // Group rows into manufactured components. A glass run starts at a surface whose following
    // medium is glass and closes at the first surface followed by air. A stop plane or an
    // isolated mirror in air is its own part.
    let mut runs: Vec<Run> = Vec::new();
    let mut air_planes = 0usize;
    let mut i = 0usize;
    while i < rows.len() {
        let row = &rows[i];
        if !row.thickness_mm.is_finite() {
            return Err(crate::Error::InvalidParameter(format!(
                "surface {i}: thickness {} is not finite",
                row.thickness_mm
            )));
        }
        if air_before[i] && air_after[i] {
            if row.role == SurfaceRole::Stop || row.surface.interaction.kind() == InteractionKind::Reflect {
                runs.push(Run { indices: vec![i] });
                i += 1;
                continue;
            }
            if matches!(
                row.surface.interaction.kind(),
                InteractionKind::Refract | InteractionKind::PassThrough
            ) {
                // A surface with air on both sides is optically inert: Snell's law with equal
                // indices leaves the ray direction unchanged. It still marks an axial station and
                // may carry the cone's clear aperture (often the stop or a barrel mount), so keep
                // it as its own single-surface part rather than dropping the geometry or refusing
                // the whole prescription.
                air_planes += 1;
                runs.push(Run { indices: vec![i] });
                i += 1;
                continue;
            }
            // An ideal lens, a grating or a diffractive lens standing in air.
            runs.push(Run { indices: vec![i] });
            i += 1;
            continue;
        }
        if !air_after[i] {
            let start = i;
            let mut indices = vec![i];
            let mut j = i + 1;
            while j < rows.len() {
                if !rows[j].thickness_mm.is_finite() {
                    return Err(crate::Error::InvalidParameter(format!(
                        "surface {j}: thickness {} is not finite",
                        rows[j].thickness_mm
                    )));
                }
                indices.push(j);
                if air_after[j] {
                    break;
                }
                j += 1;
            }
            // The last part may end in the medium the image lies in.
            let last = *indices.last().unwrap_or(&start);
            runs.push(Run { indices });
            i = last + 1;
            continue;
        }
        // The first surface, met from the medium the object lies in.
        runs.push(Run { indices: vec![i] });
        i += 1;
    }

    // First vertex position of every row in the assembled stack.
    let mut prefix_z = vec![0.0_f64; rows.len()];
    let mut z = 0.0;
    for (index, row) in rows.iter().enumerate() {
        prefix_z[index] = z;
        if row.thickness_mm.is_finite() && row.thickness_mm > 0.0 {
            z += row.thickness_mm;
        }
    }

    let multi = runs.len() > 1;
    let mut components: Vec<NamedComponent> = Vec::with_capacity(runs.len());
    let mut coating_surfaces = 0usize;
    for (run_index, run) in runs.iter().enumerate() {
        // What follows the last surface is outside the part.
        let bulk = if let Some(first_glass) = run.indices[..run.indices.len() - 1]
            .iter()
            .find_map(|&index| (!is_air(&rows[index].medium_after)).then(|| &rows[index].medium_after))
        {
            medium_ref(first_glass, catalogue)
        } else {
            air_medium()
        };
        let mut surfaces = Vec::with_capacity(run.indices.len());
        let last_pos = run.indices.len() - 1;
        for (position, &row_index) in run.indices.iter().enumerate() {
            let row = &rows[row_index];
            let geometry = geometry_of(&row.surface, row_index)?;
            let interaction = interaction_of(&row.surface, row_index)?;
            let aperture = match &row.surface.aperture {
                Some(aperture) => Some(aperture_of(aperture, row_index)?),
                None => None,
            };
            if row.surface.coating.is_some() {
                coating_surfaces += 1;
            }
            let gradient_after = (position != last_pos)
                .then(|| gradient_after(&row.medium_after))
                .flatten();
            let (to_next_mm, medium_after) = if position == last_pos {
                (None, None)
            } else {
                let medium = if is_air(&row.medium_after) {
                    air_medium()
                } else {
                    medium_ref(&row.medium_after, catalogue)
                };
                (Some(row.thickness_mm.max(0.0)), Some(medium))
            };
            surfaces.push(SurfaceSpec {
                id: Some(format!("s{position}")),
                geometry,
                frame: None,
                interaction,
                coating: None,
                coating_spec: None,
                aperture,
                stop: row.role == SurfaceRole::Stop,
                to_next_mm,
                medium_after,
                gradient_after,
                tolerances: None,
                fabrication: None,
                meta: None,
            });
        }
        let component = component_document(&name, options, multi.then_some(run_index), bulk, surfaces)?;
        components.push(NamedComponent {
            file: if multi {
                format!("c{}.component.json", run_index + 1)
            } else {
                "component.json".to_string()
            },
            document: component,
        });
    }

    report_losses(coating_surfaces, &mut findings);
    if air_planes > 0 {
        findings.push(format!(
            "{air_planes} air-spaced plane/spherical surface(s) were kept as single-surface \
             components; with air on both sides they do not deflect the ray and retain their \
             clear aperture"
        ));
    }
    if !multi && !ends.need_assembly() {
        ends.report_dropped_image(&mut findings);
        let component = components.remove(0);
        let export = Format1Export {
            component: Some(component.document),
            assembly: None,
            components: Vec::new(),
            findings,
        };
        export.validate()?;
        return Ok(export);
    }

    let mut instances = Vec::with_capacity(runs.len());
    for (run_index, run) in runs.iter().enumerate() {
        let origin_z = prefix_z[run.indices[0]];
        let id = format!("C{}", run_index + 1);
        let file = components[run_index].file.clone();
        instances.push(InstanceSpec {
            id,
            component: ComponentRef::Path { path: file },
            frame: Some(FrameSpec {
                decenter_mm: [0.0, 0.0, origin_z],
                tilt_deg: [0.0, 0.0, 0.0],
            }),
            relations: Vec::new(),
            tolerances: None,
            fabrication: None,
            meta: None,
        });
    }
    let export = Format1Export {
        component: None,
        assembly: Some(assembly_document(&name, options, instances, Vec::new(), ends)),
        components,
        findings,
    };
    export.validate()?;
    Ok(export)
}

/// The object and the image as the assembly document states them.
struct Ends {
    object: Option<ObjectSpec>,
    image: Option<ImageSpec>,
}

impl Ends {
    fn of(
        system: &SequentialSystem,
        rows: &[SeqSurface],
        image_index: Option<usize>,
        catalogue: &MaterialLibrary,
        findings: &mut Vec<String>,
    ) -> crate::Result<Self> {
        let medium = |material: &Arc<dyn Material>, what: &str| {
            if material.gradient().is_some() {
                return Err(crate::Error::InvalidParameter(format!(
                    "the {what} lies in a gradient medium, which has no surface to measure it from"
                )));
            }
            Ok((!is_air(material)).then(|| medium_ref(material, catalogue)))
        };
        let frames = system.frames()?;
        let distance_mm = match system.conjugate {
            Conjugate::Infinite => None,
            Conjugate::Finite { distance_mm } => {
                // A leading reference plane is not written, so the distance starts at the first real surface.
                let first = rows.iter().position(|row| row.role != SurfaceRole::Dummy).unwrap_or(0);
                Some(distance_mm + frames[first].origin().z)
            }
        };
        let object = ObjectSpec {
            distance_mm,
            medium: medium(&system.object, "object")?,
        };
        let mut image = ImageSpec {
            medium: medium(&rows[rows.len() - 1].medium_after, "image")?,
            ..ImageSpec::default()
        };
        if let Some(index) = image_index {
            let surface = &system.surfaces[index].surface;
            let geometry = geometry_of(surface, index)?;
            image.geometry = (geometry != GeometrySpec::Plane).then_some(geometry);
            image.aperture = match &surface.aperture {
                Some(aperture) => match aperture_of(aperture, index) {
                    Ok(aperture) => Some(aperture),
                    Err(error) => {
                        findings.push(format!("the image aperture is not written: {error}"));
                        None
                    }
                },
                None => None,
            };
            image.frame = Some(spec::frame_spec_of(&frames[index]));
        }
        Ok(Self {
            object: (object != ObjectSpec::default()).then_some(object),
            image: (image != ImageSpec::default()).then_some(image),
        })
    }

    /// Whether more than the place of the image has to be said, which a component cannot do.
    fn need_assembly(&self) -> bool {
        self.object.is_some() || self.image.as_ref().is_some_and(|image| image.medium.is_some())
    }

    fn report_dropped_image(&self, findings: &mut Vec<String>) {
        if self.image.is_some() {
            findings.push("a single part is written as a component, which does not say where the image is".to_string());
        }
    }
}

fn report_losses(coating_surfaces: usize, findings: &mut Vec<String>) {
    if coating_surfaces > 0 {
        findings.push(format!(
            "coatings were present on {coating_surfaces} surface(s) and are not carried; the \
             prescription geometry and media are complete"
        ));
    }
}

/// One part as a checked component document; `part` numbers it when there are several.
fn component_document(
    name: &str,
    options: &ExportOptions,
    part: Option<usize>,
    medium: MediumRef,
    surfaces: Vec<SurfaceSpec>,
) -> crate::Result<ComponentDocument> {
    let component = ComponentDocument {
        format: ComponentFormat::V1,
        kind: ComponentKind::Stack,
        name: match part {
            Some(index) => format!("{name} / part {}", index + 1),
            None => name.to_string(),
        },
        catalogue_order: None,
        description: options.description.clone(),
        conventions: Conventions {
            reference_wavelength_nm: options.reference_wavelength_nm,
            ..Conventions::default()
        },
        medium,
        datums: BTreeMap::new(),
        outline: None,
        surfaces,
        tolerances: None,
        fabrication: None,
        meta: (part.is_none() || options.meta_on_components)
            .then(|| options.meta.clone())
            .flatten(),
    };
    let diagnostics = validate_component(&component);
    match diagnostics.iter().find(|d| d.severity == Severity::Error) {
        Some(error) => Err(crate::Error::InvalidParameter(format!(
            "{} at {}: {}",
            error.code, error.path, error.message
        ))),
        None => Ok(component),
    }
}

fn assembly_document(
    name: &str,
    options: &ExportOptions,
    instances: Vec<InstanceSpec>,
    light_path: Vec<String>,
    ends: Ends,
) -> AssemblyDocument {
    AssemblyDocument {
        format: AssemblyFormat::V1,
        name: name.to_string(),
        catalogue_order: None,
        description: options.description.clone(),
        conventions: Conventions {
            reference_wavelength_nm: options.reference_wavelength_nm,
            ..Conventions::default()
        },
        datums: BTreeMap::new(),
        object: ends.object,
        image: ends.image,
        instances,
        interfaces: Vec::new(),
        groups: Vec::new(),
        light_path,
        scenarios: Vec::new(),
        tolerances: None,
        fabrication: None,
        meta: options.meta.clone(),
    }
}

/// Whether the rows stand on one axis, front to back, with no mirror before the last.
fn is_straight(rows: &[SeqSurface]) -> bool {
    let last = rows.len() - 1;
    rows.iter().enumerate().all(|(index, row)| {
        row.break_before.is_none()
            && row.local_break.is_none()
            && row.role != SurfaceRole::Dummy
            && (index == last || (row.thickness_mm >= 0.0 && !row.surface.interaction.is_reflective()))
    })
}

/// One physical surface of a part being written.
struct Face {
    /// The document surface, without its place, gap and medium.
    document: SurfaceSpec,
    /// Where it stands in space.
    frame: Frame,
}

impl Face {
    /// Whether this is the same surface at the same place.
    fn is(&self, other: &Self) -> bool {
        let near = 1e-9;
        self.document.geometry == other.document.geometry
            && self.document.interaction == other.document.interaction
            && self.document.aperture == other.document.aperture
            && (self.frame.origin() - other.frame.origin()).norm() < near
            && (self.frame.rotation_matrix() - other.frame.rotation_matrix()).norm() < near
    }
}

/// A part being written: its surfaces and the media between neighbours.
#[derive(Default)]
struct PartFaces {
    faces: Vec<Face>,
    gaps: Vec<Arc<dyn Material>>,
}

impl PartFaces {
    /// Whether light going from one surface to another crosses `medium`, as a reader of the
    /// document would work it out.
    fn is_crossed_in(&self, from: usize, to: usize, medium: &Arc<dyn Material>) -> bool {
        let gaps = &self.gaps[from.min(to)..from.max(to)];
        // A gradient is measured from the surface the light enters by, so only the pass it was
        // written for can use it again.
        !gaps.is_empty()
            && gaps.iter().all(|gap| same_medium(gap, medium))
            && (medium.gradient().is_none() || to == from + 1)
    }

    /// The way through this part that a run of surfaces takes, if it takes one.
    fn path_of(&self, run: &[(Face, Arc<dyn Material>)]) -> Option<Vec<usize>> {
        let mut path: Vec<usize> = Vec::with_capacity(run.len());
        for (index, (face, _)) in run.iter().enumerate() {
            let previous = index.checked_sub(1).map(|i| (path[i], &run[i].1));
            let found = self.faces.iter().enumerate().position(|(at, own)| {
                own.is(face) && previous.is_none_or(|(from, medium)| self.is_crossed_in(from, at, medium))
            })?;
            path.push(found);
        }
        Some(path)
    }
}

fn same_medium(a: &Arc<dyn Material>, b: &Arc<dyn Material>) -> bool {
    Arc::ptr_eq(a, b)
        || (a.name() == b.name()
            && a.gradient() == b.gradient()
            && [lines::F, lines::D, lines::C]
                .iter()
                .all(|&line| (a.n(line) - b.n(line)).abs() < 1e-12))
}

/// Writes a system by position: parts with frames, and the order the light meets them in.
fn export_placed(
    system: &SequentialSystem,
    rows: &[SeqSurface],
    catalogue: &MaterialLibrary,
    options: &ExportOptions,
    name: &str,
    ends: Ends,
    mut findings: Vec<String>,
) -> crate::Result<Format1Export> {
    let frames = system.frames()?;
    let mut coating_surfaces = 0usize;
    let mut reference_planes = 0usize;

    // Every run of surfaces from air back to air is a pass through one part.
    let mut parts: Vec<PartFaces> = Vec::new();
    let mut path: Vec<(usize, usize)> = Vec::new();
    let mut run: Vec<(Face, Arc<dyn Material>)> = Vec::new();
    for (index, row) in rows.iter().enumerate() {
        if row.role == SurfaceRole::Dummy {
            // It only moves the axes, and the frames already say where everything is.
            reference_planes += 1;
            continue;
        }
        if row.surface.coating.is_some() {
            coating_surfaces += 1;
        }
        let aperture = row.surface.aperture.as_ref();
        run.push((
            Face {
                document: SurfaceSpec {
                    id: None,
                    geometry: geometry_of(&row.surface, index)?,
                    frame: None,
                    interaction: interaction_of(&row.surface, index)?,
                    coating: None,
                    coating_spec: None,
                    aperture: aperture.map(|aperture| aperture_of(aperture, index)).transpose()?,
                    stop: row.role == SurfaceRole::Stop,
                    to_next_mm: None,
                    medium_after: None,
                    gradient_after: None,
                    tolerances: None,
                    fabrication: None,
                    meta: None,
                },
                frame: frames[index],
            },
            Arc::clone(&row.medium_after),
        ));
        if is_air(&row.medium_after) {
            add_run(&mut parts, &mut path, std::mem::take(&mut run));
        }
    }
    if !run.is_empty() {
        // The last part ends in the medium the image lies in.
        add_run(&mut parts, &mut path, run);
    }

    if parts.is_empty() {
        return Err(crate::Error::InvalidParameter(
            "the system has only reference planes, with no optical part to export".to_string(),
        ));
    }

    report_losses(coating_surfaces, &mut findings);
    if reference_planes > 0 {
        findings.push(format!(
            "{reference_planes} reference plane(s) are not surfaces and are not written; the parts carry their \
             resulting positions"
        ));
    }

    // One part standing at the origin and passed once, front to back, needs no assembly.
    let single = parts.len() == 1
        && !ends.need_assembly()
        && path.iter().enumerate().all(|(index, &(_, face))| face == index)
        && path.len() == parts[0].faces.len()
        && spec::frame_spec_of(&parts[0].faces[0].frame) == spec::frame_spec_of(&Frame::identity());
    let mut components = Vec::with_capacity(parts.len());
    let mut instances = Vec::with_capacity(parts.len());
    for (index, part) in parts.iter().enumerate() {
        let frame = spec::frame_spec_of(&part.faces[0].frame);
        let (medium, surfaces) = part_surfaces(part, catalogue)?;
        let file = if single {
            "component.json".to_string()
        } else {
            format!("c{}.component.json", index + 1)
        };
        instances.push(InstanceSpec {
            id: format!("C{}", index + 1),
            component: ComponentRef::Path { path: file.clone() },
            frame: Some(frame),
            relations: Vec::new(),
            tolerances: None,
            fabrication: None,
            meta: None,
        });
        components.push(NamedComponent {
            file,
            document: component_document(name, options, (!single).then_some(index), medium, surfaces)?,
        });
    }
    let export = if single {
        ends.report_dropped_image(&mut findings);
        Format1Export {
            component: Some(components.remove(0).document),
            assembly: None,
            components: Vec::new(),
            findings,
        }
    } else {
        let light_path = addresses(&path, &parts);
        Format1Export {
            component: None,
            assembly: Some(assembly_document(name, options, instances, light_path, ends)),
            components,
            findings,
        }
    };
    export.validate()?;
    Ok(export)
}

/// Adds a pass from air to air, through a part already written if it is one.
fn add_run(parts: &mut Vec<PartFaces>, path: &mut Vec<(usize, usize)>, run: Vec<(Face, Arc<dyn Material>)>) {
    // Two passes in a row through one part would read as one pass that stays inside it, so the
    // second one gets a part of its own.
    let last = path.last().map(|&(part, _)| part);
    if let Some((index, faces)) = parts
        .iter()
        .enumerate()
        .filter(|&(index, _)| Some(index) != last)
        .find_map(|(index, part)| Some((index, part.path_of(&run)?)))
    {
        for ((face, _), &at) in run.iter().zip(&faces) {
            parts[index].faces[at].document.stop |= face.document.stop;
        }
        path.extend(faces.into_iter().map(|face| (index, face)));
        return;
    }
    let index = parts.len();
    let mut part = PartFaces::default();
    let mut previous: Option<(usize, Arc<dyn Material>)> = None;
    for (face, medium_after) in run {
        let known = previous.as_ref().and_then(|(from, medium)| {
            (0..part.faces.len()).find(|&at| part.faces[at].is(&face) && part.is_crossed_in(*from, at, medium))
        });
        let at = known.unwrap_or_else(|| {
            if let Some((_, medium)) = &previous {
                part.gaps.push(Arc::clone(medium));
            }
            part.faces.push(face);
            part.faces.len() - 1
        });
        path.push((index, at));
        previous = Some((at, medium_after));
    }
    parts.push(part);
}

/// The surfaces of a part, each at its station on the axis of the first one.
///
/// A surface that is not on that axis, or stands before the one written ahead of it, carries the
/// difference in its own frame.
fn part_surfaces(part: &PartFaces, catalogue: &MaterialLibrary) -> crate::Result<(MediumRef, Vec<SurfaceSpec>)> {
    let origin = part.faces[0].frame.inverse();
    let mut station_mm = 0.0;
    let mut surfaces: Vec<SurfaceSpec> = Vec::with_capacity(part.faces.len());
    for (index, face) in part.faces.iter().enumerate() {
        let place = origin.then(&face.frame);
        let mut surface = face.document.clone();
        surface.id = Some(format!("s{index}"));
        if index > 0 {
            // Round-off of a position is not a distance.
            let gap_mm = (place.origin().z - station_mm).max(0.0);
            let gap_mm = (gap_mm * 1e12).round() / 1e12;
            station_mm += gap_mm;
            let own = Frame::translation(Vec3::new(0.0, 0.0, -station_mm))?.then(&place);
            let own = spec::frame_spec_of(&own);
            let off = own
                .decenter_mm
                .iter()
                .chain(&own.tilt_deg)
                .any(|value| value.abs() > 1e-10);
            surface.frame = off.then_some(own);
            surfaces[index - 1].to_next_mm = Some(gap_mm);
        }
        if let Some(medium) = part.gaps.get(index) {
            surface.medium_after = Some(medium_ref(medium, catalogue));
            surface.gradient_after = gradient_after(medium);
        }
        surfaces.push(surface);
    }
    let bulk = part
        .gaps
        .first()
        .map_or_else(air_medium, |medium| medium_ref(medium, catalogue));
    Ok((bulk, surfaces))
}

/// The light path as addresses, a bare instance id where a part is passed whole.
fn addresses(path: &[(usize, usize)], parts: &[PartFaces]) -> Vec<String> {
    let mut out = Vec::new();
    let mut at = 0;
    while at < path.len() {
        let part = path[at].0;
        let count = parts[part].faces.len();
        let whole = path[at..]
            .iter()
            .take(count)
            .enumerate()
            .filter(|&(face, step)| *step == (part, face))
            .count()
            == count;
        if whole {
            out.push(format!("C{}", part + 1));
            at += count;
        } else {
            out.push(format!("C{}/{}", part + 1, path[at].1));
            at += 1;
        }
    }
    out
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;
    use taffeta_core::aperture::ApertureShape;
    use taffeta_core::geometry::RadialProfile;
    use taffeta_materials::presets;
    use taffeta_seq::builder::{Row, SystemBuilder};
    use taffeta_seq::paraxial::ParaxialSystem;

    const WAVELENGTH_NM: f64 = 587.5618;

    fn efl_of(system: &SequentialSystem) -> f64 {
        let resolved = system.resolve().expect("resolve");
        ParaxialSystem::new(&resolved, WAVELENGTH_NM)
            .expect("paraxial")
            .efl()
            .expect("finite efl")
    }

    fn rebuild_component(component: &ComponentDocument, catalogue: &MaterialLibrary) -> SequentialSystem {
        let built = crate::document::component_rows(component, catalogue).expect("component rows");
        built
            .rows
            .iter()
            .cloned()
            .fold(SystemBuilder::new(), SystemBuilder::row)
            .build(&built.catalogue(catalogue))
            .expect("component system")
    }

    fn rebuild_assembly(export: &Format1Export, catalogue: &MaterialLibrary) -> crate::document::AssemblyBuild {
        let assembly = export.assembly.as_ref().expect("assembly");
        let load = |reference: &ComponentRef| match reference {
            ComponentRef::Path { path } => export
                .components
                .iter()
                .find(|component| component.file == *path)
                .map(|component| component.document.clone()),
            _ => None,
        };
        crate::document::assembly_system(assembly, &load, catalogue).expect("assembly system")
    }

    #[test]
    fn a_model_glass_is_written_with_the_numbers_it_was_made_from() {
        // The fit gives this Abbe number back as 47.11199999999977.
        let (nd, vd) = (1.67003, 47.112);
        let model = taffeta_materials::ModelGlass::new(nd, vd).expect("a glass");
        let glass = taffeta_materials::NavetteMaterial::new("LaF", model);
        let written = |glass: Arc<dyn Material>| match medium_ref(&glass, &presets()) {
            MediumRef::Inline { inline, .. } => (inline.nd, inline.vd),
            other => panic!("{other:?}"),
        };
        assert_ne!(written(Arc::new(glass.clone())), (nd, Some(vd)));
        assert_eq!(written(Arc::new(glass.with_stated_nd_vd(nd, vd))), (nd, Some(vd)));
    }

    #[test]
    fn component_round_trip_preserves_conic_aperture_stop_and_efl() {
        let catalogue = presets();
        let system = SystemBuilder::new()
            .row(Row::new(80.0, 5.0).glass("N-BK7").conic(-0.25).semi_diameter(12.5))
            .row(Row::new(-120.0, 0.0).semi_diameter(11.5))
            .with_stop(1)
            .build(&catalogue)
            .expect("test system");
        let original_efl = efl_of(&system);

        let mut meta = Meta::new();
        meta.insert("source".to_string(), serde_json::Value::String("unit-test".to_string()));
        let options = ExportOptions {
            name: "conic singlet".to_string(),
            description: Some("round-trip test".to_string()),
            meta: Some(meta),
            reference_wavelength_nm: Some(WAVELENGTH_NM),
            meta_on_components: false,
        };
        let export = export_system(&system, &catalogue, &options).expect("export");
        assert!(export.component.is_some());
        assert!(export.assembly.is_none());
        let doc = export.component.as_ref().expect("component");
        assert_eq!(doc.name, "conic singlet");
        assert_eq!(doc.conventions.reference_wavelength_nm, Some(WAVELENGTH_NM));
        assert_eq!(
            doc.meta
                .as_ref()
                .and_then(|meta| meta.get("source"))
                .and_then(serde_json::Value::as_str),
            Some("unit-test")
        );
        assert_eq!(doc.surfaces.len(), 2);
        assert_eq!(
            doc.surfaces[0].geometry,
            GeometrySpec::Conic {
                radius_mm: 80.0,
                conic: -0.25,
            }
        );
        assert_eq!(
            doc.surfaces[1].geometry,
            GeometrySpec::Conic {
                radius_mm: -120.0,
                conic: 0.0,
            }
        );
        assert_eq!(doc.surfaces[0].to_next_mm, Some(5.0));
        assert_eq!(doc.surfaces[1].to_next_mm, None);
        assert!(matches!(
            doc.surfaces[0].aperture.as_ref().and_then(|aperture| aperture.outer.as_ref()),
            Some(ShapeSpec::Circle { radius_mm }) if (*radius_mm - 12.5).abs() < 1e-12
        ));
        assert!(doc.surfaces[1].stop);

        let rebuilt = rebuild_component(doc, &catalogue);
        assert_eq!(rebuilt.surfaces.len(), 2);
        assert!((rebuilt.surfaces[0].thickness_mm - 5.0).abs() < 1e-12);
        assert!((efl_of(&rebuilt) - original_efl).abs() < 1e-9);
        let resolved = rebuilt.resolve().expect("resolve");
        match resolved.surfaces()[0].surface.geometry.radial_profile() {
            Some(RadialProfile::Conic(conic)) => {
                assert!((conic.curvature - 1.0 / 80.0).abs() < 1e-12);
                assert!((conic.conic_constant + 0.25).abs() < 1e-12);
            }
            other => panic!("expected conic, got {other:?}"),
        }
        match &resolved.surfaces()[0].surface.aperture {
            Some(aperture) => match aperture.shape {
                ApertureShape::Circular { radius_mm } => assert!((radius_mm - 12.5).abs() < 1e-12),
                ref other => panic!("expected circular aperture, got {other:?}"),
            },
            None => panic!("aperture missing"),
        }
    }

    #[test]
    fn even_asphere_round_trip_preserves_terms_and_efl() {
        let catalogue = presets();
        let terms = vec![0.0, 2.0e-6, -1.0e-9];
        let system = SystemBuilder::new()
            .row(
                Row::new(100.0, 6.0)
                    .glass("N-BK7")
                    .conic(-1.0)
                    .even_asphere(terms.clone())
                    .semi_diameter(10.0),
            )
            .row(Row::new(-100.0, 0.0).semi_diameter(10.0))
            .build(&catalogue)
            .expect("asphere system");
        let original_efl = efl_of(&system);
        let export = export_system(&system, &catalogue, &ExportOptions::new("asphere bi-convex")).expect("export");
        let doc = export.component.as_ref().expect("component");
        assert_eq!(
            doc.surfaces[0].geometry,
            GeometrySpec::Asphere {
                radius_mm: 100.0,
                conic: -1.0,
                even_coefficients_mm: terms.clone(),
                odd_coefficients_mm: Vec::new(),
            }
        );

        let rebuilt = rebuild_component(doc, &catalogue);
        assert!((efl_of(&rebuilt) - original_efl).abs() < 1e-8);
        let resolved = rebuilt.resolve().expect("resolve");
        match resolved.surfaces()[0].surface.geometry.radial_profile() {
            Some(RadialProfile::Asphere(asphere)) => {
                assert!((asphere.curvature - 0.01).abs() < 1e-12);
                assert!((asphere.conic_constant + 1.0).abs() < 1e-12);
                assert_eq!(asphere.even_coefficients, terms);
                assert!(asphere.odd_coefficients.is_empty());
            }
            other => panic!("expected asphere, got {other:?}"),
        }
        // The base geometry really is an even asphere, not flattened to its conic.
        let sag = resolved.surfaces()[0].surface.geometry.sag(5.0, 0.0);
        assert!(sag.is_some_and(|sag| sag.abs() > 0.0));
    }

    #[test]
    fn assembly_round_trip_preserves_air_plane_components_gaps_and_efl() {
        let catalogue = presets();
        let system = SystemBuilder::new()
            .row(Row::new(50.0, 6.0).glass("N-BK7").semi_diameter(10.0))
            .row(Row::new(-50.0, 12.0).semi_diameter(10.0))
            .row(Row::new(0.0, 4.0).semi_diameter(3.5))
            .row(Row::new(60.0, 5.0).glass("N-BK7").semi_diameter(9.0))
            .row(Row::new(-60.0, 0.0).semi_diameter(9.0))
            .with_stop(0)
            .build(&catalogue)
            .expect("assembly system");
        let original_efl = efl_of(&system);
        let mut meta = Meta::new();
        meta.insert("source".to_string(), serde_json::Value::String("unit-test".to_string()));
        let options = ExportOptions {
            name: "two singlet relay".to_string(),
            description: None,
            meta: Some(meta),
            reference_wavelength_nm: Some(WAVELENGTH_NM),
            meta_on_components: true,
        };
        let export = export_system(&system, &catalogue, &options).expect("export");
        assert!(export.component.is_none());
        let assembly = export.assembly.as_ref().expect("assembly");
        assert_eq!(assembly.name, "two singlet relay");
        assert_eq!(assembly.instances.len(), 3);
        assert_eq!(export.components.len(), 3);
        assert!(export.findings.iter().any(|finding| finding.contains("air-spaced")));
        let origins: Vec<f64> = assembly
            .instances
            .iter()
            .map(|instance| instance.frame.as_ref().expect("frame").decenter_mm[2])
            .collect();
        for (got, want) in origins.iter().zip([0.0, 18.0, 22.0]) {
            assert!((got - want).abs() < 1e-12, "{origins:?}");
        }
        let plane = &export.components[1].document;
        assert_eq!(plane.surfaces.len(), 1);
        assert_eq!(plane.surfaces[0].geometry, GeometrySpec::Plane);
        assert!(export.components[0].document.surfaces[0].stop);
        assert_eq!(
            plane
                .meta
                .as_ref()
                .and_then(|meta| meta.get("source"))
                .and_then(serde_json::Value::as_str),
            Some("unit-test")
        );

        let built = rebuild_assembly(&export, &catalogue);
        let thicknesses: Vec<f64> = built.rows.iter().map(|row| row.thickness_mm).collect();
        for (got, want) in thicknesses.iter().zip([6.0, 12.0, 4.0, 5.0, 0.0]) {
            assert!((got - want).abs() < 1e-12, "{thicknesses:?}");
        }
        assert!((efl_of(&built.system) - original_efl).abs() < 1e-8);
        let resolved = built.system.resolve().expect("resolve");
        assert_eq!(resolved.surfaces().len(), 5);
        assert!(matches!(
            resolved.surfaces()[1]
                .surface
                .geometry
                .radial_profile(),
            Some(RadialProfile::Conic(conic)) if (conic.curvature + 1.0 / 50.0).abs() < 1e-12
        ));
        match &resolved.surfaces()[2].surface.aperture {
            Some(aperture) => match aperture.shape {
                ApertureShape::Circular { radius_mm } => assert!((radius_mm - 3.5).abs() < 1e-12),
                ref other => panic!("expected circular aperture, got {other:?}"),
            },
            None => panic!("air-plane stop aperture missing"),
        }
    }

    #[test]
    fn abbe_and_air_helpers() {
        let cat = taffeta_materials::presets();
        let bk7 = cat.get("N-BK7").expect("BK7 preset");
        assert!(!is_air(&bk7));
        let vac: Arc<dyn Material> = Arc::new(taffeta_core::material::Vacuum);
        assert!(is_air(&vac));
        let vd = abbe_of(bk7.as_ref()).expect("BK7 dispersion");
        assert!((vd - 64.17).abs() < 0.2, "Vd {vd}");
    }
}
