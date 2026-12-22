//! Export a sequential prescription to Taffeta Format 1 documents.
//!
//! This is the reverse of [`crate::document`]: a built [`SequentialSystem`] becomes either one
//! `taffeta.component/1` document (a singlet, a cemented achromat, any single manufactured stack)
//! or a `taffeta.assembly/1` document plus one component per part in air. Components are split
//! where the prescription has an air gap between surfaces; cemented groups stay together as one
//! stack whose surfaces carry their own `medium_after` transitions.
//!
//! The exporter keeps geometry (plane, conic, even and odd asphere, biconic),
//! interaction (refractive and
//! reflective), clear apertures, catalogue-scoped glass references with `nd`/`Vd` fallbacks, and
//! axial spacing. Format 1 has no stop role, no coordinate breaks and no image-plane role, so those
//! are reported as findings or refused rather than silently dropped.

use std::collections::BTreeMap;
use std::sync::Arc;

use taffeta_core::Aperture;
use taffeta_core::InteractionKind;
use taffeta_core::Surface;
use taffeta_core::geometry::RadialProfile;
use taffeta_core::material::{Material, MaterialLibrary, lines};
use taffeta_io::document::validate::{Severity, validate_assembly_with, validate_component};
use taffeta_io::document::{
    ApertureSpec, AssemblyDocument, AssemblyFormat, ComponentDocument, ComponentFormat, ComponentKind, ComponentRef,
    Conventions, FrameSpec, GeometrySpec, InlineMedium, InstanceSpec, InteractionSpec, MediumRef, Meta,
    RefractiveFallback, ShapeSpec, SurfaceSpec,
};
use taffeta_seq::{SequentialSystem, SurfaceRole};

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
    let name = material.name().trim().to_string();
    let nd = material.n(lines::D);
    let vd = abbe_of(material.as_ref());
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
    if let Some(biconic) = surface.geometry.biconic() {
        // The document bridge reads a zero (or non-finite) radius as a flat
        // meridian — the cylinder case — so a flat side exports as 0.0.
        let radius = |radius_mm: f64| {
            if radius_mm.is_finite() { radius_mm } else { 0.0 }
        };
        return Ok(GeometrySpec::Biconic {
            radius_x_mm: radius(biconic.radius_x()),
            conic_x: biconic.kx,
            radius_y_mm: radius(biconic.radius_y()),
            conic_y: biconic.ky,
        });
    }
    match surface.geometry.radial_profile() {
        Some(RadialProfile::Conic(conic)) => {
            if conic.curvature.abs() < 1e-300 {
                Ok(GeometrySpec::Plane)
            } else {
                Ok(GeometrySpec::Conic {
                    radius_mm: 1.0 / conic.curvature,
                    conic: conic.conic_constant,
                })
            }
        }
        Some(RadialProfile::Asphere(asphere)) => {
            let radius_mm = if asphere.curvature.abs() < 1e-300 {
                0.0
            } else {
                1.0 / asphere.curvature
            };
            if asphere.even_coefficients.is_empty() && asphere.odd_coefficients.is_empty() {
                if radius_mm == 0.0 {
                    Ok(GeometrySpec::Plane)
                } else {
                    Ok(GeometrySpec::Conic {
                        radius_mm,
                        conic: asphere.conic_constant,
                    })
                }
            } else {
                Ok(GeometrySpec::Asphere {
                    radius_mm,
                    conic: asphere.conic_constant,
                    even_coefficients_mm: asphere.even_coefficients.clone(),
                    odd_coefficients_mm: asphere.odd_coefficients.clone(),
                })
            }
        }
        None => Err(crate::Error::InvalidParameter(format!(
            "surface {index}: geometry is not a radial plane, conic or asphere, which is all \
             taffeta.component/1 carries in the sequential bridge"
        ))),
    }
}

fn interaction_of(surface: &Surface, index: usize) -> crate::Result<InteractionSpec> {
    match surface.interaction.kind() {
        InteractionKind::Refract => Ok(InteractionSpec::Refractive),
        InteractionKind::Reflect => Ok(InteractionSpec::Reflective),
        InteractionKind::PassThrough => Ok(InteractionSpec::PassThrough),
        InteractionKind::Absorb => Err(crate::Error::InvalidParameter(format!(
            "surface {index}: an absorbing surface has no sequential row in taffeta.component/1"
        ))),
        InteractionKind::Diffract => Err(crate::Error::InvalidParameter(format!(
            "surface {index}: a diffraction grating is not exported by this Format 1 exporter"
        ))),
        InteractionKind::ThinLens => Err(crate::Error::InvalidParameter(format!(
            "surface {index}: an ideal thin lens is not a manufacturable Format 1 stack surface"
        ))),
        InteractionKind::Composite => Err(crate::Error::InvalidParameter(format!(
            "surface {index}: a region-dependent interaction is not a Format 1 stack surface"
        ))),
    }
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
    if aperture.is_obscuration {
        return Err(crate::Error::InvalidParameter(format!(
            "surface {index}: an inverted (obscuring) aperture cannot be written as a Format 1 \
             clear aperture"
        )));
    }
    let outer = shape_of(aperture, index)?;
    let mut obscurations = Vec::new();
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
/// cannot express (coordinate breaks, non-radial freeforms, gratings, absorbing faces, negative
/// gaps, inverted apertures), when the system has no optical surface, or when validation of the
/// produced document reports an error.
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
    // Format 1 spacings are unsigned: a double-pass / return-leg system
    // (e.g. a Mangin mirror written with a negative return gap) cannot be
    // spelled as a manufactured stack. Refuse every negative thickness up
    // front — including rows inside a glass run, which the run-start check
    // below would otherwise never see and would silently drop.
    for (index, row) in rows.iter().enumerate() {
        if index + 1 < rows.len() && row.thickness_mm.is_finite() && row.thickness_mm < 0.0 {
            return Err(crate::Error::InvalidParameter(format!(
                "surface {index}: negative thickness {} mm has no Format 1 representation; \
                 return paths / double passes are refused at export rather than silently \
                 rewritten with the negative gap dropped",
                row.thickness_mm
            )));
        }
    }
    let mut runs: Vec<Run> = Vec::new();
    let mut air_planes = 0usize;
    let mut i = 0usize;
    while i < rows.len() {
        let row = &rows[i];
        if row.role == SurfaceRole::Dummy {
            return Err(crate::Error::InvalidParameter(format!(
                "surface {i}: a reference-plane (dummy) row is not part of Format 1 version 1"
            )));
        }
        if row.break_before.is_some() || row.local_break.is_some() {
            return Err(crate::Error::InvalidParameter(format!(
                "surface {i}: a coordinate break or tilt/decenter is not a Format 1 stack surface"
            )));
        }
        if !row.thickness_mm.is_finite() {
            return Err(crate::Error::InvalidParameter(format!(
                "surface {i}: thickness {} is not finite",
                row.thickness_mm
            )));
        }
        if i + 1 < rows.len() && row.thickness_mm < 0.0 {
            return Err(crate::Error::InvalidParameter(format!(
                "surface {i}: negative thickness {} mm has no Format 1 representation",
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
            return Err(crate::Error::InvalidParameter(format!(
                "surface {i}: a surface with air on both sides has no Format 1 component representation"
            )));
        }
        if !air_after[i] {
            let start = i;
            let mut indices = vec![i];
            let mut j = i + 1;
            while j < rows.len() {
                if rows[j].role == SurfaceRole::Dummy || rows[j].break_before.is_some() || rows[j].local_break.is_some()
                {
                    return Err(crate::Error::InvalidParameter(format!(
                        "surface {j}: a coordinate break, reference plane or tilted surface cannot \
                         be written as a Format 1 stack surface"
                    )));
                }
                if !rows[j].thickness_mm.is_finite() || (j + 1 < rows.len() && rows[j].thickness_mm < 0.0) {
                    return Err(crate::Error::InvalidParameter(format!(
                        "surface {j}: negative thickness {} mm has no Format 1 representation; \
                         return paths / double passes are refused at export rather than silently \
                         rewritten with the negative gap dropped",
                        rows[j].thickness_mm
                    )));
                }
                indices.push(j);
                if air_after[j] {
                    break;
                }
                if j + 1 == rows.len() {
                    return Err(crate::Error::InvalidParameter(format!(
                        "surface {start}: the component ends inside the medium after surface {j}"
                    )));
                }
                j += 1;
            }
            let last = *indices.last().unwrap_or(&start);
            if !air_after[last] {
                return Err(crate::Error::InvalidParameter(format!(
                    "surface {start}: the component never returns to air"
                )));
            }
            runs.push(Run { indices });
            i = last + 1;
            continue;
        }
        return Err(crate::Error::InvalidParameter(format!(
            "surface {i}: a surface entered from glass and followed by air has no matching front \
             surface in this stack"
        )));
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
    let mut stop_surfaces = 0usize;
    for (run_index, run) in runs.iter().enumerate() {
        let bulk = if let Some(first_glass) = run
            .indices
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
            let mut meta: Option<Meta> = None;
            if row.role == SurfaceRole::Stop {
                stop_surfaces += 1;
                let mut map = Meta::new();
                map.insert("stop".to_string(), serde_json::Value::Bool(true));
                meta = Some(map);
            }
            if row.surface.coating.is_some() {
                coating_surfaces += 1;
            }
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
                interaction,
                coating: None,
                coating_spec: None,
                aperture,
                to_next_mm,
                medium_after,
                tolerances: None,
                fabrication: None,
                meta,
            });
        }
        let component_name = if multi {
            format!("{name} / part {}", run_index + 1)
        } else {
            name.clone()
        };
        let doc_meta = if !multi || options.meta_on_components {
            options.meta.clone()
        } else {
            None
        };
        let component = ComponentDocument {
            format: ComponentFormat::V1,
            kind: ComponentKind::Stack,
            name: component_name,
            catalogue_order: None,
            description: options.description.clone(),
            conventions: Conventions {
                reference_wavelength_nm: options.reference_wavelength_nm,
                ..Conventions::default()
            },
            medium: bulk,
            datums: BTreeMap::new(),
            outline: None,
            surfaces,
            tolerances: None,
            fabrication: None,
            meta: doc_meta,
        };
        let diagnostics = validate_component(&component);
        if let Some(error) = diagnostics.iter().find(|d| d.severity == Severity::Error) {
            return Err(crate::Error::InvalidParameter(format!(
                "{} at {}: {}",
                error.code, error.path, error.message
            )));
        }
        components.push(NamedComponent {
            file: if multi {
                format!("c{}.component.json", run_index + 1)
            } else {
                "component.json".to_string()
            },
            document: component,
        });
    }

    if coating_surfaces > 0 {
        findings.push(format!(
            "coatings were present on {coating_surfaces} surface(s) and are not carried; the \
             prescription geometry and media are complete"
        ));
    }
    if stop_surfaces > 0 {
        findings.push(format!(
            "Format 1 version 1 has no stop role; {stop_surfaces} stop surface(s) carry their \
             aperture and meta.stop = true"
        ));
    }
    if air_planes > 0 {
        findings.push(format!(
            "{air_planes} air-spaced plane/spherical surface(s) were kept as single-surface \
             components; with air on both sides they do not deflect the ray and retain their \
             clear aperture"
        ));
    }
    if image_index.is_some() {
        findings.push(
            "the trailing image plane is not a manufactured surface and is not part of the \
             component or assembly document"
                .to_string(),
        );
    }

    if !multi {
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
    let assembly = AssemblyDocument {
        format: AssemblyFormat::V1,
        name: name.clone(),
        catalogue_order: None,
        description: options.description.clone(),
        conventions: Conventions {
            reference_wavelength_nm: options.reference_wavelength_nm,
            ..Conventions::default()
        },
        datums: BTreeMap::new(),
        instances,
        interfaces: Vec::new(),
        tolerances: None,
        fabrication: None,
        meta: options.meta.clone(),
    };
    let export = Format1Export {
        component: None,
        assembly: Some(assembly),
        components,
        findings,
    };
    export.validate()?;
    Ok(export)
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
        assert!(export.findings.iter().any(|finding| finding.contains("stop role")));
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
            doc.surfaces[0].aperture.as_ref().map(|aperture| &aperture.outer),
            Some(ShapeSpec::Circle { radius_mm }) if (*radius_mm - 12.5).abs() < 1e-12
        ));
        assert_eq!(
            doc.surfaces[1]
                .meta
                .as_ref()
                .and_then(|meta| meta.get("stop"))
                .and_then(serde_json::Value::as_bool),
            Some(true)
        );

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
        assert!(export.findings.iter().any(|finding| finding.contains("stop role")));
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
        assert_eq!(
            export.components[0].document.surfaces[0]
                .meta
                .as_ref()
                .and_then(|meta| meta.get("stop"))
                .and_then(serde_json::Value::as_bool),
            Some(true)
        );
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
