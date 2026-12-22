//! Format documents become traceable systems.
//!
//! [`component_rows`] turns one `taffeta.component/1` document into the engine's [`Row`]s, and
//! [`assembly_system`] places those components and builds a [`SequentialSystem`] from the whole
//! assembly. Placement comes from the document resolver, never from a second implementation here.
//!
//! A [`Row`] carries a radius, conic constant, even asphere, mirror flag, grating, circular
//! semi-diameter, medium and coating. The bridge reports approximations such as a grating vector
//! away from x or a non-circular aperture. An absorbing face or thin lens is a build error.
//!
//! A medium the catalogue does not hold is modelled here rather than dropped: `n_d` with `V_d`
//! becomes a [`ModelGlass`], registered in a copy of the catalogue under a key that carries the
//! declared name *and* the numbers, so it can neither shadow the catalogue's own `N-BK7` nor merge
//! with a different melt of the same name. The materials a build invents are returned in
//! [`ComponentBuild::materials`] and [`ComponentBuild::catalogue`] registers them.

use std::collections::BTreeMap;
use std::sync::Arc;

use taffeta_coatings::{CoatingCatalogue, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::Coating;
use taffeta_core::material::{Constant, Material, MaterialLibrary};
use taffeta_io::document::{
    ApertureSpec, AssemblyDocument, CoatingLayer, CoatingPolicy, CoatingRef, ComponentDocument, ComponentKind,
    ComponentRef, FrameSpec, GeometrySpec, GratingSide, InteractionSpec, MediumRef, ShapeSpec, SurfaceAddress,
    SurfaceSpec, resolve_placements,
};
use taffeta_materials::{ModelGlass, NavetteMaterial};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Grating, MediumSpec, Row, SystemBuilder};

use crate::{Error, Result};

/// How close an assembly must be to the axis for the sequential bridge to accept it, in mm or
/// degrees. A sequential system has one axis; a part off it is another system.
const ON_AXIS: f64 = 1e-9;

/// The wavelength range a modelled glass is declared valid over, in nm.
///
/// [`ModelGlass`] is fitted at the `d`, `C`, `F` and `g` lines and is only reliable across the
/// visible; the range is declared so a trace further into the infrared reports an undefined index
/// instead of an invented one. It matches the range the `.zmx` importer gives the same fit.
const MODEL_GLASS_RANGE_NM: (f64, f64) = (400.0, 700.0);

/// What the bridge could not carry, and where.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Finding {
    /// Which kind of loss.
    pub kind: FindingKind,
    /// Dotted path: `l1.surfaces[0].coating`, or `doublet.instances[L2]`.
    pub path: String,
    /// What was done instead.
    pub detail: String,
}

/// The kinds of loss a [`Finding`] reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FindingKind {
    /// An optional named coating was unavailable and supplied no fallback.
    CoatingDropped,
    /// Several glass entries matched at the winning spelling rank.
    GlassAmbiguous,
    /// Several coating entries matched at the winning spelling rank.
    CoatingAmbiguous,
    /// Only the design order was carried; neighbouring orders and the efficiency table were not.
    GratingOrderSingle,
    /// The grating vector is not along x, and a [`Row`] has no other direction.
    GratingDirectionDropped,
    /// The clear aperture is not a centred circle; only its extent could be carried.
    ApertureApproximated,
    /// The catalogue does not hold the medium, so the bridge modelled it: a normal-line glass
    /// fitted from `n_d` and `V_d`, or a constant index when either is unusable.
    DispersionModelled,
    /// One assembly declares the same medium name with different numbers; each surface keeps its
    /// own values rather than the first one winning.
    MediumConflict,
    /// A cemented joint declared no cement, so the gap is ambient.
    CementMissing,
    /// The assembly states no image plane, so the last row carries no thickness.
    NoImagePlane,
}

impl Finding {
    fn new(kind: FindingKind, path: impl Into<String>, detail: impl Into<String>) -> Self {
        Self {
            kind,
            path: path.into(),
            detail: detail.into(),
        }
    }
}

/// A component as engine rows, plus what the bridge had to drop.
#[derive(Debug, Clone)]
pub struct ComponentBuild {
    /// One row per component surface, in order.
    pub rows: Vec<Row>,
    /// Everything the conversion could not carry exactly.
    pub findings: Vec<Finding>,
    /// Materials and aliases the bridge adds to preserve the modelled or resolved glass.
    /// These have to be registered in the catalogue the rows are built against —
    /// [`ComponentBuild::catalogue`] does it.
    pub materials: Vec<(String, Arc<dyn Material>)>,
}

impl ComponentBuild {
    /// `base` with this component's modelled media and aliases registered in `document`.
    #[must_use]
    pub fn catalogue(&self, base: &MaterialLibrary) -> MaterialLibrary {
        let mut catalogue = base.clone();
        for (key, material) in &self.materials {
            catalogue.insert_as_in("document", key, Arc::clone(material));
        }
        catalogue
    }
}

/// An assembly as a traceable system, plus its placements and findings.
#[derive(Debug, Clone)]
pub struct AssemblyBuild {
    /// The sequential system: every instance on one axis, in placement order.
    pub system: SequentialSystem,
    /// The row chain the system was built from, with each joint's gap and medium filled in.
    pub rows: Vec<Row>,
    /// The resolved placement of each instance, in the assembly root frame.
    pub placements: BTreeMap<String, FrameSpec>,
    /// Everything the conversion could not carry exactly.
    pub findings: Vec<Finding>,
}

/// One component document as engine rows.
///
/// The bridge resolves glass names and models any supplied fallback. Use
/// [`ComponentBuild::catalogue`] with the builder to carry those models and any scoped aliases.
/// Use [`component_rows_with_coatings`] to supply named stacks.
pub fn component_rows(component: &ComponentDocument, catalogue: &MaterialLibrary) -> Result<ComponentBuild> {
    component_rows_with_coatings(component, catalogue, &CoatingCatalogue::new())
}

/// Builds component rows using named coating stacks as well as a glass library.
pub fn component_rows_with_coatings(
    component: &ComponentDocument,
    catalogue: &MaterialLibrary,
    coatings: &CoatingCatalogue,
) -> Result<ComponentBuild> {
    let order = catalogue_order(component.catalogue_order.as_deref());
    let catalogues = Catalogues {
        materials: catalogue,
        coatings,
        order: &order,
    };
    let mut findings = Vec::new();
    let mut media = Media::default();
    let rows = rows_for(component, &catalogues, &mut findings, &mut media)?;
    Ok(ComponentBuild {
        rows,
        findings,
        materials: media.materials.into_iter().collect(),
    })
}

/// One component's rows, accumulating its media into `media`.
///
/// This is the whole of [`component_rows`] apart from collecting the results, so an assembly can
/// share one [`Media`] across its parts and report a name declared twice with different numbers.
fn rows_for(
    component: &ComponentDocument,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
    media: &mut Media,
) -> Result<Vec<Row>> {
    match component.kind {
        ComponentKind::Stack => {}
    }
    let name = &component.name;
    let mut rows = Vec::with_capacity(component.surfaces.len());
    for (index, surface) in component.surfaces.iter().enumerate() {
        let path = format!("{name}.surfaces[{index}]");
        rows.push(surface_row(surface, index, &path, catalogues, findings, media)?);
    }
    Ok(rows)
}

fn surface_row(
    surface: &SurfaceSpec,
    index: usize,
    path: &str,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
    media: &mut Media,
) -> Result<Row> {
    let thickness_mm = surface.to_next_mm.unwrap_or(0.0);
    // A zero (or non-finite) biconic radius is a flat meridian — the same
    // convention the Format 1 exporter writes for a cylinder's flat side,
    // and the one Zemax uses for its x radius.
    let flat = |radius_mm: f64| {
        if radius_mm == 0.0 || !radius_mm.is_finite() {
            f64::INFINITY
        } else {
            radius_mm
        }
    };
    let mut row = match &surface.geometry {
        GeometrySpec::Plane => Row::new(0.0, thickness_mm),
        GeometrySpec::Conic { radius_mm, conic } => Row::new(*radius_mm, thickness_mm).conic(*conic),
        GeometrySpec::Asphere { radius_mm, conic, .. } => Row::new(*radius_mm, thickness_mm).conic(*conic),
        GeometrySpec::Biconic {
            radius_x_mm,
            conic_x,
            radius_y_mm,
            conic_y,
        } => Row::new(flat(*radius_x_mm), thickness_mm).biconic(
            flat(*radius_x_mm),
            *conic_x,
            flat(*radius_y_mm),
            *conic_y,
        ),
        other => {
            return Err(Error::InvalidParameter(format!(
                "{path}: {} is not a surface a sequential row carries; it is a stack element with \
                 a non-conic base, and flattening it would trace another system",
                geometry_name(other)
            )));
        }
    };

    if let GeometrySpec::Asphere {
        even_coefficients_mm,
        odd_coefficients_mm,
        ..
    } = &surface.geometry
    {
        if !even_coefficients_mm.is_empty() {
            row = row.even_asphere(even_coefficients_mm.clone());
        }
        if !odd_coefficients_mm.is_empty() {
            row = row.odd_asphere(odd_coefficients_mm.clone());
        }
    }

    match &surface.interaction {
        InteractionSpec::Refractive => {}
        InteractionSpec::Reflective => row = row.mirror(),
        InteractionSpec::PassThrough => row = row.dummy(),
        InteractionSpec::Absorbing { .. } => {
            return Err(Error::InvalidParameter(format!(
                "{path}: an absorbing face stops the ray, and a sequential row has no way to say \
                 so; drop the face or trace the assembly non-sequentially"
            )));
        }
        InteractionSpec::ThinLens { focal_length_mm } => {
            return Err(Error::InvalidParameter(format!(
                "{path}: an ideal thin lens (f = {focal_length_mm} mm) is not a sequential row; \
                 give it a real radius and a glass"
            )));
        }
        InteractionSpec::Diffractive {
            grating,
            side,
            design_order,
            orders,
            guided_order0: _,
            efficiency,
        } => {
            if grating.angle_deg.abs() > ON_AXIS {
                findings.push(Finding::new(
                    FindingKind::GratingDirectionDropped,
                    format!("{path}.interaction.grating.angle_deg"),
                    format!(
                        "the grating vector is {} deg from +x; the row model carries it along x \
                         only",
                        grating.angle_deg
                    ),
                ));
            }
            if orders.len() > 1 || !efficiency.is_empty() {
                findings.push(Finding::new(
                    FindingKind::GratingOrderSingle,
                    format!("{path}.interaction"),
                    format!(
                        "order {design_order} is traced and {} other order(s) are not; an \
                         efficiency table is not a row property",
                        orders.len().saturating_sub(1)
                    ),
                ));
            }
            row = row.grating(Grating::new(grating.period_mm, *design_order).along_x());
            if matches!(side, GratingSide::Reflect) {
                row = row.mirror();
            }
        }
    }

    if let Some(reference) = &surface.coating
        && let Some(coating) = resolve_coating(reference, index, &format!("{path}.coating"), catalogues, findings)?
    {
        row = row.coating(coating);
    }

    if let Some(aperture) = &surface.aperture {
        row = apply_aperture(row, aperture, path, findings);
    }

    let medium = match &surface.medium_after {
        Some(reference) => medium_spec(
            reference,
            index,
            &format!("{path}.medium_after"),
            catalogues,
            findings,
            media,
        )?,
        None => MediumSpec::Air,
    };
    Ok(match medium {
        MediumSpec::Air => row,
        MediumSpec::Glass(name) => row.glass(name),
        MediumSpec::Index(index) => row.index(index),
    })
}

fn apply_aperture(row: Row, aperture: &ApertureSpec, path: &str, findings: &mut Vec<Finding>) -> Row {
    let exact = aperture.obscurations.is_empty() && aperture.decenter_mm.is_none();
    let (radius, exact) = match &aperture.outer {
        ShapeSpec::Circle { radius_mm } if exact => (*radius_mm, true),
        ShapeSpec::Circle { radius_mm } => (*radius_mm, false),
        ShapeSpec::Ellipse {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => (semi_axis_x_mm.max(*semi_axis_y_mm), false),
        ShapeSpec::Rectangle {
            half_width_mm,
            half_height_mm,
        } => (half_width_mm.hypot(*half_height_mm), false),
        ShapeSpec::Polygon { vertices_mm } => (
            vertices_mm.iter().map(|[x, y]| x.hypot(*y)).fold(0.0_f64, f64::max),
            false,
        ),
        ShapeSpec::HalfPlane { .. } | ShapeSpec::Intersection { .. } => {
            findings.push(Finding::new(
                FindingKind::ApertureApproximated,
                format!("{path}.aperture"),
                "the clear region is a half-plane or an intersection of shapes, which a row cannot \
                 carry; the surface is left unbounded",
            ));
            return row;
        }
    };
    if !exact {
        findings.push(Finding::new(
            FindingKind::ApertureApproximated,
            format!("{path}.aperture"),
            format!(
                "the clear region is not a centred circle; the row carries its extent, {radius} mm \
                 semi-diameter, so the shape and any obscuration are not applied"
            ),
        ));
    }
    if radius > 0.0 { row.semi_diameter(radius) } else { row }
}

/// The media one document declares that the catalogue does not hold.
#[derive(Debug, Default)]
struct Media {
    /// Registered materials, keyed by the declared name and the numbers it was fitted from.
    materials: BTreeMap<String, Arc<dyn Material>>,
    /// Every medium the document declared inline or as a fallback, for conflict reporting.
    declared: Vec<(String, f64, Option<f64>)>,
}

fn catalogue_order(order: Option<&[String]>) -> Vec<&str> {
    order.unwrap_or_default().iter().map(String::as_str).collect()
}

struct Catalogues<'a> {
    materials: &'a MaterialLibrary,
    coatings: &'a CoatingCatalogue,
    order: &'a [&'a str],
}

fn medium_spec(
    reference: &MediumRef,
    surface: usize,
    path: &str,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
    media: &mut Media,
) -> Result<MediumSpec> {
    let (name, scope, fallback) = match reference {
        MediumRef::Ref { r#ref, fallback, .. } => (r#ref, None, fallback),
        MediumRef::ScopedRef {
            r#ref,
            catalogue,
            fallback,
            ..
        } => (r#ref, Some(catalogue.as_str()), fallback),
        MediumRef::Inline { inline, .. } => {
            return Ok(modelled_medium(
                &inline.name,
                inline.nd,
                inline.vd,
                path,
                findings,
                media,
            ));
        }
    };
    let restricted = scope.map(|catalogue| [catalogue]);
    let order = restricted.as_ref().map_or(catalogues.order, |one| one.as_slice());
    if let Some(resolution) = catalogues.materials.resolve(name, order) {
        if let Some(detail) = resolution.ambiguity() {
            findings.push(Finding::new(FindingKind::GlassAmbiguous, path, detail));
        }
        let winner = resolution.winner;
        if catalogues
            .materials
            .get(name)
            .is_some_and(|legacy| Arc::ptr_eq(&legacy, &winner.value))
        {
            return Ok(MediumSpec::Glass(name.clone()));
        }
        let stem = format!("<document glass: {}:{}>", winner.catalogue, winner.name);
        let mut key = stem.clone();
        let mut suffix = 2;
        while catalogues.materials.get(&key).is_some()
            || media.materials.iter().any(|(registered, material)| {
                registered.eq_ignore_ascii_case(&key) && !Arc::ptr_eq(material, &winner.value)
            })
        {
            key = format!("{stem} {suffix}");
            suffix += 1;
        }
        media.materials.insert(key.clone(), Arc::clone(&winner.value));
        return Ok(MediumSpec::Glass(key));
    }
    if let Some(fallback) = fallback {
        return Ok(modelled_medium(name, fallback.nd, fallback.vd, path, findings, media));
    }
    let (name, suggestion) = if order.is_empty() {
        (
            name.clone(),
            catalogues.materials.closest_name(name).map(str::to_string),
        )
    } else {
        (format!("{name} (catalogue search: {})", order.join(", ")), None)
    };
    Err(Error::UnknownGlass {
        surface,
        name,
        suggestion,
    })
}

fn resolve_coating(
    reference: &CoatingRef,
    surface: usize,
    path: &str,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
) -> Result<Option<Arc<dyn Coating>>> {
    let (name, scope, fallback, optional) = match reference {
        CoatingRef::Ref { r#ref, fallback } => (r#ref, None, fallback, false),
        CoatingRef::ExtendedRef {
            r#ref,
            catalogue,
            fallback,
            optional,
        } => (r#ref, catalogue.as_deref(), fallback, optional.unwrap_or(false)),
        CoatingRef::Stack { layers } => {
            return Ok(Some(explicit_coating(layers, surface, path, catalogues, findings)?));
        }
    };
    let restricted = scope.map(|catalogue| [catalogue]);
    let order = restricted.as_ref().map_or(catalogues.order, |one| one.as_slice());
    if let Some(resolution) = catalogues.coatings.resolve(name, order) {
        if let Some(detail) = resolution.ambiguity() {
            findings.push(Finding::new(FindingKind::CoatingAmbiguous, path, detail));
        }
        let stack = &resolution.winner.value;
        let mut registry = MaterialRegistry::new();
        for (index, layer) in stack.layers().iter().enumerate() {
            let layer_path = format!("{path}.layers[{index}].material");
            let reference = MediumRef::Ref {
                r#ref: layer.material.clone(),
                fallback: None,
                tolerances: None,
            };
            let material = layer_material(&reference, surface, &layer_path, catalogues, findings)?;
            registry.insert_as(&layer.material, material);
        }
        return Ok(Some(Arc::new(NavetteCoating::new(stack.clone(), registry))));
    }
    if let Some(fallback) = fallback {
        return Ok(Some(explicit_coating(
            &fallback.layers,
            surface,
            path,
            catalogues,
            findings,
        )?));
    }
    let mut detail = format!("unknown coating `{name}`");
    if !order.is_empty() {
        detail.push_str(&format!(" (catalogue search: {})", order.join(", ")));
    }
    if optional {
        findings.push(Finding::new(
            FindingKind::CoatingDropped,
            path,
            format!("{detail}; tracing bare"),
        ));
        return Ok(None);
    }
    Err(Error::InvalidParameter(format!("{path}: {detail}")))
}

fn explicit_coating(
    layers: &[CoatingLayer],
    surface: usize,
    path: &str,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
) -> Result<Arc<dyn Coating>> {
    let mut registry = MaterialRegistry::new();
    let mut stack = LayerStack::empty();
    for (index, layer) in layers.iter().enumerate() {
        let layer_path = format!("{path}.layers[{index}]");
        if !layer.thickness_nm.is_finite() || layer.thickness_nm < 0.0 {
            return Err(Error::InvalidParameter(format!(
                "{layer_path}.thickness_nm must be nonnegative and finite"
            )));
        }
        let material = layer_material(
            &layer.material,
            surface,
            &format!("{layer_path}.material"),
            catalogues,
            findings,
        )?;
        registry.insert_as(&layer_path, material);
        stack.push(LayerSpec::new(layer_path, layer.thickness_nm));
    }
    Ok(Arc::new(NavetteCoating::new(stack, registry)))
}

fn layer_material(
    reference: &MediumRef,
    surface: usize,
    path: &str,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
) -> Result<Arc<dyn Material>> {
    let mut media = Media::default();
    match medium_spec(reference, surface, path, catalogues, findings, &mut media)? {
        MediumSpec::Glass(key) => media
            .materials
            .remove(&key)
            .or_else(|| catalogues.materials.get(&key))
            .ok_or_else(|| Error::InvalidParameter(format!("{path}: unresolved layer material `{key}`"))),
        MediumSpec::Index(index) => Ok(Arc::new(Constant::real(reference.name(), index))),
        MediumSpec::Air => Ok(Arc::new(taffeta_core::material::Vacuum)),
    }
}

/// A medium the catalogue does not hold, as a normal-line glass when the numbers allow one.
///
/// `n_d` with an Abbe number is a [`ModelGlass`] fit, which is dispersive; anything less is a
/// constant index, and the [`Finding`] says which and why.
fn modelled_medium(
    declared: &str,
    nd: f64,
    vd: Option<f64>,
    path: &str,
    findings: &mut Vec<Finding>,
    media: &mut Media,
) -> MediumSpec {
    media.declared.push((declared.to_owned(), nd, vd));
    let fit = match vd {
        Some(vd) if nd.is_finite() && nd > 1.0 && vd.is_finite() && vd > 0.0 => {
            ModelGlass::new(nd, vd).ok().map(|model| (vd, model))
        }
        _ => None,
    };
    let Some((abbe, model)) = fit else {
        findings.push(Finding::new(
            FindingKind::DispersionModelled,
            path,
            constant_reason(nd, vd),
        ));
        return MediumSpec::Index(nd);
    };
    // The numbers distinguish melts with the same declared name.
    let key = format!("{declared} (nd={nd}, vd={abbe})");
    let material: Arc<dyn Material> = Arc::new(
        NavetteMaterial::new(key.clone(), model).with_validity(MODEL_GLASS_RANGE_NM.0, MODEL_GLASS_RANGE_NM.1),
    );
    media.materials.insert(key.clone(), material);
    findings.push(Finding::new(
        FindingKind::DispersionModelled,
        path,
        format!("modelled from n_d = {nd}, V_d = {abbe} (normal-line glass)"),
    ));
    MediumSpec::Glass(key)
}

/// Why a medium stayed a constant index, in the words of whoever has to fix the file.
fn constant_reason(nd: f64, vd: Option<f64>) -> String {
    match vd {
        None => "no V_d given, so the index is constant".to_owned(),
        Some(_) if !(nd.is_finite() && nd > 1.0) => {
            format!("n_d = {nd} is not an index a glass can have, so the index is constant")
        }
        Some(vd) if !(vd.is_finite() && vd > 0.0) => {
            format!("V_d = {vd} is not an Abbe number, so the index is constant")
        }
        Some(vd) => format!("no normal-line glass fits n_d = {nd} and V_d = {vd}, so the index is constant"),
    }
}

/// One finding per name an assembly declares with more than one set of numbers.
///
/// Neither declaration is wrong and neither is dropped: each surface traces its own values. What
/// an assembly may not do is pretend one name means one glass.
fn conflicts(name: &str, declared: &[(String, f64, Option<f64>)]) -> Vec<Finding> {
    let mut groups: BTreeMap<String, Vec<(String, f64, Option<f64>)>> = BTreeMap::new();
    for (declared_name, nd, vd) in declared {
        let group = groups.entry(declared_name.to_ascii_lowercase()).or_default();
        if !group
            .iter()
            .any(|(_, other_nd, other_vd)| other_nd == nd && other_vd == vd)
        {
            group.push((declared_name.clone(), *nd, *vd));
        }
    }
    groups
        .into_values()
        .filter(|group| group.len() > 1)
        .map(|group| {
            let values: Vec<String> = group
                .iter()
                .map(|(_, nd, vd)| match vd {
                    Some(vd) => format!("n_d = {nd}, V_d = {vd}"),
                    None => format!("n_d = {nd} and no V_d"),
                })
                .collect();
            Finding::new(
                FindingKind::MediumConflict,
                format!("{name}.instances[*].component.medium"),
                format!(
                    "`{}` is declared with {}; each surface keeps its own values",
                    group[0].0,
                    values.join(" and ")
                ),
            )
        })
        .collect()
}

fn geometry_name(geometry: &GeometrySpec) -> &'static str {
    match geometry {
        GeometrySpec::Plane => "a plane",
        GeometrySpec::Conic { .. } => "a conic",
        GeometrySpec::Asphere { .. } => "an asphere",
        GeometrySpec::Biconic { .. } => "a biconic",
        GeometrySpec::XyPolynomial { .. } => "an XY polynomial",
        GeometrySpec::Zernike { .. } => "a Zernike surface",
        GeometrySpec::ForbesQcon { .. } => "a Forbes Q-con",
        GeometrySpec::ForbesQbfs { .. } => "a Forbes Q-bfs",
    }
}

/// One instance's rows and where its first vertex sits.
struct Piece {
    id: String,
    origin_mm: f64,
    track_mm: f64,
    rows: Vec<Row>,
}

/// An assembly as one sequential system.
///
/// Version 1 is a stack: every instance must sit on the axis, in one order, without overlapping
/// its neighbour. That is what the sequential engine can trace, and an assembly that is two
/// branches rather than one chain is not one — it is refused instead of flattened into fiction.
pub fn assembly_system(
    assembly: &AssemblyDocument,
    load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
    catalogue: &MaterialLibrary,
) -> Result<AssemblyBuild> {
    assembly_system_with_coatings(assembly, load, catalogue, &CoatingCatalogue::new())
}

/// Builds a placed sequential assembly using named coating stacks as well as a glass library.
pub fn assembly_system_with_coatings(
    assembly: &AssemblyDocument,
    load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
    catalogue: &MaterialLibrary,
    coatings: &CoatingCatalogue,
) -> Result<AssemblyBuild> {
    let order = catalogue_order(assembly.catalogue_order.as_deref());
    let catalogues = Catalogues {
        materials: catalogue,
        coatings,
        order: &order,
    };
    let resolved = resolve_placements(assembly, load);
    let Some(placements) = resolved.placements else {
        let first_error = resolved
            .diagnostics
            .iter()
            .find(|diagnostic| diagnostic.is_error())
            .map(|diagnostic| format!("{} at {}: {}", diagnostic.code, diagnostic.path, diagnostic.message))
            .unwrap_or_else(|| "the placement resolver refused the assembly".to_owned());
        return Err(Error::InvalidParameter(format!(
            "`{}` does not resolve: {first_error}",
            assembly.name
        )));
    };

    let mut findings = Vec::new();
    let mut media = Media::default();
    let mut pieces = Vec::with_capacity(assembly.instances.len());
    for instance in &assembly.instances {
        let Some(frame) = placements.get(&instance.id) else {
            continue;
        };
        let Some(mut component) = component_of(instance, load) else {
            return Err(Error::InvalidParameter(format!(
                "instance `{}` names a component the loader did not supply",
                instance.id
            )));
        };
        check_on_axis(&instance.id, frame)?;
        let replacements = interface_coatings(assembly, &instance.id, &mut component)?;
        let component_order = catalogue_order(component.catalogue_order.as_deref());
        let component_catalogues = Catalogues {
            order: component
                .catalogue_order
                .as_ref()
                .map_or(catalogues.order, |_| component_order.as_slice()),
            ..catalogues
        };
        let mut rows = rows_for(&component, &component_catalogues, &mut findings, &mut media)?;
        for (face, path, reference) in replacements {
            if let Some(coating) = resolve_coating(reference, face, &path, &catalogues, &mut findings)? {
                rows[face].coating = Some(taffeta_seq::builder::RowCoating(coating));
            }
        }
        let track_mm = component
            .surfaces
            .iter()
            .map(|surface| surface.to_next_mm.unwrap_or(0.0))
            .sum();
        pieces.push(Piece {
            id: instance.id.clone(),
            origin_mm: frame.decenter_mm[2],
            track_mm,
            rows,
        });
    }
    pieces.sort_by(|a, b| a.origin_mm.total_cmp(&b.origin_mm));

    for pair in pieces.windows(2) {
        let (first, second) = (&pair[0], &pair[1]);
        if first.origin_mm + first.track_mm > second.origin_mm + ON_AXIS {
            return Err(Error::InvalidParameter(format!(
                "instances `{}` and `{}` overlap along the axis ({} mm track from {} mm, next starts \
                 at {} mm); a sequential chain cannot fold one part inside another",
                first.id, second.id, first.track_mm, first.origin_mm, second.origin_mm
            )));
        }
    }

    if pieces.is_empty() {
        return Err(Error::InvalidParameter(format!(
            "`{}` has no placeable instance",
            assembly.name
        )));
    }

    // The joint of piece `index` is the gap to piece `index + 1`, and what fills it.
    let starts: Vec<f64> = pieces.iter().map(|piece| piece.origin_mm).collect();
    let ids: Vec<String> = pieces.iter().map(|piece| piece.id.clone()).collect();
    let mut rows: Vec<Row> = Vec::new();
    for index in 0..pieces.len() {
        let origin_mm = starts[index];
        let track_mm = pieces[index].track_mm;
        let next = starts.get(index + 1).copied().map(|next| next - (origin_mm + track_mm));
        let joint = match next {
            Some(gap_mm) => {
                // An unknown cement is an error naming the row the gap follows, which is the row
                // whose trailing medium it would become.
                let medium = joint_medium(
                    assembly,
                    &ids[index],
                    &ids[index + 1],
                    rows.len(),
                    &catalogues,
                    &mut findings,
                    &mut media,
                )?;
                Some((gap_mm, medium))
            }
            None => {
                findings.push(Finding::new(
                    FindingKind::NoImagePlane,
                    format!("{}.instances[{}]", assembly.name, ids[index]),
                    "the assembly states no image plane, so the last row carries no thickness",
                ));
                None
            }
        };
        let piece = &mut pieces[index];
        if let Some(last) = piece.rows.last_mut() {
            match joint {
                Some((gap_mm, medium)) => {
                    last.thickness_mm = gap_mm;
                    last.medium = medium;
                }
                None => {
                    last.thickness_mm = 0.0;
                    last.medium = MediumSpec::Air;
                }
            }
        }
        rows.extend(piece.rows.iter().cloned());
    }

    for finding in conflicts(&assembly.name, &media.declared) {
        findings.push(finding);
    }

    // The rows name modelled media by key, so the build runs against a copy of the caller's
    // catalogue with every component's and every cement's material registered. The caller's
    // catalogue is left as it was.
    let mut working = catalogue.clone();
    for (key, material) in media.materials {
        working.insert_as_in("document", &key, material);
    }

    let mut builder = SystemBuilder::new();
    for row in &rows {
        builder = builder.row(row.clone());
    }
    let system = builder.build(&working)?;

    Ok(AssemblyBuild {
        system,
        rows,
        placements,
        findings,
    })
}

/// The medium the joint between two parts puts in the gap: the cement when an interface spans
/// them, ambient otherwise.
///
/// # Errors
/// [`Error::UnknownGlass`] when a cement names a medium neither the catalogue nor a fallback
/// covers. The gap is not traced in air instead: a joint the file says is cemented is not a joint
/// in air, and the difference is invisible in the result.
fn joint_medium(
    assembly: &AssemblyDocument,
    first_id: &str,
    second_id: &str,
    surface: usize,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
    media: &mut Media,
) -> Result<MediumSpec> {
    let cement = assembly.interfaces.iter().enumerate().find(|(_, interface)| {
        if !matches!(interface.kind, taffeta_io::document::InterfaceKind::Cemented) {
            return false;
        }
        let mentions: Vec<&str> = interface
            .between
            .iter()
            .filter_map(|address| address.split('/').next())
            .collect();
        mentions.contains(&first_id) && mentions.contains(&second_id)
    });
    let Some((interface_index, interface)) = cement else {
        return Ok(MediumSpec::Air);
    };
    let Some(reference) = &interface.cement else {
        findings.push(Finding::new(
            FindingKind::CementMissing,
            format!("interfaces({first_id} -> {second_id})"),
            "a cemented joint declares no cement, so the gap is traced in air",
        ));
        return Ok(MediumSpec::Air);
    };
    medium_spec(
        reference,
        surface,
        &format!("interfaces[{interface_index}].cement"),
        catalogues,
        findings,
        media,
    )
}

fn interface_coatings<'a>(
    assembly: &'a AssemblyDocument,
    instance: &str,
    component: &mut ComponentDocument,
) -> Result<Vec<(usize, String, &'a CoatingRef)>> {
    let mut replacements = Vec::new();
    for (index, interface) in assembly.interfaces.iter().enumerate() {
        let mode = interface
            .coatings
            .as_ref()
            .map(|coatings| coatings.mode)
            .unwrap_or(match interface.kind {
                taffeta_io::document::InterfaceKind::Cemented => CoatingPolicy::Drop,
                _ => CoatingPolicy::Keep,
            });
        if mode == CoatingPolicy::Keep {
            continue;
        }
        for (side, text) in interface.between.iter().enumerate() {
            let Some(address) = SurfaceAddress::parse(text).filter(|address| address.instance == instance) else {
                continue;
            };
            let face = address.index.or_else(|| {
                let id = address.id.as_deref()?;
                component
                    .surfaces
                    .iter()
                    .position(|surface| surface.id.as_deref() == Some(id))
            });
            let Some((face, surface)) =
                face.and_then(|face| component.surfaces.get_mut(face).map(|surface| (face, surface)))
            else {
                continue;
            };
            surface.coating = None;
            if mode == CoatingPolicy::Replace && side == 0 {
                let path = format!("interfaces[{index}].coatings.replace_with");
                let reference = interface
                    .coatings
                    .as_ref()
                    .and_then(|rule| rule.replace_with.as_ref())
                    .ok_or_else(|| Error::InvalidParameter(format!("{path}: a replacement coating is required")))?;
                replacements.push((face, path, reference));
            }
        }
    }
    Ok(replacements)
}

fn component_of(
    instance: &taffeta_io::document::InstanceSpec,
    load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
) -> Option<ComponentDocument> {
    match &instance.component {
        ComponentRef::Inline { inline } => Some((**inline).clone()),
        other => load(other),
    }
}

fn check_on_axis(instance: &str, frame: &FrameSpec) -> Result<()> {
    let [x, y, z] = frame.decenter_mm;
    let [tx, ty, tz] = frame.tilt_deg;
    let off_axis = x.abs() > ON_AXIS || y.abs() > ON_AXIS;
    let off_axis = off_axis || tx.abs() > ON_AXIS || ty.abs() > ON_AXIS || tz.abs() > ON_AXIS;
    if off_axis {
        return Err(Error::InvalidParameter(format!(
            "instance `{instance}` sits off the axis at [{x}, {y}, {z}] mm with tilt [{tx}, {ty}, \
             {tz}] deg; a sequential system has one axis"
        )));
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use std::path::PathBuf;

    use taffeta_core::material::lines;
    use taffeta_io::document::{InlineMedium, RefractiveFallback};
    use taffeta_materials::presets;
    use taffeta_seq::paraxial::ParaxialSystem;

    use super::*;

    fn data_path(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../taffeta-io/tests/data")
            .join(name)
    }

    fn load_example(reference: &ComponentRef) -> Option<ComponentDocument> {
        let ComponentRef::Path { path } = reference else {
            return None;
        };
        let text = std::fs::read_to_string(data_path(path)).ok()?;
        serde_json::from_str(&text).ok()
    }

    fn assembly(name: &str) -> AssemblyDocument {
        let text = std::fs::read_to_string(data_path(name)).expect("example is readable");
        serde_json::from_str(&text).expect("example parses")
    }

    fn component(name: &str) -> ComponentDocument {
        let text = std::fs::read_to_string(data_path(name)).expect("example is readable");
        serde_json::from_str(&text).expect("example parses")
    }

    const WAVELENGTH_NM: f64 = 587.5618;

    fn build_component_system(
        doc: &ComponentDocument,
        glass: &MaterialLibrary,
        coatings: &CoatingCatalogue,
    ) -> SequentialSystem {
        let built = component_rows_with_coatings(doc, glass, coatings).expect("component rows");
        let builder = built
            .rows
            .iter()
            .cloned()
            .fold(SystemBuilder::new(), SystemBuilder::row);
        builder.build(&built.catalogue(glass)).expect("component system")
    }

    #[test]
    fn component_glass_references_are_restricted_and_fall_back_on_a_miss() {
        let mut glass = MaterialLibrary::new();
        glass.insert_in("SCHOTT", Arc::new(Constant::real("BAF2", 1.6)));
        glass.insert_in("crystals", Arc::new(Constant::real("BaF2", 1.4)));
        let mut doc = component("example-l1.component.json");
        doc.surfaces[0].coating = None;
        let empty = CoatingCatalogue::new();
        for (reference, expected) in [
            (r#"{"ref":"BAF2","catalogue":"SCHOTT"}"#, 1.6),
            (r#"{"ref":"BAF2","catalogue":"crystals"}"#, 1.4),
            (r#"{"ref":"BAF2","catalogue":"missing","fallback":{"nd":1.55}}"#, 1.55),
        ] {
            doc.surfaces[0].medium_after = Some(serde_json::from_str(reference).expect("medium ref"));
            let system = build_component_system(&doc, &glass, &empty).resolve().expect("resolve");
            assert!((system.surfaces()[0].medium_after.n(550.0) - expected).abs() < 1e-12);
        }
        doc.surfaces[0].medium_after =
            Some(serde_json::from_str(r#"{"ref":"BAF2","catalogue":"missing"}"#).expect("medium ref"));
        assert!(
            component_rows(&doc, &glass)
                .expect_err("restricted miss")
                .to_string()
                .contains("missing")
        );

        doc.surfaces[0].medium_after = Some(serde_json::from_str(r#"{"ref":"baf2"}"#).expect("medium ref"));
        doc.catalogue_order = Some(vec!["SCHOTT".to_owned(), "crystals".to_owned()]);
        let built = component_rows(&doc, &glass).expect("ordered resolution");
        assert!(
            built
                .findings
                .iter()
                .any(|finding| finding.kind == FindingKind::GlassAmbiguous)
        );
        let system = build_component_system(&doc, &glass, &empty).resolve().expect("resolve");
        assert!((system.surfaces()[0].medium_after.n(550.0) - 1.6).abs() < 1e-12);
    }

    #[test]
    fn component_order_overrides_inherited_assembly_order() {
        let mut glass = presets();
        glass.insert_in("vendor", Arc::new(Constant::real("N-BK7", 1.65)));
        let mut doc = assembly("example-airspace.assembly.json");
        doc.catalogue_order = Some(vec!["vendor".to_owned(), "presets".to_owned()]);
        let first = assembly_system(&doc, &load_example, &glass).expect("assembly order");
        assert!((first.system.surfaces[0].medium_after.n(550.0) - 1.65).abs() < 1e-12);
        let load = |reference: &ComponentRef| {
            let mut component = load_example(reference)?;
            component.catalogue_order = Some(vec!["presets".to_owned()]);
            Some(component)
        };
        let overridden = assembly_system(&doc, &load, &glass).expect("component order");
        assert!(
            (overridden.system.surfaces[0].medium_after.n(550.0)
                - glass
                    .resolve("N-BK7", &["presets"])
                    .expect("preset")
                    .winner
                    .value
                    .n(550.0))
            .abs()
                < 1e-12
        );
    }

    #[test]
    fn a_named_coating_and_its_fallback_change_traced_transmission() {
        use taffeta_core::types::{Ray, Vec3};

        let mut glass = presets();
        glass.insert_in("presets", Arc::new(Constant::real("MgF2", 1.38)));
        let film = glass.require("MgF2").expect("film");
        let mut coatings = CoatingCatalogue::new();
        coatings.insert("other", "AR", LayerStack::empty());
        coatings.insert("vendor", "AR", LayerStack::quarter_wave_ar(550.0, film.as_ref()));
        let mut doc = component("example-l1.component.json");
        let ray = Ray::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), 550.0, 1.0).expect("ray");
        let throughput = |doc: &ComponentDocument| {
            let system = build_component_system(doc, &glass, &coatings)
                .resolve()
                .expect("resolve");
            taffeta_seq::trace::trace(&system, &ray).expect("trace").throughput
        };
        doc.surfaces[0].coating = None;
        let bare = throughput(&doc);
        doc.surfaces[0].coating =
            Some(serde_json::from_str(r#"{"ref":"AR","catalogue":"vendor"}"#).expect("named ref"));
        let named = throughput(&doc);
        assert!(named > bare + 0.02, "{named} vs {bare}");

        doc.catalogue_order = Some(vec!["other".to_owned(), "vendor".to_owned(), "presets".to_owned()]);
        doc.surfaces[0].coating = Some(serde_json::from_str(r#"{"ref":"AR"}"#).expect("bare coating name"));
        let ordered = component_rows_with_coatings(&doc, &glass, &coatings).expect("ordered coating");
        assert!(
            ordered
                .findings
                .iter()
                .any(|finding| finding.kind == FindingKind::CoatingAmbiguous)
        );
        assert!((throughput(&doc) - bare).abs() < 1e-12);

        let thickness = 550.0 / (4.0 * 1.38);
        doc.surfaces[0].coating = Some(
            serde_json::from_value(serde_json::json!({
                "ref": "AR", "catalogue": "missing", "fallback": {
                    "layers": [{"material": {"ref": "MgF2", "catalogue": "presets"}, "thickness_nm": thickness}]
                }
            }))
            .expect("fallback ref"),
        );
        assert!((throughput(&doc) - named).abs() < 1e-12);

        doc.surfaces[0].coating = Some(serde_json::from_str(r#"{"ref":"missing"}"#).expect("required ref"));
        let error = component_rows_with_coatings(&doc, &glass, &coatings).expect_err("required coating");
        assert!(error.to_string().contains("unknown coating `missing`"));
    }

    #[test]
    fn an_interface_can_replace_both_coatings_with_one_stack() {
        let mut glass = presets();
        glass.insert_in("presets", Arc::new(Constant::real("MgF2", 1.38)));
        let mut coatings = CoatingCatalogue::new();
        coatings.insert("vendor", "AR", LayerStack::new(vec![LayerSpec::new("MgF2", 100.0)]));
        let mut doc = assembly("example-doublet.assembly.json");
        doc.interfaces[0].coatings = Some(
            serde_json::from_str(r#"{"mode":"replace","replace_with":{"ref":"AR","catalogue":"vendor"}}"#)
                .expect("interface coating"),
        );
        let built = assembly_system_with_coatings(&doc, &load_example, &glass, &coatings).expect("assembly system");
        assert!(built.system.surfaces[1].surface.coating.is_some());
        assert!(built.system.surfaces[2].surface.coating.is_none());
    }

    #[test]
    fn a_singlet_becomes_two_rows_with_its_own_numbers() {
        let catalogue = presets();
        let built =
            component_rows(&component("example-l1.component.json"), &catalogue).expect("the front element builds");
        assert_eq!(built.rows.len(), 2);
        assert!((built.rows[0].radius_mm - 61.0).abs() < 1e-12);
        assert!((built.rows[0].thickness_mm - 7.0).abs() < 1e-12);
        assert_eq!(built.rows[0].medium, MediumSpec::Glass("N-BK7".to_owned()));
        assert!((built.rows[1].radius_mm + 44.0).abs() < 1e-12);
        assert_eq!(built.rows[1].medium, MediumSpec::Air);
        // The example permits tracing bare when its named coating is unavailable.
        assert!(
            built.findings.iter().any(|f| f.kind == FindingKind::CoatingDropped),
            "{:?}",
            built.findings
        );
    }

    #[test]
    fn the_air_spaced_pair_builds_with_the_gap_as_a_thickness() {
        let catalogue = presets();
        let built = assembly_system(&assembly("example-airspace.assembly.json"), &load_example, &catalogue)
            .expect("the pair builds");
        let rows: Vec<f64> = built.rows.iter().map(|row| row.thickness_mm).collect();
        assert_eq!(rows.len(), 4, "{rows:?}");
        let expected = [7.0, 7.5, 3.0, 0.0];
        for (got, want) in rows.iter().zip(expected) {
            assert!((got - want).abs() < 1e-12, "{rows:?}");
        }
    }

    #[test]
    fn the_cemented_doublet_traces_its_cement_in_the_gap() {
        // The example names NOA61, which no glass catalogue holds, so the interface gives it a
        // fallback: the shipped presets are enough to trace the cement.
        let catalogue = presets();
        let built = assembly_system(&assembly("example-doublet.assembly.json"), &load_example, &catalogue)
            .expect("the doublet builds");
        let thicknesses: Vec<f64> = built.rows.iter().map(|row| row.thickness_mm).collect();
        assert!((thicknesses[1] - 0.005).abs() < 1e-12, "{thicknesses:?}");
        assert_eq!(
            built.rows[1].medium,
            MediumSpec::Glass("NOA61 (nd=1.56, vd=40)".to_owned())
        );
        let l2 = built.placements.get("L2").expect("L2 is placed");
        assert!((l2.decenter_mm[2] - 7.005).abs() < 1e-12);

        // The fallback is a normal-line glass, not a constant index: the cement disperses.
        let resolved = built.system.resolve().expect("the system resolves");
        let cement = &resolved.surfaces()[1].medium_after;
        let (f_line, c_line) = (cement.n(lines::F), cement.n(lines::C));
        assert!(
            (f_line - c_line).abs() > 1e-3,
            "the cement does not disperse: {f_line} vs {c_line}"
        );
    }

    #[test]
    fn the_air_spaced_pair_has_the_efl_an_abcd_product_gives() {
        let catalogue = presets();
        let built = assembly_system(&assembly("example-airspace.assembly.json"), &load_example, &catalogue)
            .expect("the pair builds");
        let resolved = built.system.resolve().expect("the system resolves");
        let paraxial = ParaxialSystem::new(&resolved, WAVELENGTH_NM).expect("paraxial");

        // An independent 2x2 product: refract at each surface, translate between them.
        let n_bk7 = catalogue.require("N-BK7").expect("N-BK7").n(WAVELENGTH_NM);
        let n_sf5 = catalogue.require("N-SF5").expect("N-SF5").n(WAVELENGTH_NM);
        let bends = [
            (61.0, 1.0, n_bk7),
            (-44.0, n_bk7, 1.0),
            (-44.0, 1.0, n_sf5),
            (-120.0, n_sf5, 1.0),
        ];
        let gaps = [(7.0, n_bk7), (7.5, 1.0), (3.0, n_sf5)];
        let mut matrix = [[1.0_f64, 0.0], [0.0, 1.0]];
        for (index, (radius, before, after)) in bends.iter().enumerate() {
            let power = (after - before) / radius;
            matrix = multiply(&matrix, &[[1.0, 0.0], [-power, 1.0]]);
            if let Some((thickness, index_after)) = gaps.get(index) {
                matrix = multiply(&matrix, &[[1.0, thickness / index_after], [0.0, 1.0]]);
            }
        }
        let expected = -1.0 / matrix[1][0];
        let efl = paraxial.efl().expect("the pair has an EFL");
        assert!(
            (efl - expected).abs() < 1e-6 * expected.abs(),
            "bridge EFL {efl} mm, ABCD {expected} mm"
        );
    }

    fn multiply(a: &[[f64; 2]; 2], b: &[[f64; 2]; 2]) -> [[f64; 2]; 2] {
        let mut out = [[0.0; 2]; 2];
        for (row, out_row) in out.iter_mut().enumerate() {
            for (column, cell) in out_row.iter_mut().enumerate() {
                *cell = (0..2).map(|k| a[row][k] * b[k][column]).sum();
            }
        }
        out
    }

    #[test]
    fn an_off_axis_instance_is_refused() {
        let catalogue = presets();
        let text = std::fs::read_to_string(data_path("example-airspace.assembly.json"))
            .expect("readable")
            .replace("\"decenter_mm\": [0, 0, 0]", "\"decenter_mm\": [1.5, 0, 0]");
        let doc: AssemblyDocument = serde_json::from_str(&text).expect("parses");
        let error = assembly_system(&doc, &load_example, &catalogue).expect_err("refused");
        assert!(error.to_string().contains("off the axis"), "{error}");
    }

    /// The example singlet with its own glass declared in the document.
    fn inline_singlet(name: &str, nd: f64, vd: Option<f64>) -> ComponentDocument {
        let mut doc = component("example-l1.component.json");
        doc.name = name.to_owned();
        let medium = MediumRef::Inline {
            inline: InlineMedium {
                name: name.to_owned(),
                nd,
                vd,
            },
            tolerances: None,
        };
        doc.medium = medium.clone();
        doc.surfaces[0].medium_after = Some(medium);
        doc
    }

    fn inline_value(name: &str, nd: f64, vd: Option<f64>) -> serde_json::Value {
        serde_json::to_value(inline_singlet(name, nd, vd)).expect("a component serialises")
    }

    /// Two singletons side by side, both with their glass written in the assembly.
    fn two_inline_components(first: (&str, f64, Option<f64>), second: (&str, f64, Option<f64>)) -> AssemblyDocument {
        serde_json::from_value(serde_json::json!({
            "format": "taffeta.assembly/1",
            "name": "two-document-glasses",
            "instances": [
                {
                    "id": "A",
                    "component": { "inline": inline_value(first.0, first.1, first.2) },
                    "frame": { "decenter_mm": [0, 0, 0] }
                },
                {
                    "id": "B",
                    "component": { "inline": inline_value(second.0, second.1, second.2) },
                    "frame": { "decenter_mm": [0, 0, 7.0] }
                }
            ]
        }))
        .expect("the assembly parses")
    }

    fn system_of(build: &ComponentBuild) -> SequentialSystem {
        let mut builder = SystemBuilder::new();
        for row in &build.rows {
            builder = builder.row(row.clone());
        }
        builder.build(&build.catalogue(&presets())).expect("the rows build")
    }

    fn efl_at(system: &SequentialSystem, wavelength_nm: f64) -> f64 {
        let resolved = system.resolve().expect("the system resolves");
        ParaxialSystem::new(&resolved, wavelength_nm)
            .expect("paraxial")
            .efl()
            .expect("an EFL")
    }

    fn finding(build: &ComponentBuild, kind: FindingKind) -> &Finding {
        build
            .findings
            .iter()
            .find(|finding| finding.kind == kind)
            .unwrap_or_else(|| panic!("no {kind:?} in {:?}", build.findings))
    }

    #[test]
    fn a_document_glass_with_an_abbe_number_is_dispersive() {
        let built =
            component_rows(&inline_singlet("melt-4711", 1.5168, Some(64.17)), &presets()).expect("the singlet builds");
        assert_eq!(
            built.rows[0].medium,
            MediumSpec::Glass("melt-4711 (nd=1.5168, vd=64.17)".to_owned())
        );
        assert_eq!(built.materials.len(), 1);
        assert_eq!(
            finding(&built, FindingKind::DispersionModelled).detail,
            "modelled from n_d = 1.5168, V_d = 64.17 (normal-line glass)"
        );

        let system = system_of(&built);
        let [f_line, d_line, c_line] = [lines::F, lines::D, lines::C].map(|w| efl_at(&system, w));
        let shift = f_line - c_line;
        let expected = d_line / 64.17;
        assert!(shift.abs() > 0.1, "no chromatic shift: {f_line} vs {c_line} mm");
        assert!(
            (shift.abs() - expected.abs()).abs() < 0.1 * expected.abs(),
            "f_F - f_C = {shift} mm, f_d / V_d = {expected} mm"
        );
    }

    #[test]
    fn a_document_glass_without_an_abbe_number_is_a_constant_index() {
        let built = component_rows(&inline_singlet("melt-4711", 1.5168, None), &presets()).expect("the singlet builds");
        assert_eq!(built.rows[0].medium, MediumSpec::Index(1.5168));
        assert!(built.materials.is_empty());
        assert_eq!(
            finding(&built, FindingKind::DispersionModelled).detail,
            "no V_d given, so the index is constant"
        );
        let system = system_of(&built);
        let shift = (efl_at(&system, lines::F) - efl_at(&system, lines::C)).abs();
        assert!(shift < 1e-9, "a constant index has no shift: {shift} mm");
    }

    #[test]
    fn an_index_a_glass_cannot_have_stays_constant_and_says_why() {
        let built =
            component_rows(&inline_singlet("water-like", 0.9, Some(60.0)), &presets()).expect("the singlet builds");
        assert_eq!(built.rows[0].medium, MediumSpec::Index(0.9));
        assert!(built.materials.is_empty());
        let detail = &finding(&built, FindingKind::DispersionModelled).detail;
        assert!(detail.contains("n_d = 0.9"), "{detail}");
        assert!(detail.contains("constant"), "{detail}");
    }

    #[test]
    fn an_inline_glass_named_like_a_catalogue_glass_leaves_the_catalogue_alone() {
        let catalogue = presets();
        let inline =
            component_rows(&inline_singlet("N-BK7", 1.6, Some(50.0)), &catalogue).expect("the inline singlet builds");
        assert_eq!(
            inline.rows[0].medium,
            MediumSpec::Glass("N-BK7 (nd=1.6, vd=50)".to_owned())
        );

        let merged = inline.catalogue(&catalogue);
        let catalogued = catalogue.require("N-BK7").expect("the catalogue's N-BK7");
        let still_catalogued = merged.require("N-BK7").expect("N-BK7 after registration");
        assert!(
            (still_catalogued.n(lines::D) - catalogued.n(lines::D)).abs() < 1e-12,
            "registering the inline glass replaced the catalogue's own"
        );
        let modelled = merged.require("N-BK7 (nd=1.6, vd=50)").expect("the modelled glass");
        assert!((modelled.n(lines::D) - 1.6).abs() < 1e-9);
    }

    #[test]
    fn one_name_with_two_sets_of_numbers_is_traced_twice_and_reported_once() {
        let doc = two_inline_components(("melt", 1.5, Some(50.0)), ("melt", 1.6, Some(50.0)));
        let built = assembly_system(&doc, &|_| None, &presets()).expect("the assembly builds");
        assert_eq!(
            built.rows[0].medium,
            MediumSpec::Glass("melt (nd=1.5, vd=50)".to_owned())
        );
        assert_eq!(
            built.rows[2].medium,
            MediumSpec::Glass("melt (nd=1.6, vd=50)".to_owned())
        );

        let conflicts: Vec<&Finding> = built
            .findings
            .iter()
            .filter(|finding| finding.kind == FindingKind::MediumConflict)
            .collect();
        assert_eq!(conflicts.len(), 1, "{:?}", built.findings);
        let detail = &conflicts[0].detail;
        assert!(detail.contains("n_d = 1.5"), "{detail}");
        assert!(detail.contains("n_d = 1.6"), "{detail}");

        let resolved = built.system.resolve().expect("the system resolves");
        let first = resolved.surfaces()[0].medium_after.n(lines::D);
        let second = resolved.surfaces()[2].medium_after.n(lines::D);
        assert!((first - 1.5).abs() < 1e-9, "{first}");
        assert!((second - 1.6).abs() < 1e-9, "{second}");
    }

    #[test]
    fn identical_declarations_share_one_material_and_raise_no_conflict() {
        let mut single = inline_singlet("melt", 1.6, Some(50.0));
        single.surfaces[1].medium_after = single.surfaces[0].medium_after.clone();
        let built = component_rows(&single, &presets()).expect("the singlet builds");
        assert_eq!(built.materials.len(), 1);
        assert_eq!(built.rows[0].medium, built.rows[1].medium);

        let doc = two_inline_components(("melt", 1.6, Some(50.0)), ("melt", 1.6, Some(50.0)));
        let built = assembly_system(&doc, &|_| None, &presets()).expect("the assembly builds");
        assert!(
            !built
                .findings
                .iter()
                .any(|finding| finding.kind == FindingKind::MediumConflict),
            "{:?}",
            built.findings
        );
        assert_eq!(built.rows[0].medium, built.rows[2].medium);
    }

    /// The cemented doublet with its interface's cement replaced by `cement`.
    fn doublet_with_cement(cement: &str) -> AssemblyDocument {
        let text = std::fs::read_to_string(data_path("example-doublet.assembly.json"))
            .expect("readable")
            .replace(
                "\"cement\": { \"ref\": \"NOA61\", \"fallback\": { \"nd\": 1.56, \"vd\": 40 } }",
                cement,
            );
        serde_json::from_str(&text).expect("parses")
    }

    #[test]
    fn a_cement_declared_in_the_assembly_is_dispersive_in_the_gap() {
        let doc = doublet_with_cement("\"cement\": { \"inline\": { \"name\": \"cement\", \"nd\": 1.56, \"vd\": 40 } }");
        let built = assembly_system(&doc, &load_example, &presets()).expect("the doublet builds");
        assert_eq!(
            built.rows[1].medium,
            MediumSpec::Glass("cement (nd=1.56, vd=40)".to_owned())
        );
        assert!((built.rows[1].thickness_mm - 0.005).abs() < 1e-12);

        let resolved = built.system.resolve().expect("the system resolves");
        let cement = &resolved.surfaces()[1].medium_after;
        let (f_line, c_line) = (cement.n(lines::F), cement.n(lines::C));
        assert!(
            (f_line - c_line).abs() > 1e-3,
            "the cement does not disperse: {f_line} vs {c_line}"
        );
    }

    #[test]
    fn an_unknown_cement_is_an_error_rather_than_air() {
        let doc = doublet_with_cement("\"cement\": { \"ref\": \"UNOBTAINIUM\" }");
        let error = assembly_system(&doc, &load_example, &presets()).expect_err("refused");
        assert!(error.to_string().contains("UNOBTAINIUM"), "{error}");
    }

    #[test]
    fn a_fallback_with_an_abbe_number_is_dispersive() {
        let mut doc = component("example-l1.component.json");
        doc.surfaces[0].medium_after = Some(MediumRef::Ref {
            r#ref: "MyMelt".to_owned(),
            fallback: Some(RefractiveFallback {
                nd: 1.5,
                vd: Some(55.0),
            }),
            tolerances: None,
        });
        let built = component_rows(&doc, &presets()).expect("the singlet builds");
        assert_eq!(
            built.rows[0].medium,
            MediumSpec::Glass("MyMelt (nd=1.5, vd=55)".to_owned())
        );
        let system = system_of(&built);
        let shift = (efl_at(&system, lines::F) - efl_at(&system, lines::C)).abs();
        assert!(shift > 0.1, "the fallback is not dispersive: {shift} mm");
    }
}
