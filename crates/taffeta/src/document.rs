//! Format documents become traceable systems.
//!
//! [`component_rows`] turns one `taffeta.component/1` document into the engine's [`Row`]s, and
//! [`assembly_system`] places those components and builds a [`SequentialSystem`] from the whole
//! assembly. Placement comes from the document resolver, never from a second implementation here.
//!
//! Every shape the format states becomes the same shape in the engine. The bridge reports
//! approximations such as a non-circular aperture. An absorbing face is a build error.
//!
//! An assembly whose parts all stand on the axis, front to back, is chained by its gaps. One with
//! a decentered, tilted or reversed part, a surface with a frame of its own, or a `light_path` is
//! placed instead: every surface gets its position in space from the document, and the rows step
//! from one to the next in the order the light meets them.
//!
//! A medium the catalogue does not hold is modelled here rather than dropped: `n_d` with `V_d`
//! becomes a [`ModelGlass`], registered in a copy of the catalogue under a key that carries the
//! declared name *and* the numbers, so it can neither shadow the catalogue's own `N-BK7` nor merge
//! with a different melt of the same name. The materials a build invents are returned in
//! [`ComponentBuild::materials`] and [`ComponentBuild::catalogue`] registers them.

use std::collections::BTreeMap;
use std::sync::Arc;

use taffeta_coatings::{CoatingCatalogue, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::aperture::{Aperture, ApertureShape};
use taffeta_core::coating::Coating;
use taffeta_core::material::{Constant, Material, MaterialLibrary};
use taffeta_core::phase::RadialPhase;
use taffeta_core::types::Vec3;
use taffeta_core::{CoordinateBreak, Frame};
use taffeta_io::document::{
    ApertureSpec, AssemblyDocument, CoatingLayer, CoatingPolicy, CoatingRef, ComponentDocument, ComponentKind,
    ComponentRef, FrameSpec, GeometrySpec, GratingSide, InteractionSpec, MediumRef, ShapeSpec, SurfaceAddress,
    SurfaceSpec, resolve_placements,
};
use taffeta_materials::{ModelGlass, NavetteMaterial};
use taffeta_seq::builder::{Grating, MediumSpec, Row, SystemBuilder};
use taffeta_seq::{AxisConvention, Conjugate, SequentialSystem};

use crate::{Error, Result, spec};

/// How close an instance must be to the axis to be chained by its gaps, in mm or degrees. A part
/// further off is placed by its frame.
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
    /// The clear aperture is a shape no surface can carry; only its extent was kept, or nothing.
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
    /// How the rows spell the gaps after a mirror; [`ComponentBuild::builder`] applies it.
    pub axis: AxisConvention,
}

impl ComponentBuild {
    /// A builder holding this component's rows, ready for further rows or a stop.
    #[must_use]
    pub fn builder(&self) -> SystemBuilder {
        chain(&self.rows, self.axis)
    }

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
    /// The sequential system: every surface in the order the light meets it.
    pub system: SequentialSystem,
    /// The row chain the system was built from, with each joint's gap and medium filled in.
    pub rows: Vec<Row>,
    /// The part and surface each row comes from, by instance id and surface
    /// index; `None` for the image. A surface the light meets twice is listed
    /// twice.
    pub faces: Vec<Option<SurfaceAddress>>,
    /// How the rows spell the gaps after a mirror.
    pub axis: AxisConvention,
    /// The resolved placement of each instance, in the assembly root frame.
    pub placements: BTreeMap<String, FrameSpec>,
    /// Where the system starts on the `z` axis of the root frame: the resolved
    /// system has its first vertex at `z = 0`, so it is shifted by this much.
    pub start_z_mm: f64,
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
    let mut rows = rows_for(component, &catalogues, &mut findings, &mut media)?;
    let placed = component.surfaces.iter().any(|surface| surface.frame.is_some());
    if placed {
        let part = Part::new(component.name.clone(), component, &Frame::identity(), rows)?;
        let path: Vec<(usize, usize)> = (0..part.rows.len()).map(|face| (0, face)).collect();
        rows = step(&[part], &path);
    }
    Ok(ComponentBuild {
        rows,
        findings,
        materials: media.materials.into_iter().collect(),
        axis: convention(placed),
    })
}

/// Placed rows leave the axes alone at a mirror; chained ones say so by their signs.
fn convention(placed: bool) -> AxisConvention {
    if placed {
        AxisConvention::AsWritten
    } else {
        AxisConvention::Auto
    }
}

fn chain(rows: &[Row], axis: AxisConvention) -> SystemBuilder {
    rows.iter()
        .cloned()
        .fold(SystemBuilder::new().with_axis_convention(axis), SystemBuilder::row)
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
            // The radius is for reporting; the shape is what builds.
            let radius_mm = match other {
                GeometrySpec::XyPolynomial { radius_mm, .. }
                | GeometrySpec::Zernike { radius_mm, .. }
                | GeometrySpec::ForbesQcon { radius_mm, .. }
                | GeometrySpec::ForbesQbfs { radius_mm, .. } => *radius_mm,
                GeometrySpec::Toroidal { base_radius_mm, .. } => *base_radius_mm,
                _ => 0.0,
            };
            let shape = spec::shape_of(other).map_err(|error| Error::InvalidParameter(format!("{path}: {error}")))?;
            Row::new(radius_mm, thickness_mm).shape(shape)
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
        InteractionSpec::ThinLens { focal_length_mm } => row = row.thin_lens(*focal_length_mm),
        InteractionSpec::DiffractiveLens {
            coefficients_rad,
            norm_radius_mm,
            side,
            design_order,
        } => {
            let phase = RadialPhase {
                coefficients: coefficients_rad.clone(),
                norm_radius_mm: *norm_radius_mm,
            };
            row = row.diffractive_lens(phase, *design_order);
            if matches!(side, GratingSide::Reflect) {
                row = row.mirror();
            }
        }
        InteractionSpec::Diffractive {
            grating,
            side,
            design_order,
            orders,
            guided_order0: _,
            efficiency,
        } => {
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
            row = row.grating(Grating {
                period_mm: grating.period_mm,
                order: *design_order,
                angle_rad: grating.angle_deg.to_radians(),
            });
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
    // Files written before the field existed say it in `meta`.
    let noted = surface.meta.as_ref().and_then(|meta| meta.get("stop"));
    row.stop = surface.stop || noted.and_then(serde_json::Value::as_bool) == Some(true);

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
    row.medium = medium;
    if let Some(gradient) = &surface.gradient_after {
        row = row.gradient(spec::gradient_of(gradient));
    }
    Ok(row)
}

fn apply_aperture(row: Row, aperture: &ApertureSpec, path: &str, findings: &mut Vec<Finding>) -> Row {
    let mut approximated = |detail: String| {
        findings.push(Finding::new(
            FindingKind::ApertureApproximated,
            format!("{path}.aperture"),
            detail,
        ));
    };
    // Without an outer boundary the one obscuration is the shape, and it blocks instead of bounding.
    let (region, holes) = match (&aperture.outer, aperture.obscurations.as_slice()) {
        (Some(outer), holes) => (outer, holes),
        (None, [only]) => (only, [].as_slice()),
        (None, _) => {
            approximated("a surface can carry one obscuration without an outer boundary; none is applied".into());
            return row;
        }
    };
    let mut shape = match region {
        ShapeSpec::Circle { radius_mm } => ApertureShape::Circular { radius_mm: *radius_mm },
        ShapeSpec::Ellipse {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => ApertureShape::Elliptical {
            semi_axis_x_mm: *semi_axis_x_mm,
            semi_axis_y_mm: *semi_axis_y_mm,
        },
        ShapeSpec::Rectangle {
            half_width_mm,
            half_height_mm,
        } => ApertureShape::Rectangular {
            half_width_mm: *half_width_mm,
            half_height_mm: *half_height_mm,
        },
        ShapeSpec::Polygon { vertices_mm } => ApertureShape::Polygonal {
            vertices: vertices_mm.iter().map(|[x, y]| (*x, *y)).collect(),
        },
        ShapeSpec::HalfPlane { .. } | ShapeSpec::Intersection { .. } => {
            approximated(
                "the clear region is a half-plane or an intersection of shapes, which a surface cannot carry; the \
                 surface is left unbounded"
                    .into(),
            );
            return row;
        }
    };
    // A hole in the middle of a round aperture makes a ring; no other obscuration has a shape here.
    match (&shape, holes) {
        (_, []) => {}
        (ApertureShape::Circular { radius_mm: outer }, [ShapeSpec::Circle { radius_mm: inner }]) if inner < outer => {
            shape = ApertureShape::Annular {
                inner_radius_mm: *inner,
                outer_radius_mm: *outer,
            };
        }
        _ => approximated(
            "only a round hole in a round aperture can be carried; the obscurations are not applied".to_owned(),
        ),
    }
    let decenter = aperture.decenter_mm.unwrap_or_default();
    match shape {
        ApertureShape::Circular { radius_mm } if decenter == [0.0, 0.0] && aperture.outer.is_some() => {
            if radius_mm > 0.0 {
                row.semi_diameter(radius_mm)
            } else {
                row
            }
        }
        shape => {
            let mut built = Aperture::new(shape);
            built.is_obscuration = aperture.outer.is_none();
            [built.decenter_x_mm, built.decenter_y_mm] = decenter;
            row.aperture(built)
        }
    }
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
        MediumSpec::Gradient { .. } => Err(Error::InvalidParameter(format!(
            "{path}: a coating layer cannot be a gradient medium"
        ))),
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
        NavetteMaterial::new(key.clone(), model)
            .with_validity(MODEL_GLASS_RANGE_NM.0, MODEL_GLASS_RANGE_NM.1)
            .with_stated_nd_vd(nd, abbe),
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

/// One instance's rows and where its first vertex sits.
struct Piece {
    id: String,
    origin_mm: f64,
    track_mm: f64,
    rows: Vec<Row>,
}

/// One instance with every surface at its place in space.
struct Part {
    id: String,
    rows: Vec<Row>,
    /// The global frame of each surface.
    faces: Vec<Frame>,
    /// Whether the surface sits on its station on the component axis.
    on_station: Vec<bool>,
}

impl Part {
    fn new(id: String, component: &ComponentDocument, frame: &Frame, rows: Vec<Row>) -> Result<Self> {
        let mut station_mm = 0.0;
        let mut faces = Vec::with_capacity(rows.len());
        let mut on_station = Vec::with_capacity(rows.len());
        for surface in &component.surfaces {
            let station = frame.then(&Frame::translation(Vec3::new(0.0, 0.0, station_mm))?);
            faces.push(match &surface.frame {
                Some(own) => station.then(&spec::frame_of(own)?),
                None => station,
            });
            on_station.push(surface.frame.is_none());
            station_mm += surface.to_next_mm.unwrap_or(0.0);
        }
        Ok(Self {
            id,
            rows,
            faces,
            on_station,
        })
    }

    /// The medium between two of this part's surfaces, met in this order.
    fn medium_between(&self, from: usize, to: usize) -> Result<MediumSpec> {
        let refuse = |what: String| Err(Error::InvalidParameter(format!("instance `{}`: {what}", self.id)));
        if from == to {
            return refuse(format!("the light path meets surface {from} twice in a row"));
        }
        let gaps = &self.rows[from.min(to)..from.max(to)];
        let medium = &gaps[0].medium;
        if gaps.iter().any(|row| row.medium != *medium) {
            return refuse(format!(
                "the light path runs from surface {from} to surface {to} through more than one medium; name the \
                 surfaces between them"
            ));
        }
        if let MediumSpec::Gradient { profile, .. } = medium {
            // The profile is measured from the surface the medium starts at, and a row measures it
            // from the surface the light enters by.
            let same_axis = gaps.len() == 1 && self.on_station[from] && self.on_station[to];
            if from > to && !(same_axis && profile.z.iter().all(|&a| a == 0.0)) || gaps.len() > 1 {
                return refuse(format!(
                    "the light path crosses the gradient medium from surface {from} to surface {to}, where its \
                     index profile is measured from another surface"
                ));
            }
        }
        Ok(medium.clone())
    }
}

/// The rows for a path through placed parts, each entry a part and one of its surfaces.
///
/// Every row steps from the frame before it to its own. The media are left to the caller.
fn step(parts: &[Part], path: &[(usize, usize)]) -> Vec<Row> {
    let mut rows: Vec<Row> = Vec::with_capacity(path.len());
    let mut previous: Option<(usize, usize)> = None;
    for &(part, face) in path {
        let frame = &parts[part].faces[face];
        let mut row = parts[part].rows[face].clone();
        row.thickness_mm = 0.0;
        let step = match previous {
            // The first vertex is where z starts.
            None => {
                let start = Frame::translation(Vec3::new(0.0, 0.0, frame.origin().z));
                start.map_or(*frame, |start| start.inverse().then(frame))
            }
            Some((p, f)) => parts[p].faces[f].inverse().then(frame),
        };
        let clean = |value: f64| if value.abs() < 1e-12 { 0.0 } else { value };
        let step = CoordinateBreak::from_frame(&step);
        let mut gap_mm = clean(step.decenter_mm.z);
        row.decenter_mm = Vec3::new(clean(step.decenter_mm.x), clean(step.decenter_mm.y), 0.0);
        row.tilt_deg = step.tilt_deg.map(clean);
        if let Some((p, f)) = previous {
            // Neighbours on one axis keep the file's own number.
            let owner = &parts[p];
            if p == part && owner.on_station[f] && owner.on_station[face] && f.abs_diff(face) == 1 {
                let written = owner.rows[f.min(face)].thickness_mm;
                gap_mm = if face > f { written } else { -written };
                row.decenter_mm = Vec3::zeros();
                row.tilt_deg = Vec3::zeros();
            }
            if let Some(last) = rows.last_mut() {
                last.thickness_mm = gap_mm;
            }
        }
        rows.push(row);
        previous = Some((part, face));
    }
    rows
}

/// The surfaces in the order the light meets them, as `(part, surface)`.
fn light_path(
    assembly: &AssemblyDocument,
    parts: &[Part],
    components: &[ComponentDocument],
) -> Result<Vec<(usize, usize)>> {
    if assembly.light_path.is_empty() {
        // Front to back along z, each part from the side it turns towards the light.
        let reflects = parts
            .iter()
            .flat_map(|part| &part.rows)
            .filter(|row| row.mirror)
            .count();
        let surfaces: usize = parts.iter().map(|part| part.rows.len()).sum();
        let mut order: Vec<(f64, Vec<(usize, usize)>)> = parts
            .iter()
            .enumerate()
            .filter(|(_, part)| !part.rows.is_empty())
            .map(|(index, part)| {
                let mut faces: Vec<(usize, usize)> = (0..part.rows.len()).map(|face| (index, face)).collect();
                if part.faces[0].axis().z < 0.0 {
                    faces.reverse();
                }
                let (_, entry) = faces[0];
                (part.faces[entry].origin().z, faces)
            })
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let path: Vec<(usize, usize)> = order.into_iter().flat_map(|(_, faces)| faces).collect();
        let ends_on_mirror = path.last().is_some_and(|&(part, face)| parts[part].rows[face].mirror);
        if surfaces > 1 && reflects > usize::from(ends_on_mirror) {
            return Err(Error::InvalidParameter(format!(
                "`{}` has a mirror and parts off the axis, so their order along z is not the order the light meets \
                 them in; state it in `light_path`",
                assembly.name
            )));
        }
        return Ok(path);
    }
    let mut path = Vec::new();
    for (index, text) in assembly.light_path.iter().enumerate() {
        let refuse = || Error::InvalidParameter(format!("light_path[{index}]: `{text}` names no surface here"));
        let address = SurfaceAddress::parse(text).ok_or_else(refuse)?;
        let part = parts
            .iter()
            .position(|part| part.id == address.instance)
            .ok_or_else(refuse)?;
        let count = parts[part].rows.len();
        match (&address.index, &address.id) {
            (None, None) => path.extend((0..count).map(|face| (part, face))),
            (Some(face), _) if *face < count => path.push((part, *face)),
            (None, Some(id)) => {
                let face = components[part]
                    .surfaces
                    .iter()
                    .position(|surface| surface.id.as_deref() == Some(id.as_str()))
                    .ok_or_else(refuse)?;
                path.push((part, face));
            }
            _ => return Err(refuse()),
        }
    }
    Ok(path)
}

/// An assembly as one sequential system.
///
/// Parts on the axis, front to back, become a plain stack. Decentered, tilted and reversed parts
/// keep their place in space. The light meets the parts in order along z unless the document's
/// `light_path` says otherwise, which any system with a mirror in the middle has to.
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
    let mut frames = Vec::with_capacity(assembly.instances.len());
    let mut components = Vec::with_capacity(assembly.instances.len());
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
        frames.push(*frame);
        components.push(component);
    }
    if pieces.is_empty() {
        return Err(Error::InvalidParameter(format!(
            "`{}` has no placeable instance",
            assembly.name
        )));
    }

    let ends = Ends::of(assembly, &catalogues, &mut findings, &mut media)?;
    let mirrors = pieces.iter().flat_map(|piece| &piece.rows).any(|row| row.mirror);
    let placed = !assembly.light_path.is_empty()
        || ends
            .image
            .as_ref()
            .is_some_and(|(frame, _)| mirrors || !is_on_axis(frame))
        || frames.iter().any(|frame| !is_on_axis(frame))
        || components
            .iter()
            .flat_map(|component| &component.surfaces)
            .any(|surface| surface.frame.is_some());
    let (rows, faces, start_z_mm) = if placed {
        let mut parts = Vec::with_capacity(pieces.len() + 1);
        for ((piece, frame), component) in pieces.into_iter().zip(&frames).zip(&components) {
            parts.push(Part::new(piece.id, component, &spec::frame_of(frame)?, piece.rows)?);
        }
        placed_rows(
            assembly,
            parts,
            &components,
            &ends,
            &catalogues,
            &mut findings,
            &mut media,
        )?
    } else {
        stacked_rows(assembly, pieces, &ends, &catalogues, &mut findings, &mut media)?
    };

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

    let axis = convention(placed);
    let system = chain(&rows, axis)
        .with_object_medium(ends.object)
        .with_conjugate(ends.conjugate)
        .build(&working)?;

    Ok(AssemblyBuild {
        system,
        rows,
        faces,
        axis,
        placements,
        start_z_mm,
        findings,
    })
}

/// What lies at the two ends of the light's way through an assembly.
struct Ends {
    object: MediumSpec,
    conjugate: Conjugate,
    /// The image surface and its place, when the file states one.
    image: Option<(FrameSpec, Row)>,
    /// What follows the last surface, when the file says so.
    image_medium: Option<MediumSpec>,
}

impl Ends {
    fn of(
        assembly: &AssemblyDocument,
        catalogues: &Catalogues<'_>,
        findings: &mut Vec<Finding>,
        media: &mut Media,
    ) -> Result<Self> {
        let mut ends = Self {
            object: MediumSpec::Air,
            conjugate: Conjugate::Infinite,
            image: None,
            image_medium: None,
        };
        if let Some(object) = &assembly.object {
            if let Some(distance_mm) = object.distance_mm {
                ends.conjugate = Conjugate::Finite { distance_mm };
            }
            if let Some(medium) = &object.medium {
                ends.object = medium_spec(medium, 0, "object.medium", catalogues, findings, media)?;
            }
        }
        if let Some(image) = &assembly.image {
            if let Some(medium) = &image.medium {
                ends.image_medium = Some(medium_spec(medium, 0, "image.medium", catalogues, findings, media)?);
            }
            if let Some(frame) = image.frame {
                let mut row = Row::new(0.0, 0.0).image();
                if let Some(geometry) = &image.geometry {
                    row = row.shape(spec::shape_of(geometry)?);
                }
                if let Some(aperture) = &image.aperture {
                    row = apply_aperture(row, aperture, "image", findings);
                }
                ends.image = Some((frame, row));
            }
        }
        Ok(ends)
    }

    /// The medium after the last surface, which a mirror or reference plane takes from before it.
    fn after(&self, last: &Row, before: &MediumSpec) -> MediumSpec {
        match &self.image_medium {
            Some(medium) => medium.clone(),
            None if last.mirror || last.pass_through => before.clone(),
            None => MediumSpec::Air,
        }
    }
}

fn no_image_plane(assembly: &AssemblyDocument, last: &str) -> Finding {
    Finding::new(
        FindingKind::NoImagePlane,
        format!("{}.instances[{last}]", assembly.name),
        "the assembly states no image plane, so the last row carries no thickness",
    )
}

/// Rows, the part surface each one comes from, and the root `z` of the first vertex.
type AddressedRows = (Vec<Row>, Vec<Option<SurfaceAddress>>, f64);

fn face_address(instance: &str, face: usize) -> SurfaceAddress {
    SurfaceAddress {
        instance: instance.to_owned(),
        index: Some(face),
        id: None,
    }
}

/// The rows of an assembly whose surfaces are placed in space.
fn placed_rows(
    assembly: &AssemblyDocument,
    mut parts: Vec<Part>,
    components: &[ComponentDocument],
    ends: &Ends,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
    media: &mut Media,
) -> Result<AddressedRows> {
    let mut path = light_path(assembly, &parts, components)?;
    let count = path.len();
    let mut faces: Vec<Option<SurfaceAddress>> = path
        .iter()
        .map(|&(part, face)| Some(face_address(&parts[part].id, face)))
        .collect();
    // The image is one more place to step to.
    if let Some((frame, row)) = &ends.image {
        path.push((parts.len(), 0));
        faces.push(None);
        parts.push(Part {
            id: "image".into(),
            rows: vec![row.clone()],
            faces: vec![spec::frame_of(frame)?],
            on_station: vec![false],
        });
    }
    let start_z_mm = path
        .first()
        .map_or(0.0, |&(part, face)| parts[part].faces[face].origin().z);
    let mut rows = step(&parts, &path);
    let mut before = ends.object.clone();
    for index in 0..count {
        let (part, face) = path[index];
        let after = match path[..count].get(index + 1) {
            Some(&(next, to)) if next == part => parts[part].medium_between(face, to)?,
            Some(&(next, _)) => joint_medium(
                assembly,
                &parts[part].id,
                &parts[next].id,
                index,
                catalogues,
                findings,
                media,
            )?,
            None => ends.after(&rows[index], &before),
        };
        if (rows[index].mirror || rows[index].pass_through) && after != before {
            return Err(Error::InvalidParameter(format!(
                "`{}`: the light reaches surface {face} of `{}` in one medium and leaves it in another, but a mirror \
                 or reference plane does not change the medium; check `light_path`",
                assembly.name, parts[part].id
            )));
        }
        rows[index].medium = after.clone();
        before = after;
    }
    if ends.image.is_none()
        && let Some(&(part, _)) = path.last()
    {
        findings.push(no_image_plane(assembly, &parts[part].id));
    }
    Ok((rows, faces, start_z_mm))
}

/// The rows of an assembly whose parts stand on the axis, front to back.
fn stacked_rows(
    assembly: &AssemblyDocument,
    mut pieces: Vec<Piece>,
    ends: &Ends,
    catalogues: &Catalogues<'_>,
    findings: &mut Vec<Finding>,
    media: &mut Media,
) -> Result<AddressedRows> {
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

    // The joint of piece `index` is the gap to piece `index + 1`, and what fills it.
    let starts: Vec<f64> = pieces.iter().map(|piece| piece.origin_mm).collect();
    let ids: Vec<String> = pieces.iter().map(|piece| piece.id.clone()).collect();
    let mut rows: Vec<Row> = Vec::new();
    let mut faces = Vec::new();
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
                    catalogues,
                    findings,
                    media,
                )?;
                (gap_mm, medium)
            }
            None => {
                let image_z_mm = ends.image.as_ref().map(|(frame, _)| frame.decenter_mm[2]);
                if image_z_mm.is_none() {
                    findings.push(no_image_plane(assembly, &ids[index]));
                }
                let medium = ends.image_medium.clone().unwrap_or_default();
                (image_z_mm.map_or(0.0, |z| z - (origin_mm + track_mm)), medium)
            }
        };
        let piece = &mut pieces[index];
        if let Some(last) = piece.rows.last_mut() {
            (last.thickness_mm, last.medium) = joint;
        }
        faces.extend((0..piece.rows.len()).map(|face| Some(face_address(&piece.id, face))));
        rows.extend(piece.rows.iter().cloned());
    }
    if let Some((_, image)) = &ends.image {
        rows.push(image.clone());
        faces.push(None);
    }
    Ok((rows, faces, starts.first().copied().unwrap_or(0.0)))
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

pub(crate) fn component_of(
    instance: &taffeta_io::document::InstanceSpec,
    load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
) -> Option<ComponentDocument> {
    match &instance.component {
        ComponentRef::Inline { inline } => Some((**inline).clone()),
        other => load(other),
    }
}

fn is_on_axis(frame: &FrameSpec) -> bool {
    let [x, y, _] = frame.decenter_mm;
    [x, y].iter().chain(&frame.tilt_deg).all(|value| value.abs() <= ON_AXIS)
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
    fn an_off_axis_instance_keeps_its_place() {
        let catalogue = presets();
        let text = std::fs::read_to_string(data_path("example-airspace.assembly.json"))
            .expect("readable")
            .replace("\"decenter_mm\": [0, 0, 0]", "\"decenter_mm\": [1.5, 0, 0]");
        let doc: AssemblyDocument = serde_json::from_str(&text).expect("parses");
        let built = assembly_system(&doc, &load_example, &catalogue).expect("the assembly builds");
        let resolved = built.system.resolve().expect("the system resolves");
        let x: Vec<f64> = resolved.surfaces().iter().map(|surface| surface.vertex().x).collect();
        // `face_contact` makes L2 coaxial with L1, so it moves along.
        assert_eq!(x.len(), 4);
        assert!(x.iter().all(|x| (x - 1.5).abs() < 1e-12), "{x:?}");

        // Placed by frames alone, the second part stays where its own frame says.
        let mut doc = two_inline_components(("GLASS-A", 1.5, None), ("GLASS-B", 1.6, None));
        doc.instances[0].frame.as_mut().expect("a frame").decenter_mm[0] = 1.5;
        let built = assembly_system(&doc, &load_example, &catalogue).expect("the assembly builds");
        let resolved = built.system.resolve().expect("the system resolves");
        let x: Vec<f64> = resolved.surfaces().iter().map(|surface| surface.vertex().x).collect();
        assert_eq!(x.len(), 4);
        assert!(x[..2].iter().all(|x| (x - 1.5).abs() < 1e-12), "{x:?}");
        assert!(x[2..].iter().all(|x| x.abs() < 1e-12), "{x:?}");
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
