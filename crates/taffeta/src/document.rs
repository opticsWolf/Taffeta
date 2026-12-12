//! Format documents become traceable systems.
//!
//! [`component_rows`] turns one `taffeta.component/1` document into the engine's [`Row`]s, and
//! [`assembly_system`] places those components and builds a [`SequentialSystem`] from the whole
//! assembly. Placement comes from the document resolver, never from a second implementation here.
//!
//! The bridge is deliberately narrow and says so. A [`Row`] carries a radius, a conic constant, an
//! even asphere, a mirror flag, one grating, one circular semi-diameter and one medium. Everything
//! a document can state that a `Row` cannot — a coating, a grating vector that is not along x, a
//! non-circular aperture, dispersion from an inline medium — becomes a [`Finding`] instead of an
//! approximation nobody recorded. What is impossible rather than merely lossy — an absorbing face
//! or a thin lens in a sequential chain — is an error, because a surface that passes light when
//! the file says it stops is worse than a refusal.

use std::collections::BTreeMap;

use taffeta_core::material::MaterialLibrary;
use taffeta_io::document::{
    ApertureSpec, AssemblyDocument, ComponentDocument, ComponentKind, ComponentRef, FrameSpec,
    GeometrySpec, GratingSide, InteractionSpec, MediumRef, ShapeSpec, SurfaceSpec,
    resolve_placements,
};
use taffeta_seq::SequentialSystem;
use taffeta_seq::builder::{Grating, MediumSpec, Row, SystemBuilder};

use crate::{Error, Result};

/// How close an assembly must be to the axis for the sequential bridge to accept it, in mm or
/// degrees. A sequential system has one axis; a part off it is another system.
const ON_AXIS: f64 = 1e-9;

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
    /// A coating is a property of the surface model, not of a [`Row`]; the sequential system
    /// traces the bare interface.
    CoatingDropped,
    /// Only the design order was carried; neighbouring orders and the efficiency table were not.
    GratingOrderSingle,
    /// The grating vector is not along x, and a [`Row`] has no other direction.
    GratingDirectionDropped,
    /// The clear aperture is not a centred circle; only its extent could be carried.
    ApertureApproximated,
    /// The medium was modelled as a constant index, so its dispersion is not applied.
    DispersionModelled,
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
/// Glass names are kept as names and resolved by [`SystemBuilder::build`] against the same
/// `catalogue`, so a name the catalogue lacks is an error rather than a silent vacuum.
pub fn component_rows(
    component: &ComponentDocument,
    catalogue: &MaterialLibrary,
) -> Result<ComponentBuild> {
    match component.kind {
        ComponentKind::Stack => {}
    }
    let name = &component.name;
    let mut findings = Vec::new();
    let mut rows = Vec::with_capacity(component.surfaces.len());
    for (index, surface) in component.surfaces.iter().enumerate() {
        let path = format!("{name}.surfaces[{index}]");
        rows.push(surface_row(
            surface,
            index,
            &path,
            catalogue,
            &mut findings,
        )?);
    }
    Ok(ComponentBuild { rows, findings })
}

fn surface_row(
    surface: &SurfaceSpec,
    index: usize,
    path: &str,
    catalogue: &MaterialLibrary,
    findings: &mut Vec<Finding>,
) -> Result<Row> {
    let thickness_mm = surface.to_next_mm.unwrap_or(0.0);
    let (radius_mm, conic) = match &surface.geometry {
        GeometrySpec::Plane => (0.0, 0.0),
        GeometrySpec::Conic { radius_mm, conic } => (*radius_mm, *conic),
        GeometrySpec::Asphere {
            radius_mm, conic, ..
        } => (*radius_mm, *conic),
        other => {
            return Err(Error::InvalidParameter(format!(
                "{path}: {} is not a surface a sequential row carries; it is a stack element with \
                 a non-conic base, and flattening it would trace another system",
                geometry_name(other)
            )));
        }
    };
    let mut row = Row::new(radius_mm, thickness_mm).conic(conic);

    if let GeometrySpec::Asphere {
        even_coefficients_mm,
        odd_coefficients_mm,
        ..
    } = &surface.geometry
    {
        if !odd_coefficients_mm.is_empty() {
            return Err(Error::InvalidParameter(format!(
                "{path}: odd asphere terms are not a surface the sequential row model carries"
            )));
        }
        if !even_coefficients_mm.is_empty() {
            row = row.even_asphere(even_coefficients_mm.clone());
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

    if surface.coating.is_some() {
        findings.push(Finding::new(
            FindingKind::CoatingDropped,
            format!("{path}.coating"),
            "a row has no coating: the interface is traced bare",
        ));
    }

    if let Some(aperture) = &surface.aperture {
        row = apply_aperture(row, aperture, path, findings);
    }

    let medium = match &surface.medium_after {
        Some(reference) => medium_spec(reference, index, path, catalogue, findings)?,
        None => MediumSpec::Air,
    };
    Ok(match medium {
        MediumSpec::Air => row,
        MediumSpec::Glass(name) => row.glass(name),
        MediumSpec::Index(index) => row.index(index),
    })
}

fn apply_aperture(
    row: Row,
    aperture: &ApertureSpec,
    path: &str,
    findings: &mut Vec<Finding>,
) -> Row {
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
            vertices_mm
                .iter()
                .map(|[x, y]| x.hypot(*y))
                .fold(0.0_f64, f64::max),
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
    if radius > 0.0 {
        row.semi_diameter(radius)
    } else {
        row
    }
}

fn medium_spec(
    reference: &MediumRef,
    surface: usize,
    path: &str,
    catalogue: &MaterialLibrary,
    findings: &mut Vec<Finding>,
) -> Result<MediumSpec> {
    match reference {
        MediumRef::Ref {
            r#ref: name,
            fallback,
            ..
        } => {
            if catalogue.get(name).is_some() {
                return Ok(MediumSpec::Glass(name.clone()));
            }
            match fallback {
                Some(fallback) => {
                    findings.push(Finding::new(
                        FindingKind::DispersionModelled,
                        format!("{path}.medium_after"),
                        format!(
                            "the catalogue has no `{name}`, so it is the constant index {} and V_d \
                             = {:?} is not applied",
                            fallback.nd, fallback.vd
                        ),
                    ));
                    Ok(MediumSpec::Index(fallback.nd))
                }
                None => Err(Error::UnknownGlass {
                    surface,
                    name: name.clone(),
                    suggestion: catalogue.closest_name(name).map(str::to_string),
                }),
            }
        }
        MediumRef::Inline { inline, .. } => {
            findings.push(Finding::new(
                FindingKind::DispersionModelled,
                format!("{path}.medium_after"),
                format!(
                    "`{}` is declared inline, so it is the constant index {} and V_d = {:?} is not \
                     applied",
                    inline.name, inline.nd, inline.vd
                ),
            ));
            Ok(MediumSpec::Index(inline.nd))
        }
    }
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
    let resolved = resolve_placements(assembly, load);
    let Some(placements) = resolved.placements else {
        let first_error = resolved
            .diagnostics
            .iter()
            .find(|diagnostic| diagnostic.is_error())
            .map(|diagnostic| {
                format!(
                    "{} at {}: {}",
                    diagnostic.code, diagnostic.path, diagnostic.message
                )
            })
            .unwrap_or_else(|| "the placement resolver refused the assembly".to_owned());
        return Err(Error::InvalidParameter(format!(
            "`{}` does not resolve: {first_error}",
            assembly.name
        )));
    };

    let mut findings = Vec::new();
    let mut pieces = Vec::with_capacity(assembly.instances.len());
    for instance in &assembly.instances {
        let Some(frame) = placements.get(&instance.id) else {
            continue;
        };
        let Some(component) = component_of(instance, load) else {
            return Err(Error::InvalidParameter(format!(
                "instance `{}` names a component the loader did not supply",
                instance.id
            )));
        };
        check_on_axis(&instance.id, frame)?;
        let build = component_rows(&component, catalogue)?;
        findings.extend(build.findings);
        let track_mm = component
            .surfaces
            .iter()
            .map(|surface| surface.to_next_mm.unwrap_or(0.0))
            .sum();
        pieces.push(Piece {
            id: instance.id.clone(),
            origin_mm: frame.decenter_mm[2],
            track_mm,
            rows: build.rows,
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
        let next = starts
            .get(index + 1)
            .copied()
            .map(|next| next - (origin_mm + track_mm));
        let joint = match next {
            Some(gap_mm) => {
                let medium = joint_medium(
                    assembly,
                    &ids[index],
                    &ids[index + 1],
                    catalogue,
                    &mut findings,
                );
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

    let mut builder = SystemBuilder::new();
    for row in &rows {
        builder = builder.row(row.clone());
    }
    let system = builder.build(catalogue)?;

    Ok(AssemblyBuild {
        system,
        rows,
        placements,
        findings,
    })
}

/// The medium the joint between two parts puts in the gap: the cement when an interface spans
/// them, ambient otherwise.
fn joint_medium(
    assembly: &AssemblyDocument,
    first_id: &str,
    second_id: &str,
    catalogue: &MaterialLibrary,
    findings: &mut Vec<Finding>,
) -> MediumSpec {
    let cement = assembly.interfaces.iter().find(|interface| {
        if !matches!(
            interface.kind,
            taffeta_io::document::InterfaceKind::Cemented
        ) {
            return false;
        }
        let mentions: Vec<&str> = interface
            .between
            .iter()
            .filter_map(|address| address.split('/').next())
            .collect();
        mentions.contains(&first_id) && mentions.contains(&second_id)
    });
    let Some(interface) = cement else {
        return MediumSpec::Air;
    };
    let Some(reference) = &interface.cement else {
        findings.push(Finding::new(
            FindingKind::CementMissing,
            format!("interfaces({first_id} -> {second_id})"),
            "a cemented joint declares no cement, so the gap is traced in air",
        ));
        return MediumSpec::Air;
    };
    match medium_spec(reference, 0, "interfaces", catalogue, findings) {
        Ok(spec) => spec,
        Err(_) => MediumSpec::Air,
    }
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

    #[test]
    fn a_singlet_becomes_two_rows_with_its_own_numbers() {
        let catalogue = presets();
        let built = component_rows(&component("example-l1.component.json"), &catalogue)
            .expect("the front element builds");
        assert_eq!(built.rows.len(), 2);
        assert!((built.rows[0].radius_mm - 61.0).abs() < 1e-12);
        assert!((built.rows[0].thickness_mm - 7.0).abs() < 1e-12);
        assert_eq!(built.rows[0].medium, MediumSpec::Glass("N-BK7".to_owned()));
        assert!((built.rows[1].radius_mm + 44.0).abs() < 1e-12);
        assert_eq!(built.rows[1].medium, MediumSpec::Air);
        // The front face carries a coating, which a row cannot hold.
        assert!(
            built
                .findings
                .iter()
                .any(|f| f.kind == FindingKind::CoatingDropped),
            "{:?}",
            built.findings
        );
    }

    #[test]
    fn the_air_spaced_pair_builds_with_the_gap_as_a_thickness() {
        let catalogue = presets();
        let built = assembly_system(
            &assembly("example-airspace.assembly.json"),
            &load_example,
            &catalogue,
        )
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
        let catalogue = presets();
        let built = assembly_system(
            &assembly("example-doublet.assembly.json"),
            &load_example,
            &catalogue,
        )
        .expect("the doublet builds");
        let thicknesses: Vec<f64> = built.rows.iter().map(|row| row.thickness_mm).collect();
        assert!((thicknesses[1] - 0.005).abs() < 1e-12, "{thicknesses:?}");
        let l2 = built.placements.get("L2").expect("L2 is placed");
        assert!((l2.decenter_mm[2] - 7.005).abs() < 1e-12);
    }

    #[test]
    fn the_air_spaced_pair_has_the_efl_an_abcd_product_gives() {
        let catalogue = presets();
        let built = assembly_system(
            &assembly("example-airspace.assembly.json"),
            &load_example,
            &catalogue,
        )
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
}
