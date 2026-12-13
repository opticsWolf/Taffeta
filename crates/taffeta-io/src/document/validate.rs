//! Structural checks that go beyond what a shape schema can say.
//!
//! The JSON Schema catches typos and wrong types; these checks catch documents
//! that are well-formed but contradictory — a fringe count next to a radius
//! tolerance, a datum that is not declared, a relation cycle, an interface that
//! cements a part to itself.
//!
//! Errors mean the document cannot be loaded. Warnings mean it loads, but the
//! author almost certainly meant something else.

use std::collections::{BTreeMap, BTreeSet};

use super::assembly::{AssemblyDocument, ComponentRef, InterfaceKind, SurfaceAddress};
use super::component::ComponentDocument;
use super::tolerances::SurfaceTolerances;

/// How serious a diagnostic is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Severity {
    /// The document cannot be loaded.
    Error,
    /// The document loads, but something probably disagrees with intent.
    Warning,
}

/// One finding.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Diagnostic {
    /// Severity.
    pub severity: Severity,
    /// Stable code, so tests and tooling can match without parsing prose.
    pub code: &'static str,
    /// Where the problem is, as a dotted path.
    pub path: String,
    /// What is wrong.
    pub message: String,
}

impl Diagnostic {
    pub(crate) fn error(code: &'static str, path: impl Into<String>, message: impl Into<String>) -> Self {
        Self {
            severity: Severity::Error,
            code,
            path: path.into(),
            message: message.into(),
        }
    }

    pub(crate) fn warning(code: &'static str, path: impl Into<String>, message: impl Into<String>) -> Self {
        Self {
            severity: Severity::Warning,
            code,
            path: path.into(),
            message: message.into(),
        }
    }

    /// Whether this finding blocks loading.
    #[must_use]
    pub fn is_error(&self) -> bool {
        self.severity == Severity::Error
    }
}

/// Checks a component document.
#[must_use]
pub fn validate_component(doc: &ComponentDocument) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    let last = doc.surfaces.len().saturating_sub(1);

    for (i, surface) in doc.surfaces.iter().enumerate() {
        let path = format!("surfaces[{i}]");
        let is_last = i == last;
        match (surface.to_next_mm, is_last) {
            (None, false) => out.push(Diagnostic::error(
                "E001",
                format!("{path}.to_next_mm"),
                "every surface but the last needs a distance to the next one",
            )),
            (Some(_), true) => out.push(Diagnostic::error(
                "E002",
                format!("{path}.to_next_mm"),
                "the last surface has no next surface in this component",
            )),
            _ => {}
        }
        match (surface.medium_after.is_some(), is_last) {
            (false, false) => out.push(Diagnostic::error(
                "E003",
                format!("{path}.medium_after"),
                "the medium between this surface and the next is missing; an assembly interface may override it, but it cannot invent it",
            )),
            (true, true) => out.push(Diagnostic::error(
                "E004",
                format!("{path}.medium_after"),
                "the last surface has nothing after it inside this component",
            )),
            _ => {}
        }
        if let Some(tolerances) = &surface.tolerances {
            check_surface_tolerances(&path, tolerances, &doc.datums, &mut out);
        }
    }

    check_unique_surface_ids(doc, &mut out);
    check_component_datums(doc, &mut out);
    check_outline(doc, &mut out);
    out
}

fn check_surface_tolerances(
    path: &str,
    tolerances: &SurfaceTolerances,
    datums: &super::common::Datums,
    out: &mut Vec<Diagnostic>,
) {
    if let Some(centering) = &tolerances.centering
        && !datums.contains_key(&centering.datum_ref)
    {
        out.push(Diagnostic::error(
            "E005",
            format!("{path}.tolerances.centering.datum_ref"),
            format!(
                "datum {} is not declared in this document's datums; a tilt or decenter without a reference axis is meaningless",
                centering.datum_ref
            ),
        ));
    }
    if tolerances.double_counts_radius() {
        out.push(Diagnostic::error(
            "E006",
            format!("{path}.tolerances"),
            "ISO 10110-5 forbids a power tolerance next to a dimensional radius tolerance, in fringes or in nm: the same radius error would be counted twice",
        ));
    }
    if let Some(form) = &tolerances.form {
        // One code, one unit: a fringe count and a height in nm are two statements of the same
        // limit, and a reader would have to choose. The schema rejects the pair; this catches a
        // document built through the API.
        for (code, fringes, nanometres) in [
            ("A", form.power_fringes, form.power_nm),
            ("B", form.irregularity_fringes, form.irregularity_nm),
            ("C", form.rot_sym_fringes, form.rot_sym_nm),
        ] {
            if fringes.is_some() && nanometres.is_some() {
                out.push(Diagnostic::error(
                    "E029",
                    format!("{path}.tolerances.form"),
                    format!(
                        "ISO 10110-5 code {code} is stated twice, in fringes and in nm; one code takes one unit, and nanometres are the preferred one"
                    ),
                ));
            }
        }
        let has_fringes =
            form.power_fringes.is_some() || form.irregularity_fringes.is_some() || form.rot_sym_fringes.is_some();
        if has_fringes && form.test_wavelength_nm.is_none() {
            out.push(Diagnostic::warning(
                "W001",
                format!("{path}.tolerances.form.test_wavelength_nm"),
                "fringe counts inherit the document's test wavelength; say so per surface when the shop tests at another line",
            ));
        }
    }
    if let Some(imperfections) = &tolerances.imperfections {
        for (name, allowance) in [
            ("coating_blemish", &imperfections.coating_blemish),
            ("long_scratches", &imperfections.long_scratches),
        ] {
            if let Some(super::tolerances::ImperfectionAllowance::Legacy(text)) = allowance {
                out.push(Diagnostic::warning(
                    "W012",
                    format!("{path}.tolerances.imperfections.{name}"),
                    format!(
                        "{name} is a free-text string (\"{text}\"); that form is deprecated and will be removed, so state it as a count and a grade, {{\"count\": N, \"grade_mm\": A}}"
                    ),
                ));
            }
        }
    }
    if let Some(lidt) = &tolerances.lidt {
        let needs_pulse = matches!(lidt.mode, super::tolerances::LidtMode::Pulsed);
        match (lidt.pulse_ns.is_some(), needs_pulse) {
            (false, true) => out.push(Diagnostic::error(
                "E007",
                format!("{path}.tolerances.lidt.pulse_ns"),
                "a pulsed LIDT needs a pulse duration",
            )),
            (true, false) => out.push(Diagnostic::error(
                "E008",
                format!("{path}.tolerances.lidt.pulse_ns"),
                "a continuous-wave LIDT has no pulse duration",
            )),
            _ => {}
        }
    }
    let names_standard = tolerances.standard.is_some();
    let has_any = tolerances.radius_mm.is_some()
        || tolerances.to_next_mm.is_some()
        || tolerances.form.is_some()
        || tolerances.imperfections.is_some();
    if !names_standard && has_any {
        out.push(Diagnostic::warning(
            "W002",
            format!("{path}.tolerances.standard"),
            "tolerances are present without naming ISO 10110",
        ));
    }
}

fn check_unique_surface_ids(doc: &ComponentDocument, out: &mut Vec<Diagnostic>) {
    let mut seen = BTreeSet::new();
    for (i, surface) in doc.surfaces.iter().enumerate() {
        if let Some(id) = &surface.id
            && !seen.insert(id.clone())
        {
            out.push(Diagnostic::error(
                "E009",
                format!("surfaces[{i}].id"),
                format!("surface id {id} appears more than once"),
            ));
        }
    }
}

fn check_component_datums(doc: &ComponentDocument, out: &mut Vec<Diagnostic>) {
    for (name, datum) in &doc.datums {
        if let super::common::Datum::SurfaceAxis { surface } = datum
            && *surface >= doc.surfaces.len()
        {
            out.push(Diagnostic::error(
                "E010",
                format!("datums.{name}.surface"),
                format!(
                    "datum {name} names surface {surface}, but this component has {} surfaces",
                    doc.surfaces.len()
                ),
            ));
        }
    }
    for name in doc.datums.keys() {
        let referenced = doc.surfaces.iter().any(|s| {
            s.tolerances
                .as_ref()
                .and_then(|t| t.centering.as_ref())
                .is_some_and(|c| &c.datum_ref == name)
        });
        if !referenced {
            out.push(Diagnostic::warning(
                "W003",
                format!("datums.{name}"),
                "datum is declared but no tolerance refers to it",
            ));
        }
    }
}

/// Checks the nominal outline against the surface apertures, and the diameter
/// tolerance against the outline it tolerances.
fn check_outline(doc: &ComponentDocument, out: &mut Vec<Diagnostic>) {
    let has_diameter_tolerance = doc
        .tolerances
        .as_ref()
        .is_some_and(|tolerances| tolerances.diameter_mm.is_some());
    match &doc.outline {
        Some(outline) => {
            for (i, surface) in doc.surfaces.iter().enumerate() {
                let Some(aperture) = &surface.aperture else {
                    continue;
                };
                if let Some(overhang) = overhang(&aperture.outer, aperture.decenter_mm, &outline.shape) {
                    out.push(Diagnostic::error(
                        "E028",
                        format!("surfaces[{i}].aperture.outer"),
                        format!(
                            "the surface's effective aperture extends beyond the part outline: {overhang}; the outline is the part diameter a drawing calls out, and an aperture is the clear area of one surface"
                        ),
                    ));
                }
            }
        }
        None if has_diameter_tolerance => out.push(Diagnostic::warning(
            "W011",
            "tolerances.diameter_mm",
            "a diameter is toleranced but the component states no outline, so the tolerance has no nominal value to apply to",
        )),
        None => {}
    }
}

/// An axis-aligned box, infinite on the sides that bound nothing.
#[derive(Debug, Clone, Copy)]
struct Bounds {
    min_x: f64,
    max_x: f64,
    min_y: f64,
    max_y: f64,
}

impl Bounds {
    /// The whole plane, for a region nothing bounds.
    const UNBOUNDED: Self = Self {
        min_x: f64::NEG_INFINITY,
        max_x: f64::INFINITY,
        min_y: f64::NEG_INFINITY,
        max_y: f64::INFINITY,
    };

    /// The empty box, which widens to the first point folded into it.
    const EMPTY: Self = Self {
        min_x: f64::INFINITY,
        max_x: f64::NEG_INFINITY,
        min_y: f64::INFINITY,
        max_y: f64::NEG_INFINITY,
    };

    /// The common part of two boxes. A region's box is a superset of the region,
    /// so this stays a superset of the intersection.
    fn intersect(self, other: Self) -> Self {
        Self {
            min_x: self.min_x.max(other.min_x),
            max_x: self.max_x.min(other.max_x),
            min_y: self.min_y.max(other.min_y),
            max_y: self.max_y.min(other.max_y),
        }
    }

    /// The same box, moved by an aperture decenter.
    fn shifted(self, decenter_mm: Option<[f64; 2]>) -> Self {
        let [dx, dy] = decenter_mm.unwrap_or([0.0, 0.0]);
        Self {
            min_x: self.min_x + dx,
            max_x: self.max_x + dx,
            min_y: self.min_y + dy,
            max_y: self.max_y + dy,
        }
    }
}

/// The axis-aligned box a shape occupies.
fn bounds(shape: &super::component::ShapeSpec) -> Bounds {
    use super::component::ShapeSpec;
    match shape {
        ShapeSpec::Circle { radius_mm } => Bounds {
            min_x: -radius_mm,
            max_x: *radius_mm,
            min_y: -radius_mm,
            max_y: *radius_mm,
        },
        ShapeSpec::Rectangle {
            half_width_mm,
            half_height_mm,
        } => Bounds {
            min_x: -half_width_mm,
            max_x: *half_width_mm,
            min_y: -half_height_mm,
            max_y: *half_height_mm,
        },
        ShapeSpec::Ellipse {
            semi_axis_x_mm,
            semi_axis_y_mm,
        } => Bounds {
            min_x: -semi_axis_x_mm,
            max_x: *semi_axis_x_mm,
            min_y: -semi_axis_y_mm,
            max_y: *semi_axis_y_mm,
        },
        // Start from the empty box (min at +inf, max at -inf) so the vertices set the extent.
        ShapeSpec::Polygon { vertices_mm } => vertices_mm.iter().fold(Bounds::EMPTY, |mut box_, vertex| {
            box_.min_x = box_.min_x.min(vertex[0]);
            box_.max_x = box_.max_x.max(vertex[0]);
            box_.min_y = box_.min_y.min(vertex[1]);
            box_.max_y = box_.max_y.max(vertex[1]);
            box_
        }),
        // A half-plane is unbounded unless its normal lies along an axis, so normally it bounds
        // nothing and the bounded shapes of an intersection carry the extent. Comparing boxes is
        // a superset test either way: it can miss a corner that pokes out, never invent one, apart
        // from a rotated cut whose partner is larger than the outline.
        ShapeSpec::HalfPlane { normal_deg, offset_mm } => {
            let (sin, cos) = normal_deg.to_radians().sin_cos();
            let mut box_ = Bounds::UNBOUNDED;
            // sin and cos of an exact right angle are not exactly zero, so the axis case needs a
            // tolerance rather than an equality.
            const ALONG_AN_AXIS: f64 = 1e-12;
            if cos.abs() <= ALONG_AN_AXIS {
                let bound = offset_mm / sin;
                if sin > 0.0 {
                    box_.max_y = bound;
                } else {
                    box_.min_y = bound;
                }
            } else if sin.abs() <= ALONG_AN_AXIS {
                let bound = offset_mm / cos;
                if cos > 0.0 {
                    box_.max_x = bound;
                } else {
                    box_.min_x = bound;
                }
            }
            box_
        }
        ShapeSpec::Intersection { shapes } => shapes
            .iter()
            .fold(Bounds::UNBOUNDED, |box_, shape| box_.intersect(bounds(shape))),
    }
}

/// Describes how an aperture reaches past the outline, when it does.
///
/// A circle inside a circle is decided exactly, because that is the round part
/// every drawing starts from; any other pair of shapes is decided on their
/// bounding boxes.
fn overhang(
    aperture: &super::component::ShapeSpec,
    decenter_mm: Option<[f64; 2]>,
    outline: &super::component::ShapeSpec,
) -> Option<String> {
    use super::component::ShapeSpec;
    if let (ShapeSpec::Circle { radius_mm: aperture_r }, ShapeSpec::Circle { radius_mm: outline_r }) =
        (aperture, outline)
    {
        let [dx, dy] = decenter_mm.unwrap_or([0.0, 0.0]);
        let offset = dx.hypot(dy);
        return (offset + aperture_r > *outline_r).then(|| {
            format!(
                "the aperture is a circle of radius {aperture_r} mm decentred by {offset} mm, so it reaches {:.4} mm from the axis, and the outline is a circle of radius {outline_r} mm",
                offset + aperture_r
            )
        });
    }
    let aperture_box = bounds(aperture).shifted(decenter_mm);
    let outline_box = bounds(outline);
    let outside = aperture_box.min_x < outline_box.min_x
        || aperture_box.max_x > outline_box.max_x
        || aperture_box.min_y < outline_box.min_y
        || aperture_box.max_y > outline_box.max_y;
    outside.then(|| {
        format!(
            "the aperture box spans x {:.4} to {:.4} mm and y {:.4} to {:.4} mm, the outline box x {:.4} to {:.4} mm and y {:.4} to {:.4} mm",
            aperture_box.min_x,
            aperture_box.max_x,
            aperture_box.min_y,
            aperture_box.max_y,
            outline_box.min_x,
            outline_box.max_x,
            outline_box.min_y,
            outline_box.max_y
        )
    })
}

/// Checks an assembly document without resolving its components.
#[must_use]
pub fn validate_assembly(doc: &AssemblyDocument) -> Vec<Diagnostic> {
    validate_assembly_with(doc, &|_| None)
}

/// Checks an assembly, resolving components when the caller can.
///
/// The resolver maps a [`ComponentRef`] to the component it names. Returning
/// `None` downgrades surface-address checks to a warning instead of guessing.
#[must_use]
pub fn validate_assembly_with(
    doc: &AssemblyDocument,
    resolve: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    check_instance_ids(doc, &mut out);
    check_placement(doc, &mut out);
    check_relation_graph(doc, &mut out);
    check_interfaces(doc, &mut out);
    check_instance_datums(doc, &mut out);
    check_addresses(doc, resolve, &mut out);
    // The resolver is the second opinion: it derives the frames and reports what the structural
    // checks cannot see. A code already reported for the same path is not repeated, because a
    // cycle found by both passes is one finding, not two.
    let resolved = super::placement::resolve_placements(doc, resolve);
    for diagnostic in resolved.diagnostics {
        let known = out
            .iter()
            .any(|seen| seen.code == diagnostic.code && seen.path == diagnostic.path);
        if !known {
            out.push(diagnostic);
        }
    }
    out
}

fn check_instance_ids(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let mut seen = BTreeSet::new();
    for (i, instance) in doc.instances.iter().enumerate() {
        if !seen.insert(instance.id.clone()) {
            out.push(Diagnostic::error(
                "E011",
                format!("instances[{i}].id"),
                format!("instance id {} appears more than once", instance.id),
            ));
        }
    }
}

fn check_placement(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    for (i, instance) in doc.instances.iter().enumerate() {
        let path = format!("instances[{i}]");
        match (&instance.frame, instance.relations.is_empty()) {
            (None, true) => out.push(Diagnostic::error(
                "E014",
                path.clone(),
                "an instance needs a frame or at least one relation to be placed at all",
            )),
            (Some(_), false) => out.push(Diagnostic::warning(
                "W004",
                format!("{path}.frame"),
                "frame and relations are both present: relations decide the placement and the frame is only checked against them",
            )),
            _ => {}
        }
        if instance.relations.len() > 1 {
            out.push(Diagnostic::warning(
                "W005",
                format!("{path}.relations"),
                "more than one relation on an instance: they are applied in written order",
            ));
        }
    }
}

fn check_relation_graph(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let ids: BTreeSet<String> = doc.instances.iter().map(|i| i.id.clone()).collect();
    let mut edges: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (i, instance) in doc.instances.iter().enumerate() {
        for (j, relation) in instance.relations.iter().enumerate() {
            let path = format!("instances[{i}].relations[{j}].to");
            let Some(address) = SurfaceAddress::parse(&relation.to) else {
                out.push(Diagnostic::error(
                    "E012",
                    path,
                    format!(
                        "{} is not an address of the form <instance> or <instance>/<surface>",
                        relation.to
                    ),
                ));
                continue;
            };
            if !ids.contains(&address.instance) {
                out.push(Diagnostic::error(
                    "E013",
                    path,
                    format!("relation names unknown instance {}", address.instance),
                ));
                continue;
            }
            if address.instance == instance.id {
                out.push(Diagnostic::error(
                    "E015",
                    path,
                    "an instance cannot be positioned against itself",
                ));
                continue;
            }
            edges.entry(instance.id.clone()).or_default().push(address.instance);
        }
    }
    if let Some(cycle) = find_cycle(&edges, &ids) {
        out.push(Diagnostic::error(
            "E016",
            "instances",
            format!("relation cycle: {}", cycle.join(" -> ")),
        ));
    }
}

fn find_cycle(edges: &BTreeMap<String, Vec<String>>, ids: &BTreeSet<String>) -> Option<Vec<String>> {
    #[derive(Clone, Copy, PartialEq)]
    enum Mark {
        Open,
        Done,
    }
    fn visit(
        node: &str,
        edges: &BTreeMap<String, Vec<String>>,
        marks: &mut BTreeMap<String, Mark>,
        stack: &mut Vec<String>,
    ) -> Option<Vec<String>> {
        match marks.get(node).copied() {
            Some(Mark::Done) => return None,
            Some(Mark::Open) => {
                let start = stack.iter().position(|n| n == node).unwrap_or(0);
                let mut cycle: Vec<String> = stack[start..].to_vec();
                cycle.push(node.to_owned());
                return Some(cycle);
            }
            None => {}
        }
        marks.insert(node.to_owned(), Mark::Open);
        stack.push(node.to_owned());
        if let Some(next) = edges.get(node) {
            for child in next {
                if let Some(cycle) = visit(child, edges, marks, stack) {
                    return Some(cycle);
                }
            }
        }
        stack.pop();
        marks.insert(node.to_owned(), Mark::Done);
        None
    }

    let mut marks = BTreeMap::new();
    for id in ids {
        let mut stack = Vec::new();
        if let Some(cycle) = visit(id, edges, &mut marks, &mut stack) {
            return Some(cycle);
        }
    }
    None
}

fn check_interfaces(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let ids: BTreeSet<&str> = doc.instances.iter().map(|i| i.id.as_str()).collect();
    let mut pairs = BTreeSet::new();
    for (i, interface) in doc.interfaces.iter().enumerate() {
        let path = format!("interfaces[{i}]");
        let mut addressed = Vec::new();
        for (side, text) in interface.between.iter().enumerate() {
            match SurfaceAddress::parse(text) {
                None => out.push(Diagnostic::error(
                    "E017",
                    format!("{path}.between[{side}]"),
                    format!("{text} is not an address of the form <instance>/<surface>"),
                )),
                Some(address) => {
                    if !ids.contains(address.instance.as_str()) {
                        out.push(Diagnostic::error(
                            "E018",
                            format!("{path}.between[{side}]"),
                            format!("unknown instance {}", address.instance),
                        ));
                    }
                    if address.index.is_none() && address.id.is_none() {
                        out.push(Diagnostic::error(
                            "E019",
                            format!("{path}.between[{side}]"),
                            "an interface names faces, not whole instances",
                        ));
                    }
                    addressed.push(address);
                }
            }
        }
        if addressed.len() == 2 && addressed[0].instance == addressed[1].instance {
            out.push(Diagnostic::error(
                "E020",
                format!("{path}.between"),
                "an interface cannot join an instance to itself",
            ));
        }
        if addressed.len() == 2 {
            let mut key = [addressed[0].to_string(), addressed[1].to_string()];
            key.sort();
            if !pairs.insert(key.clone()) {
                out.push(Diagnostic::warning(
                    "W006",
                    format!("{path}.between"),
                    format!("another interface already joins {} and {}", key[0], key[1]),
                ));
            }
        }
        match (interface.kind, interface.cement.is_some()) {
            (InterfaceKind::Cemented, false) => out.push(Diagnostic::error(
                "E021",
                format!("{path}.cement"),
                "a cemented interface needs the cement medium",
            )),
            (InterfaceKind::AirGap, true) => out.push(Diagnostic::warning(
                "W007",
                format!("{path}.cement"),
                "an air gap carries a cement medium; it will be ignored",
            )),
            _ => {}
        }
        if let Some(coatings) = &interface.coatings {
            let replace = super::assembly::CoatingPolicy::Replace;
            match (coatings.mode, coatings.replace_with.is_some()) {
                (mode, false) if mode == replace => out.push(Diagnostic::error(
                    "E022",
                    format!("{path}.coatings.replace_with"),
                    "replace mode needs the coating that replaces the authored ones",
                )),
                (mode, true) if mode != replace => out.push(Diagnostic::warning(
                    "W008",
                    format!("{path}.coatings.replace_with"),
                    "replace_with is only read in replace mode",
                )),
                _ => {}
            }
        }
    }
}

fn check_instance_datums(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    for (i, instance) in doc.instances.iter().enumerate() {
        if let Some(centering) = instance.tolerances.as_ref().and_then(|t| t.centering.as_ref())
            && !doc.datums.contains_key(&centering.datum_ref)
        {
            out.push(Diagnostic::error(
                "E023",
                format!("instances[{i}].tolerances.centering.datum_ref"),
                format!("datum {} is not declared in this assembly", centering.datum_ref),
            ));
        }
    }
}

fn check_addresses(
    doc: &AssemblyDocument,
    resolve: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
    out: &mut Vec<Diagnostic>,
) {
    for (i, instance) in doc.instances.iter().enumerate() {
        let Some(component) = resolve(&instance.component) else {
            out.push(Diagnostic::warning(
                "W009",
                format!("instances[{i}].component"),
                "component could not be resolved, so surface addresses were not checked",
            ));
            continue;
        };
        for (j, relation) in instance.relations.iter().enumerate() {
            check_address(
                &component,
                &relation.to,
                &format!("instances[{i}].relations[{j}].to"),
                out,
            );
            if let Some(selector) = &relation.self_face {
                check_selector(
                    &component,
                    selector,
                    &format!("instances[{i}].relations[{j}].self_face"),
                    out,
                );
            }
        }
    }
    for (i, interface) in doc.interfaces.iter().enumerate() {
        for (side, text) in interface.between.iter().enumerate() {
            let Some(address) = SurfaceAddress::parse(text) else {
                continue;
            };
            let Some(other) = doc.instance(&address.instance) else {
                continue;
            };
            let Some(component) = resolve(&other.component) else {
                continue;
            };
            check_address(&component, text, &format!("interfaces[{i}].between[{side}]"), out);
        }
    }
}

fn check_address(component: &ComponentDocument, text: &str, path: &str, out: &mut Vec<Diagnostic>) {
    let Some(address) = SurfaceAddress::parse(text) else {
        return;
    };
    if component.surface(&address).is_none() {
        let named = address
            .index
            .map(|i| i.to_string())
            .or(address.id.clone())
            .unwrap_or_default();
        out.push(Diagnostic::error(
            "E024",
            path,
            format!("{} has no surface {named}", component.name),
        ));
    }
}

fn check_selector(
    component: &ComponentDocument,
    selector: &super::assembly::SurfaceSelector,
    path: &str,
    out: &mut Vec<Diagnostic>,
) {
    let exists = match selector {
        super::assembly::SurfaceSelector::Index(i) => *i < component.surfaces.len(),
        super::assembly::SurfaceSelector::Id(id) => {
            component.surfaces.iter().any(|s| s.id.as_deref() == Some(id.as_str()))
        }
    };
    if !exists {
        out.push(Diagnostic::error(
            "E025",
            path,
            format!("{} has no such surface", component.name),
        ));
    }
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;

    fn achromat() -> ComponentDocument {
        serde_json::from_str(include_str!("../../tests/data/example-achromat.component.json")).expect("parses")
    }

    fn assembly() -> AssemblyDocument {
        serde_json::from_str(include_str!("../../tests/data/example-doublet.assembly.json")).expect("parses")
    }

    #[test]
    fn the_examples_carry_only_warnings() {
        let component = achromat();
        let diags = validate_component(&component);
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");

        let doc = assembly();
        let diags = validate_assembly(&doc);
        // Without a resolver the surface addresses cannot be checked, which is a warning.
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");
        assert!(diags.iter().any(|d| d.code == "W009"), "{diags:?}");
    }

    #[test]
    fn a_cycle_is_reported_once() {
        // Both the structural graph check and the resolver see this cycle. One finding, not two.
        let doc: AssemblyDocument = serde_json::from_str(
            r#"{"format":"taffeta.assembly/1","name":"loop",
                "instances":[
                  {"id":"A","component":{"path":"example-l1.component.json"},
                   "relations":[{"kind":"face_contact","to":"B/1"}]},
                  {"id":"B","component":{"path":"example-l2.component.json"},
                   "relations":[{"kind":"face_contact","to":"A/1"}]}
                ]}"#,
        )
        .expect("parses");
        let load = |reference: &ComponentRef| -> Option<ComponentDocument> {
            let ComponentRef::Path { path } = reference else {
                return None;
            };
            match path.as_str() {
                "example-l1.component.json" => Some(
                    serde_json::from_str(include_str!("../../tests/data/example-l1.component.json"))
                        .expect("l1 parses"),
                ),
                "example-l2.component.json" => Some(
                    serde_json::from_str(include_str!("../../tests/data/example-l2.component.json"))
                        .expect("l2 parses"),
                ),
                _ => None,
            }
        };
        let diags = validate_assembly_with(&doc, &load);
        let cycles = diags.iter().filter(|d| d.code == "E016").count();
        assert_eq!(cycles, 1, "{diags:?}");
    }

    #[test]
    fn a_fringe_count_next_to_a_radius_tolerance_is_an_error() {
        let mut doc = achromat();
        let tolerances = doc.surfaces[3].tolerances.as_mut().expect("tolerances");
        tolerances.form = Some(super::super::tolerances::FormTolerances {
            power_fringes: Some(2.0),
            ..Default::default()
        });
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E006"), "{diags:?}");
    }

    #[test]
    fn an_undeclared_datum_is_an_error() {
        let mut doc = achromat();
        doc.datums.remove("A");
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E005"), "{diags:?}");
    }

    #[test]
    fn an_aperture_beyond_the_outline_is_an_error() {
        let doc = achromat();
        // The example's apertures are circles of radius 12.7 inside a 12.7 outline: flush, not over.
        assert!(
            validate_component(&doc).iter().all(|d| d.code != "E028"),
            "{:?}",
            validate_component(&doc)
        );

        let mut tight = achromat();
        tight.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Circle { radius_mm: 12.0 },
        });
        let diags = validate_component(&tight);
        assert!(diags.iter().any(|d| d.code == "E028"), "{diags:?}");

        // A decenter is allowed for, so a centred-but-offset aperture is caught as well.
        let mut off_axis = achromat();
        off_axis.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Circle { radius_mm: 13.0 },
        });
        off_axis.surfaces[0].aperture.as_mut().expect("aperture").decenter_mm = Some([0.5, 0.0]);
        let diags = validate_component(&off_axis);
        assert!(diags.iter().any(|d| d.code == "E028"), "{diags:?}");
    }

    #[test]
    fn shapes_other_than_two_circles_are_compared_by_their_bounding_boxes() {
        let mut doc = achromat();
        doc.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Rectangle {
                half_width_mm: 10.0,
                half_height_mm: 10.0,
            },
        });
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E028"), "{diags:?}");

        // A D-cut that fits inside a square outline passes, obscured aperture and all.
        let mut fits = achromat();
        fits.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Rectangle {
                half_width_mm: 13.0,
                half_height_mm: 13.0,
            },
        });
        assert!(
            validate_component(&fits).iter().all(|d| d.code != "E028"),
            "{:?}",
            validate_component(&fits)
        );
    }

    #[test]
    fn a_polygon_aperture_inside_the_outline_passes() {
        let mut doc = achromat();
        doc.outline = Some(super::super::component::OutlineSpec {
            shape: super::super::component::ShapeSpec::Circle { radius_mm: 12.7 },
        });
        let square = super::super::component::ShapeSpec::Polygon {
            vertices_mm: vec![[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]],
        };
        for surface in &mut doc.surfaces {
            if let Some(aperture) = surface.aperture.as_mut() {
                aperture.outer = square.clone();
            }
        }
        let diags = validate_component(&doc);
        assert!(diags.iter().all(|d| d.code != "E028"), "{diags:?}");
    }

    #[test]
    fn an_unstated_reference_wavelength_is_not_serialized() {
        let json = serde_json::to_string(&super::super::common::Conventions::default()).expect("serializes");
        assert!(!json.contains("reference_wavelength_nm"), "{json}");
    }

    #[test]
    fn a_diameter_tolerance_without_an_outline_is_a_warning() {
        let mut doc = achromat();
        doc.outline = None;
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "W011"), "{diags:?}");
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");
    }

    #[test]
    fn one_form_code_in_fringes_and_in_nm_is_an_error() {
        let mut doc = achromat();
        let tolerances = doc.surfaces[0].tolerances.as_mut().expect("tolerances");
        tolerances.form = Some(super::super::tolerances::FormTolerances {
            power_fringes: Some(3.0),
            power_nm: Some(819.0),
            ..Default::default()
        });
        let diags = validate_component(&doc);
        let found = diags
            .iter()
            .find(|d| d.code == "E029")
            .expect("the doubled code is reported");
        assert!(found.message.contains("code A"), "{found:?}");
    }

    #[test]
    fn a_power_in_nm_next_to_a_radius_tolerance_is_an_error() {
        let mut doc = achromat();
        let tolerances = doc.surfaces[3].tolerances.as_mut().expect("tolerances");
        tolerances.form = Some(super::super::tolerances::FormTolerances {
            power_nm: Some(819.0),
            ..Default::default()
        });
        let diags = validate_component(&doc);
        assert!(diags.iter().any(|d| d.code == "E006"), "{diags:?}");
    }

    #[test]
    fn a_free_text_imperfection_allowance_is_a_deprecation_warning() {
        let legacy: ComponentDocument = serde_json::from_str(
            r#"{"format":"taffeta.component/1","name":"legacy","medium":{"ref":"N-BK7"},
                "surfaces":[{"geometry":{"type":"plane"},"interaction":{"type":"refractive"},
                  "tolerances":{"standard":"ISO 10110",
                    "imperfections":{"count":3,"grade_mm":0.16,"coating_blemish":"4 x 0.1"}}}]}"#,
        )
        .expect("the legacy string form parses");
        let diags = validate_component(&legacy);
        let found = diags
            .iter()
            .find(|d| d.code == "W012")
            .expect("the string form is deprecated");
        assert_eq!(found.path, "surfaces[0].tolerances.imperfections.coating_blemish");
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");

        // The structured form the examples use says nothing.
        let structured = achromat();
        assert!(
            validate_component(&structured).iter().all(|d| d.code != "W012"),
            "{:?}",
            validate_component(&structured)
        );
    }

    #[test]
    fn a_relation_cycle_is_an_error() {
        let mut doc = assembly();
        doc.instances[0].relations.push(super::super::assembly::RelationSpec {
            kind: super::super::assembly::RelationKind::FaceContact,
            to: "L2/0".to_owned(),
            self_face: None,
            gap_mm: None,
            flip: false,
        });
        let diags = validate_assembly(&doc);
        assert!(diags.iter().any(|d| d.code == "E016"), "{diags:?}");
    }

    #[test]
    fn a_cemented_interface_without_cement_is_an_error() {
        let mut doc = assembly();
        doc.interfaces[0].cement = None;
        let diags = validate_assembly(&doc);
        assert!(diags.iter().any(|d| d.code == "E021"), "{diags:?}");
    }

    #[test]
    fn a_resolver_checks_surface_addresses() {
        let doc = assembly();
        let l1: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l1.component.json")).expect("parses");
        let l2: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l2.component.json")).expect("parses");
        let resolver = |r: &ComponentRef| match r {
            ComponentRef::Path { path } if path.contains("l1") => Some(l1.clone()),
            ComponentRef::Path { path } if path.contains("l2") => Some(l2.clone()),
            _ => None,
        };
        let diags = validate_assembly_with(&doc, &resolver);
        assert!(diags.iter().all(|d| d.code != "E024"), "{diags:?}");

        let mut broken = doc;
        broken.interfaces[0].between[1] = "L2/9".to_owned();
        let diags = validate_assembly_with(&broken, &resolver);
        assert!(diags.iter().any(|d| d.code == "E024"), "{diags:?}");
    }

    #[test]
    fn a_frame_next_to_relations_is_only_a_warning() {
        let doc = assembly();
        let diags = validate_assembly(&doc);
        assert!(diags.iter().any(|d| d.code == "W004"), "{diags:?}");
        assert!(diags.iter().all(|d| !d.is_error()), "{diags:?}");
    }
}
