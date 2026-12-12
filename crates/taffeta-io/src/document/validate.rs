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
    pub(crate) fn error(
        code: &'static str,
        path: impl Into<String>,
        message: impl Into<String>,
    ) -> Self {
        Self {
            severity: Severity::Error,
            code,
            path: path.into(),
            message: message.into(),
        }
    }

    pub(crate) fn warning(
        code: &'static str,
        path: impl Into<String>,
        message: impl Into<String>,
    ) -> Self {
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
            "ISO 10110-5 forbids a power fringe count next to a dimensional radius tolerance: the same radius error would be counted twice",
        ));
    }
    if let Some(form) = &tolerances.form {
        let has_fringes = form.power_fringes.is_some()
            || form.irregularity_fringes.is_some()
            || form.rot_sym_fringes.is_some();
        if has_fringes && form.test_wavelength_nm.is_none() {
            out.push(Diagnostic::warning(
                "W001",
                format!("{path}.tolerances.form.test_wavelength_nm"),
                "fringe counts inherit the document's test wavelength; say so per surface when the shop tests at another line",
            ));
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
            edges
                .entry(instance.id.clone())
                .or_default()
                .push(address.instance);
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

fn find_cycle(
    edges: &BTreeMap<String, Vec<String>>,
    ids: &BTreeSet<String>,
) -> Option<Vec<String>> {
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
        if let Some(centering) = instance
            .tolerances
            .as_ref()
            .and_then(|t| t.centering.as_ref())
            && !doc.datums.contains_key(&centering.datum_ref)
        {
            out.push(Diagnostic::error(
                "E023",
                format!("instances[{i}].tolerances.centering.datum_ref"),
                format!(
                    "datum {} is not declared in this assembly",
                    centering.datum_ref
                ),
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
            check_address(
                &component,
                text,
                &format!("interfaces[{i}].between[{side}]"),
                out,
            );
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
        super::assembly::SurfaceSelector::Id(id) => component
            .surfaces
            .iter()
            .any(|s| s.id.as_deref() == Some(id.as_str())),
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
        serde_json::from_str(include_str!(
            "../../tests/data/example-achromat.component.json"
        ))
        .expect("parses")
    }

    fn assembly() -> AssemblyDocument {
        serde_json::from_str(include_str!(
            "../../tests/data/example-doublet.assembly.json"
        ))
        .expect("parses")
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
                    serde_json::from_str(include_str!(
                        "../../tests/data/example-l1.component.json"
                    ))
                    .expect("l1 parses"),
                ),
                "example-l2.component.json" => Some(
                    serde_json::from_str(include_str!(
                        "../../tests/data/example-l2.component.json"
                    ))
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
    fn a_relation_cycle_is_an_error() {
        let mut doc = assembly();
        doc.instances[0]
            .relations
            .push(super::super::assembly::RelationSpec {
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
            serde_json::from_str(include_str!("../../tests/data/example-l1.component.json"))
                .expect("parses");
        let l2: ComponentDocument =
            serde_json::from_str(include_str!("../../tests/data/example-l2.component.json"))
                .expect("parses");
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
