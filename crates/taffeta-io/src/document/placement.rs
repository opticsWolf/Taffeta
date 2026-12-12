//! Where every instance sits: relations in, placements out.
//!
//! [`resolve_placements`] is the one function that turns a relation graph into frames, and it
//! hands its diagnostics back with the answer, because frame disagreement is a warning and a
//! warning must survive a successful resolve.
//!
//! The rule for `face_contact` is on-axis vertex to vertex:
//!
//! ```text
//! origin = T_target([0, 0, z_a + gap]) - R_self([0, 0, z_b])
//! ```
//!
//! `z_a` and `z_b` are the vertex heights of the two named faces inside their own components,
//! `R_self` is the target's rotation — turned by a half turn about local x when `flip` is set —
//! and `gap` is the joint's business: a cemented interface's bond thickness when one spans the
//! two faces, zero otherwise, and an error when a `gap_mm` contradicts the interface.
//!
//! `axis_coincident` and `concentric` constrain orientation and lateral offset but leave the
//! axial coordinate free; the instance's own frame supplies that one coordinate, and an instance
//! with neither a frame nor a contact relation cannot be placed at all.
//!
//! Edge or mechanical contact, which would need the sag of both faces, is not in format
//! version 1.

use std::collections::BTreeMap;

use super::assembly::{
    AssemblyDocument, ComponentRef, FrameSpec, InstanceSpec, InterfaceKind, RelationKind,
    RelationSpec, SurfaceAddress, SurfaceSelector,
};
use super::common::Conventions;
use super::component::ComponentDocument;
use super::validate::Diagnostic;

/// A 3×3 rotation matrix, row-major.
type Mat3 = [[f64; 3]; 3];

/// A half turn about local x: the flip that turns an element around in its mount.
const FLIP_X: Mat3 = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];

/// A resolved placement, and everything the resolver noticed while making it.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Resolved {
    /// One frame per instance in the assembly root frame, or `None` when an error stopped the
    /// resolution: half a placement graph would put parts against the wrong reference.
    pub placements: Option<BTreeMap<String, FrameSpec>>,
    /// Errors and warnings, in document order.
    pub diagnostics: Vec<Diagnostic>,
}

/// Resolves every instance of `doc` against the components `load` supplies.
///
/// `load` answers a [`ComponentRef`] with the component it names, exactly as the caller's
/// catalog does; `None` means "not found" and costs that instance its placement.
#[must_use]
pub fn resolve_placements(
    doc: &AssemblyDocument,
    load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
) -> Resolved {
    let components = load_components(doc, load);
    let ctx = Ctx {
        doc,
        components: &components,
        conventions: doc.conventions,
    };
    let mut diagnostics = Vec::new();
    let mut placements = BTreeMap::new();
    let mut visiting = Vec::new();
    for instance in &doc.instances {
        let _ = ctx.placement_of(
            &instance.id,
            &mut placements,
            &mut visiting,
            &mut diagnostics,
        );
    }
    let failed = diagnostics.iter().any(Diagnostic::is_error);
    Resolved {
        placements: if failed { None } else { Some(placements) },
        diagnostics,
    }
}

/// The rotation a `tilt_deg` triple means: `Rz · Ry · Rx`, so x turns first about the fixed
/// axis, then y, then z.
#[must_use]
fn rotation(tilt_deg: [f64; 3]) -> Mat3 {
    let [alpha, beta, gamma] = tilt_deg.map(f64::to_radians);
    let (sa, ca) = alpha.sin_cos();
    let (sb, cb) = beta.sin_cos();
    let (sg, cg) = gamma.sin_cos();
    [
        [cg * cb, cg * sb * sa - sg * ca, cg * sb * ca + sg * sa],
        [sg * cb, sg * sb * sa + cg * ca, sg * sb * ca - cg * sa],
        [-sb, cb * sa, cb * ca],
    ]
}

/// The `tilt_deg` triple for a rotation, the inverse of [`rotation`].
fn tilt_deg_of(m: &Mat3) -> [f64; 3] {
    let sine = -m[2][0];
    let cosine = m[2][1].hypot(m[2][2]);
    if cosine < 1e-12 {
        // Gimbal lock: only alpha -/+ gamma is defined, so fold the pair into alpha.
        let beta = if sine > 0.0 { 90.0 } else { -90.0 };
        let alpha = if sine > 0.0 {
            m[0][1].atan2(m[1][1])
        } else {
            (-m[0][1]).atan2(m[1][1])
        };
        return [alpha.to_degrees(), beta, 0.0];
    }
    let alpha = m[2][1].atan2(m[2][2]);
    let beta = sine.clamp(-1.0, 1.0).asin();
    let gamma = m[1][0].atan2(m[0][0]);
    [alpha.to_degrees(), beta.to_degrees(), gamma.to_degrees()]
}

fn multiply(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for (row, out_row) in out.iter_mut().enumerate() {
        for (column, cell) in out_row.iter_mut().enumerate() {
            *cell = (0..3).map(|k| a[row][k] * b[k][column]).sum();
        }
    }
    out
}

fn apply(m: &Mat3, v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

/// The angle between two rotations' optical axes, in arcseconds.
fn axis_angle_arcsec(a: &Mat3, b: &Mat3) -> f64 {
    let first = apply(a, [0.0, 0.0, 1.0]);
    let second = apply(b, [0.0, 0.0, 1.0]);
    let dot: f64 = (0..3).map(|k| first[k] * second[k]).sum();
    dot.clamp(-1.0, 1.0).acos().to_degrees() * 3600.0
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

/// Where a relation sits in the document, so a placement diagnostic names the same path the
/// structural checks use and the two passes cannot report one finding twice.
struct Site {
    /// `instances[2]`.
    instance: String,
    /// `instances[2].relations[0]`.
    relation: String,
}

impl Site {
    fn new(instance_index: usize, relation_index: usize) -> Self {
        let instance = format!("instances[{instance_index}]");
        let relation = format!("{instance}.relations[{relation_index}]");
        Self { instance, relation }
    }
}

/// Everything the resolver reads, borrowed once so the recursion stays immutable.
struct Ctx<'a> {
    doc: &'a AssemblyDocument,
    components: &'a BTreeMap<String, ComponentDocument>,
    conventions: Conventions,
}

impl Ctx<'_> {
    fn instance(&self, id: &str) -> Option<&InstanceSpec> {
        self.doc.instances.iter().find(|i| i.id == id)
    }

    fn component(&self, id: &str) -> Option<&ComponentDocument> {
        self.components.get(id)
    }

    /// The position of an instance in the document, so a diagnostic names the same path the
    /// structural checks use and the two passes cannot report one finding twice.
    fn index_of_instance(&self, id: &str) -> Option<usize> {
        self.doc
            .instances
            .iter()
            .position(|instance| instance.id == id)
    }

    /// The index a surface address names, by number or by id.
    fn index_of(&self, address: &SurfaceAddress) -> Option<usize> {
        let component = self.component(&address.instance)?;
        match (&address.index, &address.id) {
            (Some(index), _) => (*index < component.surfaces.len()).then_some(*index),
            (None, Some(id)) => component
                .surfaces
                .iter()
                .position(|surface| surface.id.as_deref() == Some(id.as_str())),
            (None, None) => Some(0),
        }
    }

    fn index_of_selector(
        &self,
        instance: &str,
        selector: Option<&SurfaceSelector>,
    ) -> Option<usize> {
        let component = self.component(instance)?;
        match selector {
            None => Some(0),
            Some(SurfaceSelector::Index(index)) => {
                (*index < component.surfaces.len()).then_some(*index)
            }
            Some(SurfaceSelector::Id(id)) => component
                .surfaces
                .iter()
                .position(|surface| surface.id.as_deref() == Some(id.as_str())),
        }
    }

    /// The vertex height of a surface along its component's axis, measured from the first.
    fn vertex_mm(&self, instance: &str, index: usize) -> Option<f64> {
        let component = self.component(instance)?;
        let mut z = 0.0;
        for surface in component.surfaces.get(..index)? {
            z += surface.to_next_mm?;
        }
        Some(z)
    }

    /// The bond thickness of the cemented interface spanning these two faces, if one does.
    fn cement_gap(&self, first: (&str, usize), second: (&str, usize)) -> Option<f64> {
        self.doc.interfaces.iter().find_map(|interface| {
            if !matches!(interface.kind, InterfaceKind::Cemented) {
                return None;
            }
            let a = SurfaceAddress::parse(&interface.between[0])?;
            let b = SurfaceAddress::parse(&interface.between[1])?;
            let first_address = (a.instance.clone(), self.index_of(&a)?);
            let second_address = (b.instance.clone(), self.index_of(&b)?);
            let same = |left: &(String, usize), right: &(&str, usize)| {
                left.0 == right.0 && left.1 == right.1
            };
            let spans = (same(&first_address, &first) && same(&second_address, &second))
                || (same(&first_address, &second) && same(&second_address, &first));
            spans.then(|| interface.bond_thickness_mm.unwrap_or(0.0))
        })
    }

    /// Places `id`, memoizing what it learns.
    fn placement_of(
        &self,
        id: &str,
        memo: &mut BTreeMap<String, FrameSpec>,
        visiting: &mut Vec<String>,
        out: &mut Vec<Diagnostic>,
    ) -> Option<FrameSpec> {
        if let Some(placed) = memo.get(id) {
            return Some(*placed);
        }
        if visiting.iter().any(|seen| seen == id) {
            let mut cycle: Vec<String> = visiting.clone();
            cycle.push(id.to_owned());
            out.push(Diagnostic::error(
                "E016",
                "instances",
                format!("relation cycle: {}", cycle.join(" -> ")),
            ));
            return None;
        }
        let instance = self.instance(id)?;
        let index_of_instance = self.index_of_instance(id)?;
        if instance.relations.is_empty() {
            let Some(frame) = instance.frame else {
                out.push(Diagnostic::error(
                    "E014",
                    format!("instances[{index_of_instance}]"),
                    "an instance needs a frame or at least one relation to be placed at all",
                ));
                return None;
            };
            memo.insert(id.to_owned(), frame);
            return Some(frame);
        }

        visiting.push(id.to_owned());
        let mut placed: Option<FrameSpec> = None;
        for (index, relation) in instance.relations.iter().enumerate() {
            let site = Site::new(index_of_instance, index);
            match self.relation_placement(id, &site, relation, memo, visiting, out) {
                Some(frame) => placed = Some(frame),
                None => {
                    visiting.pop();
                    return None;
                }
            }
        }
        visiting.pop();

        let frame = placed?;
        if let Some(authored) = instance.frame {
            self.check_frame(index_of_instance, &authored, &frame, out);
        }
        memo.insert(id.to_owned(), frame);
        Some(frame)
    }

    /// The placement one relation implies.
    fn relation_placement(
        &self,
        id: &str,
        site: &Site,
        relation: &RelationSpec,
        memo: &mut BTreeMap<String, FrameSpec>,
        visiting: &mut Vec<String>,
        out: &mut Vec<Diagnostic>,
    ) -> Option<FrameSpec> {
        let path = &site.relation;
        let Some(address) = SurfaceAddress::parse(&relation.to) else {
            out.push(Diagnostic::error(
                "E012",
                format!("{path}.to"),
                format!(
                    "{} is not an address of the form <instance> or <instance>/<surface>",
                    relation.to
                ),
            ));
            return None;
        };
        let target = self.placement_of(&address.instance, memo, visiting, out)?;
        let target_rotation = rotation(target.tilt_deg);
        let self_rotation = if relation.flip {
            multiply(&target_rotation, &FLIP_X)
        } else {
            target_rotation
        };
        let face_a = self.index_of(&address)?;
        let z_a = self.vertex_mm(&address.instance, face_a)?;
        let face_b = self.index_of_selector(id, relation.self_face.as_ref())?;
        let z_b = self.vertex_mm(id, face_b)?;

        let axial_mm = match relation.kind {
            RelationKind::FaceContact => {
                z_a + self.gap_for(id, face_b, &address, path, relation, out)?
            }
            RelationKind::AxisCoincident | RelationKind::Concentric => {
                let Some(authored) = self.instance(id).and_then(|instance| instance.frame) else {
                    out.push(Diagnostic::error(
                        "E027",
                        format!("{}.frame", site.instance),
                        "a relation that does not touch a face leaves the axial coordinate free; \
                         only the instance's own frame can supply it, and there is none",
                    ));
                    return None;
                };
                let axis = apply(&target_rotation, [0.0, 0.0, 1.0]);
                let along: f64 = (0..3)
                    .map(|k| (authored.decenter_mm[k] - target.decenter_mm[k]) * axis[k])
                    .sum();
                z_a + along
            }
        };

        let ahead = apply(&target_rotation, [0.0, 0.0, axial_mm]);
        let back = apply(&self_rotation, [0.0, 0.0, z_b]);
        Some(FrameSpec {
            decenter_mm: [
                target.decenter_mm[0] + ahead[0] - back[0],
                target.decenter_mm[1] + ahead[1] - back[1],
                target.decenter_mm[2] + ahead[2] - back[2],
            ],
            tilt_deg: tilt_deg_of(&self_rotation),
        })
    }

    /// The gap a `face_contact` uses: the cement's, the file's, or an error if they disagree.
    fn gap_for(
        &self,
        id: &str,
        face_b: usize,
        address: &SurfaceAddress,
        path: &str,
        relation: &RelationSpec,
        out: &mut Vec<Diagnostic>,
    ) -> Option<f64> {
        let face_a = self.index_of(address)?;
        let cement = self.cement_gap((id, face_b), (&address.instance, face_a));
        let tolerance = self.conventions.frame_agreement_tolerance_mm;
        match (cement, relation.gap_mm) {
            (Some(bond), Some(gap)) if (bond - gap).abs() > tolerance => {
                out.push(Diagnostic::error(
                    "E026",
                    format!("{path}.gap_mm"),
                    format!(
                        "gap_mm is {gap} mm but the cemented interface's bond_thickness_mm is \
                         {bond} mm; the interface owns the gap of a cemented pair, so state it \
                         there once"
                    ),
                ));
                None
            }
            (Some(bond), _) => Some(bond),
            (None, gap) => Some(gap.unwrap_or(0.0)),
        }
    }

    /// Warns when a relation moved an instance away from the frame its author wrote.
    fn check_frame(
        &self,
        index: usize,
        authored: &FrameSpec,
        derived: &FrameSpec,
        out: &mut Vec<Diagnostic>,
    ) {
        let offset_mm = distance(authored.decenter_mm, derived.decenter_mm);
        let axis_arcsec =
            axis_angle_arcsec(&rotation(authored.tilt_deg), &rotation(derived.tilt_deg));
        let tolerance_mm = self.conventions.frame_agreement_tolerance_mm;
        let tolerance_arcsec = self.conventions.frame_agreement_tolerance_arcsec;
        if offset_mm > tolerance_mm || axis_arcsec > tolerance_arcsec {
            out.push(Diagnostic::warning(
                "W010",
                format!("instances[{index}].frame"),
                format!(
                    "the relations put this instance {offset_mm:.6} mm and {axis_arcsec:.3} \
                     arcsec from the frame the file states, past the {tolerance_mm} mm and \
                     {tolerance_arcsec} arcsec conventions; the relations decide and the frame \
                     is only checked"
                ),
            ));
        }
    }
}

fn load_components(
    doc: &AssemblyDocument,
    load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
) -> BTreeMap<String, ComponentDocument> {
    let mut map = BTreeMap::new();
    for instance in &doc.instances {
        let component = match &instance.component {
            ComponentRef::Inline { inline } => Some((**inline).clone()),
            other => load(other),
        };
        if let Some(component) = component {
            map.insert(instance.id.clone(), component);
        }
    }
    map
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use std::path::PathBuf;

    use super::*;

    fn data_path(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("data")
            .join(name)
    }

    /// The loader the examples use: a path relative to `tests/data`.
    fn load_example(reference: &ComponentRef) -> Option<ComponentDocument> {
        let ComponentRef::Path { path } = reference else {
            return None;
        };
        let text = std::fs::read_to_string(data_path(path)).ok()?;
        serde_json::from_str(&text).ok()
    }

    fn assembly_of(text: &str) -> AssemblyDocument {
        serde_json::from_str(text).expect("assembly parses")
    }

    fn editor_of(name: &str) -> String {
        std::fs::read_to_string(data_path(name)).expect("example is readable")
    }

    /// A two-surface component of the given thickness, built from the document format itself
    /// so the test cannot drift from the schema.
    fn stack(name: &str, thicknesses: &[f64]) -> ComponentDocument {
        let mut surfaces = String::new();
        for (index, thickness) in thicknesses.iter().enumerate() {
            let radius = if index % 2 == 0 { 10.0 } else { -10.0 };
            surfaces.push_str(&format!(
                r#"{{"geometry":{{"type":"conic","radius_mm":{radius}}},"interaction":{{"type":"refractive"}},"to_next_mm":{thickness},"medium_after":{{"ref":"N-BK7"}}}},"#
            ));
        }
        surfaces.push_str(
            r#"{"geometry":{"type":"conic","radius_mm":-20.0},"interaction":{"type":"refractive"}}"#,
        );
        let text = format!(
            r#"{{"format":"taffeta.component/1","name":"{name}","medium":{{"ref":"N-BK7"}},
                 "surfaces":[{surfaces}]}}"#
        );
        serde_json::from_str(&text).expect("component parses")
    }

    #[test]
    fn the_doublet_places_l2_at_seven_point_zero_zero_five() {
        let doc = assembly_of(&editor_of("example-doublet.assembly.json"));
        let resolved = resolve_placements(&doc, &load_example);
        assert!(
            resolved.diagnostics.iter().all(|d| !d.is_error()),
            "{:?}",
            resolved.diagnostics
        );
        let placements = resolved.placements.expect("the doublet resolves");
        let l2 = placements.get("L2").expect("L2 is placed");
        assert!(
            (l2.decenter_mm[0]).abs() < 1e-12 && (l2.decenter_mm[1]).abs() < 1e-12,
            "{:?}",
            l2.decenter_mm
        );
        assert!(
            (l2.decenter_mm[2] - 7.005).abs() < 1e-12,
            "{:?}",
            l2.decenter_mm
        );
        assert_eq!(l2.tilt_deg, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn a_flipped_element_sits_behind_its_own_thickness() {
        let doc = assembly_of(
            r#"{
              "format": "taffeta.assembly/1",
              "name": "flip",
              "instances": [
                {"id": "A", "component": {"ref": "a"}, "frame": {"decenter_mm": [0,0,0]}},
                {"id": "B", "component": {"ref": "b"},
                 "relations": [{"kind": "face_contact", "to": "A/1", "self_face": 1, "flip": true}]}
              ]
            }"#,
        );
        let resolved = resolve_placements(&doc, &|reference| match reference {
            ComponentRef::Ref { r#ref } if r#ref == "a" => Some(stack("a", &[4.0])),
            ComponentRef::Ref { r#ref } if r#ref == "b" => Some(stack("b", &[3.0])),
            _ => None,
        });
        let placements = resolved.placements.expect("resolves");
        let b = placements.get("B").expect("B is placed");
        assert_eq!(b.decenter_mm, [0.0, 0.0, 7.0]);
        assert_eq!(b.tilt_deg, [180.0, 0.0, 0.0]);
    }

    #[test]
    fn inner_faces_on_both_sides_use_both_vertex_heights() {
        let doc = assembly_of(
            r#"{
              "format": "taffeta.assembly/1",
              "name": "inner",
              "instances": [
                {"id": "A", "component": {"ref": "a"}, "frame": {"decenter_mm": [0,0,0]}},
                {"id": "B", "component": {"ref": "b"},
                 "relations": [{"kind": "face_contact", "to": "A/1", "self_face": 1, "gap_mm": 2.0}]}
              ]
            }"#,
        );
        let resolved = resolve_placements(&doc, &|reference| match reference {
            ComponentRef::Ref { r#ref } if r#ref == "a" => Some(stack("a", &[5.0, 1.0])),
            ComponentRef::Ref { r#ref } if r#ref == "b" => Some(stack("b", &[4.0, 1.0])),
            _ => None,
        });
        let placements = resolved.placements.expect("resolves");
        // A's face 1 sits at z = 5; B's face 1 sits at its own z = 4, so B lands at 5 + 2 - 4.
        assert_eq!(placements.get("B").expect("B").decenter_mm, [0.0, 0.0, 3.0]);
    }

    #[test]
    fn a_gap_that_contradicts_the_cement_is_an_error() {
        let text = editor_of("example-doublet.assembly.json").replace(
            "\"self_face\": 0 }",
            "\"self_face\": 0, \"gap_mm\": 0.010 }",
        );
        let doc = assembly_of(&text);
        let resolved = resolve_placements(&doc, &load_example);
        assert!(resolved.placements.is_none());
        assert!(
            resolved.diagnostics.iter().any(|d| d.code == "E026"),
            "{:?}",
            resolved.diagnostics
        );
    }

    #[test]
    fn an_axis_relation_without_a_frame_is_an_error() {
        let doc = assembly_of(
            r#"{
              "format": "taffeta.assembly/1",
              "name": "coaxial",
              "instances": [
                {"id": "A", "component": {"ref": "a"}, "frame": {"decenter_mm": [0,0,0]}},
                {"id": "B", "component": {"ref": "b"},
                 "relations": [{"kind": "axis_coincident", "to": "A"}]}
              ]
            }"#,
        );
        let resolved = resolve_placements(&doc, &|_| Some(stack("a", &[4.0])));
        assert!(
            resolved.diagnostics.iter().any(|d| d.code == "E027"),
            "{:?}",
            resolved.diagnostics
        );
    }

    #[test]
    fn a_frame_that_disagrees_warns_rather_than_fails() {
        let text = editor_of("example-doublet.assembly.json").replace(
            "\"decenter_mm\": [0, 0, 7.005]",
            "\"decenter_mm\": [0, 0, 7.02]",
        );
        let doc = assembly_of(&text);
        let resolved = resolve_placements(&doc, &load_example);
        assert!(resolved.placements.is_some(), "{:?}", resolved.diagnostics);
        assert!(
            resolved.diagnostics.iter().any(|d| d.code == "W010"),
            "{:?}",
            resolved.diagnostics
        );
    }

    #[test]
    fn a_rotation_that_disagrees_also_warns() {
        let text = editor_of("example-doublet.assembly.json").replace(
            "\"decenter_mm\": [0, 0, 7.005]",
            "\"decenter_mm\": [0, 0, 7.005], \"tilt_deg\": [0, 1, 0]",
        );
        let doc = assembly_of(&text);
        let resolved = resolve_placements(&doc, &load_example);
        let warnings: Vec<&Diagnostic> = resolved
            .diagnostics
            .iter()
            .filter(|d| d.code == "W010")
            .collect();
        assert_eq!(warnings.len(), 1, "{:?}", resolved.diagnostics);
        assert!(warnings[0].message.contains("arcsec"));
    }

    #[test]
    fn a_relation_cycle_stops_the_resolution() {
        let doc = assembly_of(
            r#"{
              "format": "taffeta.assembly/1",
              "name": "loop",
              "instances": [
                {"id": "A", "component": {"ref": "a"},
                 "relations": [{"kind": "face_contact", "to": "B/0"}]},
                {"id": "B", "component": {"ref": "b"},
                 "relations": [{"kind": "face_contact", "to": "A/0"}]}
              ]
            }"#,
        );
        let resolved = resolve_placements(&doc, &|_| Some(stack("a", &[4.0])));
        assert!(resolved.placements.is_none());
        assert!(resolved.diagnostics.iter().any(|d| d.code == "E016"));
    }
}
