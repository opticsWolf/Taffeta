//! `taffeta.assembly/1`: component instances and the interfaces between them.
//!
//! Placement has exactly one source of truth. An instance either carries a
//! `frame` (absolute, authoritative) or one or more `relations` (declarative,
//! resolved in DAG order). When it carries both, the relations decide and the
//! frame is only a hint: the loader resolves the relations, then checks the
//! authored frame against the result and warns when they disagree beyond
//! [`Conventions::frame_agreement_tolerance_mm`]. A cycle is an error, never a
//! silent fallback to the frame.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::common::{CoatingRef, Conventions, Datum, Datums, Fabrication, MediumRef, Meta, PlusMinus};
use super::component::{ApertureSpec, ComponentDocument, GeometrySpec};
use super::tolerances::AssemblyTolerances;

/// The `format` tag of an assembly document.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum AssemblyFormat {
    /// Version 1.
    #[default]
    #[serde(rename = "taffeta.assembly/1")]
    V1,
}

/// An address of a surface inside an assembly: `L1`, `L1/1` or `L1/front`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SurfaceAddress {
    /// Instance id.
    pub instance: String,
    /// Numeric surface index, when the address used one.
    pub index: Option<usize>,
    /// Surface id, when the address used one.
    pub id: Option<String>,
}

impl SurfaceAddress {
    /// Parses `<instance>`, `<instance>/<index>` or `<instance>/<id>`.
    #[must_use]
    pub fn parse(text: &str) -> Option<Self> {
        let mut parts = text.splitn(2, '/');
        let instance = parts.next()?.trim();
        if instance.is_empty() {
            return None;
        }
        let tail = parts.next();
        let (index, id) = match tail {
            None => (None, None),
            Some("") => return None,
            Some(t) => match t.parse::<usize>() {
                Ok(i) => (Some(i), None),
                Err(_) => (None, Some(t.to_owned())),
            },
        };
        Some(Self {
            instance: instance.to_owned(),
            index,
            id,
        })
    }
}

impl std::fmt::Display for SurfaceAddress {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match (&self.index, &self.id) {
            (Some(i), _) => write!(f, "{}/{}", self.instance, i),
            (None, Some(id)) => write!(f, "{}/{}", self.instance, id),
            (None, None) => f.write_str(&self.instance),
        }
    }
}

/// Where an instance's component comes from.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ComponentRef {
    /// A catalog or library name.
    Ref {
        /// Name the loader resolves.
        r#ref: String,
    },
    /// A `taffeta.component/1` file, relative to the assembly file.
    Path {
        /// Relative path.
        path: String,
    },
    /// A component document embedded in the assembly.
    Inline {
        /// The component.
        inline: Box<ComponentDocument>,
    },
}

/// An absolute placement in the assembly's root frame.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FrameSpec {
    /// Origin `[x, y, z]` in mm.
    pub decenter_mm: [f64; 3],
    /// Tilt about `[x, y, z]` in degrees.
    #[serde(default)]
    pub tilt_deg: [f64; 3],
}

/// How one instance is positioned against another.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RelationSpec {
    /// The relation.
    pub kind: RelationKind,
    /// The other end, as a surface address.
    pub to: String,
    /// The face on this instance, for `face_contact`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub self_face: Option<SurfaceSelector>,
    /// Axial separation in mm for `face_contact`.
    ///
    /// Omitted means "whatever the joint implies": the cemented interface's
    /// `bond_thickness_mm` when one spans these two faces, otherwise zero. A value that
    /// disagrees with the interface is an error, because a pair must have one gap and not two.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_mm: Option<f64>,
    /// Reverse this instance's axis before aligning.
    #[serde(default)]
    pub flip: bool,
}

/// The relation kinds format version 1 defines.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RelationKind {
    /// Two faces butt together, `gap_mm` apart.
    FaceContact,
    /// Axes coincide, parts do not touch.
    AxisCoincident,
    /// Axes coincide and outer cylinders are centered.
    Concentric,
}

/// A surface named by index or by id.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum SurfaceSelector {
    /// By 0-based index.
    Index(usize),
    /// By surface id.
    Id(String),
}

/// How far an instance, or a [group](GroupSpec) of them, may sit from its
/// nominal place.
///
/// The part moves as one rigid body: every surface keeps its place in it. The
/// `centering` allowance shifts the part's datum point across its axis and
/// tilts the part about that point; `roll_arcmin` turns it about the axis, and
/// `axial_mm` slides it along the axis.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InstanceTolerances {
    /// Centering against an assembly datum.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub centering: Option<super::tolerances::Centering>,
    /// Axial position tolerance. For a part placed by `face_contact` this is
    /// the tolerance of the gap to the part it is placed on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axial_mm: Option<PlusMinus>,
    /// Largest turn about the part's own axis, in arcminutes, to either side.
    /// It matters only to a part that is not rotationally symmetric.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub roll_arcmin: Option<f64>,
    /// The datum point the part tilts about, in mm along the part's own axis
    /// from the origin of its frame. Omitted means that origin, which is the
    /// vertex of the first surface for a part without a surface frame there.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pivot_mm: Option<f64>,
}

/// Several parts held in one cell or barrel, which move together.
///
/// The members keep their own tolerances: a part's error is measured inside
/// its cell, and the error of the cell is applied to the result. Groups nest;
/// a member is an instance or a group declared earlier in the document.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GroupSpec {
    /// Group id, unique among the instances and groups of the assembly.
    pub id: String,
    /// The instances and earlier groups in the cell. A part belongs to at most
    /// one group directly.
    pub members: Vec<String>,
    /// The frame of the cell in the assembly's root frame: its origin and axis
    /// are what the group's tolerances refer to. Omitted means the frame of
    /// the first member.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frame: Option<FrameSpec>,
    /// Placement tolerance of the cell as a whole.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerances: Option<InstanceTolerances>,
    /// Reserved escape hatch.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

/// One placed component.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InstanceSpec {
    /// Instance id, unique in the assembly.
    pub id: String,
    /// Where the component comes from.
    pub component: ComponentRef,
    /// Absolute placement; a hint when `relations` is present.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frame: Option<FrameSpec>,
    /// Declarative placement; wins over `frame`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub relations: Vec<RelationSpec>,
    /// Placement tolerance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerances: Option<InstanceTolerances>,
    /// Manufacturing data the tracer ignores.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fabrication: Option<Fabrication>,
    /// Reserved escape hatch.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

/// What two joined faces become.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InterfaceKind {
    /// A cement layer joins them.
    Cemented,
    /// Optical contact, nothing between.
    OpticalContact,
    /// They are separate; the authored gap stays.
    AirGap,
}

/// What happens to coatings on the two joined faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CoatingPolicy {
    /// Drop them; a cement layer against a coated face is a defect.
    #[default]
    Drop,
    /// Keep them.
    Keep,
    /// Replace both with one explicit coating.
    Replace,
}

/// The coating rule of an interface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InterfaceCoatings {
    /// Drop, keep or replace.
    #[serde(default)]
    pub mode: CoatingPolicy,
    /// The replacement, required when `mode` is `replace`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub replace_with: Option<CoatingRef>,
}

/// Tolerances of a joint.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InterfaceTolerances {
    /// ISO 10110-6 code `4/t` wedge allowance in arcminutes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cement_wedge_arcmin: Option<f64>,
    /// Bond-line thickness tolerance.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bond_thickness_mm: Option<PlusMinus>,
}

/// Where two instances meet.
///
/// The interface owns the gap between the two parts, not anything inside either one: its
/// `bond_thickness_mm` is the single statement of a cemented pair's thickness, and a
/// `face_contact` gap that contradicts it is an error. Neither component file is rewritten.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InterfaceSpec {
    /// The two faces, in order.
    pub between: [String; 2],
    /// The kind of joint.
    pub kind: InterfaceKind,
    /// The cement medium; required when `kind` is `cemented`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cement: Option<MediumRef>,
    /// Bond-line thickness in mm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bond_thickness_mm: Option<f64>,
    /// The coating rule.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coatings: Option<InterfaceCoatings>,
    /// Joint tolerances.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerances: Option<InterfaceTolerances>,
    /// Reserved escape hatch.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

/// Where the light comes from.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ObjectSpec {
    /// Distance in mm from the object plane to the first vertex the light
    /// meets, positive in front of it. Omitted means an object at infinity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub distance_mm: Option<f64>,
    /// What the object lies in, up to the first surface: water, immersion oil.
    /// Omitted means air.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub medium: Option<MediumRef>,
}

/// Where the image is formed.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImageSpec {
    /// The image surface's place in the assembly's root frame, like an
    /// instance's. Omitted means the file does not say where the image is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frame: Option<FrameSpec>,
    /// Shape of the image surface; omitted means flat.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub geometry: Option<GeometrySpec>,
    /// The part of the image surface that is used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aperture: Option<ApertureSpec>,
    /// What the image lies in, from the last surface on: a sensor's cover
    /// glass, the inside of an eye. Omitted means air.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub medium: Option<MediumRef>,
}

/// A `taffeta.assembly/1` document.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssemblyDocument {
    /// Format tag.
    pub format: AssemblyFormat,
    /// Assembly name.
    pub name: String,
    /// Catalogue search order for bare glass and coating references.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalogue_order: Option<Vec<String>>,
    /// Free-text description.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    /// House rules, including the frame/relation agreement tolerance.
    #[serde(default)]
    pub conventions: Conventions,
    /// Named datums for instance centering.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub datums: Datums,
    /// Where the light comes from; omitted means an object at infinity, in air.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub object: Option<ObjectSpec>,
    /// Where the image is formed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub image: Option<ImageSpec>,
    /// Placed components.
    pub instances: Vec<InstanceSpec>,
    /// Joints between them.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub interfaces: Vec<InterfaceSpec>,
    /// Parts that are mounted together and move as one.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub groups: Vec<GroupSpec>,
    /// The surfaces in the order the light meets them, when that is not
    /// simply front to back.
    ///
    /// Each entry is a surface address. A bare instance id stands for all its
    /// surfaces from first to last. A surface the light meets twice, as in a
    /// lens in front of a mirror, is listed twice; the part itself is placed
    /// once.
    ///
    /// Without it, the parts are met in order along z, each from the side it
    /// faces the light with.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub light_path: Vec<String>,
    /// Operating points: which parts are pumped, and how hard. Not part of the
    /// hardware; an assembly is passive until one is chosen.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub scenarios: Vec<super::scenarios::ScenarioSpec>,
    /// Tolerances of the assembled stack as a whole, ISO 10110-14 wavefront.
    ///
    /// An assembly has no surfaces of its own, so this is the only place a
    /// wavefront requirement for the finished assembly can sit. A component's
    /// equivalent is `component.tolerances.wavefront`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerances: Option<AssemblyTolerances>,
    /// Manufacturing data the tracer ignores.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fabrication: Option<Fabrication>,
    /// Reserved escape hatch.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

impl AssemblyDocument {
    /// The instance with this id.
    #[must_use]
    pub fn instance(&self, id: &str) -> Option<&InstanceSpec> {
        self.instances.iter().find(|i| i.id == id)
    }

    /// The group with this id.
    #[must_use]
    pub fn group(&self, id: &str) -> Option<&GroupSpec> {
        self.groups.iter().find(|g| g.id == id)
    }

    /// The group that holds this instance or group directly.
    #[must_use]
    pub fn group_of(&self, id: &str) -> Option<&GroupSpec> {
        self.groups.iter().find(|g| g.members.iter().any(|m| m == id))
    }

    /// A datum by name.
    #[must_use]
    pub fn datum(&self, name: &str) -> Option<&Datum> {
        self.datums.get(name)
    }
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::unwrap_used)]
mod tests {
    use super::*;

    const ASSEMBLY: &str = include_str!("../../tests/data/example-doublet.assembly.json");

    #[test]
    fn the_example_assembly_round_trips() {
        let doc: AssemblyDocument = serde_json::from_str(ASSEMBLY).expect("parses");
        assert_eq!(doc.instances.len(), 2);
        assert_eq!(doc.interfaces.len(), 1);
        let json = serde_json::to_string(&doc).expect("serializes");
        let again: AssemblyDocument = serde_json::from_str(&json).expect("reparses");
        assert_eq!(again, doc);
    }

    #[test]
    fn a_cemented_interface_names_its_cement_and_drops_coatings() {
        let doc: AssemblyDocument = serde_json::from_str(ASSEMBLY).expect("parses");
        let i = &doc.interfaces[0];
        assert_eq!(i.kind, InterfaceKind::Cemented);
        assert_eq!(i.cement.as_ref().map(MediumRef::name), Some("NOA61"));
        assert_eq!(i.coatings.as_ref().map(|c| c.mode), Some(CoatingPolicy::Drop));
    }

    #[test]
    fn surface_addresses_parse_and_format() {
        assert_eq!(SurfaceAddress::parse("L1").expect("id").instance, "L1");
        assert_eq!(SurfaceAddress::parse("L1/1").expect("index").index, Some(1));
        assert_eq!(
            SurfaceAddress::parse("L1/front").expect("id").id.as_deref(),
            Some("front")
        );
        assert!(SurfaceAddress::parse("").is_none());
        assert!(SurfaceAddress::parse("L1/").is_none());
        assert_eq!(SurfaceAddress::parse("L1/2").expect("index").to_string(), "L1/2");
    }

    #[test]
    fn an_instance_with_neither_frame_nor_relations_parses_but_does_not_validate() {
        let mut value: serde_json::Value = serde_json::from_str(ASSEMBLY).expect("json");
        let instance = value["instances"][1].as_object_mut().expect("object");
        instance.remove("frame");
        instance.remove("relations");
        let parsed: AssemblyDocument = serde_json::from_value(value).expect("serde allows it");
        let diags = super::super::validate::validate_assembly(&parsed);
        assert!(diags.iter().any(|d| d.code == "E014"), "{diags:?}");
    }
}
