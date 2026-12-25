//! Keeps the serde DTOs and the JSON Schemas from drifting apart.
//!
//! The schema is the contract; the Rust types are its mirror. A field renamed
//! on one side and not the other is the failure this test exists to catch, and
//! it does it without a JSON Schema validator dependency: it serializes the
//! example documents back to JSON and asserts that every key the DTOs emit is
//! declared by the schema at the same level.

#![allow(clippy::expect_used, clippy::unwrap_used)]
use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use serde_json::Value;
use taffeta_io::document::{AssemblyDocument, ComponentDocument};

fn schema_file(name: &str) -> Value {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("schemas").join(name);
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{} is unreadable: {e}", path.display()));
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{} is not JSON: {e}", path.display()))
}

fn example(name: &str) -> String {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{} is unreadable: {e}", path.display()))
}

fn declared_keys(schema: &Value) -> BTreeSet<String> {
    schema
        .get("properties")
        .and_then(Value::as_object)
        .unwrap_or_else(|| panic!("schema has no properties: {schema}"))
        .keys()
        .cloned()
        .collect()
}

/// Asserts every key of `value` is declared in `schema.properties`.
fn assert_declared(value: &Value, schema: &Value, path: &str) {
    let object = value.as_object().unwrap_or_else(|| panic!("{path} is not an object"));
    let declared = declared_keys(schema);
    let unexpected: Vec<&String> = object.keys().filter(|k| !declared.contains(*k)).collect();
    assert!(
        unexpected.is_empty(),
        "{path} emits keys the schema does not declare: {unexpected:?}"
    );
}

#[test]
fn the_format_tags_match_the_schemas() {
    let component = schema_file("taffeta.component-1.schema.json");
    let assembly = schema_file("taffeta.assembly-1.schema.json");

    let tag = serde_json::to_value(taffeta_io::document::ComponentFormat::V1).expect("serializes");
    assert_eq!(tag, component["properties"]["format"]["const"]);

    let tag = serde_json::to_value(taffeta_io::document::AssemblyFormat::V1).expect("serializes");
    assert_eq!(tag, assembly["properties"]["format"]["const"]);
}

#[test]
fn a_component_serializes_into_keys_its_schema_declares() {
    let schema = schema_file("taffeta.component-1.schema.json");
    let doc: ComponentDocument =
        serde_json::from_str(&example("example-achromat.component.json")).expect("the example parses");
    let value = serde_json::to_value(&doc).expect("serializes");

    assert_declared(&value, &schema, "component");

    let surface_schema = &schema["$defs"]["surface"];
    for (i, surface) in value["surfaces"].as_array().expect("surfaces").iter().enumerate() {
        assert_declared(surface, surface_schema, &format!("surfaces[{i}]"));
    }
    let aperture_schema = &schema["$defs"]["aperture"];
    for (i, surface) in value["surfaces"].as_array().expect("surfaces").iter().enumerate() {
        if surface.get("aperture").is_some() {
            assert_declared(
                &surface["aperture"],
                aperture_schema,
                &format!("surfaces[{i}].aperture"),
            );
        }
    }
}

#[test]
fn an_assembly_serializes_into_keys_its_schema_declares() {
    let schema = schema_file("taffeta.assembly-1.schema.json");
    let doc: AssemblyDocument =
        serde_json::from_str(&example("example-doublet.assembly.json")).expect("the example parses");
    let value = serde_json::to_value(&doc).expect("serializes");

    assert_declared(&value, &schema, "assembly");
    for (i, instance) in value["instances"].as_array().expect("instances").iter().enumerate() {
        assert_declared(instance, &schema["$defs"]["instance"], &format!("instances[{i}]"));
    }
    for (i, interface) in value["interfaces"].as_array().expect("interfaces").iter().enumerate() {
        assert_declared(interface, &schema["$defs"]["interface"], &format!("interfaces[{i}]"));
    }
}

#[test]
fn catalogue_fields_round_trip_and_are_declared_in_the_schemas() {
    let mut component: Value = serde_json::from_str(&example("example-l1.component.json")).expect("example");
    component["catalogue_order"] = serde_json::json!(["SCHOTT", "presets"]);
    component["surfaces"][0]["medium_after"]["catalogue"] = serde_json::json!("SCHOTT");
    component["surfaces"][0]["coating"]["catalogue"] = serde_json::json!("vendor");
    let parsed: ComponentDocument = serde_json::from_value(component.clone()).expect("scoped component");
    let output = serde_json::to_value(parsed).expect("component serializes");
    for key in ["medium_after", "coating"] {
        assert_eq!(output["surfaces"][0][key], component["surfaces"][0][key]);
    }
    assert_eq!(output["catalogue_order"], component["catalogue_order"]);
    assert_declared(&output, &schema_file("taffeta.component-1.schema.json"), "component");

    let common = schema_file("taffeta.common-1.schema.json");
    for key in ["medium_ref", "coating_ref"] {
        assert_eq!(
            common["$defs"][key]["oneOf"][0]["properties"]["catalogue"]["type"],
            "string"
        );
    }
    assert_eq!(
        common["$defs"]["coating_ref"]["oneOf"][0]["properties"]["optional"]["type"],
        "boolean"
    );

    let mut assembly: Value = serde_json::from_str(&example("example-doublet.assembly.json")).expect("example");
    assembly["catalogue_order"] = serde_json::json!(["presets"]);
    let parsed: AssemblyDocument = serde_json::from_value(assembly.clone()).expect("scoped assembly");
    let output = serde_json::to_value(parsed).expect("assembly serializes");
    assert_eq!(output["catalogue_order"], assembly["catalogue_order"]);
    assert_declared(&output, &schema_file("taffeta.assembly-1.schema.json"), "assembly");
}

#[test]
fn the_newer_shapes_round_trip_and_are_declared() {
    // One of each: the surface kinds no example document uses.
    let shapes = serde_json::json!([
        {"type": "toroidal", "rotation_radius_mm": 40.0, "base_radius_mm": -60.0, "base_conic": 0.0,
         "base_even_coefficients_mm": [0.0, 1e-6]},
        {"type": "acylindrical_roof", "radius_x_mm": 2.0, "conic_x": -3.0, "slope": 0.1},
        {"type": "axicon", "slope": 0.2, "tip_radius_mm": 0.05},
        {"type": "fresnel", "facets": {"radius_mm": 30.0, "conic": -1.0},
         "substrate": {"radius_mm": 0.0, "conic": 0.0}},
        {"type": "zernike_departure", "base": {"type": "biconic", "radius_x_mm": 50.0, "conic_x": 0.0,
         "radius_y_mm": 60.0, "conic_y": 0.0}, "norm_radius_mm": 10.0,
         "coefficients": [{"noll": 4, "coefficient_mm": 1e-3}], "decenter_mm": [1.0, 2.0]}
    ]);
    let schema = schema_file("taffeta.component-1.schema.json");
    let variants = |name: &str| schema["$defs"][name]["oneOf"].as_array().expect("variants").clone();
    let mut component: Value = serde_json::from_str(&example("example-l1.component.json")).expect("example");
    for shape in shapes.as_array().expect("shapes") {
        component["surfaces"][0]["geometry"] = shape.clone();
        component["surfaces"][0]["frame"] =
            serde_json::json!({"decenter_mm": [0.0, 1.0, 0.0], "tilt_deg": [2.0, 0.0, 0.0]});
        component["surfaces"][0]["gradient_after"] =
            serde_json::json!({"form": "index_squared", "radial_linear": 1e-4, "radial_even": [-1e-3], "z": [1e-3]});
        component["surfaces"][0]["interaction"] = serde_json::json!({"type": "diffractive_lens",
            "coefficients_rad": [-20.0, 0.5], "norm_radius_mm": 10.0, "side": "transmit", "design_order": 1});
        let parsed: ComponentDocument = serde_json::from_value(component.clone()).expect("the shape parses");
        let output = serde_json::to_value(parsed).expect("the shape serializes");
        let (surface, given) = (&output["surfaces"][0], &component["surfaces"][0]);
        assert_declared(surface, &schema["$defs"]["surface"], "surface");
        assert_declared(&surface["gradient_after"], &schema["$defs"]["gradient"], "gradient");
        for key in ["geometry", "frame", "gradient_after", "interaction"] {
            assert_eq!(surface[key], given[key]);
        }
        for key in ["geometry", "interaction"] {
            let variant = variants(key)
                .into_iter()
                .find(|variant| variant["properties"]["type"]["const"] == surface[key]["type"])
                .unwrap_or_else(|| panic!("the schema has no {key} {}", surface[key]["type"]));
            assert_declared(&surface[key], &variant, key);
        }
    }
}

#[test]
fn the_ends_of_the_light_path_round_trip_and_are_declared() {
    let schema = schema_file("taffeta.assembly-1.schema.json");
    let mut assembly: Value = serde_json::from_str(&example("example-doublet.assembly.json")).expect("example");
    let object = serde_json::json!({"distance_mm": 120.0, "medium": {"ref": "WATER"}});
    let image = serde_json::json!({
        "frame": {"decenter_mm": [0.0, 1.0, 84.2], "tilt_deg": [3.0, 0.0, 0.0]},
        "geometry": {"type": "conic", "radius_mm": -50.0, "conic": 0.0},
        "aperture": {"obscurations": [{"type": "circle", "radius_mm": 2.0}]},
        "medium": {"ref": "N-BK7"}
    });
    assembly["object"] = object.clone();
    assembly["image"] = image.clone();
    let parsed: AssemblyDocument = serde_json::from_value(assembly).expect("both ends parse");
    let output = serde_json::to_value(parsed).expect("both ends serialize");
    assert_eq!((&output["object"], &output["image"]), (&object, &image));
    assert_declared(&output["object"], &schema["$defs"]["object"], "object");
    assert_declared(&output["image"], &schema["$defs"]["image"], "image");
}

#[test]
fn groups_and_mounting_tolerances_round_trip_and_are_declared() {
    let schema = schema_file("taffeta.assembly-1.schema.json");
    let text = example("example-mounted-pair.assembly.json");
    let given: Value = serde_json::from_str(&text).expect("example");
    let parsed: AssemblyDocument = serde_json::from_str(&text).expect("groups parse");
    let output = serde_json::to_value(&parsed).expect("groups serialize");
    let group = &output["groups"][0];
    assert_declared(group, &schema["$defs"]["group"], "group");
    assert_declared(
        &group["tolerances"],
        &schema["$defs"]["instance_tolerances"],
        "group.tolerances",
    );
    assert_eq!(group["members"], given["groups"][0]["members"]);
    let second = &output["instances"][1]["tolerances"];
    assert_declared(second, &schema["$defs"]["instance_tolerances"], "instance.tolerances");
    assert_eq!(second["roll_arcmin"], 30.0);
    assert_eq!(output["instances"][0]["tolerances"]["pivot_mm"], 3.5);

    // A document without them writes none of the new keys.
    let old: AssemblyDocument =
        serde_json::from_str(&example("example-doublet.assembly.json")).expect("the older example parses");
    let output = serde_json::to_value(old).expect("serializes");
    assert!(output.get("groups").is_none());
    assert_eq!(
        output["instances"][0]["tolerances"]
            .as_object()
            .expect("tolerances")
            .keys()
            .collect::<Vec<_>>(),
        ["centering"]
    );
}

#[test]
fn every_schema_referenced_by_id_is_present() {
    // The documents reference each other by $id, so a missing file is only
    // noticed at validation time. Catch it here instead.
    for name in [
        "taffeta.common-1.schema.json",
        "taffeta.fabrication-1.schema.json",
        "taffeta.component-1.schema.json",
        "taffeta.assembly-1.schema.json",
    ] {
        let schema = schema_file(name);
        assert!(schema["$id"].is_string(), "{name} has no $id");
    }
}

// ---------------------------------------------------------------------------
// The reverse direction: every property a schema declares must be reachable.
//
// The checks above catch a DTO field the schema does not declare. They cannot
// catch the opposite — a property the schema declares that no DTO can emit —
// which is a dead field every reader then has to keep honouring. This walk
// resolves `$ref` across the four documents, keys each property by the `$defs`
// entry that owns it, and requires it to be exercised by an example or named in
// `UNEXERCISED` with the reason it is not.
// ---------------------------------------------------------------------------

/// Declared properties no example sets, keyed by owning definition and property.
///
/// An entry says "this field is deliberate, and no example happens to reach it".
/// A new schema property therefore needs an example or an entry here, which is
/// the point: the decision cannot be skipped.
const UNEXERCISED: &[(&str, &str)] = &[
    // Union variants an example exercises one branch of, optional blocks no example
    // sets, and optional scalars a drawing would carry. Each one is a field the DTO
    // does have; the list records that the examples do not reach it.
    ("aperture", "decenter_mm"),
    ("assembly", "catalogue_order"),
    ("assembly", "fabrication"),
    ("assembly", "image"),
    ("assembly", "light_path"),
    ("assembly", "object"),
    ("bulk_tolerances", "inhomogeneity_class"),
    ("bulk_tolerances", "striae_class"),
    ("coating_layer", "material"),
    ("coating_layer", "thickness_nm"),
    ("coating_ref", "catalogue"),
    ("coating_ref", "fallback"),
    ("coating_ref", "layers"),
    ("component", "catalogue_order"),
    ("component_ref", "inline"),
    ("component_ref", "ref"),
    ("conventions", "angle_units"),
    // No example ships cross sections, so that nobody takes them for data. The
    // round trip is in `tests/scenarios.rs`.
    ("cross_sections", "absorption_cm2"),
    ("cross_sections", "emission_cm2"),
    ("cross_sections", "mccumber"),
    ("cross_sections", "partition_ratio"),
    ("cross_sections", "source"),
    ("cross_sections", "temperature_k"),
    ("cross_sections", "wavelength_nm"),
    ("cross_sections", "zero_line_nm"),
    ("frame", "tilt_deg"),
    ("geometry", "base"),
    ("geometry", "base_conic"),
    ("geometry", "base_even_coefficients_mm"),
    ("geometry", "base_radius_mm"),
    ("geometry", "coefficient_mm"),
    ("geometry", "coefficients"),
    ("geometry", "conic_x"),
    ("geometry", "conic_y"),
    ("geometry", "decenter_mm"),
    ("geometry", "even_coefficients_mm"),
    ("geometry", "facets"),
    ("geometry", "noll"),
    ("geometry", "norm_radius_mm"),
    ("geometry", "odd_coefficients_mm"),
    ("geometry", "r_max_mm"),
    ("geometry", "radius_x_mm"),
    ("geometry", "radius_y_mm"),
    ("geometry", "rotation_radius_mm"),
    ("geometry", "slope"),
    ("geometry", "substrate"),
    ("geometry", "terms"),
    ("geometry", "tip_radius_mm"),
    ("geometry", "x_power"),
    ("geometry", "y_power"),
    ("gain", "cross_sections"),
    ("gain", "lower_per_mm3"),
    ("gain", "upper_per_mm3"),
    ("gradient", "form"),
    ("gradient", "radial_even"),
    ("gradient", "radial_linear"),
    ("gradient", "x"),
    ("gradient", "y"),
    ("gradient", "z"),
    ("instance", "fabrication"),
    ("interaction", "angle_deg"),
    ("interaction", "coefficients_rad"),
    ("interaction", "design_order"),
    ("interaction", "efficiency"),
    ("interaction", "focal_length_mm"),
    ("interaction", "grating"),
    ("interaction", "guided_order0"),
    ("interaction", "norm_radius_mm"),
    ("interaction", "order"),
    ("interaction", "orders"),
    ("interaction", "period_mm"),
    ("interaction", "side"),
    ("interface", "replace_with"),
    ("medium_ref", "catalogue"),
    ("medium_ref", "fallback"),
    ("medium_ref", "inline"),
    ("medium_ref", "name"),
    ("medium_ref", "nd"),
    ("medium_ref", "vd"),
    ("plus_minus", "comment"),
    ("radial_profile", "conic"),
    ("radial_profile", "even_coefficients_mm"),
    ("radial_profile", "odd_coefficients_mm"),
    ("radial_profile", "radius_mm"),
    ("relation", "flip"),
    ("shape", "half_height_mm"),
    ("shape", "half_width_mm"),
    ("shape", "semi_axis_x_mm"),
    ("shape", "semi_axis_y_mm"),
    ("shape", "vertices_mm"),
    ("image", "aperture"),
    ("image", "frame"),
    ("image", "geometry"),
    ("image", "medium"),
    ("object", "distance_mm"),
    ("object", "medium"),
    ("surface", "frame"),
    ("surface", "gradient_after"),
    ("surface", "stop"),
    ("surface_tolerances", "lidt"),
    ("surface_tolerances", "mode"),
    ("surface_tolerances", "pulse_ns"),
    ("surface_tolerances", "rms_a_nm"),
    ("surface_tolerances", "rms_i_nm"),
    ("surface_tolerances", "rms_t_nm"),
    ("surface_tolerances", "rot_sym_fringes"),
    ("surface_tolerances", "unit"),
    ("surface_tolerances", "value"),
    ("surface_tolerances", "wavelength_nm"),
];

const SCHEMA_FILES: [&str; 4] = [
    "taffeta.common-1.schema.json",
    "taffeta.fabrication-1.schema.json",
    "taffeta.component-1.schema.json",
    "taffeta.assembly-1.schema.json",
];

/// The four schema documents, addressable by `$id` so `$ref` can be followed.
struct Schemas {
    by_id: BTreeMap<String, Value>,
}

impl Schemas {
    fn load() -> Self {
        let mut by_id = BTreeMap::new();
        for name in SCHEMA_FILES {
            let schema = schema_file(name);
            let id = schema["$id"]
                .as_str()
                .unwrap_or_else(|| panic!("{name} has no $id"))
                .to_owned();
            by_id.insert(id, schema);
        }
        Self { by_id }
    }

    /// Resolves a node to the definition it names, crossing `$id` boundaries.
    fn deref<'a>(&'a self, doc: &'a str, node: &'a Value) -> (&'a str, &'a Value) {
        let mut doc = doc;
        let mut node = node;
        // A chain of references is legal; eight hops is far past what these schemas use and
        // bounds a malformed cycle.
        for _ in 0..8 {
            let Some(reference) = node.get("$ref").and_then(Value::as_str) else {
                return (doc, node);
            };
            let (base, pointer) = reference.split_once('#').unwrap_or((reference, ""));
            if !base.is_empty()
                && let Some(id) = self.by_id.keys().find(|id| id.as_str() == base)
            {
                doc = id.as_str();
            }
            let mut target = &self.by_id[doc];
            for segment in pointer.split('/').filter(|s| !s.is_empty()) {
                target = &target[segment];
            }
            node = target;
        }
        (doc, node)
    }

    /// The `$defs` name a node refers to, when it is a bare reference.
    fn def_name(node: &Value) -> Option<&str> {
        let reference = node.get("$ref").and_then(Value::as_str)?;
        let pointer = reference.split_once('#').map_or("", |(_, pointer)| pointer);
        pointer.strip_prefix("/$defs/")
    }

    /// The label a subschema is filed under.
    ///
    /// A `$defs` reference is filed under its name; a reference to a whole document is filed
    /// under that document's `$id` tail, so `fabrication` inside an assembly and `fabrication`
    /// inside a surface are the same block and are checked once.
    fn label_for(&self, doc: &str, sub: &Value, parent: &str) -> (String, bool) {
        if let Some(name) = Self::def_name(sub) {
            return (name.to_owned(), true);
        }
        if sub.get("$ref").is_some() {
            let (resolved, _) = self.deref(doc, sub);
            let id = self.by_id[resolved]["$id"].as_str().unwrap_or_default();
            let tail = id.rsplit('/').nth(1).unwrap_or_default();
            return (tail.trim_start_matches("taffeta.").to_owned(), true);
        }
        (parent.to_owned(), false)
    }

    /// Resolves a property or item subschema and names the definition it reaches.
    ///
    /// Returns `None` for a definition already expanded, because `shape` contains
    /// itself through `intersection`.
    fn descend<'a>(
        &'a self,
        doc: &'a str,
        sub: &'a Value,
        parent_label: &str,
        expanded: &mut BTreeSet<String>,
    ) -> Option<(String, &'a str, &'a Value)> {
        let (label, is_definition) = self.label_for(doc, sub, parent_label);
        if is_definition && !expanded.insert(label.clone()) {
            return None;
        }
        let (doc, node) = self.deref(doc, sub);
        Some((label, doc, node))
    }

    /// Every property a definition declares, keyed by the definition that owns it.
    fn declared(
        &self,
        doc: &str,
        node: &Value,
        label: &str,
        expanded: &mut BTreeSet<String>,
        out: &mut BTreeMap<String, BTreeSet<String>>,
    ) {
        let (doc, node) = self.deref(doc, node);
        if let Some(properties) = node.get("properties").and_then(Value::as_object) {
            for (key, sub) in properties {
                out.entry(label.to_owned()).or_default().insert(key.clone());
                if let Some((sub_label, sub_doc, sub_node)) = self.descend(doc, sub, label, expanded) {
                    self.declared(sub_doc, sub_node, &sub_label, expanded, out);
                }
            }
        }
        if let Some(items) = node.get("items")
            && let Some((sub_label, sub_doc, sub_node)) = self.descend(doc, items, label, expanded)
        {
            self.declared(sub_doc, sub_node, &sub_label, expanded, out);
        }
        for branch in ["allOf", "anyOf", "oneOf"] {
            if let Some(subs) = node.get(branch).and_then(Value::as_array) {
                for sub in subs {
                    self.declared(doc, sub, label, expanded, out);
                }
            }
        }
    }

    /// The keys an example actually carries, keyed the same way.
    fn emitted(
        &self,
        doc: &str,
        node: &Value,
        value: &Value,
        label: &str,
        out: &mut BTreeMap<String, BTreeSet<String>>,
    ) {
        let (doc, node) = self.deref(doc, node);
        if let (Some(object), Some(properties)) = (value.as_object(), node.get("properties").and_then(Value::as_object))
        {
            for (key, inner) in object {
                out.entry(label.to_owned()).or_default().insert(key.clone());
                if let Some(sub) = properties.get(key) {
                    let (sub_label, _) = self.label_for(doc, sub, label);
                    self.emitted(doc, sub, inner, &sub_label, out);
                }
            }
        }
        if let (Some(array), Some(items)) = (value.as_array(), node.get("items")) {
            let (sub_label, _) = self.label_for(doc, items, label);
            for element in array {
                self.emitted(doc, items, element, &sub_label, out);
            }
        }
        for branch in ["allOf", "anyOf", "oneOf"] {
            if let Some(subs) = node.get(branch).and_then(Value::as_array) {
                for sub in subs {
                    self.emitted(doc, sub, value, label, out);
                }
            }
        }
    }
}

#[test]
fn every_declared_property_is_exercised_or_listed() {
    let schemas = Schemas::load();
    let mut declared: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut emitted: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();

    // Declaration side: both document schemas, rooted at themselves.
    let mut expanded = BTreeSet::new();
    for (name, label) in [
        ("taffeta.component-1.schema.json", "component"),
        ("taffeta.assembly-1.schema.json", "assembly"),
    ] {
        let schema = schema_file(name);
        let id = schema["$id"].as_str().expect("$id").to_owned();
        schemas.declared(&id, &schema, label, &mut expanded, &mut declared);
    }

    // Use side: every example read through its own document schema.
    let data = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data");
    for entry in std::fs::read_dir(&data).expect("tests/data exists") {
        let path = entry.expect("readable").path();
        if path.extension().is_none_or(|ext| ext != "json") {
            continue;
        }
        let text = std::fs::read_to_string(&path).expect("example is readable");
        let value: Value = serde_json::from_str(&text).expect("example is JSON");
        let is_assembly = value["format"].as_str().unwrap_or_default().contains("assembly");
        let (name, label) = if is_assembly {
            ("taffeta.assembly-1.schema.json", "assembly")
        } else {
            ("taffeta.component-1.schema.json", "component")
        };
        let schema = schema_file(name);
        let id = schema["$id"].as_str().expect("$id").to_owned();
        schemas.emitted(&id, &schema, &value, label, &mut emitted);
    }

    let allowed: BTreeSet<(&str, &str)> = UNEXERCISED.iter().copied().collect();
    let mut unexercised = Vec::new();
    for (label, keys) in &declared {
        for key in keys {
            // `meta` is the open escape hatch, so it has no closed property set to check.
            if key == "meta" {
                continue;
            }
            let reached = emitted.get(label).is_some_and(|emitted| emitted.contains(key));
            if !reached && !allowed.contains(&(label.as_str(), key.as_str())) {
                unexercised.push(format!("{label}.{key}"));
            }
        }
    }
    assert!(
        unexercised.is_empty(),
        "the schema declares properties no example reaches and `UNEXERCISED` does not list: \
         {unexercised:?}"
    );
}

// ---------------------------------------------------------------------------
// The output direction: every example's DTO serializes to a document that
// re-reads, and writes no `null`.
//
// A schema declares an optional property as absent-or-present, never as null, so
// an optional field without `skip_serializing_if` produces output the schema
// rejects. The two checks above cannot see that: they compare declaration with
// input. This one compares a DTO with its own output.
// ---------------------------------------------------------------------------

fn round_trip<T>(name: &str, text: &str) -> Value
where
    T: serde::Serialize + serde::de::DeserializeOwned + PartialEq + std::fmt::Debug,
{
    let doc: T = serde_json::from_str(text).unwrap_or_else(|e| panic!("{name} parses: {e}"));
    let output = serde_json::to_value(&doc).unwrap_or_else(|e| panic!("{name} serializes: {e}"));
    let again: T = serde_json::from_value(output.clone()).unwrap_or_else(|e| panic!("{name} output reparses: {e}"));
    assert_eq!(again, doc, "{name} does not survive a round trip");
    output
}

fn collect_nulls(value: &Value, path: &str, out: &mut Vec<String>) {
    match value {
        Value::Null => out.push(path.to_owned()),
        Value::Object(map) => {
            for (key, inner) in map {
                collect_nulls(inner, &format!("{path}.{key}"), out);
            }
        }
        Value::Array(items) => {
            for (i, inner) in items.iter().enumerate() {
                collect_nulls(inner, &format!("{path}[{i}]"), out);
            }
        }
        _ => {}
    }
}

#[test]
fn every_example_serializes_without_nulls_and_reparses() {
    let data = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data");
    let mut checked = 0;
    for entry in std::fs::read_dir(&data).expect("tests/data exists") {
        let path = entry.expect("readable").path();
        if path.extension().is_none_or(|ext| ext != "json") {
            continue;
        }
        let name = path
            .file_name()
            .and_then(|name| name.to_str())
            .expect("an example has a name");
        let text = std::fs::read_to_string(&path).expect("example is readable");
        let value: Value = serde_json::from_str(&text).expect("example is JSON");
        let is_assembly = value["format"].as_str().unwrap_or_default().contains("assembly");
        let output = if is_assembly {
            round_trip::<AssemblyDocument>(name, &text)
        } else {
            round_trip::<ComponentDocument>(name, &text)
        };

        let mut nulls = Vec::new();
        collect_nulls(&output, "", &mut nulls);
        assert!(nulls.is_empty(), "{name} writes null at {nulls:?}");
        checked += 1;
    }
    assert!(checked > 0, "no example was found in {}", data.display());
}
