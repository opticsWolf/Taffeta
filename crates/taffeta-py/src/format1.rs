//! Format 1 documents: read, edit, check, build and write them, and export a
//! sequential system to them.
//!
//! The document types, the checks, the builders and the exporter are
//! `taffeta::io::document`, `taffeta::document` and `taffeta::format1`. Python
//! edits a document as a `dict` that mirrors the JSON schema, so the hundred
//! Rust types are not mirrored as classes.
//!
//! The tolerancing reads documents with the same parser as here
//! (`parse_document`, `load_components`).
//!
//! One check is added for the two document classes. Serde cannot refuse an
//! unknown key inside a tagged union (`geometry`, `interaction`, `shape`,
//! `datum`), so a misspelt key there would be dropped without a word. See
//! `ignored_key`.

use std::collections::HashMap;
use std::io::Write as _;
use std::path::{Component as PathPart, Path, PathBuf};

use pyo3::exceptions::{PyFileExistsError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyMapping, PyString, PyTuple};
use serde::Serialize;
use serde::de::DeserializeOwned;
use serde_json::{Map, Value};
use taffeta::coatings::CoatingCatalogue;
use taffeta::core::material::MaterialLibrary;
use taffeta::document::{assembly_system_with_coatings, component_rows_with_coatings};
use taffeta::format1 as engine;
use taffeta::io::document::{
    AssemblyDocument, ComponentDocument, ComponentRef, Diagnostic as SeqDiagnostic, InstanceSpec, InterfaceSpec,
    Severity, SurfaceSpec, validate_assembly_with, validate_component,
};

use crate::coatings::Stack;
use crate::error;
use crate::materials::{Library, shared_presets};
use crate::sequential::System;
use crate::tolerance::build_finding_kind;

/// The tag of a component document.
const COMPONENT: &str = "taffeta.component/1";
/// The tag of an assembly document.
const ASSEMBLY: &str = "taffeta.assembly/1";
/// How deep a Python object may nest, which also stops a list that holds itself.
const DEPTH: usize = 128;

// -------------------------------------------------------------------- reading

/// A Format 1 document of either kind.
pub(crate) enum Document {
    /// A `taffeta.component/1` document.
    Component(Box<ComponentDocument>),
    /// A `taffeta.assembly/1` document.
    Assembly(Box<AssemblyDocument>),
}

/// Why the first unusable component inside an assembly is refused. The error of
/// the whole document only says that some component does not fit.
fn inline_error(assembly: &Value, what: &str) -> Option<PyErr> {
    let instances = assembly.get("instances")?.as_array()?;
    instances.iter().enumerate().find_map(|(index, instance)| {
        let inline = instance.get("component")?.get("inline")?;
        let error = serde_json::from_value::<ComponentDocument>(inline.clone()).err()?;
        Some(error::format(format!(
            "{what}: instances[{index}].component.inline: {error}"
        )))
    })
}

/// The refusal of a `format` tag that names neither document.
fn wrong_tag(value: &Value, what: &str) -> PyErr {
    let found = value.get("format").and_then(Value::as_str);
    error::format(format!(
        "{what}: `format` must be \"{COMPONENT}\" or \"{ASSEMBLY}\", found {}",
        found.map_or_else(|| "none".to_string(), |other| format!("{other:?}"))
    ))
}

/// Parses the text of a document. `what` names it in the message.
pub(crate) fn parse_document(text: &str, what: &str) -> PyResult<Document> {
    let refuse = |error: serde_json::Error| error::format(format!("{what}: {error}"));
    // The tag decides the type; the typed parse then reports lines and columns.
    let value: Value = serde_json::from_str(text).map_err(refuse)?;
    match value.get("format").and_then(Value::as_str) {
        Some(COMPONENT) => Ok(Document::Component(Box::new(
            serde_json::from_str(text).map_err(refuse)?,
        ))),
        Some(ASSEMBLY) => match serde_json::from_str(text) {
            Ok(assembly) => Ok(Document::Assembly(Box::new(assembly))),
            Err(whole) => Err(inline_error(&value, what).unwrap_or_else(|| refuse(whole))),
        },
        _ => Err(wrong_tag(&value, what)),
    }
}

/// The text of a file, with the path in the message.
pub(crate) fn read_text(path: &Path) -> PyResult<String> {
    std::fs::read_to_string(path).map_err(|error| error::format(format!("{}: {error}", path.display())))
}

/// A component file or text that an assembly names.
fn parse_component(text: &str, what: &str) -> PyResult<ComponentDocument> {
    serde_json::from_str(text).map_err(|error| error::format(format!("{what}: {error}")))
}

/// The components an assembly names, by the name it uses.
///
/// `supplied` is searched first and `folder` is where relative paths start;
/// without one only `supplied` is searched. `read` turns a file into a
/// component. A name that nothing supplies is left out, and the engine then
/// refuses or reports the assembly.
pub(crate) fn load_components(
    assembly: &AssemblyDocument,
    supplied: &dyn Fn(&str) -> Option<PyResult<ComponentDocument>>,
    folder: Option<&Path>,
    read: &dyn Fn(&Path) -> PyResult<Option<ComponentDocument>>,
) -> PyResult<HashMap<String, ComponentDocument>> {
    let mut components = HashMap::new();
    for instance in &assembly.instances {
        let (name, is_path) = match &instance.component {
            ComponentRef::Path { path } => (path, true),
            ComponentRef::Ref { r#ref } => (r#ref, false),
            ComponentRef::Inline { .. } => continue,
        };
        if components.contains_key(name) {
            continue;
        }
        let component = match (supplied(name), folder) {
            (Some(component), _) => Some(component?),
            (None, Some(folder)) if is_path => read(&folder.join(name))?,
            _ => None,
        };
        if let Some(component) = component {
            components.insert(name.clone(), component);
        }
    }
    Ok(components)
}

/// The texts of components as `supplied` for [`load_components`].
pub(crate) fn from_texts(given: &HashMap<String, String>) -> impl Fn(&str) -> Option<PyResult<ComponentDocument>> {
    |name| {
        given
            .get(name)
            .map(|text| parse_component(text, &format!("component `{name}`")))
    }
}

/// Reads one component file, as the tolerancing does.
pub(crate) fn read_component(file: &Path) -> PyResult<Option<ComponentDocument>> {
    Ok(Some(parse_component(&read_text(file)?, &file.display().to_string())?))
}

/// Reads one component file, refusing ignored keys as the document classes do.
fn read_component_strictly(file: &Path) -> PyResult<Option<ComponentDocument>> {
    let what = file.display().to_string();
    let text = read_text(file)?;
    let component = parse_component(&text, &what)?;
    check_text(&text, &component, &what)?;
    Ok(Some(component))
}

/// The loader the engine takes, over components already gathered.
pub(crate) fn loader(
    components: &HashMap<String, ComponentDocument>,
) -> impl Fn(&ComponentRef) -> Option<ComponentDocument> {
    |reference| match reference {
        ComponentRef::Path { path: name } | ComponentRef::Ref { r#ref: name } => components.get(name).cloned(),
        ComponentRef::Inline { inline } => Some((**inline).clone()),
    }
}

// ------------------------------------------------------- the ignored-key check

/// One step into a JSON value.
#[derive(Clone)]
enum Step {
    Key(String),
    Index(usize),
}

/// The keys of `input` that `output`, its reserialization, does not have.
fn missing_keys(input: &Value, output: &Value, at: &mut Vec<Step>, found: &mut Vec<Vec<Step>>) {
    match (input, output) {
        (Value::Object(given), Value::Object(kept)) => {
            for (key, value) in given {
                at.push(Step::Key(key.clone()));
                match kept.get(key) {
                    Some(other) => missing_keys(value, other, at, found),
                    None => found.push(at.clone()),
                }
                at.pop();
            }
        }
        (Value::Array(given), Value::Array(kept)) => {
            for (index, (value, other)) in given.iter().zip(kept).enumerate() {
                at.push(Step::Index(index));
                missing_keys(value, other, at, found);
                at.pop();
            }
        }
        _ => {}
    }
}

/// A value that no field of a document accepts.
fn probe() -> Value {
    let mut object = Map::new();
    object.insert("\u{0}probe".to_string(), Value::Null);
    Value::Array(vec![Value::Array(vec![Value::Array(vec![Value::Object(object)])])])
}

/// `surfaces[0].geometry`, or nothing for the document itself.
fn dotted(steps: &[Step]) -> String {
    let mut text = String::new();
    for step in steps {
        match step {
            Step::Key(key) if text.is_empty() => text.push_str(key),
            Step::Key(key) => {
                text.push('.');
                text.push_str(key);
            }
            Step::Index(index) => text.push_str(&format!("[{index}]")),
        }
    }
    text
}

/// The first key of `input` that the parser ignored, with where it stands.
///
/// A key can be absent from the reserialized document for two reasons: it was
/// ignored, or it holds a default that is left out. They are told apart by
/// putting a value no field accepts in its place. The document still parses
/// only when the key is ignored. So there is no list of field names to keep up
/// to date.
fn ignored_key<T: DeserializeOwned + Serialize>(input: &Value, document: &T) -> Option<(String, String)> {
    let output = serde_json::to_value(document).ok()?;
    let mut missing = Vec::new();
    missing_keys(input, &output, &mut Vec::new(), &mut missing);
    missing.into_iter().find_map(|steps| {
        let mut probed = input.clone();
        let target = steps.iter().try_fold(&mut probed, |value, step| match step {
            Step::Key(key) => value.get_mut(key.as_str()),
            Step::Index(index) => value.get_mut(*index),
        })?;
        *target = probe();
        serde_json::from_value::<T>(probed).ok()?;
        let (last, parent) = steps.split_last()?;
        let Step::Key(key) = last else { return None };
        Some((key.clone(), dotted(parent)))
    })
}

fn check_value<T: DeserializeOwned + Serialize>(input: &Value, document: &T, what: &str) -> PyResult<()> {
    match ignored_key(input, document) {
        None => Ok(()),
        Some((key, at)) => {
            let place = if at.is_empty() {
                String::new()
            } else {
                format!(" at {at}")
            };
            Err(error::format(format!("{what}: unknown field `{key}`{place}")))
        }
    }
}

fn check_text<T: DeserializeOwned + Serialize>(text: &str, document: &T, what: &str) -> PyResult<()> {
    let value: Value = serde_json::from_str(text).map_err(|error| error::format(format!("{what}: {error}")))?;
    check_value(&value, document, what)
}

/// Parses a document's text and refuses ignored keys.
fn parse_strictly(text: &str, what: &str) -> PyResult<Document> {
    let document = parse_document(text, what)?;
    match &document {
        Document::Component(component) => check_text(text, component.as_ref(), what)?,
        Document::Assembly(assembly) => check_text(text, assembly.as_ref(), what)?,
    }
    Ok(document)
}

/// Where in `key` the first entry that is not a `T` is, and why.
fn entry_error<T: DeserializeOwned>(value: &Value, key: &str) -> Option<(String, serde_json::Error)> {
    let entries = value.get(key)?.as_array()?;
    entries.iter().enumerate().find_map(|(index, entry)| {
        let error = serde_json::from_value::<T>(entry.clone()).err()?;
        Some((format!("{key}[{index}]"), error))
    })
}

/// The same parse from a value, which has no lines: the message names the entry
/// of the list instead.
fn parse_value(value: Value, what: &str) -> PyResult<Document> {
    let document = match value.get("format").and_then(Value::as_str) {
        Some(COMPONENT) => match serde_json::from_value::<ComponentDocument>(value.clone()) {
            Ok(component) => {
                check_value(&value, &component, what)?;
                Document::Component(Box::new(component))
            }
            Err(whole) => {
                return Err(match entry_error::<SurfaceSpec>(&value, "surfaces") {
                    Some((at, error)) => error::format(format!("{what}: {at}: {error}")),
                    None => error::format(format!("{what}: {whole}")),
                });
            }
        },
        Some(ASSEMBLY) => match serde_json::from_value::<AssemblyDocument>(value.clone()) {
            Ok(assembly) => {
                check_value(&value, &assembly, what)?;
                Document::Assembly(Box::new(assembly))
            }
            Err(whole) => {
                if let Some(error) = inline_error(&value, what) {
                    return Err(error);
                }
                let entry = entry_error::<InstanceSpec>(&value, "instances")
                    .or_else(|| entry_error::<InterfaceSpec>(&value, "interfaces"));
                return Err(match entry {
                    Some((at, error)) => error::format(format!("{what}: {at}: {error}")),
                    None => error::format(format!("{what}: {whole}")),
                });
            }
        },
        _ => return Err(wrong_tag(&value, what)),
    };
    Ok(document)
}

// ----------------------------------------------------------- Python to JSON

/// A Python object as a JSON value, without going through text, so that every
/// float arrives bit for bit. `path` names the place in a refusal.
fn json_value(object: &Bound<'_, PyAny>, path: &mut Vec<Step>, depth: usize) -> PyResult<Value> {
    let place = |path: &[Step]| {
        let text = dotted(path);
        if text.is_empty() {
            "the document".to_string()
        } else {
            text
        }
    };
    if depth > DEPTH {
        return Err(error::format(format!("{}: nested more than {DEPTH} deep", place(path))));
    }
    if object.is_none() {
        return Ok(Value::Null);
    }
    // `bool` is a subclass of `int`, so it is asked first.
    if let Ok(flag) = object.cast::<PyBool>() {
        return Ok(Value::Bool(flag.is_true()));
    }
    if let Ok(text) = object.cast::<PyString>() {
        return Ok(Value::String(text.to_str()?.to_string()));
    }
    if object.cast::<PyInt>().is_ok() {
        if let Ok(number) = object.extract::<i64>() {
            return Ok(Value::from(number));
        }
        return object
            .extract::<u64>()
            .map(Value::from)
            .map_err(|_| error::format(format!("{}: the integer does not fit 64 bits", place(path))));
    }
    if let Ok(float) = object.cast::<PyFloat>() {
        let number = float.value();
        return serde_json::Number::from_f64(number)
            .map(Value::Number)
            .ok_or_else(|| error::format(format!("{}: {number} is not a JSON number", place(path))));
    }
    if object.cast::<PyList>().is_ok() || object.cast::<PyTuple>().is_ok() {
        let mut items = Vec::new();
        for (index, item) in object.try_iter()?.enumerate() {
            path.push(Step::Index(index));
            items.push(json_value(&item?, path, depth + 1)?);
            path.pop();
        }
        return Ok(Value::Array(items));
    }
    if let Ok(mapping) = object.cast::<PyMapping>() {
        let mut map = Map::new();
        for pair in mapping.items()?.iter() {
            let (key, item): (Bound<'_, PyAny>, Bound<'_, PyAny>) = pair.extract()?;
            let Ok(key) = key.extract::<String>() else {
                return Err(error::format(format!(
                    "{}: the key {} is not a string",
                    place(path),
                    key.repr()?
                )));
            };
            path.push(Step::Key(key.clone()));
            map.insert(key, json_value(&item, path, depth + 1)?);
            path.pop();
        }
        return Ok(Value::Object(map));
    }
    // NumPy scalars and arrays have the plain Python form of their value.
    let kind = object.get_type();
    if kind.module()?.to_str()?.starts_with("numpy") && object.hasattr("tolist")? {
        let plain = object.call_method0("tolist")?;
        if !plain.get_type().is(&kind) {
            return json_value(&plain, path, depth + 1);
        }
    }
    Err(error::format(format!(
        "{}: a {} cannot be written into a document",
        place(path),
        kind.name()?
    )))
}

fn mapping_value(object: &Bound<'_, PyAny>) -> PyResult<Value> {
    json_value(object, &mut Vec::new(), 0)
}

// ----------------------------------------------------------- JSON to Python

fn to_json<T: Serialize>(value: &T) -> PyResult<String> {
    serde_json::to_string(value).map_err(error::format)
}

/// A serializable value as Python objects, with keys in the order of the
/// structs. Python reads the shortest form of a float back exactly.
fn to_python<T: Serialize>(py: Python<'_>, value: &T) -> PyResult<Py<PyAny>> {
    Ok(py.import("json")?.call_method1("loads", (to_json(value)?,))?.unbind())
}

/// The text of a document, indented by `indent` spaces or on one line.
fn pretty<T: Serialize>(value: &T, indent: Option<usize>) -> PyResult<String> {
    let Some(indent) = indent else {
        return to_json(value);
    };
    let spaces = " ".repeat(indent);
    let mut bytes = Vec::new();
    let formatter = serde_json::ser::PrettyFormatter::with_indent(spaces.as_bytes());
    let mut serializer = serde_json::Serializer::with_formatter(&mut bytes, formatter);
    value.serialize(&mut serializer).map_err(error::format)?;
    String::from_utf8(bytes).map_err(error::format)
}

// -------------------------------------------------------------------- writing

/// Writes `text` with a final line break. Without `overwrite` the file is only
/// created, never replaced.
fn write_file(path: &Path, text: &str, overwrite: bool) -> PyResult<()> {
    let mut options = std::fs::OpenOptions::new();
    options.write(true);
    if overwrite {
        options.create(true).truncate(true);
    } else {
        options.create_new(true);
    }
    let failed = |error: std::io::Error| {
        if error.kind() == std::io::ErrorKind::AlreadyExists {
            exists(path)
        } else {
            error::format(format!("{}: {error}", path.display()))
        }
    };
    let mut file = options.open(path).map_err(failed)?;
    file.write_all(text.as_bytes()).map_err(failed)?;
    file.write_all(b"\n").map_err(failed)
}

fn exists(path: &Path) -> PyErr {
    PyFileExistsError::new_err(format!(
        "{}: the file exists; pass overwrite=True to replace it",
        path.display()
    ))
}

/// Refuses a file name that would leave the folder it is written into.
fn inside(name: &str) -> PyResult<()> {
    let parts: Vec<PathPart<'_>> = Path::new(name).components().collect();
    let plain = parts
        .iter()
        .all(|part| matches!(part, PathPart::Normal(_) | PathPart::CurDir));
    if plain && parts.iter().any(|part| matches!(part, PathPart::Normal(_))) {
        Ok(())
    } else {
        Err(PyValueError::new_err(format!(
            "file name {name:?} does not stay inside the target folder: it must be relative and without `..`"
        )))
    }
}

// ------------------------------------------------------------------- findings

/// One finding of a structural check.
#[pyclass(module = "taffeta", name = "Diagnostic", frozen, get_all, eq)]
#[derive(Clone, PartialEq, Eq)]
pub struct Diagnostic {
    /// `"error"` or `"warning"`.
    severity: String,
    /// Stable code, `E001`, `W010`.
    code: String,
    /// Dotted path of the offending value.
    path: String,
    /// What is wrong.
    message: String,
}

impl Diagnostic {
    fn wrap(inner: SeqDiagnostic) -> Self {
        Self {
            severity: match inner.severity {
                Severity::Error => "error",
                Severity::Warning => "warning",
            }
            .to_string(),
            code: inner.code.to_string(),
            path: inner.path,
            message: inner.message,
        }
    }
}

#[pymethods]
impl Diagnostic {
    /// Whether this finding blocks loading.
    #[getter]
    fn is_error(&self) -> bool {
        self.severity == "error"
    }

    fn __str__(&self) -> String {
        format!("{} {} at {}: {}", self.severity, self.code, self.path, self.message)
    }

    fn __repr__(&self) -> String {
        format!("<Diagnostic {}>", self.__str__())
    }
}

/// Something the bridge to the engine could not carry exactly.
#[pyclass(module = "taffeta", name = "BuildFinding", frozen, get_all, eq)]
#[derive(Clone, PartialEq, Eq)]
pub struct BuildFinding {
    /// Which kind of loss, as `ToleranceModel.build_findings` names it.
    kind: String,
    /// Dotted path of the place.
    path: String,
    /// What was done instead.
    detail: String,
}

impl BuildFinding {
    fn wrap(inner: &taffeta::Finding) -> Self {
        Self {
            kind: build_finding_kind(inner.kind).to_string(),
            path: inner.path.clone(),
            detail: inner.detail.clone(),
        }
    }
}

#[pymethods]
impl BuildFinding {
    fn __str__(&self) -> String {
        format!("{}: {}", self.path, self.detail)
    }

    fn __repr__(&self) -> String {
        format!("<BuildFinding {}, {}: {}>", self.kind, self.path, self.detail)
    }
}

// --------------------------------------------------------------------- builds

/// A component as a traceable system.
#[pyclass(module = "taffeta", name = "ComponentBuild", frozen)]
pub struct ComponentBuild {
    system: System,
    findings: Vec<BuildFinding>,
}

impl ComponentBuild {
    /// The engine's system, for the export.
    pub(crate) fn engine(&self) -> &taffeta::seq::SequentialSystem {
        self.system.inner()
    }
}

#[pymethods]
impl ComponentBuild {
    /// The component's surfaces, without an image plane, for an object at
    /// infinity.
    #[getter]
    fn system(&self) -> System {
        self.system.clone()
    }

    /// What the build could not carry exactly.
    #[getter]
    fn findings(&self) -> Vec<BuildFinding> {
        self.findings.clone()
    }

    fn __repr__(&self) -> String {
        format!("<ComponentBuild {} findings>", self.findings.len())
    }
}

/// An assembly as a traceable system, with its placements.
#[pyclass(module = "taffeta", name = "AssemblyBuild", frozen)]
pub struct AssemblyBuild {
    system: System,
    findings: Vec<BuildFinding>,
    faces: Vec<Option<(String, usize)>>,
    placements: Py<PyAny>,
    engine: taffeta::AssemblyBuild,
}

impl AssemblyBuild {
    /// The engine's build, for the export.
    pub(crate) fn engine(&self) -> &taffeta::AssemblyBuild {
        &self.engine
    }
}

#[pymethods]
impl AssemblyBuild {
    /// Every surface in the order the light meets it.
    #[getter]
    fn system(&self) -> System {
        self.system.clone()
    }

    /// What the build could not carry exactly.
    #[getter]
    fn findings(&self) -> Vec<BuildFinding> {
        self.findings.clone()
    }

    /// `(instance id, surface index)` of each row, `None` for the image.
    #[getter]
    fn faces(&self) -> Vec<Option<(String, usize)>> {
        self.faces.clone()
    }

    /// The resolved frame of each instance, in the assembly root frame.
    #[getter]
    fn placements(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        // A copy, so that a caller cannot change what the build says.
        let copy = self.placements.bind(py).cast::<PyDict>()?.copy()?;
        for (key, value) in copy.iter() {
            let frame = value.cast::<PyDict>()?.copy()?;
            for (name, numbers) in frame.iter() {
                frame.set_item(name, numbers.cast::<PyList>()?.get_slice(0, 3))?;
            }
            copy.set_item(key, frame)?;
        }
        Ok(copy.into_any().unbind())
    }

    fn __repr__(&self) -> String {
        format!(
            "<AssemblyBuild {} rows, {} findings>",
            self.faces.len(),
            self.findings.len()
        )
    }
}

/// The catalogues a build takes: the presets, and the named stacks.
fn catalogues(
    catalogue: Option<&Library>,
    coatings: Option<HashMap<String, PyRef<'_, Stack>>>,
) -> (MaterialLibrary, CoatingCatalogue) {
    let library = catalogue.map_or_else(shared_presets, Library::inner_clone);
    let mut stacks = CoatingCatalogue::new();
    for (name, stack) in coatings.into_iter().flatten() {
        stacks.insert("python", &name, stack.inner().clone());
    }
    (library, stacks)
}

// ------------------------------------------------------------------ documents

/// A `taffeta.component/1` document: one manufactured part.
#[pyclass(module = "taffeta", name = "ComponentDocument", frozen)]
#[derive(Clone)]
pub struct Component {
    pub(crate) inner: ComponentDocument,
}

impl Component {
    fn of(document: Document, what: &str) -> PyResult<Self> {
        match document {
            Document::Component(inner) => Ok(Self { inner: *inner }),
            Document::Assembly(_) => Err(error::format(format!(
                "{what}: `format` must be \"{COMPONENT}\", found \"{ASSEMBLY}\""
            ))),
        }
    }
}

#[pymethods]
impl Component {
    /// Reads a component file.
    #[staticmethod]
    fn from_file(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let what = path.display().to_string();
        py.detach(|| Self::of(parse_strictly(&read_text(&path)?, &what)?, &what))
    }

    /// Reads the text of a component document.
    #[staticmethod]
    fn from_text(py: Python<'_>, text: &str) -> PyResult<Self> {
        let what = "the document";
        py.detach(|| Self::of(parse_strictly(text, what)?, what))
    }

    /// Reads a mapping shaped like the JSON document.
    #[staticmethod]
    fn from_dict(py: Python<'_>, mapping: &Bound<'_, PyMapping>) -> PyResult<Self> {
        let value = mapping_value(mapping.as_any())?;
        let what = "the document";
        py.detach(|| Self::of(parse_value(value, what)?, what))
    }

    /// The document as a new `dict`.
    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        to_python(py, &self.inner)
    }

    /// The document as JSON text, without a final line break.
    #[pyo3(signature = (indent = Some(2)))]
    fn to_text(&self, indent: Option<usize>) -> PyResult<String> {
        pretty(&self.inner, indent)
    }

    /// Writes the document to a file.
    #[pyo3(signature = (path, *, indent = Some(2), overwrite = false))]
    fn write(&self, py: Python<'_>, path: PathBuf, indent: Option<usize>, overwrite: bool) -> PyResult<()> {
        py.detach(|| write_file(&path, &pretty(&self.inner, indent)?, overwrite))
    }

    /// The structural checks of the engine.
    fn validate(&self, py: Python<'_>) -> Vec<Diagnostic> {
        py.detach(|| validate_component(&self.inner))
            .into_iter()
            .map(Diagnostic::wrap)
            .collect()
    }

    /// The component as a traceable system.
    #[pyo3(signature = (catalogue = None, coatings = None))]
    fn build(
        &self,
        py: Python<'_>,
        catalogue: Option<&Library>,
        coatings: Option<HashMap<String, PyRef<'_, Stack>>>,
    ) -> PyResult<ComponentBuild> {
        let (library, stacks) = catalogues(catalogue, coatings);
        let (system, findings) = py.detach(|| {
            let build = component_rows_with_coatings(&self.inner, &library, &stacks).map_err(error::taffeta)?;
            let system = build.builder().build(&build.catalogue(&library)).map_err(error::seq)?;
            Ok::<_, PyErr>((system, build.findings))
        })?;
        Ok(ComponentBuild {
            system: System::wrap(system),
            findings: findings.iter().map(BuildFinding::wrap).collect(),
        })
    }

    /// `"taffeta.component/1"`.
    #[getter]
    fn format(&self) -> &'static str {
        COMPONENT
    }

    /// The part's name.
    #[getter]
    fn name(&self) -> String {
        self.inner.name.clone()
    }

    /// Its free-text description.
    #[getter]
    fn description(&self) -> Option<String> {
        self.inner.description.clone()
    }

    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!(
            "<ComponentDocument {:?}, {} surfaces>",
            self.inner.name,
            self.inner.surfaces.len()
        )
    }
}

/// A `taffeta.assembly/1` document: placed parts and their joints.
#[pyclass(module = "taffeta", name = "AssemblyDocument", frozen)]
#[derive(Clone)]
pub struct Assembly {
    pub(crate) inner: AssemblyDocument,
    /// Where relative component paths start, when the document came from a file.
    pub(crate) folder: Option<PathBuf>,
}

impl Assembly {
    fn of(document: Document, folder: Option<PathBuf>, what: &str) -> PyResult<Self> {
        match document {
            Document::Assembly(inner) => Ok(Self { inner: *inner, folder }),
            Document::Component(_) => Err(error::format(format!(
                "{what}: `format` must be \"{ASSEMBLY}\", found \"{COMPONENT}\""
            ))),
        }
    }

    /// The components this assembly names, from the given documents and then
    /// from the folder. A missing file is an error only when `required`.
    pub(crate) fn components(
        &self,
        given: &HashMap<String, ComponentDocument>,
        folder: Option<&Path>,
        required: bool,
    ) -> PyResult<HashMap<String, ComponentDocument>> {
        let folder = folder.or(self.folder.as_deref());
        load_components(&self.inner, &|name| given.get(name).cloned().map(Ok), folder, &|file| {
            if !required && !file.exists() {
                return Ok(None);
            }
            read_component_strictly(file)
        })
    }
}

/// The component documents a Python mapping holds.
pub(crate) fn given_components(
    components: Option<HashMap<String, PyRef<'_, Component>>>,
) -> HashMap<String, ComponentDocument> {
    components
        .into_iter()
        .flatten()
        .map(|(name, component)| (name, component.inner.clone()))
        .collect()
}

#[pymethods]
impl Assembly {
    /// Reads an assembly file and remembers its folder.
    #[staticmethod]
    fn from_file(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let what = path.display().to_string();
        py.detach(|| {
            let document = parse_strictly(&read_text(&path)?, &what)?;
            let folder = path.parent().map(Path::to_path_buf);
            Self::of(document, folder, &what)
        })
    }

    /// Reads the text of an assembly document. `folder` is where its relative
    /// component paths start.
    #[staticmethod]
    #[pyo3(signature = (text, folder = None))]
    fn from_text(py: Python<'_>, text: &str, folder: Option<PathBuf>) -> PyResult<Self> {
        let what = "the document";
        py.detach(|| Self::of(parse_strictly(text, what)?, folder, what))
    }

    /// Reads a mapping shaped like the JSON document. `folder` is where its
    /// relative component paths start.
    #[staticmethod]
    #[pyo3(signature = (mapping, folder = None))]
    fn from_dict(py: Python<'_>, mapping: &Bound<'_, PyMapping>, folder: Option<PathBuf>) -> PyResult<Self> {
        let value = mapping_value(mapping.as_any())?;
        let what = "the document";
        py.detach(|| Self::of(parse_value(value, what)?, folder, what))
    }

    /// Where relative component paths start, or `None`.
    #[getter]
    fn folder(&self) -> Option<PathBuf> {
        self.folder.clone()
    }

    /// The document as a new `dict`.
    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        to_python(py, &self.inner)
    }

    /// The document as JSON text, without a final line break.
    #[pyo3(signature = (indent = Some(2)))]
    fn to_text(&self, indent: Option<usize>) -> PyResult<String> {
        pretty(&self.inner, indent)
    }

    /// Writes the assembly to a file. Component files are not written.
    #[pyo3(signature = (path, *, indent = Some(2), overwrite = false))]
    fn write(&self, py: Python<'_>, path: PathBuf, indent: Option<usize>, overwrite: bool) -> PyResult<()> {
        py.detach(|| write_file(&path, &pretty(&self.inner, indent)?, overwrite))
    }

    /// The structural checks and the placement resolver of the engine.
    #[pyo3(signature = (components = None, folder = None))]
    fn validate(
        &self,
        py: Python<'_>,
        components: Option<HashMap<String, PyRef<'_, Component>>>,
        folder: Option<PathBuf>,
    ) -> PyResult<Vec<Diagnostic>> {
        let given = given_components(components);
        let diagnostics = py.detach(|| {
            let components = self.components(&given, folder.as_deref(), false)?;
            Ok::<_, PyErr>(validate_assembly_with(&self.inner, &loader(&components)))
        })?;
        Ok(diagnostics.into_iter().map(Diagnostic::wrap).collect())
    }

    /// The assembly as a traceable system.
    #[pyo3(signature = (components = None, folder = None, catalogue = None, coatings = None))]
    fn build(
        &self,
        py: Python<'_>,
        components: Option<HashMap<String, PyRef<'_, Component>>>,
        folder: Option<PathBuf>,
        catalogue: Option<&Library>,
        coatings: Option<HashMap<String, PyRef<'_, Stack>>>,
    ) -> PyResult<AssemblyBuild> {
        let given = given_components(components);
        let (library, stacks) = catalogues(catalogue, coatings);
        let build = py.detach(|| {
            let components = self.components(&given, folder.as_deref(), true)?;
            assembly_system_with_coatings(&self.inner, &loader(&components), &library, &stacks).map_err(error::taffeta)
        })?;
        Ok(AssemblyBuild {
            system: System::wrap(build.system.clone()),
            findings: build.findings.iter().map(BuildFinding::wrap).collect(),
            faces: build
                .faces
                .iter()
                .map(|face| {
                    face.as_ref()
                        .and_then(|face| Some((face.instance.clone(), face.index?)))
                })
                .collect(),
            placements: to_python(py, &build.placements)?,
            engine: build,
        })
    }

    /// `"taffeta.assembly/1"`.
    #[getter]
    fn format(&self) -> &'static str {
        ASSEMBLY
    }

    /// The assembly's name.
    #[getter]
    fn name(&self) -> String {
        self.inner.name.clone()
    }

    /// Its free-text description.
    #[getter]
    fn description(&self) -> Option<String> {
        self.inner.description.clone()
    }

    /// The names the instances refer to and do not hold inline, each once, in
    /// the order of the instances.
    #[getter]
    fn component_names(&self) -> Vec<String> {
        let mut names: Vec<String> = Vec::new();
        for instance in &self.inner.instances {
            if let ComponentRef::Path { path: name } | ComponentRef::Ref { r#ref: name } = &instance.component
                && !names.contains(name)
            {
                names.push(name.clone());
            }
        }
        names
    }

    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!(
            "<AssemblyDocument {:?}, {} instances, {} interfaces>",
            self.inner.name,
            self.inner.instances.len(),
            self.inner.interfaces.len()
        )
    }
}

fn document_object(py: Python<'_>, document: Document, folder: Option<PathBuf>) -> PyResult<Py<PyAny>> {
    Ok(match document {
        Document::Component(inner) => Py::new(py, Component { inner: *inner })?.into_any(),
        Document::Assembly(inner) => Py::new(py, Assembly { inner: *inner, folder })?.into_any(),
    })
}

/// Reads a file as whichever document its `format` tag names.
#[pyfunction]
fn read_document(py: Python<'_>, path: PathBuf) -> PyResult<Py<PyAny>> {
    let document = py.detach(|| parse_strictly(&read_text(&path)?, &path.display().to_string()))?;
    document_object(py, document, path.parent().map(Path::to_path_buf))
}

/// Reads a text as whichever document its `format` tag names.
#[pyfunction(name = "parse_document")]
fn parse_text(py: Python<'_>, text: &str) -> PyResult<Py<PyAny>> {
    let document = py.detach(|| parse_strictly(text, "the document"))?;
    document_object(py, document, None)
}

// --------------------------------------------------------------------- export

/// The documents one sequential system becomes.
#[pyclass(module = "taffeta", name = "Format1Export", frozen)]
pub struct Export {
    inner: engine::Format1Export,
}

#[pymethods]
impl Export {
    /// The single component, when the design needs no assembly.
    #[getter]
    fn component(&self) -> Option<Component> {
        self.inner.component.clone().map(|inner| Component { inner })
    }

    /// The assembly, when the design has more than one part.
    #[getter]
    fn assembly(&self) -> Option<Assembly> {
        self.inner
            .assembly
            .clone()
            .map(|inner| Assembly { inner, folder: None })
    }

    /// The component files of the assembly, by the name it uses for each.
    #[getter]
    fn components<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let components = PyDict::new(py);
        for named in &self.inner.components {
            let document = Component {
                inner: named.document.clone(),
            };
            components.set_item(&named.file, Py::new(py, document)?)?;
        }
        Ok(components)
    }

    /// What the export approximated or could not express.
    #[getter]
    fn findings(&self) -> Vec<String> {
        self.inner.findings.clone()
    }

    /// The structural checks a loader runs. Raises for an error.
    fn validate(&self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| self.inner.validate()).map_err(error::taffeta)
    }

    /// Writes the main document as `folder/file_name` and the component files
    /// beside it, where the assembly's paths point. All targets are checked
    /// before the first is written. Returns the paths, the main one first.
    #[pyo3(signature = (folder, file_name, *, overwrite = false, indent = Some(2)))]
    fn write(
        &self,
        py: Python<'_>,
        folder: PathBuf,
        file_name: &str,
        overwrite: bool,
        indent: Option<usize>,
    ) -> PyResult<Vec<PathBuf>> {
        py.detach(|| {
            let main = match (&self.inner.component, &self.inner.assembly) {
                (Some(component), _) => pretty(component, indent)?,
                (None, Some(assembly)) => pretty(assembly, indent)?,
                (None, None) => return Err(error::format("the export holds no document")),
            };
            inside(file_name)?;
            let mut files = vec![(folder.join(file_name), main)];
            for named in &self.inner.components {
                inside(&named.file)?;
                files.push((folder.join(&named.file), pretty(&named.document, indent)?));
            }
            for (index, (path, _)) in files.iter().enumerate() {
                if files[..index].iter().any(|(other, _)| other == path) {
                    return Err(PyValueError::new_err(format!(
                        "{}: two documents would be written to this file",
                        path.display()
                    )));
                }
                if path.is_dir() {
                    return Err(error::format(format!("{}: is a directory", path.display())));
                }
                if !overwrite && path.exists() {
                    return Err(exists(path));
                }
            }
            for (path, _) in &files {
                if let Some(parent) = path.parent() {
                    std::fs::create_dir_all(parent)
                        .map_err(|error| error::format(format!("{}: {error}", parent.display())))?;
                }
            }
            // The main document goes last, so it never names a file not there.
            for (path, text) in files.iter().rev() {
                write_file(path, text, overwrite)?;
            }
            Ok(files.into_iter().map(|(path, _)| path).collect())
        })
    }

    fn __repr__(&self) -> String {
        let kind = if self.inner.assembly.is_some() {
            "assembly"
        } else {
            "component"
        };
        format!(
            "<Format1Export {kind}, {} component files, {} findings>",
            self.inner.components.len(),
            self.inner.findings.len()
        )
    }
}

/// Writes a built sequential system as Format 1 documents.
///
/// Glasses are named when the system was built with `catalogue`, or with the
/// presets when it is left out. Other materials are written with their numbers.
#[pyfunction]
#[pyo3(signature = (system, name, catalogue = None, description = None, meta = None,
                    reference_wavelength_nm = None, meta_on_components = false))]
#[allow(clippy::too_many_arguments)] // one keyword per engine field
fn export_system(
    py: Python<'_>,
    system: &System,
    name: String,
    catalogue: Option<&Library>,
    description: Option<String>,
    meta: Option<&Bound<'_, PyMapping>>,
    reference_wavelength_nm: Option<f64>,
    meta_on_components: bool,
) -> PyResult<Export> {
    let meta = match meta {
        None => None,
        Some(meta) => match json_value(meta.as_any(), &mut vec![Step::Key("meta".into())], 0)? {
            Value::Object(map) => Some(map),
            _ => return Err(error::format("meta must be a mapping")),
        },
    };
    if reference_wavelength_nm.is_some_and(|value| !value.is_finite()) {
        return Err(error::format("reference_wavelength_nm is not a JSON number"));
    }
    let library = catalogue.map_or_else(shared_presets, Library::inner_clone);
    let options = engine::ExportOptions {
        name,
        description,
        meta,
        reference_wavelength_nm,
        meta_on_components,
    };
    let system = system.inner().clone();
    let inner = py
        .detach(|| engine::export_system(&system, &library, &options))
        .map_err(error::taffeta)?;
    Ok(Export { inner })
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class` or `add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Diagnostic>()?;
    m.add_class::<BuildFinding>()?;
    m.add_class::<ComponentBuild>()?;
    m.add_class::<AssemblyBuild>()?;
    m.add_class::<Component>()?;
    m.add_class::<Assembly>()?;
    m.add_class::<Export>()?;
    m.add_function(wrap_pyfunction!(read_document, m)?)?;
    m.add_function(wrap_pyfunction!(parse_text, m)?)?;
    m.add_function(wrap_pyfunction!(export_system, m)?)?;
    Ok(())
}
