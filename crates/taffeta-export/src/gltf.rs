//! GLB and glTF 2.0.
//!
//! # Units and axes
//!
//! glTF uses metres and `+Y` up in a right-handed system. Taffeta uses
//! millimetres in a right-handed system with `+y` up and the light along `+z`.
//! The axes are therefore the same, and only the scale changes: every length is
//! multiplied by 0.001. The factor is applied to the vertices and to the node
//! translations, so no node carries a scale.
//!
//! glTF stores vertices as `f32`. Each element's vertices are written in the
//! frame of its first surface, which keeps the numbers small: the rounding is
//! below 1e-7 of the element's size. Rays are written in world coordinates.
//!
//! # Structure
//!
//! The root node has the name of the system. Under it are its elements, or for an
//! assembly one node for each instance with the elements under that. Each node's
//! transform is the frame of what it stands for, relative to its parent.
//!
//! # Materials
//!
//! Solids use `KHR_materials_transmission` and `KHR_materials_ior`, with the index
//! of the glass at the d line. Rays are `LINES` with a colour for each vertex and
//! `KHR_materials_unlit`.

use std::collections::BTreeMap;

use nalgebra::{Rotation3, UnitQuaternion};
use serde_json::{Map, Value, json};
use taffeta_core::material::lines;
use taffeta_core::{Frame, Vec3};

use crate::error::{Error, Result};
use crate::mesh::Mesh;
use crate::model::Model;
use crate::rays::{RayColor, RaySegment};
use crate::scene::{Element, Role};

/// Metres in a millimetre.
const METRE: f64 = 1e-3;
/// The most ray segments of a waveguide trace that are written, strongest first.
pub const MAX_WAVEGUIDE_SEGMENTS: usize = 50_000;

const FLOAT: u32 = 5126;
const UNSIGNED_INT: u32 = 5125;
const ARRAY_BUFFER: u32 = 34962;
const ELEMENT_ARRAY_BUFFER: u32 = 34963;
const LINES: u32 = 1;
const TRIANGLES: u32 = 4;

/// A glTF document and its binary buffer.
#[derive(Debug, Clone)]
pub struct Gltf {
    root: Value,
    /// The vertices and indices.
    pub bin: Vec<u8>,
}

impl Gltf {
    /// Builds the document from a model, with its meshes as they are.
    ///
    /// # Errors
    /// [`Error::Invalid`] when a number does not fit into glTF's `f32`.
    pub fn new(model: &Model) -> Result<Self> {
        let mut writer = Writer::default();
        let mut top = Vec::new();
        let mut in_part = vec![Vec::new(); model.parts.len()];
        for item in &model.items {
            let element = &item.element;
            let Some(face) = element.surfaces.first() else {
                continue;
            };
            let frame = face.surface.frame;
            let mesh = writer.element(element, &frame)?;
            match item.part {
                Some(part) => {
                    let parent = model.document_frame.then(&model.parts[part].frame);
                    let node = writer.node(&element.name, &parent.inverse().then(&frame), Some(mesh), &[])?;
                    in_part[part].push(node);
                }
                None => top.push(writer.node(&element.name, &frame, Some(mesh), &[])?),
            }
        }
        let mut instances = Vec::new();
        for (part, children) in model.parts.iter().zip(&in_part) {
            instances.push(writer.node(&part.name, &part.frame, None, children)?);
        }
        if !instances.is_empty() {
            top.push(writer.node("Parts", &model.document_frame, None, &instances)?);
        }
        let rays = writer.rays(model)?;
        if !rays.is_empty() {
            top.push(writer.node("Rays", &Frame::identity(), None, &rays)?);
        }
        let root = writer.node(&model.name, &Frame::identity(), None, &top)?;
        Ok(writer.finish(&model.name, root))
    }

    /// The document as text, for a buffer in the file `uri` beside it.
    #[must_use]
    pub fn json(&self, uri: &str) -> String {
        let mut root = self.root.clone();
        root["buffers"][0]["uri"] = percent_encoded(uri).into();
        format!("{root:#}\n")
    }

    /// The document and its buffer in one `.glb` file.
    ///
    /// # Errors
    /// [`Error::Invalid`] when the file would pass the 4 GB of the format.
    pub fn glb(&self) -> Result<Vec<u8>> {
        let mut text = self.root.to_string().into_bytes();
        text.resize(text.len().next_multiple_of(4), b' ');
        let mut bin = self.bin.clone();
        bin.resize(bin.len().next_multiple_of(4), 0);
        let length = |n: usize| u32::try_from(n).map_err(|_| Error::Invalid("the model is too large for GLB".into()));
        let mut out = Vec::with_capacity(28 + text.len() + bin.len());
        out.extend(b"glTF");
        out.extend(2_u32.to_le_bytes());
        out.extend(length(28 + text.len() + bin.len())?.to_le_bytes());
        for (kind, chunk) in [(b"JSON", &text), (b"BIN\0", &bin)] {
            out.extend(length(chunk.len())?.to_le_bytes());
            out.extend(kind);
            out.extend(chunk);
        }
        Ok(out)
    }
}

/// Escapes a file name for use as a relative URI.
fn percent_encoded(name: &str) -> String {
    name.bytes()
        .map(|byte| match byte {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'.' | b'_' | b'~' => char::from(byte).to_string(),
            _ => format!("%{byte:02X}"),
        })
        .collect()
}

/// Decodes a gamma-encoded sRGB channel, as glTF colours are linear.
fn linear(channel: f32) -> f32 {
    if channel <= 0.04045 {
        channel / 12.92
    } else {
        ((channel + 0.055) / 1.055).powf(2.4)
    }
}

#[derive(Default)]
struct Writer {
    bin: Vec<u8>,
    views: Vec<Value>,
    accessors: Vec<Value>,
    materials: Vec<Value>,
    /// Material indices by their text, so that equal ones are written once.
    known: BTreeMap<String, usize>,
    meshes: Vec<Value>,
    nodes: Vec<Value>,
    extensions: std::collections::BTreeSet<&'static str>,
}

impl Writer {
    fn view(&mut self, target: u32, data: impl Iterator<Item = [u8; 4]>) -> usize {
        let start = self.bin.len();
        self.bin.extend(data.flatten());
        self.views.push(json!({
            "buffer": 0, "byteOffset": start, "byteLength": self.bin.len() - start, "target": target,
        }));
        self.views.len() - 1
    }

    /// Three floats for each vertex, with their bounds.
    fn vectors(&mut self, data: &[[f32; 3]]) -> Result<usize> {
        if data.iter().flatten().any(|value| !value.is_finite()) {
            return Err(Error::Invalid("a coordinate does not fit into glTF".into()));
        }
        let view = self.view(ARRAY_BUFFER, data.iter().flatten().map(|value| value.to_le_bytes()));
        let bound = |pick: fn(f32, f32) -> f32, start: f32| -> Vec<f32> {
            (0..3)
                .map(|axis| data.iter().map(|v| v[axis]).fold(start, pick))
                .collect()
        };
        self.accessors.push(json!({
            "bufferView": view, "componentType": FLOAT, "count": data.len(), "type": "VEC3",
            "min": bound(f32::min, f32::INFINITY), "max": bound(f32::max, f32::NEG_INFINITY),
        }));
        Ok(self.accessors.len() - 1)
    }

    fn indices(&mut self, triangles: &[[u32; 3]]) -> usize {
        let view = self.view(
            ELEMENT_ARRAY_BUFFER,
            triangles.iter().flatten().map(|index| index.to_le_bytes()),
        );
        self.accessors.push(json!({
            "bufferView": view, "componentType": UNSIGNED_INT, "count": triangles.len() * 3, "type": "SCALAR",
        }));
        self.accessors.len() - 1
    }

    fn material(&mut self, material: Value) -> usize {
        let next = self.materials.len();
        let index = *self.known.entry(material.to_string()).or_insert(next);
        if index == next {
            self.materials.push(material);
        }
        index
    }

    fn element_material(&mut self, element: &Element) -> usize {
        if element.is_solid() {
            let glass = &element.surfaces[0].material;
            let index = glass.n(lines::D);
            let mut extensions = Map::new();
            self.extensions.insert("KHR_materials_transmission");
            extensions.insert(
                "KHR_materials_transmission".into(),
                json!({ "transmissionFactor": 1.0 }),
            );
            // The extension allows no index below 1.
            if index.is_finite() && index >= 1.0 {
                self.extensions.insert("KHR_materials_ior");
                extensions.insert("KHR_materials_ior".into(), json!({ "ior": index }));
            }
            return self.material(json!({
                "name": glass.name(),
                "pbrMetallicRoughness": { "metallicFactor": 0.0, "roughnessFactor": 0.0 },
                "extensions": extensions,
            }));
        }
        let [r, g, b, a] = element.color;
        let metal = element.role == Role::Mirror;
        let mut material = json!({
            "name": crate::model::role_name(element.role),
            "doubleSided": true,
            "pbrMetallicRoughness": {
                "baseColorFactor": [r, g, b, a],
                "metallicFactor": if metal { 1.0 } else { 0.0 },
                "roughnessFactor": if metal { 0.1 } else { 0.6 },
            },
        });
        if a < 1.0 {
            material["alphaMode"] = "BLEND".into();
        }
        self.material(material)
    }

    fn element(&mut self, element: &Element, frame: &Frame) -> Result<usize> {
        let (positions, normals, triangles) = shaded(&element.mesh, frame);
        let primitive = json!({
            "attributes": { "POSITION": self.vectors(&positions)?, "NORMAL": self.vectors(&normals)? },
            "indices": self.indices(&triangles),
            "material": self.element_material(element),
            "mode": TRIANGLES,
        });
        self.meshes
            .push(json!({ "name": element.name, "primitives": [primitive] }));
        Ok(self.meshes.len() - 1)
    }

    /// One mesh of lines for each field and wavelength, or one for a waveguide,
    /// where the colour shows the energy.
    fn rays(&mut self, model: &Model) -> Result<Vec<usize>> {
        let rays = &model.rays;
        let mut groups: Vec<(String, Vec<RaySegment>)> = Vec::new();
        if rays.waveguide {
            let all = vec![true; rays.wavelengths_nm.len()];
            let segments = rays.segments(&[true], &all, RayColor::Wavelength, 0.0, MAX_WAVEGUIDE_SEGMENTS);
            groups.push(("Rays by energy".into(), segments));
        } else {
            for group in &rays.groups {
                let nm = rays.wavelengths_nm[group.wavelength];
                let color = crate::rays::shown_color(nm).map(linear);
                let segments = group.paths.iter().flat_map(|path| {
                    path.points
                        .windows(2)
                        .filter(|pair| pair[0] != pair[1])
                        .map(|pair| RaySegment {
                            points: [pair[0], pair[1]],
                            color,
                        })
                });
                groups.push((format!("{}, {nm} nm", rays.fields[group.field]), segments.collect()));
            }
        }
        let mut nodes = Vec::new();
        for (name, segments) in groups {
            if segments.is_empty() {
                continue;
            }
            let points: Vec<_> = segments.iter().flat_map(|s| s.points.map(metres)).collect();
            let colors: Vec<_> = segments
                .iter()
                .flat_map(|s| [s.color.map(|c| c.clamp(0.0, 1.0)); 2])
                .collect();
            self.extensions.insert("KHR_materials_unlit");
            let material = self.material(json!({ "name": "ray", "extensions": { "KHR_materials_unlit": {} } }));
            let primitive = json!({
                "attributes": { "POSITION": self.vectors(&points)?, "COLOR_0": self.vectors(&colors)? },
                "material": material,
                "mode": LINES,
            });
            self.meshes.push(json!({ "name": name, "primitives": [primitive] }));
            let mesh = self.meshes.len() - 1;
            nodes.push(self.node(&name, &Frame::identity(), Some(mesh), &[])?);
        }
        Ok(nodes)
    }

    fn node(&mut self, name: &str, frame: &Frame, mesh: Option<usize>, children: &[usize]) -> Result<usize> {
        let mut node = json!({ "name": name });
        if *frame != Frame::identity() {
            let origin = metres(frame.origin());
            if origin.iter().any(|value| !value.is_finite()) {
                return Err(Error::Invalid(format!(
                    "the position of `{name}` does not fit into glTF"
                )));
            }
            let turn = UnitQuaternion::from_rotation_matrix(&Rotation3::from_matrix_unchecked(frame.rotation_matrix()));
            node["translation"] = json!(origin);
            // The order is x, y, z, w.
            node["rotation"] = json!(turn.coords.map(|value| value as f32).as_slice());
        }
        if let Some(mesh) = mesh {
            node["mesh"] = mesh.into();
        }
        if !children.is_empty() {
            node["children"] = json!(children);
        }
        self.nodes.push(node);
        Ok(self.nodes.len() - 1)
    }

    fn finish(self, name: &str, root: usize) -> Gltf {
        let root = json!({
            "asset": { "version": "2.0", "generator": concat!("taffeta-export ", env!("CARGO_PKG_VERSION")) },
            "extensionsUsed": self.extensions,
            "scene": 0,
            "scenes": [{ "name": name, "nodes": [root] }],
            "nodes": self.nodes,
            "meshes": self.meshes,
            "materials": self.materials,
            "accessors": self.accessors,
            "bufferViews": self.views,
            "buffers": [{ "byteLength": self.bin.len() }],
        });
        Gltf { root, bin: self.bin }
    }
}

fn metres(point: Vec3) -> [f32; 3] {
    (point * METRE).map(|value| value as f32).into()
}

type Shaded = (Vec<[f32; 3]>, Vec<[f32; 3]>, Vec<[u32; 3]>);

/// The vertices of a mesh in `frame` with normals that agree with its winding.
///
/// The faces keep the exact normals of their surfaces. The wall of a solid gets
/// vertices of its own, because its normals are not those of the faces it meets.
fn shaded(mesh: &Mesh, frame: &Frame) -> Shaded {
    let caps = mesh.wall_start.unwrap_or(mesh.triangles.len());
    let face_normal = |t: &[u32; 3]| {
        let [a, b, c] = t.map(|i| mesh.vertices[i as usize].position);
        (b - a).cross(&(c - a))
    };
    let mut toward = vec![Vec3::zeros(); mesh.vertices.len()];
    for t in &mesh.triangles[..caps] {
        for &i in t {
            toward[i as usize] += face_normal(t);
        }
    }
    let unit = |v: Vec3| -> [f32; 3] { frame.to_local_direction(v).normalize().map(|x| x as f32).into() };
    let mut positions: Vec<_> = mesh
        .vertices
        .iter()
        .map(|v| metres(frame.to_local_point(v.position)))
        .collect();
    let mut normals: Vec<_> = mesh
        .vertices
        .iter()
        .zip(&toward)
        .map(|(v, toward)| {
            unit(if v.normal.dot(toward) < 0.0 {
                -v.normal
            } else {
                v.normal
            })
        })
        .collect();
    let mut triangles = mesh.triangles[..caps].to_vec();
    let wall = &mesh.triangles[caps..];
    let mut around: BTreeMap<u32, Vec<Vec3>> = BTreeMap::new();
    for t in wall {
        for &i in t {
            around.entry(i).or_default().push(face_normal(t));
        }
    }
    for t in wall {
        let own = face_normal(t);
        if own.norm() == 0.0 {
            continue;
        }
        let start = positions.len() as u32;
        for &i in t {
            // Smooth around a round rim, but not across a corner.
            let blend: Vec3 = around[&i]
                .iter()
                .filter(|other| other.dot(&own) > 0.8 * other.norm() * own.norm())
                .sum();
            positions.push(positions[i as usize]);
            normals.push(unit(blend));
        }
        triangles.push([start, start + 1, start + 2]);
    }
    (positions, normals, triangles)
}
