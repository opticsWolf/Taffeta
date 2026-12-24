//! Binary STL of the solids, in millimetres.
//!
//! STL is for mechanical work, so it holds only what can be made: each lens and
//! each waveguide plate, as a closed shell wound outwards. Two cemented lenses
//! are two shells that touch.
//!
//! A mirror, the stop, the image, a detector, a grating region, a facet and a
//! prism face are surfaces without a thickness. They belong to no solid and are
//! left out, as is cement: the filled gap between two parts, and a thin layer
//! that a part states between two of its lenses. [`Stl::skipped`] names them.
//!
//! STL has no field for the unit. The numbers are millimetres, as the header
//! says. They are stored as `f32`, which rounds a coordinate by less than 6e-8
//! of its size: 6e-6 mm at 100 mm from the origin.

use std::collections::HashMap;

use taffeta_core::Vec3;

use crate::error::{Error, Result};
use crate::mesh::{Mesh, Vertex};
use crate::model::{Item, Model, role_name};

/// An STL file and what it holds.
#[derive(Debug, Clone)]
pub struct Stl {
    /// The file.
    pub bytes: Vec<u8>,
    /// The solids in it, in order.
    pub solids: Vec<String>,
    /// What was left out, with the reason.
    pub skipped: Vec<(String, String)>,
}

impl Stl {
    /// Writes the solids of a model, with its meshes as they are; see
    /// [`Model::within`] for a mesh with a stated error.
    ///
    /// With `only`, just the solids of that name are written.
    ///
    /// # Errors
    /// [`Error::Invalid`] when there is no solid to write, when the faces of one
    /// cross, or when its shell is not closed.
    pub fn new(model: &Model, only: Option<&str>) -> Result<Self> {
        let mut solids = Vec::new();
        let mut skipped = Vec::new();
        let mut triangles = Vec::new();
        for item in &model.items {
            let name = &item.element.name;
            if only.is_some_and(|only| only != name) {
                continue;
            }
            if !Model::is_part(item) {
                let reason = if item.joint {
                    "the filled gap between two parts".to_owned()
                } else if item.cement {
                    "a layer of cement between two lenses".to_owned()
                } else {
                    format!("{}: a surface without a thickness", role_name(item.element.role))
                };
                skipped.push((name.clone(), reason));
                continue;
            }
            triangles.extend(shell(item)?);
            solids.push(name.clone());
        }
        if solids.is_empty() {
            return Err(Error::Invalid(match only {
                Some(name) => format!("there is no solid named {name:?} to write as STL"),
                None => "the system has no solid to write as STL: no lens and no plate".into(),
            }));
        }
        let count = u32::try_from(triangles.len())
            .map_err(|_| Error::Invalid("the model has too many triangles for STL".into()))?;
        let mut bytes = Vec::with_capacity(84 + 50 * triangles.len());
        // A text file starts with "solid", so the header must not.
        bytes.extend(format!("{:<80}", "Taffeta binary STL, millimetres").into_bytes());
        bytes.extend(count.to_le_bytes());
        for corners in triangles {
            let [a, b, c] = corners.map(|p| Vec3::from(p.map(f64::from)));
            let normal = (b - a).cross(&(c - a)).try_normalize(0.0).unwrap_or_else(Vec3::zeros);
            for value in [normal.x as f32, normal.y as f32, normal.z as f32]
                .into_iter()
                .chain(corners.into_iter().flatten())
            {
                bytes.extend(value.to_le_bytes());
            }
            bytes.extend([0; 2]);
        }
        Ok(Self { bytes, solids, skipped })
    }
}

/// The triangles of one solid as they are stored.
fn shell(item: &Item) -> Result<Vec<[[f32; 3]; 3]>> {
    let element = &item.element;
    let refuse = |why: &str| Error::Invalid(format!("{} cannot be written as STL: {why}", element.name));
    if let [front, back, ..] = element.surfaces.as_slice() {
        let step = back.surface.frame.origin() - front.surface.frame.origin();
        if step.norm() < 1e-12 {
            return Err(refuse("it has no thickness"));
        }
        if element.faces_cross() {
            return Err(refuse("its two faces cross"));
        }
    }
    // Points that fall together in f32 become one, and a triangle that loses a
    // corner goes. Its neighbours then meet at the edge it leaves.
    let mut points = Vec::new();
    let mut index = HashMap::new();
    let mut of = Vec::with_capacity(element.mesh.vertices.len());
    for vertex in &element.mesh.vertices {
        // Adding zero turns -0 into 0.
        let p: [f32; 3] = vertex.position.map(|v| v as f32 + 0.0).into();
        if !p.iter().all(|v| v.is_finite()) {
            return Err(refuse("a coordinate does not fit into STL's f32"));
        }
        of.push(*index.entry(p.map(f32::to_bits)).or_insert_with(|| {
            points.push(p);
            points.len() as u32 - 1
        }));
    }
    let triangles: Vec<[u32; 3]> = element
        .mesh
        .triangles
        .iter()
        .map(|t| t.map(|i| of[i as usize]))
        .filter(|[a, b, c]| a != b && b != c && c != a)
        .collect();
    let stored = Mesh {
        vertices: points
            .iter()
            .map(|p| Vertex {
                position: Vec3::from(p.map(f64::from)),
                normal: Vec3::z(),
            })
            .collect(),
        triangles,
        ..Mesh::default()
    };
    if !stored.is_closed() {
        return Err(refuse("its shell is not closed"));
    }
    if stored.signed_volume_mm3() <= 0.0 {
        return Err(refuse("its shell encloses no volume"));
    }
    Ok(stored.triangles.iter().map(|t| t.map(|i| points[i as usize])).collect())
}
