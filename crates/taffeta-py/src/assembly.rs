//! Compound prisms: convex solids joined at declared faces.
//!
//! `AssemblyBuilder` takes finished prisms and polyhedra and a list of joints,
//! and merges them into one scene. A contact joint (cemented or coated) becomes
//! one surface, and an air gap keeps both faces.
//!
//! Nothing is re-derived here: the joint checks, the surface order and the
//! error messages are `taffeta-waveguide`'s.

use pyo3::exceptions::PyIndexError;
use pyo3::prelude::*;

use taffeta::core::Vec3;
use taffeta::core::coating::CoatingSide as SeqCoatingSide;
use taffeta::waveguide::assembly::{
    Assembly as SeqAssembly, AssemblyBuilder as SeqAssemblyBuilder, FaceRef as SeqFaceRef, Joint as SeqJoint, PartFace,
};
use taffeta::waveguide::scene::Scene;
use taffeta::waveguide::solid::{
    HalfSpace as SeqHalfSpace, Polyhedron as SeqPolyhedron, PolyhedronBuilder as SeqPolyhedronBuilder,
};

use crate::coatings::{Coat, CoatingSide};
use crate::error;
use crate::materials::Material;
use crate::prism::{Pentaprism, Prism, RoofPrism};
use crate::waveguide::{Detector, Wall};

/// A point or direction from a Python triple.
fn vec3(value: (f64, f64, f64)) -> Vec3 {
    Vec3::new(value.0, value.1, value.2)
}

/// One face of a solid given as a plane: the solid is on the side the normal
/// points away from.
#[pyclass(module = "taffeta", name = "HalfSpace", frozen)]
#[derive(Clone)]
pub struct HalfSpace {
    /// The engine's half-space.
    inner: SeqHalfSpace,
}

#[pymethods]
impl HalfSpace {
    /// The half-space `normal · x <= offset`, mm, with the face on the plane.
    ///
    /// `behaviour` is polished by default. `name` labels the face.
    #[new]
    #[pyo3(signature = (normal, offset, behaviour = None, name = None))]
    fn new(normal: (f64, f64, f64), offset: f64, behaviour: Option<&Wall>, name: Option<&str>) -> PyResult<Self> {
        let behaviour = behaviour.map_or(taffeta::waveguide::plate::WallBehaviour::Polished, Wall::inner);
        let inner = SeqHalfSpace::new(vec3(normal), offset, behaviour).map_err(error::parameter)?;
        Ok(Self {
            inner: match name {
                Some(name) => inner.named(name),
                None => inner,
            },
        })
    }
}

/// Builds a `Polyhedron` from vertices and face loops, or from half-spaces.
#[pyclass(module = "taffeta", name = "PolyhedronBuilder", frozen)]
#[derive(Clone)]
pub struct PolyhedronBuilder {
    /// The engine's builder.
    inner: SeqPolyhedronBuilder,
}

#[pymethods]
impl PolyhedronBuilder {
    /// A solid of `material` in `ambient`, with no faces yet.
    #[new]
    fn new(material: &Material, ambient: &Material) -> Self {
        Self {
            inner: SeqPolyhedronBuilder::new(material.handle(), ambient.handle()),
        }
    }

    /// The solid that the half-spaces enclose, one face each.
    #[staticmethod]
    fn from_half_spaces(material: &Material, ambient: &Material, spaces: Vec<PyRef<'_, HalfSpace>>) -> PyResult<Self> {
        let spaces = spaces.iter().map(|space| space.inner.clone()).collect();
        SeqPolyhedronBuilder::from_half_spaces(material.handle(), ambient.handle(), spaces)
            .map(|inner| Self { inner })
            .map_err(error::parameter)
    }

    /// A builder with these shared corners, mm.
    fn vertices(&self, vertices: Vec<(f64, f64, f64)>) -> Self {
        Self {
            inner: self.inner.clone().vertices(vertices.into_iter().map(vec3).collect()),
        }
    }

    /// A builder with one more face: corner indices, counter-clockwise seen
    /// from outside.
    #[pyo3(signature = (loop_indices, behaviour = None))]
    fn face(&self, loop_indices: Vec<usize>, behaviour: Option<&Wall>) -> PyResult<Self> {
        let behaviour = behaviour.map_or(taffeta::waveguide::plate::WallBehaviour::Polished, Wall::inner);
        self.inner
            .clone()
            .face(loop_indices, behaviour)
            .map(|inner| Self { inner })
            .map_err(error::parameter)
    }

    /// A builder whose last face carries `label`.
    fn named_face(&self, label: &str) -> PyResult<Self> {
        self.inner
            .clone()
            .named_face(label)
            .map(|inner| Self { inner })
            .map_err(error::parameter)
    }

    /// A builder whose surfaces are named after `name`.
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
    }

    /// Builds the solid.
    fn build(&self) -> PyResult<Polyhedron> {
        self.inner
            .clone()
            .build()
            .map(|inner| Polyhedron { inner })
            .map_err(error::parameter)
    }
}

/// A convex solid of plane faces in a scene.
#[pyclass(module = "taffeta", name = "Polyhedron")]
pub struct Polyhedron {
    /// The engine's solid, which owns the scene.
    inner: SeqPolyhedron,
}

impl Polyhedron {
    /// The scene the solid owns.
    pub(crate) fn scene(&self) -> &Scene {
        &self.inner.scene
    }
}

#[pymethods]
impl Polyhedron {
    /// Surface ids of the faces, in build order.
    #[getter]
    fn faces(&self) -> Vec<usize> {
        self.inner.faces().to_vec()
    }

    /// The surface id of one face.
    fn face(&self, index: usize) -> PyResult<usize> {
        self.inner.face(index).ok_or_else(|| {
            PyIndexError::new_err(format!(
                "face {index} of a {}-face solid is out of range",
                self.inner.faces().len()
            ))
        })
    }

    /// The corners, mm.
    #[getter]
    fn vertices(&self) -> Vec<(f64, f64, f64)> {
        self.inner.vertices().iter().map(|v| (v.x, v.y, v.z)).collect()
    }

    /// The corner indices of one face, or `None`.
    fn face_vertices(&self, index: usize) -> Option<Vec<usize>> {
        self.inner.face_loop(index).map(<[usize]>::to_vec)
    }

    /// The surface id of the face with this label, or `None`.
    fn surface_named(&self, label: &str) -> Option<usize> {
        self.inner.surface_named(label)
    }

    /// The volume in mm³.
    #[getter]
    fn volume_mm3(&self) -> f64 {
        self.inner.volume_mm3()
    }

    /// Adds a detector to the scene and returns its surface id.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene.push(surface))
    }

    /// The number of surfaces in the scene.
    fn __len__(&self) -> usize {
        self.inner.scene.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<Polyhedron {} faces, {:.3} mm³, {} surfaces>",
            self.inner.faces().len(),
            self.inner.volume_mm3(),
            self.inner.scene.len()
        )
    }
}

/// One face of one part, by the order the parts were added in.
#[pyclass(module = "taffeta", name = "FaceRef", frozen, eq, hash, from_py_object)]
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct FaceRef {
    /// The engine's reference.
    inner: SeqFaceRef,
}

#[pymethods]
impl FaceRef {
    /// Face `index` of part `part`, both counted from 0.
    #[new]
    fn new(part: usize, index: usize) -> Self {
        Self {
            inner: SeqFaceRef::new(part, index),
        }
    }

    /// The `-z` end of the prism `part`.
    #[staticmethod]
    fn end_minus(part: usize) -> Self {
        Self {
            inner: SeqFaceRef::end_minus(part),
        }
    }

    /// The `+z` end of the prism `part`.
    #[staticmethod]
    fn end_plus(part: usize) -> Self {
        Self {
            inner: SeqFaceRef::end_plus(part),
        }
    }

    /// The part's index.
    #[getter]
    fn part(&self) -> usize {
        self.inner.part
    }

    /// The face index, or `None` for an end.
    #[getter]
    fn index(&self) -> Option<usize> {
        match self.inner.face {
            PartFace::Index(index) => Some(index),
            PartFace::EndMinus | PartFace::EndPlus => None,
        }
    }

    /// `"minus"` or `"plus"` for an end, else `None`.
    #[getter]
    fn end(&self) -> Option<&'static str> {
        match self.inner.face {
            PartFace::Index(_) => None,
            PartFace::EndMinus => Some("minus"),
            PartFace::EndPlus => Some("plus"),
        }
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        match self.inner.face {
            PartFace::Index(index) => format!("FaceRef({}, {index})", self.inner.part),
            PartFace::EndMinus => format!("FaceRef.end_minus({})", self.inner.part),
            PartFace::EndPlus => format!("FaceRef.end_plus({})", self.inner.part),
        }
    }
}

/// Two faces that meet, and how.
#[pyclass(module = "taffeta", name = "Joint", frozen)]
#[derive(Clone)]
pub struct Joint {
    /// The engine's joint.
    inner: SeqJoint,
}

#[pymethods]
impl Joint {
    /// A bare interface between the two solids.
    #[staticmethod]
    fn cemented(first: FaceRef, second: FaceRef) -> Self {
        Self {
            inner: SeqJoint::cemented(first.inner, second.inner),
        }
    }

    /// One interface with a coating, listed from `side`.
    ///
    /// `CoatingSide.front()`, the default, is the first part's side.
    #[staticmethod]
    #[pyo3(signature = (first, second, coating, side = None))]
    fn coated(first: FaceRef, second: FaceRef, coating: &Coat, side: Option<&CoatingSide>) -> Self {
        let side = side.map_or(SeqCoatingSide::Front, CoatingSide::engine);
        Self {
            inner: SeqJoint::coated(first.inner, second.inner, side, coating.engine()),
        }
    }

    /// Two separate faces `gap_mm` apart along the first face's normal.
    #[staticmethod]
    fn air_gap(first: FaceRef, second: FaceRef, gap_mm: f64) -> Self {
        Self {
            inner: SeqJoint::air_gap(first.inner, second.inner, gap_mm),
        }
    }

    /// The joint with this surface name. An air gap has no surface of its own.
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
    }
}

/// Merges caller-positioned convex parts into one scene.
#[pyclass(module = "taffeta", name = "AssemblyBuilder", frozen)]
#[derive(Clone, Default)]
pub struct AssemblyBuilder {
    /// The engine's builder.
    inner: SeqAssemblyBuilder,
}

#[pymethods]
impl AssemblyBuilder {
    /// An assembly with no parts yet.
    #[new]
    fn new() -> Self {
        Self::default()
    }

    /// A builder with one more part: a `Prism` or a `Pentaprism`, where it
    /// stands.
    fn prism(&self, name: &str, prism: &Bound<'_, PyAny>) -> PyResult<Self> {
        let builder = self.inner.clone();
        let added = if let Ok(prism) = prism.extract::<PyRef<'_, Prism>>() {
            builder.prism(name, prism.engine())
        } else if let Ok(pentaprism) = prism.extract::<PyRef<'_, Pentaprism>>() {
            builder.prism(name, pentaprism.engine())
        } else {
            return Err(error::argument("expected a Prism or a Pentaprism"));
        };
        added.map(|inner| Self { inner }).map_err(error::parameter)
    }

    /// A builder with one more part: a `Polyhedron` or a `RoofPrism`, where it
    /// stands.
    fn polyhedron(&self, name: &str, solid: &Bound<'_, PyAny>) -> PyResult<Self> {
        let builder = self.inner.clone();
        let added = if let Ok(solid) = solid.extract::<PyRef<'_, Polyhedron>>() {
            builder.polyhedron(name, &solid.inner)
        } else if let Ok(roof) = solid.extract::<PyRef<'_, RoofPrism>>() {
            builder.polyhedron(name, roof.engine())
        } else {
            return Err(error::argument("expected a Polyhedron or a RoofPrism"));
        };
        added.map(|inner| Self { inner }).map_err(error::parameter)
    }

    /// A builder with one more joint. `build` checks it.
    fn joint(&self, joint: &Joint) -> Self {
        Self {
            inner: self.inner.clone().joint(joint.inner.clone()),
        }
    }

    /// Checks every joint and builds the scene.
    fn build(&self) -> PyResult<Assembly> {
        self.inner
            .clone()
            .build()
            .map(|inner| Assembly { inner })
            .map_err(error::parameter)
    }
}

/// One part of a built `Assembly`, with its surface ids in the scene.
#[pyclass(module = "taffeta", name = "AssembledPart", frozen, get_all)]
#[derive(Clone)]
pub struct AssembledPart {
    /// The part's name.
    name: String,
    /// The surface at each indexed face.
    faces: Vec<usize>,
    /// The indexed faces this part owns.
    owned_faces: Vec<usize>,
    /// A prism's two ends.
    ends: Option<(usize, usize)>,
}

#[pymethods]
impl AssembledPart {
    fn __repr__(&self) -> String {
        format!("<AssembledPart {:?}, {} faces>", self.name, self.faces.len())
    }
}

/// Convex parts merged into one traceable scene.
#[pyclass(module = "taffeta", name = "Assembly")]
pub struct Assembly {
    /// The engine's assembly, which owns the scene.
    inner: SeqAssembly,
}

impl Assembly {
    /// The scene the assembly owns.
    pub(crate) fn scene(&self) -> &Scene {
        &self.inner.scene
    }
}

#[pymethods]
impl Assembly {
    /// The parts, in the order they were added.
    #[getter]
    fn parts(&self) -> Vec<AssembledPart> {
        self.inner
            .parts()
            .iter()
            .map(|part| AssembledPart {
                name: part.name().to_string(),
                faces: part.faces().to_vec(),
                owned_faces: part.owned_faces().collect(),
                ends: part.ends().map(|ends| (ends[0], ends[1])),
            })
            .collect()
    }

    /// The surface ids of each joint's two faces.
    ///
    /// They are equal for a contact joint and differ for an air gap.
    #[getter]
    fn joints(&self) -> Vec<(usize, usize)> {
        self.inner.joints().iter().map(|pair| (pair[0], pair[1])).collect()
    }

    /// The surface id at a part's face, or `None`.
    fn surface(&self, face: FaceRef) -> Option<usize> {
        self.inner.surface(face.inner)
    }

    /// The name of one surface of the scene.
    fn surface_name(&self, surface: usize) -> PyResult<Option<String>> {
        self.inner
            .scene
            .surface(surface)
            .map(|found| found.name.clone())
            .ok_or_else(|| {
                PyIndexError::new_err(format!(
                    "surface {surface} of a {}-surface scene is out of range",
                    self.inner.scene.len()
                ))
            })
    }

    /// Adds a detector to the scene and returns its surface id.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene.push(surface))
    }

    /// The number of surfaces in the scene.
    fn __len__(&self) -> usize {
        self.inner.scene.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<Assembly {} parts, {} joints, {} surfaces>",
            self.inner.parts().len(),
            self.inner.joints().len(),
            self.inner.scene.len()
        )
    }
}

/// Registers the module's classes.
///
/// # Errors
/// Propagates a failed `add_class`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<HalfSpace>()?;
    m.add_class::<PolyhedronBuilder>()?;
    m.add_class::<Polyhedron>()?;
    m.add_class::<FaceRef>()?;
    m.add_class::<Joint>()?;
    m.add_class::<AssemblyBuilder>()?;
    m.add_class::<AssembledPart>()?;
    m.add_class::<Assembly>()?;
    Ok(())
}
