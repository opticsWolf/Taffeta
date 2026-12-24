//! Classical prisms: a 2-D section, extruded into a closed solid of plane facets.
//!
//! `PrismSection` is the section on its own — the three classical ones by name
//! (`equilateral`, `right_angle`, `dove`) or any counter-clockwise polygon — and
//! `PrismBuilder` extrudes it along z. The result is a `Prism`, whose scene is a
//! plain `Scene`: it takes a detector and traces exactly as a `Plate` from
//! `SlabBuilder` does, because it is the same construction with a polygon instead
//! of a rectangle. The working faces are `Refractive`, so total internal
//! reflection is the real thing, critical angle and all.
//!
//! Nothing is re-derived here: the section's rules, the face behaviours and the
//! energy ledger are `taffeta-waveguide`'s.

use pyo3::prelude::*;

use taffeta::waveguide::prism::{
    Pentaprism as SeqPentaprism, PentaprismFace as SeqPentaprismFace, Prism as SeqPrism,
    PrismBuilder as SeqPrismBuilder, PrismSection as SeqPrismSection,
};
use taffeta::waveguide::roof::{
    RoofPrism as SeqRoofPrism, RoofedFace as SeqRoofedFace, amici_roof as seq_amici_roof,
    roof_pentaprism as seq_roof_pentaprism,
};
use taffeta::waveguide::scene::Scene;

use crate::error;
use crate::materials::Material;
use crate::waveguide::{Detector, Wall};

/// A closed prism section in the x–y plane, mm.
///
/// The vertices are counter-clockwise and are not repeated at the end: the
/// polygon closes implicitly. The winding is not a style choice — a face's
/// outward normal is `(dy, −dx)` of its edge, which points out of the solid only
/// for a counter-clockwise section — so a clockwise one is a `ValueError`
/// instead of a prism with its media inverted.
#[pyclass(module = "taffeta", name = "PrismSection")]
#[derive(Clone)]
pub struct PrismSection {
    /// The engine's section.
    inner: SeqPrismSection,
}

impl PrismSection {
    /// Wraps a section the engine built.
    fn wrap(inner: SeqPrismSection) -> Self {
        Self { inner }
    }

    /// The engine's section.
    pub(crate) fn engine(&self) -> SeqPrismSection {
        self.inner.clone()
    }
}

#[pymethods]
impl PrismSection {
    /// A section through `vertices`, counter-clockwise and closed implicitly.
    ///
    /// # Errors
    /// `ValueError` if there are fewer than three vertices, a coordinate is not
    /// finite, two consecutive vertices coincide, the first vertex is repeated
    /// at the end, the section is clockwise, or its edges cross.
    #[new]
    fn new(vertices: Vec<(f64, f64)>) -> PyResult<Self> {
        SeqPrismSection::new(vertices).map(Self::wrap).map_err(error::parameter)
    }

    /// The equilateral section: a base of `side_mm` and a 60° apex above its
    /// centre.
    ///
    /// Face 0 is the base, face 1 the edge that rises to the right, face 2 the
    /// edge that rises to the left.
    ///
    /// # Errors
    /// `ValueError` if the side is not positive and finite.
    #[staticmethod]
    fn equilateral(side_mm: f64) -> PyResult<Self> {
        SeqPrismSection::equilateral(side_mm)
            .map(Self::wrap)
            .map_err(error::parameter)
    }

    /// The 45–45–90 section: the right angle at the origin, both legs of
    /// `leg_mm` along `+x` and `+y`, the hypotenuse between their ends.
    ///
    /// Face 0 is the `x` leg, face 1 the hypotenuse, face 2 the `y` leg. A beam
    /// entering face 0 along `+y` meets the hypotenuse at 45° and leaves along
    /// −x: the 90° turn a right-angle prism makes by total internal reflection.
    ///
    /// # Errors
    /// `ValueError` if the leg is not positive and finite.
    #[staticmethod]
    fn right_angle(leg_mm: f64) -> PyResult<Self> {
        SeqPrismSection::right_angle(leg_mm)
            .map(Self::wrap)
            .map_err(error::parameter)
    }

    /// The Dove section: a trapezoid with its long face on `y = 0`, a parallel
    /// face `height_mm` above it, and both ends cut at 45°.
    ///
    /// The long face runs from `x = 0` to `x = bottom_mm` and the short one from
    /// `x = height_mm` to `x = bottom_mm − height_mm`, so face 0 is the long
    /// (reflecting) face, faces 1 and 3 the two 45° ends, and face 2 the short
    /// face. A beam that enters one 45° end parallel to the long face comes out
    /// of the other parallel to where it came from, inverted.
    ///
    /// # Errors
    /// `ValueError` if either size is not positive and finite, or if the bottom
    /// is not longer than twice the height.
    #[staticmethod]
    fn dove(bottom_mm: f64, height_mm: f64) -> PyResult<Self> {
        SeqPrismSection::dove(bottom_mm, height_mm)
            .map(Self::wrap)
            .map_err(error::parameter)
    }

    /// The pentaprism section: five working faces of `face_mm`, with the angles
    /// `90°, 112.5° × 4` and the entrance perpendicular to the exit.
    ///
    /// Face 0 is the entrance, faces 1 and 3 the two reflectors, face 2 the
    /// truncation between them and face 4 the exit. A beam entering face 0
    /// perpendicular leaves face 4 perpendicular, deviated by exactly 90°, after
    /// two reflections at 45°.
    ///
    /// # Errors
    /// `ValueError` if the face is not positive and finite.
    #[staticmethod]
    fn pentaprism(face_mm: f64) -> PyResult<Self> {
        SeqPrismSection::pentaprism(face_mm)
            .map(Self::wrap)
            .map_err(error::parameter)
    }

    /// The vertices, in order, as `(x_mm, y_mm)` pairs.
    #[getter]
    fn vertices(&self) -> Vec<(f64, f64)> {
        self.inner.vertices().to_vec()
    }

    /// The number of side faces, one per edge.
    #[getter]
    fn faces(&self) -> usize {
        self.inner.faces()
    }

    /// The area of the section in mm².
    #[getter]
    fn area_mm2(&self) -> f64 {
        self.inner.area_mm2()
    }

    /// The perimeter of the section in mm: the total width of the working faces
    /// across the extrusion.
    #[getter]
    fn perimeter_mm(&self) -> f64 {
        self.inner.perimeter_mm()
    }

    fn __repr__(&self) -> String {
        format!(
            "<PrismSection {} faces, {:.6} mm², {:.6} mm around>",
            self.inner.faces(),
            self.inner.area_mm2(),
            self.inner.perimeter_mm()
        )
    }
}

/// An extruded prism: a closed solid of plane facets in a scene.
#[pyclass(module = "taffeta", name = "Prism")]
pub struct Prism {
    /// The engine's prism, which owns the scene.
    inner: SeqPrism,
}

#[pymethods]
impl Prism {
    /// Surface ids of the side faces, in section vertex order.
    #[getter]
    fn faces(&self) -> Vec<usize> {
        self.inner.faces().to_vec()
    }

    /// The surface id of one side face.
    ///
    /// # Errors
    /// `IndexError` when the section has no such face.
    fn face(&self, index: usize) -> PyResult<usize> {
        self.inner.face(index).ok_or_else(|| {
            pyo3::exceptions::PyIndexError::new_err(format!(
                "face {index} of a {}-face prism is out of range",
                self.inner.faces().len()
            ))
        })
    }

    /// Surface ids of the two ends: the `−z` end first, the `+z` end second.
    #[getter]
    fn ends(&self) -> (usize, usize) {
        let ends = self.inner.ends();
        (ends[0], ends[1])
    }

    /// The section the prism was built from.
    #[getter]
    fn section(&self) -> PrismSection {
        PrismSection::wrap(self.inner.section().clone())
    }

    /// Half the extrusion length in mm.
    #[getter]
    fn half_length_mm(&self) -> f64 {
        self.inner.half_length_mm()
    }

    /// Adds a detector to the scene and returns its surface id.
    ///
    /// # Errors
    /// `CoreError` for a frame the engine refuses.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene.push(surface))
    }

    /// The number of surfaces in the scene: the side faces, the two ends and any
    /// detector.
    fn __len__(&self) -> usize {
        self.inner.scene.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<Prism {} faces, {} mm long, {} surfaces>",
            self.inner.faces().len(),
            2.0 * self.inner.half_length_mm(),
            self.inner.scene.len()
        )
    }
}

impl Prism {
    /// The engine's prism, for an assembly.
    pub(crate) fn engine(&self) -> &SeqPrism {
        &self.inner
    }

    /// The scene the prism owns.
    pub(crate) fn scene(&self) -> &Scene {
        &self.inner.scene
    }
}

/// Builds a `Prism` from a section, a material and an ambient.
#[pyclass(module = "taffeta", name = "PrismBuilder")]
#[derive(Clone)]
pub struct PrismBuilder {
    /// The engine's builder.
    inner: SeqPrismBuilder,
}

#[pymethods]
impl PrismBuilder {
    /// A prism of `section` in `ambient`, extruded 20 mm along z.
    ///
    /// The default extrusion suits a study aimed at a section a few tens of
    /// millimetres across; `length_mm` sets the one a beam actually needs.
    #[new]
    fn new(prism_material: &Material, ambient: &Material, section: &PrismSection) -> Self {
        Self {
            inner: SeqPrismBuilder::new(prism_material.handle(), ambient.handle(), section.inner.clone()),
        }
    }

    /// The extrusion length along z, in mm.
    ///
    /// # Errors
    /// `ValueError` if it is not positive and finite.
    fn length_mm(&self, length_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().length_mm(length_mm).map_err(error::parameter)?,
        })
    }

    /// One side face's behaviour, indexed by section vertex; polished by default.
    ///
    /// # Errors
    /// `ValueError` if the section has no such face.
    fn face(&self, index: usize, behaviour: &Wall) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .face(index, behaviour.inner())
                .map_err(error::parameter)?,
        })
    }

    /// The behaviour of both ends; absorbing by default.
    #[must_use]
    fn ends(&self, behaviour: &Wall) -> Self {
        Self {
            inner: self.inner.clone().ends(behaviour.inner()),
        }
    }

    /// The name prefix of the built surfaces.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
    }

    /// Builds the prism.
    ///
    /// # Errors
    /// `WaveguideError` for a scene the engine refuses.
    fn build(&self) -> PyResult<Prism> {
        let inner = self.inner.clone().build().map_err(error::waveguide)?;
        Ok(Prism { inner })
    }
}

/// A pentaprism's five working faces, by role.
///
/// A pentaprism is a prism whose section is `PrismSection.pentaprism`: every
/// working face meets the beam, entrance and exit are perpendicular to it, and the
/// two reflectors are at 45°. The deviation is a quarter turn for every direction
/// in the acceptance cone, because the exit face is the entrance face carried by
/// the same rotation, so the two refractions cancel exactly — that is why a
/// pentaprism is a *constant* deviation prism and a 45° mirror pair is not.
#[pyclass(module = "taffeta", name = "Pentaprism")]
pub struct Pentaprism {
    /// The engine's pentaprism, which owns the scene.
    inner: SeqPentaprism,
}

impl Pentaprism {
    /// The pentaprism's solid, for an assembly.
    pub(crate) fn engine(&self) -> &SeqPrism {
        self.inner.prism()
    }

    /// The scene the pentaprism owns.
    pub(crate) fn scene(&self) -> &Scene {
        self.inner.scene()
    }
}

#[pymethods]
impl Pentaprism {
    /// A pentaprism of `face_mm` faces and `length_mm`, in `ambient`.
    ///
    /// The two reflectors come mirrored: at 22.5° of incidence a beam inside glass
    /// is far below the critical angle, so an uncoated one would pass the beam
    /// straight through instead of turning it.
    ///
    /// # Errors
    /// `ValueError` if a size is not positive and finite, `WaveguideError` for a
    /// scene the engine refuses.
    #[new]
    fn new(prism_material: &Material, ambient: &Material, face_mm: f64, length_mm: f64) -> PyResult<Self> {
        SeqPentaprism::new(prism_material.handle(), ambient.handle(), face_mm, length_mm)
            .map(|inner| Self { inner })
            .map_err(error::parameter)
    }

    /// The surface ids of the five working faces, in section edge order.
    #[getter]
    fn faces(&self) -> Vec<usize> {
        self.inner.prism().faces().to_vec()
    }

    /// The surface ids of the two ends: `−z` first, `+z` second.
    #[getter]
    fn ends(&self) -> (usize, usize) {
        let ends = self.inner.ends();
        (ends[0], ends[1])
    }

    /// The surface id of the face a role names.
    ///
    /// Roles: `"entrance"`, `"reflecting_a"`, `"truncation"`, `"reflecting_b"`,
    /// `"exit"`.
    ///
    /// # Errors
    /// `ValueError` for a role the pentaprism does not have.
    fn surface(&self, role: &str) -> PyResult<usize> {
        let role = pentaprism_role(role)?;
        Ok(self.inner.surface(role))
    }

    /// Every role with the surface id it names, in section edge order.
    #[getter]
    fn roles(&self) -> Vec<(&'static str, usize)> {
        self.inner
            .roles()
            .into_iter()
            .map(|(role, id)| (role.label(), id))
            .collect()
    }

    /// Adds a detector to the scene and returns its surface id.
    ///
    /// # Errors
    /// `CoreError` for a frame the engine refuses.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene_mut().push(surface))
    }

    /// The number of surfaces in the scene: five working faces, two ends and any
    /// detector.
    fn __len__(&self) -> usize {
        self.inner.scene().len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<Pentaprism {} surfaces, {:.3} mm long, roles {}>",
            self.inner.scene().len(),
            2.0 * self.inner.prism().half_length_mm(),
            self.roles().iter().map(|(role, _)| *role).collect::<Vec<_>>().join("/")
        )
    }
}

/// A roofed prism: a solid of plane facets whose reflector is a roof — two halves
/// meeting at a ridge, at 90° by default.
///
/// Roofing a reflector replaces one reflection by a half turn about the ridge, so
/// the direction map's determinant goes from `−1` to `+1`: the image is erected
/// instead of mirrored. The roof's two halves are also two total internal
/// reflections at 60° inside N-BK7, which is a strong retardance — an uncoated roof
/// is a retarder as well as a roof, and a roof that has to keep the polarisation of
/// its image needs P-coatings.
#[pyclass(module = "taffeta", name = "RoofPrism")]
pub struct RoofPrism {
    /// The engine's roofed prism, which owns the scene.
    inner: SeqRoofPrism,
}

impl RoofPrism {
    /// The wrapper around an engine prism.
    pub(crate) fn wrap(inner: SeqRoofPrism) -> Self {
        Self { inner }
    }

    /// The roofed solid, for an assembly.
    pub(crate) fn engine(&self) -> &taffeta::waveguide::solid::Polyhedron {
        self.inner.solid()
    }

    /// The scene the roofed prism owns.
    pub(crate) fn scene(&self) -> &Scene {
        self.inner.scene()
    }
}

#[pymethods]
impl RoofPrism {
    /// The surface ids of the working faces and the two roof halves, in build
    /// order.
    #[getter]
    fn faces(&self) -> Vec<usize> {
        self.inner.solid().faces().to_vec()
    }

    /// The surface id of the face a role names, or `None` when the prism has no such
    /// face.
    ///
    /// Roles: `"entrance"`, `"exit"`, `"reflecting"`, `"truncation"`, `"roof_a"`,
    /// `"roof_b"`. An Amici roof has no `"reflecting"` and no `"truncation"`, which
    /// is what `None` means.
    ///
    /// # Errors
    /// `ValueError` for a word that is not a role.
    fn surface(&self, role: &str) -> PyResult<Option<usize>> {
        let role = roofed_role(role)?;
        Ok(self.inner.surface(role))
    }

    /// Every role the prism actually has, as `(role, surface_id)` pairs.
    #[getter]
    fn roles(&self) -> Vec<(&'static str, usize)> {
        let mut roles: Vec<(&'static str, usize)> = self
            .inner
            .roles()
            .iter()
            .map(|(role, id)| (role.label(), *id))
            .collect();
        roles.sort_by_key(|(_, id)| *id);
        roles
    }

    /// The ridge's two endpoints, in mm: the line the two roof halves meet on.
    #[getter]
    fn ridge(&self) -> ((f64, f64, f64), (f64, f64, f64)) {
        let ridge = self.inner.ridge();
        (
            (ridge[0].x, ridge[0].y, ridge[0].z),
            (ridge[1].x, ridge[1].y, ridge[1].z),
        )
    }

    /// The angle between the two roof halves, in degrees: 90 by default, and the
    /// number a ridge-angle error moves.
    #[getter]
    fn ridge_angle_deg(&self) -> f64 {
        self.inner.ridge_angle_deg()
    }

    /// The solid's volume in mm³, by the divergence theorem over its facets.
    #[getter]
    fn volume_mm3(&self) -> f64 {
        self.inner.solid().volume_mm3()
    }

    /// The solid's corners, in mm: every face's polygon shares them, exactly.
    #[getter]
    fn vertices(&self) -> Vec<(f64, f64, f64)> {
        self.inner.solid().vertices().iter().map(|v| (v.x, v.y, v.z)).collect()
    }

    /// The corner indices of one face's polygon, closing implicitly; `None` when the
    /// solid has no such face.
    fn face_vertices(&self, index: usize) -> Option<Vec<usize>> {
        self.inner.solid().face_loop(index).map(<[usize]>::to_vec)
    }

    /// The number of surfaces in the scene: the facets and any detector.
    fn __len__(&self) -> usize {
        self.inner.scene().len()
    }

    /// Adds a detector to the scene and returns its surface id.
    ///
    /// # Errors
    /// `CoreError` for a frame the engine refuses.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene_mut().push(surface))
    }

    fn __repr__(&self) -> String {
        format!(
            "<RoofPrism {} faces, {:.3} mm³, ridge {:.3}°, roles {}>",
            self.inner.solid().len(),
            self.inner.solid().volume_mm3(),
            self.inner.ridge_angle_deg(),
            self.roles().iter().map(|(role, _)| *role).collect::<Vec<_>>().join("/")
        )
    }
}

/// The role a word names, for the roofed prisms.
pub(crate) fn roofed_role(name: &str) -> PyResult<SeqRoofedFace> {
    SeqRoofedFace::ALL
        .into_iter()
        .find(|role| role.label() == name)
        .ok_or_else(|| {
            pyo3::exceptions::PyValueError::new_err(format!(
                "{name:?} is not a roofed face; the roles are {}",
                SeqRoofedFace::ALL
                    .iter()
                    .map(|role| role.label())
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        })
}

/// The role a word names, for the pentaprism.
fn pentaprism_role(name: &str) -> PyResult<SeqPentaprismFace> {
    SeqPentaprismFace::ALL
        .into_iter()
        .find(|role| role.label() == name)
        .ok_or_else(|| {
            pyo3::exceptions::PyValueError::new_err(format!(
                "{name:?} is not a pentaprism face; the roles are {}",
                SeqPentaprismFace::ALL
                    .iter()
                    .map(|role| role.label())
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        })
}

/// An Amici roof prism: a right-angle prism with its hypotenuse roofed.
///
/// `leg_mm` is the length of both legs of the section, `length_mm` the extrusion.
/// The glass is N-BK7 at the d line and the ambient is air; the entrance and exit
/// are polished and the two roof halves mirrored-free, so the roof's reflections are
/// the real total internal reflections at 60°.
///
/// # Errors
/// `ValueError` if a size is not positive and finite.
#[pyfunction]
pub fn amici_roof(leg_mm: f64, length_mm: f64) -> PyResult<RoofPrism> {
    seq_amici_roof(leg_mm, length_mm)
        .map(|inner| RoofPrism { inner })
        .map_err(error::parameter)
}

/// A pentaprism with one of its reflectors roofed, in N-BK7.
///
/// The unroofed reflector stays a mirror, so the beam is turned by the other two
/// reflections and the roof erects the image the flat reflector alone would mirror.
///
/// # Errors
/// `ValueError` if the face is not positive and finite.
#[pyfunction]
pub fn roof_pentaprism(face_mm: f64) -> PyResult<RoofPrism> {
    seq_roof_pentaprism(face_mm)
        .map(|inner| RoofPrism { inner })
        .map_err(error::parameter)
}

/// Registers the module's classes.
///
/// # Errors
/// Propagates a failed `add_class`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PrismSection>()?;
    m.add_class::<Prism>()?;
    m.add_class::<PrismBuilder>()?;
    m.add_class::<Pentaprism>()?;
    m.add_class::<RoofPrism>()?;
    m.add_function(wrap_pyfunction!(amici_roof, m)?)?;
    m.add_function(wrap_pyfunction!(roof_pentaprism, m)?)?;
    Ok(())
}
