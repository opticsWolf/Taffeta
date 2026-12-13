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

use taffeta::waveguide::prism::{Prism as SeqPrism, PrismBuilder as SeqPrismBuilder, PrismSection as SeqPrismSection};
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

/// Registers the module's classes.
///
/// # Errors
/// Propagates a failed `add_class`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PrismSection>()?;
    m.add_class::<Prism>()?;
    m.add_class::<PrismBuilder>()?;
    Ok(())
}
