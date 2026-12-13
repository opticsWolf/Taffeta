//! The facet-array waveguide: a slab with ten to forty tilted partial mirrors
//! embedded in it.
//!
//! `FacetArrayBuilder` is the reflective family the waveguides are for: the plate
//! guides by total internal reflection, an in-coupling prism sets the guided
//! angle, and every facet crossing splits the beam — the reflected branch leaves
//! towards the eye and the transmitted one keeps going, so the guided light meets
//! each facet from both sides and the tree multiplies. `plate.rs` in
//! `taffeta-waveguide` builds it and `tests/facet_array.rs` is its physics (report
//! §17); this module is that builder, one-to-one, for Python.
//!
//! Nothing here decides a design. `out_coupling_facet` derives the tilt that
//! sends a guided beam to the plate normal, [`FacetRow`] lays a row of facets down
//! a pitch, `equal_output_reflectances` is the ideal-splitter ladder, and the
//! graded film is one [`Coat`] per facet — which is how
//! `examples/facet_waveguide.py` builds the 40-facet array.
//!
//! A built [`FacetArray`] is a scene owner like [`Plate`][crate::waveguide::Plate]
//! and [`Cascade`][crate::waveguide::Cascade]: `Tracer` and `Eyebox` take it by
//! the same argument, so a draw is configured and read exactly as on a plate.

use pyo3::prelude::*;

use taffeta::core::Vec3;
use taffeta::waveguide::{
    CouplingFace as SeqCouplingFace, FacetArray as SeqFacetArray, FacetArrayBuilder as SeqFacetArrayBuilder,
    FacetRow as SeqFacetRow, FacetSpec as SeqFacetSpec, OutCouplingFacet as SeqOutCouplingFacet, Scene,
    equal_output_reflectances as seq_equal_output_reflectances, out_coupling_facet as seq_out_coupling_facet,
    turning_normal as seq_turning_normal,
};

use crate::coatings::Coat;
use crate::error;
use crate::materials::Material;
use crate::waveguide::{Detector, Edge, Walls};

/// A vector Python passed, as the engine's type.
fn vec3(values: (f64, f64, f64)) -> Vec3 {
    Vec3::new(values.0, values.1, values.2)
}

/// A vector from the engine, as Python's tuple.
fn tuple(value: Vec3) -> (f64, f64, f64) {
    (value.x, value.y, value.z)
}

/// One plane facet embedded in a slab: a tilted partial mirror the guided beam
/// crosses, and the beam it crosses is split by the coating.
///
/// The facet is a rectangle in its own frame: `half_span_mm` along `in_plane` and
/// `half_length_mm` along `normal × in_plane`. The side the coating calls its
/// front is the side `normal` points along, so a facet whose normal faces the
/// guided beam has its stack listed from the side the guided beam meets first.
#[pyclass(module = "taffeta", name = "FacetSpec")]
#[derive(Clone)]
pub struct FacetSpec {
    /// The engine's facet.
    inner: SeqFacetSpec,
}

#[pymethods]
impl FacetSpec {
    /// A facet at `center_mm` of the given half-sizes and orientation.
    ///
    /// # Errors
    /// `ValueError` if a half-size is not positive and finite, or if `normal` and
    /// `in_plane` do not span a plane.
    #[new]
    #[pyo3(signature = (center_mm, half_span_mm, half_length_mm, normal, in_plane, coating))]
    fn new(
        center_mm: (f64, f64, f64),
        half_span_mm: f64,
        half_length_mm: f64,
        normal: (f64, f64, f64),
        in_plane: (f64, f64, f64),
        coating: &Coat,
    ) -> PyResult<Self> {
        Ok(Self {
            inner: SeqFacetSpec::new(
                vec3(center_mm),
                half_span_mm,
                half_length_mm,
                vec3(normal),
                vec3(in_plane),
                coating.engine(),
            )
            .map_err(error::parameter)?,
        })
    }

    /// The centre in the plate's frame, mm.
    #[getter]
    fn center(&self) -> (f64, f64, f64) {
        tuple(self.inner.center)
    }

    /// The half-extent along `in_plane`, mm.
    #[getter]
    fn half_span_mm(&self) -> f64 {
        self.inner.half_span_mm
    }

    /// The half-extent along `normal × in_plane`, mm.
    #[getter]
    fn half_length_mm(&self) -> f64 {
        self.inner.half_length_mm
    }

    /// The face normal: the coating's front points this way.
    #[getter]
    fn normal(&self) -> (f64, f64, f64) {
        tuple(self.inner.normal)
    }

    /// An in-plane direction, the axis of `half_span_mm`.
    #[getter]
    fn in_plane(&self) -> (f64, f64, f64) {
        tuple(self.inner.in_plane)
    }

    fn __repr__(&self) -> String {
        format!(
            "<FacetSpec at ({:.3}, {:.3}, {:.3}) mm, {}×{} mm>",
            self.inner.center.x,
            self.inner.center.y,
            self.inner.center.z,
            2.0 * self.inner.half_span_mm,
            2.0 * self.inner.half_length_mm
        )
    }
}

/// One row of parallel facets inside a slab.
///
/// This is the stipple of a reflective waveguide: `count` copies of one facet,
/// each with its own coating, spaced `pitch_mm` apart from `first_center_mm` along
/// `step`. A row is a 1-D out-coupler; two rows at right angles in one plate are
/// the 2-D expander.
#[pyclass(module = "taffeta", name = "FacetRow")]
#[derive(Clone)]
pub struct FacetRow {
    /// The engine's row.
    inner: SeqFacetRow,
}

#[pymethods]
impl FacetRow {
    /// A row of one facet per coating, in row order.
    ///
    /// The count is the number of coatings: a row carries one stack per facet, so
    /// asking for it twice could only disagree.
    ///
    /// # Errors
    /// `ValueError` if the pitch or the half-length is not positive and finite, if
    /// `step` or `normal` is degenerate, or if `coatings` is empty.
    #[new]
    #[pyo3(signature = (first_center_mm, step, pitch_mm, normal, half_length_mm, coatings))]
    fn new(
        first_center_mm: (f64, f64, f64),
        step: (f64, f64, f64),
        pitch_mm: f64,
        normal: (f64, f64, f64),
        half_length_mm: f64,
        coatings: Vec<PyRef<'_, Coat>>,
    ) -> PyResult<Self> {
        let count = coatings.len();
        let stacks = coatings.iter().map(|coat| coat.engine()).collect();
        Ok(Self {
            inner: SeqFacetRow::new(
                vec3(first_center_mm),
                vec3(step),
                pitch_mm,
                count,
                vec3(normal),
                half_length_mm,
                stacks,
            )
            .map_err(error::parameter)?,
        })
    }

    /// The centre of the first facet in the plate's frame, mm.
    #[getter]
    fn first_center(&self) -> (f64, f64, f64) {
        tuple(self.inner.first_center)
    }

    /// The direction the row steps along, unit.
    #[getter]
    fn step(&self) -> (f64, f64, f64) {
        tuple(self.inner.step)
    }

    /// The centre-to-centre spacing along `step`, mm.
    #[getter]
    fn pitch_mm(&self) -> f64 {
        self.inner.pitch_mm
    }

    /// The facets' shared face normal; the coating's front points this way.
    #[getter]
    fn normal(&self) -> (f64, f64, f64) {
        tuple(self.inner.normal)
    }

    /// The half-extent across the row, mm.
    #[getter]
    fn half_length_mm(&self) -> f64 {
        self.inner.half_length_mm
    }

    /// How many facets the row holds.
    fn __len__(&self) -> usize {
        self.inner.count
    }

    fn __repr__(&self) -> String {
        format!(
            "<FacetRow {} facets, {} mm pitch from ({:.3}, {:.3}, {:.3}) mm>",
            self.inner.count,
            self.inner.pitch_mm,
            self.inner.first_center.x,
            self.inner.first_center.y,
            self.inner.first_center.z
        )
    }
}

/// The in-coupling prism of a reflective waveguide.
///
/// A medium of its own on the outside of the `−x` end face of the plate, which is
/// what lets the guided beam exceed the ambient critical angle: air can carry
/// `n sin θ ≤ 1` into the plate and a real design wants more. The builder installs
/// a refractive face between the prism and the plate and derives the direction the
/// launch rays must have inside the prism (`FacetArray.input_direction`); the
/// prism's own entrance face is a flat window and is not modelled.
#[pyclass(module = "taffeta", name = "CouplingFace")]
#[derive(Clone)]
pub struct CouplingFace {
    /// The engine's coupling face.
    inner: SeqCouplingFace,
}

#[pymethods]
impl CouplingFace {
    /// A prism of `prism` on the `−x` end face, guiding at `guided_momentum`.
    ///
    /// Nothing is checked here: the builder refuses a momentum that does not fit
    /// the plate, or a prism that cannot carry the refracted beam, and names which
    /// of the two it was.
    #[new]
    #[pyo3(signature = (prism, guided_momentum, wavelength_nm, tilt_deg = 0.0))]
    fn new(prism: &Material, guided_momentum: f64, wavelength_nm: f64, tilt_deg: f64) -> Self {
        Self {
            inner: SeqCouplingFace {
                prism: prism.handle(),
                tilt_deg,
                guided_momentum,
                wavelength_nm,
            },
        }
    }

    /// Wedge tilt of the end face about y, degrees: 0 is a square-cut end.
    #[getter]
    fn tilt_deg(&self) -> f64 {
        self.inner.tilt_deg
    }

    /// The guided beam's in-plane momentum `n sin θ` inside the plate.
    #[getter]
    fn guided_momentum(&self) -> f64 {
        self.inner.guided_momentum
    }

    /// The design wavelength, nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm
    }

    fn __repr__(&self) -> String {
        format!(
            "<CouplingFace n sin θ = {}, λ = {} nm, tilt {}°>",
            self.inner.guided_momentum, self.inner.wavelength_nm, self.inner.tilt_deg
        )
    }
}

/// A slab whose pupil expansion is a row of tilted partial mirrors inside it: the
/// reflective waveguide family.
///
/// The slab guides by total internal reflection between two large faces that
/// branch, and the facets are reflective surfaces with a coating each, so the
/// guided beam's own Fresnel split is in the ledger and every facet crossing
/// splits into a delivery and a branch that keeps going. Where `CascadeBuilder`
/// makes a ladder the beam walks once, this makes an array it crosses repeatedly,
/// from both sides — the design that carries twenty or more facets and the one
/// whose ray tree multiplies.
#[pyclass(module = "taffeta", name = "FacetArrayBuilder")]
#[derive(Clone)]
pub struct FacetArrayBuilder {
    /// The engine's builder.
    inner: SeqFacetArrayBuilder,
}

#[pymethods]
impl FacetArrayBuilder {
    /// A slab of `thickness_mm` with no facets yet.
    ///
    /// # Errors
    /// `ValueError` if the thickness is not positive and finite.
    #[new]
    fn new(plate: &Material, ambient: &Material, thickness_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: SeqFacetArrayBuilder::new(plate.handle(), ambient.handle(), thickness_mm)
                .map_err(error::parameter)?,
        })
    }

    /// The face half-width and half-height in mm.
    ///
    /// # Errors
    /// `ValueError` if either is not positive and finite.
    fn size(&self, half_width_mm: f64, half_height_mm: f64) -> PyResult<Self> {
        Ok(Self {
            inner: self
                .inner
                .clone()
                .size(half_width_mm, half_height_mm)
                .map_err(error::parameter)?,
        })
    }

    /// Names the surfaces `name.bottom`, `name.top`, `name.facet<i>`,
    /// `name.coupler` and `name.edge.<edge>`.
    #[must_use]
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
    }

    /// Appends one facet.
    #[must_use]
    fn facet(&self, spec: &FacetSpec) -> Self {
        Self {
            inner: self.inner.clone().facet(spec.inner.clone()),
        }
    }

    /// Appends a row of parallel facets, each spanning the plate's thickness.
    ///
    /// The span through the thickness is derived, not asked for, so the facet
    /// reaches both large faces however steeply it is tilted.
    ///
    /// # Errors
    /// `ValueError` if the row is degenerate, or if a facet would be parallel to
    /// the plate's faces, where there is no thickness to span.
    fn row(&self, row: &FacetRow) -> PyResult<Self> {
        Ok(Self {
            inner: self.inner.clone().row(row.inner.clone()).map_err(error::parameter)?,
        })
    }

    /// Puts an in-coupling prism on the `−x` end face.
    #[must_use]
    fn coupler(&self, spec: &CouplingFace) -> Self {
        Self {
            inner: self.inner.clone().coupler(spec.inner.clone()),
        }
    }

    /// Coats both large faces (an AR stack, or an ideal splitter for a study that
    /// should see only the facets).
    #[must_use]
    fn coat_faces(&self, coating: &Coat) -> Self {
        Self {
            inner: self.inner.clone().coat_faces(coating.engine()),
        }
    }

    /// The rim treatment; absorbing by default, as on a slab.
    #[must_use]
    fn walls(&self, walls: &Walls) -> Self {
        Self {
            inner: self.inner.clone().walls(walls.inner()),
        }
    }

    /// Builds the array.
    ///
    /// # Errors
    /// `ValueError` if the coupling face cannot be built from its prism and
    /// momentum, or `WaveguideError` for a scene the engine refuses.
    fn build(&self) -> PyResult<FacetArray> {
        Ok(FacetArray {
            inner: self.inner.clone().build().map_err(error::parameter)?,
        })
    }
}

/// A built facet-array waveguide, with the ids of its surfaces.
#[pyclass(module = "taffeta", name = "FacetArray")]
pub struct FacetArray {
    /// The engine's array, which owns the scene.
    inner: SeqFacetArray,
}

#[pymethods]
impl FacetArray {
    /// Surface id of the bottom face.
    #[getter]
    fn bottom(&self) -> usize {
        self.inner.bottom
    }

    /// Surface id of the top face.
    #[getter]
    fn top(&self) -> usize {
        self.inner.top
    }

    /// Surface ids of the facets, in the order they were added.
    #[getter]
    fn facets(&self) -> Vec<usize> {
        self.inner.facets.clone()
    }

    /// Surface id of the in-coupling face, or `None` when there is no prism.
    #[getter]
    fn coupler(&self) -> Option<usize> {
        self.inner.coupler
    }

    /// Surface ids of the edge walls, in `Edge` order; `None` where no wall was
    /// built, which is the launch end when a coupling face replaces it.
    #[getter]
    fn walls(&self) -> Vec<Option<usize>> {
        self.inner.walls.to_vec()
    }

    /// The surface id of one edge wall, or `None` for an open or replaced edge.
    fn wall(&self, edge: &Edge) -> Option<usize> {
        self.inner.wall(edge.engine())
    }

    /// The direction the launch rays must have inside the prism, or `None` without
    /// a coupling face.
    ///
    /// This is the launch: the eye-side bundle starts inside the prism looking
    /// along it, and the coupling face refracts it to the guided angle.
    #[getter]
    fn input_direction(&self) -> Option<(f64, f64, f64)> {
        self.inner.input_direction.map(tuple)
    }

    /// The guided beam's design direction inside the plate, unit.
    #[getter]
    fn guided_direction(&self) -> Option<(f64, f64, f64)> {
        self.inner.guided_direction.map(tuple)
    }

    /// The guided beam's design angle from the plate normal, radians.
    #[getter]
    fn guided_angle_rad(&self) -> Option<f64> {
        self.inner.guided_angle_rad()
    }

    /// The plate thickness, mm.
    #[getter]
    fn thickness_mm(&self) -> f64 {
        self.inner.thickness_mm
    }

    /// Adds a detector to the scene and returns its surface id.
    ///
    /// # Errors
    /// `CoreError` for a frame the engine refuses.
    fn add_detector(&mut self, detector: &Detector) -> PyResult<usize> {
        let surface = detector.surface()?;
        Ok(self.inner.scene.push(surface))
    }

    /// The number of surfaces in the scene: the two faces, the facets, the
    /// coupling face and the walls, plus any detector.
    fn __len__(&self) -> usize {
        self.inner.scene.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<FacetArray {} mm thick, {} facets, {} surfaces, {} walls>",
            self.inner.thickness_mm,
            self.inner.facets.len(),
            self.inner.scene.len(),
            self.inner.walls.iter().flatten().count()
        )
    }
}

impl FacetArray {
    /// The scene the array owns.
    pub fn scene(&self) -> &Scene {
        &self.inner.scene
    }
}

/// The orientation of a facet that out-couples a guided beam to the plate normal.
#[pyclass(module = "taffeta", name = "OutCouplingFacet", frozen)]
#[derive(Clone, Copy)]
pub struct OutCouplingFacet {
    /// The engine's answer.
    inner: SeqOutCouplingFacet,
}

#[pymethods]
impl OutCouplingFacet {
    /// The face normal, oriented against the guided beam so the coating's front is
    /// the side the guided light meets first.
    #[getter]
    fn normal(&self) -> (f64, f64, f64) {
        tuple(self.inner.normal)
    }

    /// The in-plane direction that crosses the plate's thickness: the facet's long
    /// axis.
    #[getter]
    fn through(&self) -> (f64, f64, f64) {
        tuple(self.inner.through)
    }

    /// Tilt of the facet from the plate normal, radians — half the guided angle.
    #[getter]
    fn tilt_rad(&self) -> f64 {
        self.inner.tilt_rad
    }

    /// The same tilt in degrees, for the builders that take degrees.
    #[getter]
    fn tilt_deg(&self) -> f64 {
        self.inner.tilt_rad.to_degrees()
    }

    fn __repr__(&self) -> String {
        format!("<OutCouplingFacet tilt {:.4}° from the plate normal>", self.tilt_deg())
    }
}

/// The facet that out-couples a beam guided along `+x` to the plate normal.
///
/// The reflection bisects the guided direction and `+z`, so the facet's normal is
/// `normalize(ẑ − d)` and its tilt from the plate normal is `θ/2`, with
/// `sin θ = guided_sin` the beam's in-plane momentum over the plate's index. At
/// `guided_sin = 1.40/1.75` the tilt is 26.57°, and the guided beam meets the facet
/// at 63.43° on its way up and at 10.30° on its way down: the two bands of the
/// angle-selective design.
///
/// # Errors
/// `ValueError` if `guided_sin` is outside `[0, 1)`, where there is no guided beam
/// to out-couple.
#[pyfunction]
fn out_coupling_facet(guided_sin: f64) -> PyResult<OutCouplingFacet> {
    Ok(OutCouplingFacet {
        inner: seq_out_coupling_facet(guided_sin).map_err(error::parameter)?,
    })
}

/// The normal of a plane that reflects `incoming` onto `outgoing`, oriented
/// against the incoming beam.
///
/// A reflection leaves the mean of the two directions fixed, so the normal is the
/// bisector `normalize(outgoing − incoming)`, and since it points back along the
/// incoming beam the coating it carries is listed from the side that beam meets
/// first. This is how a turn facet in a 2-D array is oriented.
///
/// # Errors
/// `ValueError` if the two directions are the same, where there is no reflection,
/// or if either is degenerate.
#[pyfunction]
fn turning_normal(incoming: (f64, f64, f64), outgoing: (f64, f64, f64)) -> PyResult<(f64, f64, f64)> {
    Ok(tuple(
        seq_turning_normal(vec3(incoming), vec3(outgoing)).map_err(error::parameter)?,
    ))
}

/// Reflectances that make `n` cascaded mirrors deliver equal output.
///
/// With `R_k = 1/(n − k)` the beam reaching mirror `k` is `Π(1 − R_j)` and the
/// reflected share is always `1/n`, the discrete inverse of the geometric series —
/// the ideal-splitter ladder a graded out-coupler is the lossy version of. The
/// last mirror reflects everything left.
#[pyfunction]
fn equal_output_reflectances(n: usize) -> Vec<f64> {
    seq_equal_output_reflectances(n)
}

/// Registers the module's facet classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<FacetSpec>()?;
    m.add_class::<FacetRow>()?;
    m.add_class::<CouplingFace>()?;
    m.add_class::<FacetArrayBuilder>()?;
    m.add_class::<FacetArray>()?;
    m.add_class::<OutCouplingFacet>()?;
    m.add_function(wrap_pyfunction!(out_coupling_facet, m)?)?;
    m.add_function(wrap_pyfunction!(turning_normal, m)?)?;
    m.add_function(wrap_pyfunction!(equal_output_reflectances, m)?)?;
    Ok(())
}
