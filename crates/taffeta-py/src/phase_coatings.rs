//! Coatings for prism reflectors: opaque metals, phase-correcting stacks, and the
//! roof prisms that carry them.
//!
//! The metals and the thickness search are `taffeta::coatings`'s, the roofed
//! solids `taffeta::waveguide::roof`'s. The binding converts the arguments and
//! releases the GIL around the search.

use numpy::{AllowTypeChange, PyArrayLike1};
use pyo3::prelude::*;
use taffeta::coatings::{
    MetalMirror as SeqMetalMirror, PhaseCoatingDesign as SeqPhaseCoatingDesign, PhaseCoatingSpec,
    PhaseLayer as SeqPhaseLayer, optimize_phase_coating as seq_optimize_phase_coating,
};
use taffeta::core::CoatingSide as SeqCoatingSide;
use taffeta::core::coating::Coating as _;
use taffeta::core::fresnel::Index;
use taffeta::core::nalgebra::Complex;
use taffeta::waveguide::roof::{
    RoofCoating as SeqRoofCoating, RoofPrismBuilder as SeqRoofPrismBuilder,
    amici_roof_with_coating as seq_amici_roof_with_coating,
};

use crate::coatings::{CoatingSide, Registry, Sample, Stack};
use crate::error;
use crate::materials::Material;
use crate::prism::{PrismSection, RoofPrism, roofed_role};
use crate::reweight::any_coating;
use crate::waveguide::Wall;

/// The side a stack is listed from; the glass side unless another is given.
fn side_of(side: Option<&CoatingSide>) -> SeqCoatingSide {
    side.map_or(SeqCoatingSide::Front, CoatingSide::engine)
}

/// An opaque, unprotected metal mirror over 400–700 nm.
///
/// Light reflects at the interface between its own medium and the metal. What
/// enters the metal is absorbed. A protective layer or a thin film needs a
/// `LayerStack`.
#[pyclass(module = "taffeta", name = "MetalMirror", frozen)]
#[derive(Clone, Copy)]
pub struct MetalMirror {
    /// The engine's metal.
    inner: SeqMetalMirror,
}

impl MetalMirror {
    /// The engine's metal.
    pub(crate) fn inner(&self) -> SeqMetalMirror {
        self.inner
    }
}

#[pymethods]
impl MetalMirror {
    /// Silver, from the Johnson and Christy constants.
    #[staticmethod]
    fn silver() -> Self {
        Self {
            inner: SeqMetalMirror::Silver,
        }
    }

    /// Aluminum, from the Rakić constants.
    #[staticmethod]
    fn aluminum() -> Self {
        Self {
            inner: SeqMetalMirror::Aluminum,
        }
    }

    /// `"silver"` or `"aluminum"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqMetalMirror::Silver => "silver",
            SeqMetalMirror::Aluminum => "aluminum",
        }
    }

    /// The index `n + ik` at a wavelength, or `None` outside 400–700 nm.
    fn index(&self, wavelength_nm: f64) -> Option<Complex<f64>> {
        self.inner.index(wavelength_nm)
    }

    /// The power coefficients at an incidence cosine, a wavelength in nm and the
    /// real index of the medium the light arrives in. Both transmittances are 0.
    ///
    /// # Errors
    /// [`CoatingError`][crate::error::CoatingError] outside 400–700 nm, and for a
    /// cosine or an index that is not usable.
    #[pyo3(signature = (cos_theta, wavelength_nm, n_incident = 1.0))]
    fn sample(&self, cos_theta: f64, wavelength_nm: f64, n_incident: f64) -> PyResult<Sample> {
        self.inner
            .try_response(
                cos_theta,
                wavelength_nm,
                Index::new(n_incident, 0.0),
                Index::default(),
                true,
            )
            .map(Sample::wrap)
            .map_err(error::coating)
    }

    /// Whether both are the same metal.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<MetalMirror {}>", self.kind())
    }
}

// ------------------------------------------------------------ the phase design

/// One film of a phase design: its material and its thickness bounds.
#[pyclass(module = "taffeta", name = "PhaseLayer", frozen)]
#[derive(Clone)]
pub struct PhaseLayer {
    /// The name in the material registry.
    #[pyo3(get)]
    material: String,
    /// The smallest thickness, nm.
    #[pyo3(get)]
    min_nm: f64,
    /// The largest thickness, nm.
    #[pyo3(get)]
    max_nm: f64,
}

#[pymethods]
impl PhaseLayer {
    /// Equal bounds fix the thickness. The bounds are checked by
    /// `optimize_phase_coating`.
    #[new]
    fn new(material: String, min_nm: f64, max_nm: f64) -> Self {
        Self {
            material,
            min_nm,
            max_nm,
        }
    }

    fn __repr__(&self) -> String {
        format!("<PhaseLayer {} {} to {} nm>", self.material, self.min_nm, self.max_nm)
    }
}

/// The best stack a phase design found, with its worst values on the grid.
#[pyclass(module = "taffeta", name = "PhaseCoatingDesign", frozen)]
#[derive(Clone)]
pub struct PhaseCoatingDesign {
    /// The engine's design.
    inner: SeqPhaseCoatingDesign,
}

#[pymethods]
impl PhaseCoatingDesign {
    /// The films, in the order they were given. It is a copy.
    #[getter]
    fn stack(&self) -> Stack {
        Stack::wrap(self.inner.stack.clone())
    }

    /// The largest absolute s–p phase difference on the grid, rad.
    #[getter]
    fn max_retardance_rad(&self) -> f64 {
        self.inner.max_retardance_rad
    }

    /// The smallest power reflectance on the grid, over s and p.
    #[getter]
    fn min_reflectance(&self) -> f64 {
        self.inner.min_reflectance
    }

    fn __repr__(&self) -> String {
        let films: Vec<String> = self
            .inner
            .stack
            .layers()
            .iter()
            .map(|layer| format!("{} {:.2}", layer.material, layer.thickness_nm))
            .collect();
        format!(
            "<PhaseCoatingDesign [{}] nm, retardance {:.6} rad, reflectance {:.6}>",
            films.join(", "),
            self.inner.max_retardance_rad,
            self.inner.min_reflectance
        )
    }
}

/// Searches film thicknesses for a reflection with little s–p phase difference.
///
/// `layers` run from the incident medium to the exit medium. Every cosine is used
/// at every wavelength. The search first tries to reach `reflectance_floor` in
/// both polarizations, then lowers the retardance. It is deterministic, it holds
/// only on the grid, and it does not prove a global optimum. Compare
/// `min_reflectance` with the floor, because a missed floor is not an error.
///
/// Layers that all have equal bounds are evaluated without a search.
///
/// The GIL is released during the search.
///
/// # Errors
/// [`CoatingError`][crate::error::CoatingError] for an unknown material, bad
/// bounds or a bad grid.
#[pyfunction]
#[pyo3(signature = (layers, registry, *, wavelengths_nm, incidence_cosines, incident, exit, reflectance_floor))]
#[allow(clippy::too_many_arguments)]
fn optimize_phase_coating(
    py: Python<'_>,
    layers: Vec<PyRef<'_, PhaseLayer>>,
    registry: &Registry,
    wavelengths_nm: PyArrayLike1<'_, f64, AllowTypeChange>,
    incidence_cosines: PyArrayLike1<'_, f64, AllowTypeChange>,
    incident: &Material,
    exit: &Material,
    reflectance_floor: f64,
) -> PyResult<PhaseCoatingDesign> {
    let layers: Vec<PhaseLayer> = layers.iter().map(|layer| PhaseLayer::clone(layer)).collect();
    let registry = registry.inner().clone();
    let (incident, exit) = (incident.handle(), exit.handle());
    let wavelengths_nm = wavelengths_nm.as_array().to_vec();
    let incidence_cosines = incidence_cosines.as_array().to_vec();
    py.detach(move || {
        let layers: Vec<SeqPhaseLayer<'_>> = layers
            .iter()
            .map(|layer| SeqPhaseLayer {
                material: &layer.material,
                min_nm: layer.min_nm,
                max_nm: layer.max_nm,
            })
            .collect();
        seq_optimize_phase_coating(
            &PhaseCoatingSpec {
                layers: &layers,
                wavelengths_nm: &wavelengths_nm,
                incidence_cosines: &incidence_cosines,
                incident: &*incident,
                exit: &*exit,
                reflectance_floor,
            },
            &registry,
        )
    })
    .map(|inner| PhaseCoatingDesign { inner })
    .map_err(error::coating)
}

// ------------------------------------------------------------- the roof prisms

/// What the two roof faces of a prism carry.
#[pyclass(module = "taffeta", name = "RoofCoating", frozen)]
#[derive(Clone)]
pub struct RoofCoating {
    /// The engine's treatment.
    inner: SeqRoofCoating,
}

#[pymethods]
impl RoofCoating {
    /// Polished glass with its ordinary Fresnel phases, the default.
    #[staticmethod]
    fn bare() -> Self {
        Self {
            inner: SeqRoofCoating::Bare,
        }
    }

    /// A lossless reference that gives s and p the same phase.
    #[staticmethod]
    fn ideal_phase_corrected() -> Self {
        Self {
            inner: SeqRoofCoating::IdealPhaseCorrected,
        }
    }

    /// A `Coating` or a `CoatingLut` on the glass. Light it transmits leaves the
    /// prism.
    ///
    /// The stack is listed from the glass unless `side` says otherwise.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for anything else as the coating.
    #[staticmethod]
    #[pyo3(signature = (coating, side = None))]
    fn stack(coating: &Bound<'_, PyAny>, side: Option<&CoatingSide>) -> PyResult<Self> {
        Ok(Self {
            inner: SeqRoofCoating::Stack {
                coating: any_coating(coating)?,
                side: side_of(side),
            },
        })
    }

    /// An opaque reflector, such as a `MetalMirror`. What it does not reflect is
    /// absorbed.
    ///
    /// The stack is listed from the glass unless `side` says otherwise.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for anything that is not a coating.
    #[staticmethod]
    #[pyo3(signature = (coating, side = None))]
    fn mirror(coating: &Bound<'_, PyAny>, side: Option<&CoatingSide>) -> PyResult<Self> {
        Ok(Self {
            inner: SeqRoofCoating::Mirror {
                coating: any_coating(coating)?,
                side: side_of(side),
            },
        })
    }

    /// `"bare"`, `"ideal_phase_corrected"`, `"stack"` or `"mirror"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            SeqRoofCoating::Bare => "bare",
            SeqRoofCoating::IdealPhaseCorrected => "ideal_phase_corrected",
            SeqRoofCoating::Stack { .. } => "stack",
            SeqRoofCoating::Mirror { .. } => "mirror",
        }
    }

    fn __repr__(&self) -> String {
        format!("<RoofCoating {}>", self.kind())
    }
}

/// Builds a `RoofPrism` from a section, with coatings on its reflectors.
///
/// Each method returns a changed copy.
#[pyclass(module = "taffeta", name = "RoofPrismBuilder", frozen)]
#[derive(Clone)]
pub struct RoofPrismBuilder {
    /// The engine's builder.
    inner: SeqRoofPrismBuilder,
}

impl RoofPrismBuilder {
    /// The builder after one step the engine may refuse.
    fn step(inner: taffeta::waveguide::Result<SeqRoofPrismBuilder>) -> PyResult<Self> {
        inner.map(|inner| Self { inner }).map_err(error::parameter)
    }
}

#[pymethods]
impl RoofPrismBuilder {
    /// A solid of `section`, 20 mm long, with polished faces, absorbing ends and
    /// no roof yet.
    #[new]
    fn new(prism_material: &Material, ambient: &Material, section: &PrismSection) -> Self {
        Self {
            inner: SeqRoofPrismBuilder::new(prism_material.handle(), ambient.handle(), section.engine()),
        }
    }

    /// The standard roof pentaprism: its first reflector roofed, its second an
    /// ideal mirror, and every role named.
    ///
    /// # Errors
    /// `ValueError` if the face is not positive and finite.
    #[staticmethod]
    fn pentaprism(prism_material: &Material, ambient: &Material, face_mm: f64) -> PyResult<Self> {
        Self::step(SeqRoofPrismBuilder::pentaprism(
            prism_material.handle(),
            ambient.handle(),
            face_mm,
        ))
    }

    /// Roofs one side face of the section.
    ///
    /// # Errors
    /// `ValueError` if the section has no such face, or the angle is not between
    /// 0° and 180°.
    #[pyo3(signature = (face, ridge_angle_deg = 90.0))]
    fn roof(&self, face: usize, ridge_angle_deg: f64) -> PyResult<Self> {
        Self::step(self.inner.clone().roof(face, ridge_angle_deg))
    }

    /// The extrusion length along z, mm.
    ///
    /// # Errors
    /// `ValueError` if it is not positive and finite.
    fn length_mm(&self, length_mm: f64) -> PyResult<Self> {
        Self::step(self.inner.clone().length_mm(length_mm))
    }

    /// The behaviour of one side face. The roofed face's is that of both halves.
    ///
    /// # Errors
    /// `ValueError` if the section has no such face.
    fn face(&self, index: usize, behaviour: &Wall) -> PyResult<Self> {
        Self::step(self.inner.clone().face(index, behaviour.inner()))
    }

    /// The treatment of both roof halves. Call `roof` first.
    ///
    /// # Errors
    /// `ValueError` without a roofed face.
    fn roof_coating(&self, coating: &RoofCoating) -> PyResult<Self> {
        Self::step(self.inner.clone().roof_coating(coating.inner.clone()))
    }

    /// An opaque coating on the flat reflector of a roof pentaprism: a
    /// `MetalMirror`, a `Coating` or a `CoatingLut`.
    ///
    /// The stack is listed from the glass unless `side` says otherwise.
    ///
    /// # Errors
    /// `ValueError` if no face has the role `"reflecting"`, and
    /// [`CoreError`][crate::error::CoreError] for anything that is not a coating.
    #[pyo3(signature = (coating, side = None))]
    fn reflector_coating(&self, coating: &Bound<'_, PyAny>, side: Option<&CoatingSide>) -> PyResult<Self> {
        Self::step(
            self.inner
                .clone()
                .reflector_coating(any_coating(coating)?, side_of(side)),
        )
    }

    /// The behaviour of both ends; absorbing by default.
    fn ends(&self, behaviour: &Wall) -> Self {
        Self {
            inner: self.inner.clone().ends(behaviour.inner()),
        }
    }

    /// The name prefix of the built surfaces.
    fn named(&self, name: &str) -> Self {
        Self {
            inner: self.inner.clone().named(name),
        }
    }

    /// Names the role of one side face, for `RoofPrism.surface`.
    ///
    /// # Errors
    /// `ValueError` for a word that is not a role, a face that does not exist, or
    /// the roofed face.
    fn role(&self, index: usize, role: &str) -> PyResult<Self> {
        Self::step(self.inner.clone().role(index, roofed_role(role)?))
    }

    /// Builds the prism.
    ///
    /// # Errors
    /// `ValueError` without a roof, or for a roof that does not fit the section.
    fn build(&self) -> PyResult<RoofPrism> {
        self.inner
            .clone()
            .build()
            .map(RoofPrism::wrap)
            .map_err(error::parameter)
    }
}

/// `amici_roof` with a treatment on both roof halves.
///
/// The glass is N-BK7 at the d line, without dispersion. `RoofPrismBuilder` takes
/// another one.
///
/// # Errors
/// `ValueError` if a size is not positive and finite.
#[pyfunction]
fn amici_roof_with_coating(leg_mm: f64, length_mm: f64, coating: &RoofCoating) -> PyResult<RoofPrism> {
    seq_amici_roof_with_coating(leg_mm, length_mm, coating.inner.clone())
        .map(RoofPrism::wrap)
        .map_err(error::parameter)
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class` or `add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<MetalMirror>()?;
    m.add_class::<PhaseLayer>()?;
    m.add_class::<PhaseCoatingDesign>()?;
    m.add_function(wrap_pyfunction!(optimize_phase_coating, m)?)?;
    m.add_class::<RoofCoating>()?;
    m.add_class::<RoofPrismBuilder>()?;
    m.add_function(wrap_pyfunction!(amici_roof_with_coating, m)?)?;
    Ok(())
}
