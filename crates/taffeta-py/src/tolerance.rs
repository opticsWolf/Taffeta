//! What manufacturing errors do to a lens: the ISO 10110 tolerances of a
//! Format 1 document as random builds.
//!
//! Every number comes from `taffeta::tolerance`. The binding reads the document,
//! converts the settings and hands the results back; per-trial values cross as
//! NumPy arrays.
//!
//! A callout that is not sampled exactly as written becomes a finding. Findings
//! are easy to overlook, so their number is in the `repr` of the model and of
//! every Monte Carlo result.

mod budget;

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use numpy::{PyArray1, PyArray2};
use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use taffeta::coatings::CoatingCatalogue;
use taffeta::core::material::MaterialLibrary;
use taffeta::io::document::ComponentDocument;
use taffeta::tolerance as engine;
use taffeta::{Finding, FindingKind};

use crate::analysis::Sampled;
use crate::coatings::Stack;
use crate::convert::{array1, array1_bool, array2};
use crate::error;
use crate::format1::{self, Document, from_texts, load_components, parse_document, read_component, read_text};
use crate::materials::{Library, shared_presets};
use crate::sampling::Sequence;
use crate::sequential::{Field, Pattern, System, aiming_mode, aiming_name};

// ------------------------------------------------------------------- settings

/// The distribution of one tolerance between its limits.
#[pyclass(module = "taffeta", name = "Distribution", frozen)]
#[derive(Clone, Copy)]
pub struct Distribution {
    /// The engine's distribution.
    inner: engine::Distribution,
}

#[pymethods]
impl Distribution {
    /// A normal distribution cut off at the limits, which lie `sigmas` standard
    /// deviations from the centre. This is the default, at 2.
    ///
    /// A value outside 0 to 8 is refused when a model is built with it.
    #[staticmethod]
    #[pyo3(signature = (sigmas = 2.0))]
    fn truncated_normal(sigmas: f64) -> Self {
        Self {
            inner: engine::Distribution::TruncatedNormal { sigmas },
        }
    }

    /// Every value between the limits is equally likely.
    #[staticmethod]
    fn uniform() -> Self {
        Self {
            inner: engine::Distribution::Uniform,
        }
    }

    /// A density proportional to `1 - x²`, which falls to zero at the limits.
    #[staticmethod]
    fn parabolic() -> Self {
        Self {
            inner: engine::Distribution::Parabolic,
        }
    }

    /// `"truncated_normal"`, `"uniform"` or `"parabolic"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::Distribution::TruncatedNormal { .. } => "truncated_normal",
            engine::Distribution::Uniform => "uniform",
            engine::Distribution::Parabolic => "parabolic",
        }
    }

    /// Standard deviations between the centre and a limit, for a truncated
    /// normal.
    #[getter]
    fn sigmas(&self) -> Option<f64> {
        match self.inner {
            engine::Distribution::TruncatedNormal { sigmas } => Some(sigmas),
            _ => None,
        }
    }

    /// The value in `[-1, 1]` below which the fraction `u` of all draws lies.
    fn quantile(&self, u: f64) -> f64 {
        self.inner.quantile(u)
    }

    /// The standard deviation, as a fraction of the limit.
    #[getter]
    fn std_dev(&self) -> f64 {
        self.inner.std_dev()
    }

    /// Whether two distributions are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        match self.sigmas() {
            Some(sigmas) => format!("<Distribution {}, limits at {sigmas} sigma>", self.kind()),
            None => format!("<Distribution {}>", self.kind()),
        }
    }
}

/// The surface shape that irregularity, form code B, is given.
#[pyclass(module = "taffeta", name = "IrregularityModel", frozen)]
#[derive(Clone, Copy)]
pub struct Irregularity {
    /// The engine's model.
    inner: engine::IrregularityModel,
}

#[pymethods]
impl Irregularity {
    /// Astigmatism at a random orientation, the default.
    #[staticmethod]
    fn astigmatism() -> Self {
        Self {
            inner: engine::IrregularityModel::Astigmatism,
        }
    }

    /// Astigmatism and primary spherical in equal parts.
    #[staticmethod]
    fn half_astigmatism_half_spherical() -> Self {
        Self {
            inner: engine::IrregularityModel::HalfAstigmatismHalfSpherical,
        }
    }

    /// Noll terms 5 to 11 at random, with equal expected RMS.
    #[staticmethod]
    fn low_order_zernike() -> Self {
        Self {
            inner: engine::IrregularityModel::LowOrderZernike,
        }
    }

    /// `"astigmatism"`, `"half_astigmatism_half_spherical"` or
    /// `"low_order_zernike"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::IrregularityModel::Astigmatism => "astigmatism",
            engine::IrregularityModel::HalfAstigmatismHalfSpherical => "half_astigmatism_half_spherical",
            engine::IrregularityModel::LowOrderZernike => "low_order_zernike",
        }
    }

    /// Whether two models are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<IrregularityModel {}>", self.kind())
    }
}

/// What the height of a power callout, form code A, means on a curved surface.
#[pyclass(module = "taffeta", name = "PowerRule", frozen)]
#[derive(Clone, Copy)]
pub struct Power {
    /// The engine's rule.
    inner: engine::PowerRule,
}

#[pymethods]
impl Power {
    /// The height of a parabola over the test diameter, the default.
    #[staticmethod]
    fn parabolic() -> Self {
        Self {
            inner: engine::PowerRule::Parabolic,
        }
    }

    /// The departure along the surface normal.
    #[staticmethod]
    fn surface_normal() -> Self {
        Self {
            inner: engine::PowerRule::SurfaceNormal,
        }
    }

    /// `"parabolic"` or `"surface_normal"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::PowerRule::Parabolic => "parabolic",
            engine::PowerRule::SurfaceNormal => "surface_normal",
        }
    }

    /// Whether two rules are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<PowerRule {}>", self.kind())
    }
}

/// How a centering error is drawn.
#[pyclass(module = "taffeta", name = "CenteringSampling", frozen)]
#[derive(Clone, Copy)]
pub struct Centering {
    /// The engine's rule.
    inner: engine::CenteringSampling,
}

#[pymethods]
impl Centering {
    /// Evenly over the disc whose radius is the limit, the default.
    #[staticmethod]
    fn uniform_disc() -> Self {
        Self {
            inner: engine::CenteringSampling::UniformDisc,
        }
    }

    /// Independently along x and y, each up to the limit. The total can then
    /// reach √2 times the callout.
    #[staticmethod]
    fn per_axis(distribution: &Distribution) -> Self {
        Self {
            inner: engine::CenteringSampling::PerAxis(distribution.inner),
        }
    }

    /// `"uniform_disc"` or `"per_axis"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::CenteringSampling::UniformDisc => "uniform_disc",
            engine::CenteringSampling::PerAxis(_) => "per_axis",
        }
    }

    /// Whether two rules are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<CenteringSampling {}>", self.kind())
    }
}

/// Which elements share one draw of index and Abbe number.
#[pyclass(module = "taffeta", name = "MeltCorrelation", frozen)]
#[derive(Clone, Copy)]
pub struct Melt {
    /// The engine's rule.
    inner: engine::MeltCorrelation,
}

#[pymethods]
impl Melt {
    /// Every element has its own glass, the default.
    #[staticmethod]
    fn per_element() -> Self {
        Self {
            inner: engine::MeltCorrelation::PerElement,
        }
    }

    /// Elements of one glass name with the same callout come from one melt.
    #[staticmethod]
    fn per_glass() -> Self {
        Self {
            inner: engine::MeltCorrelation::PerGlass,
        }
    }

    /// `"per_element"` or `"per_glass"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::MeltCorrelation::PerElement => "per_element",
            engine::MeltCorrelation::PerGlass => "per_glass",
        }
    }

    /// Whether two rules are the same one.
    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!("<MeltCorrelation {}>", self.kind())
    }
}

/// How a document's tolerances are turned into random draws.
#[pyclass(module = "taffeta", name = "ToleranceOptions", frozen)]
#[derive(Clone, Default)]
pub struct Options {
    /// The engine's options.
    inner: engine::ToleranceOptions,
}

#[pymethods]
impl Options {
    /// Every argument left out keeps the engine's default.
    ///
    /// `coatings` maps the coating names a document may refer to onto stacks. A
    /// reference that is restricted to one catalogue does not find them.
    ///
    /// `mounting` is `"sampled"`, the default, or `"reported"`: the mounting and
    /// joint tolerances of an assembly then only become findings.
    #[new]
    #[pyo3(signature = (*, radius = None, thickness = None, form = None, material = None, centering = None,
                        irregularity = None, power = None, melt = None, coatings = None, roll = None,
                        mounting = "sampled"))]
    #[allow(clippy::too_many_arguments)] // one keyword per engine field
    fn new(
        radius: Option<&Distribution>,
        thickness: Option<&Distribution>,
        form: Option<&Distribution>,
        material: Option<&Distribution>,
        centering: Option<&Centering>,
        irregularity: Option<&Irregularity>,
        power: Option<&Power>,
        melt: Option<&Melt>,
        coatings: Option<HashMap<String, PyRef<'_, Stack>>>,
        roll: Option<&Distribution>,
        mounting: &str,
    ) -> PyResult<Self> {
        let mounting = match mounting {
            "sampled" => engine::MountingErrors::Sampled,
            "reported" => engine::MountingErrors::Reported,
            other => {
                return Err(error::argument(format!(
                    "mounting must be \"sampled\" or \"reported\", got {other:?}"
                )));
            }
        };
        let distribution = |given: Option<&Distribution>| given.map_or_else(Default::default, |d| d.inner);
        let mut catalogue = CoatingCatalogue::new();
        for (name, stack) in coatings.into_iter().flatten() {
            catalogue.insert("python", &name, stack.inner().clone());
        }
        Ok(Self {
            inner: engine::ToleranceOptions {
                radius: distribution(radius),
                thickness: distribution(thickness),
                form: distribution(form),
                material: distribution(material),
                centering: centering.map_or_else(Default::default, |c| c.inner),
                irregularity: irregularity.map_or_else(Default::default, |i| i.inner),
                power: power.map_or_else(Default::default, |p| p.inner),
                melt: melt.map_or_else(Default::default, |m| m.inner),
                coatings: catalogue,
                roll: distribution(roll),
                mounting,
            },
        })
    }

    /// Distribution of radius tolerances.
    #[getter]
    fn radius(&self) -> Distribution {
        Distribution {
            inner: self.inner.radius,
        }
    }

    /// Distribution of thickness tolerances.
    #[getter]
    fn thickness(&self) -> Distribution {
        Distribution {
            inner: self.inner.thickness,
        }
    }

    /// Distribution of form amplitudes.
    #[getter]
    fn form(&self) -> Distribution {
        Distribution { inner: self.inner.form }
    }

    /// Distribution of index and Abbe-number tolerances.
    #[getter]
    fn material(&self) -> Distribution {
        Distribution {
            inner: self.inner.material,
        }
    }

    /// How centering errors are drawn.
    #[getter]
    fn centering(&self) -> Centering {
        Centering {
            inner: self.inner.centering,
        }
    }

    /// The shape of irregularity.
    #[getter]
    fn irregularity(&self) -> Irregularity {
        Irregularity {
            inner: self.inner.irregularity,
        }
    }

    /// What the height of a power callout means on a curved surface.
    #[getter]
    fn power(&self) -> Power {
        Power {
            inner: self.inner.power,
        }
    }

    /// Which elements share a melt.
    #[getter]
    fn melt(&self) -> Melt {
        Melt { inner: self.inner.melt }
    }

    /// Distribution of the roll of parts and groups about their axis.
    #[getter]
    fn roll(&self) -> Distribution {
        Distribution { inner: self.inner.roll }
    }

    /// `"sampled"` or `"reported"`: what becomes of mounting and joint tolerances.
    #[getter]
    fn mounting(&self) -> &'static str {
        match self.inner.mounting {
            engine::MountingErrors::Sampled => "sampled",
            engine::MountingErrors::Reported => "reported",
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "<ToleranceOptions radius {}, thickness {}, form {}, material {}, centering {}, irregularity {}, \
             power {}, melt {}, roll {}, mounting {}>",
            self.radius().kind(),
            self.thickness().kind(),
            self.form().kind(),
            self.material().kind(),
            self.centering().kind(),
            self.irregularity().kind(),
            self.power().kind(),
            self.melt().kind(),
            self.roll().kind(),
            self.mounting()
        )
    }
}

// ---------------------------------------------------------------------- model

/// One callout that is not sampled exactly as written.
#[pyclass(module = "taffeta", name = "ToleranceFinding", frozen, get_all)]
#[derive(Clone)]
pub struct ToleranceFinding {
    /// What happened to the callout.
    kind: String,
    /// Dotted path of the place in the document.
    path: String,
    /// What was done and why.
    detail: String,
}

#[pymethods]
impl ToleranceFinding {
    fn __str__(&self) -> String {
        format!("{}: {}", self.path, self.detail)
    }

    fn __repr__(&self) -> String {
        format!("<ToleranceFinding {}, {}: {}>", self.kind, self.path, self.detail)
    }
}

/// The Python name of a kind of build finding.
pub(crate) fn build_finding_kind(kind: FindingKind) -> &'static str {
    match kind {
        FindingKind::CoatingDropped => "coating_dropped",
        FindingKind::GlassAmbiguous => "glass_ambiguous",
        FindingKind::CoatingAmbiguous => "coating_ambiguous",
        FindingKind::GratingOrderSingle => "grating_order_single",
        FindingKind::ApertureApproximated => "aperture_approximated",
        FindingKind::DispersionModelled => "dispersion_modelled",
        FindingKind::MediumConflict => "medium_conflict",
        FindingKind::CementMissing => "cement_missing",
        FindingKind::NoImagePlane => "no_image_plane",
    }
}

impl ToleranceFinding {
    fn of_callout(finding: &engine::ToleranceFinding) -> Self {
        let kind = match finding.kind {
            engine::ToleranceFindingKind::NotMapped => "not_mapped",
            engine::ToleranceFindingKind::ReportOnly => "report_only",
            engine::ToleranceFindingKind::DoubleCounted => "double_counted",
            engine::ToleranceFindingKind::NoEffect => "no_effect",
            engine::ToleranceFindingKind::Approximated => "approximated",
            engine::ToleranceFindingKind::Check => "check",
            engine::ToleranceFindingKind::NotBudgeted => "not_budgeted",
        };
        Self {
            kind: kind.to_string(),
            path: finding.path.clone(),
            detail: finding.detail.clone(),
        }
    }

    fn of_build(finding: &Finding) -> Self {
        let kind = build_finding_kind(finding.kind);
        Self {
            kind: kind.to_string(),
            path: finding.path.clone(),
            detail: finding.detail.clone(),
        }
    }
}

/// The Python name of a kind of tolerance.
fn kind_name(kind: engine::ToleranceKind) -> &'static str {
    match kind {
        engine::ToleranceKind::Radius => "radius",
        engine::ToleranceKind::Power => "power",
        engine::ToleranceKind::Irregularity => "irregularity",
        engine::ToleranceKind::RotationalIrregularity => "rotational_irregularity",
        engine::ToleranceKind::Tilt => "tilt",
        engine::ToleranceKind::Decenter => "decenter",
        engine::ToleranceKind::Thickness => "thickness",
        engine::ToleranceKind::Index => "index",
        engine::ToleranceKind::AbbeNumber => "abbe_number",
        engine::ToleranceKind::MountTilt => "mount_tilt",
        engine::ToleranceKind::MountDecenter => "mount_decenter",
        engine::ToleranceKind::AxialPosition => "axial_position",
        engine::ToleranceKind::Roll => "roll",
        engine::ToleranceKind::CementWedge => "cement_wedge",
        engine::ToleranceKind::BondThickness => "bond_thickness",
    }
}

/// One sampled manufacturing error.
#[pyclass(module = "taffeta", name = "Tolerance", frozen)]
#[derive(Clone)]
pub struct Tolerance {
    /// The engine's tolerance.
    inner: engine::Tolerance,
}

#[pymethods]
impl Tolerance {
    /// Which error it is.
    #[getter]
    fn kind(&self) -> &'static str {
        kind_name(self.inner.kind)
    }

    /// Dotted path of the callout it comes from.
    #[getter]
    fn path(&self) -> String {
        self.inner.path.clone()
    }

    /// Rows of the system it acts on.
    #[getter]
    fn surfaces(&self) -> Vec<usize> {
        self.inner.surfaces.clone()
    }

    /// Lower limit, in `unit`.
    #[getter]
    fn minus(&self) -> f64 {
        self.inner.minus
    }

    /// Upper limit, in `unit`.
    #[getter]
    fn plus(&self) -> f64 {
        self.inner.plus
    }

    /// Unit of the limits.
    #[getter]
    fn unit(&self) -> &'static str {
        self.inner.unit
    }

    /// The middle of the band.
    #[getter]
    fn centre(&self) -> f64 {
        self.inner.centre()
    }

    /// Half the width of the band.
    #[getter]
    fn half_width(&self) -> f64 {
        self.inner.half_width()
    }

    /// How many numbers describe one draw.
    #[getter]
    fn components(&self) -> usize {
        self.inner.components()
    }

    /// How many sampling dimensions one draw takes.
    #[getter]
    fn dimensions(&self) -> usize {
        self.inner.dimensions()
    }

    /// Standard deviation of each component, in `unit`.
    #[getter]
    fn std_devs(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.std_devs())
    }

    fn __repr__(&self) -> String {
        format!(
            "<Tolerance {} {:+} to {:+} {}, {}>",
            self.kind(),
            self.inner.minus,
            self.inner.plus,
            self.inner.unit,
            self.inner.path
        )
    }
}

/// `3 findings`, `1 finding`.
fn count_of(count: usize, what: &str) -> String {
    format!("{count} {what}{}", if count == 1 { "" } else { "s" })
}

/// Either document class, as an argument.
#[derive(FromPyObject)]
enum DocumentArgument<'py> {
    /// One part.
    Component(PyRef<'py, format1::Component>),
    /// Placed parts.
    Assembly(PyRef<'py, format1::Assembly>),
}

/// The tolerances of one document, ready to perturb the system it describes.
#[pyclass(module = "taffeta", name = "ToleranceModel", frozen)]
#[derive(Clone)]
pub struct Model {
    /// The engine's model.
    inner: engine::ToleranceModel,
}

impl Model {
    fn build(
        py: Python<'_>,
        document: &Document,
        components: &HashMap<String, ComponentDocument>,
        catalogue: Option<&Library>,
        options: Option<&Options>,
    ) -> PyResult<Self> {
        let library: MaterialLibrary = catalogue.map_or_else(shared_presets, Library::inner_clone);
        let options = options.map(|options| options.inner.clone()).unwrap_or_default();
        let load = format1::loader(components);
        let inner = py
            .detach(|| match document {
                Document::Component(component) => engine::ToleranceModel::from_component(component, &library, &options),
                Document::Assembly(assembly) => {
                    engine::ToleranceModel::from_assembly(assembly, &load, &library, &options)
                }
            })
            .map_err(error::taffeta)?;
        Ok(Self { inner })
    }

    /// How many findings of both kinds a run on this model leaves behind.
    fn all_findings(&self) -> usize {
        self.inner.findings().len() + self.inner.build_findings().len()
    }
}

#[pymethods]
impl Model {
    /// Reads a `taffeta.component/1` or `taffeta.assembly/1` file.
    ///
    /// An assembly's component paths start at its own folder. `components` maps
    /// the names an assembly uses to the text of component documents, and is
    /// searched first.
    ///
    /// # Errors
    /// [`FormatError`][crate::error::FormatError] for a file that cannot be read
    /// or parsed; [`TaffetaError`][crate::error::TaffetaError] for a document
    /// that cannot be built or a limit that is not usable.
    #[staticmethod]
    #[pyo3(signature = (path, catalogue = None, options = None, components = None))]
    #[allow(clippy::needless_pass_by_value)]
    fn from_file(
        py: Python<'_>,
        path: PathBuf,
        catalogue: Option<&Library>,
        options: Option<&Options>,
        components: Option<HashMap<String, String>>,
    ) -> PyResult<Self> {
        let document = parse_document(&read_text(&path)?, &path.display().to_string())?;
        let folder = path.parent().unwrap_or_else(|| Path::new(""));
        let components = match &document {
            Document::Component(_) => HashMap::new(),
            Document::Assembly(assembly) => load_components(
                assembly,
                &from_texts(&components.unwrap_or_default()),
                Some(folder),
                &read_component,
            )?,
        };
        Self::build(py, &document, &components, catalogue, options)
    }

    /// Reads the text of a component or an assembly document.
    ///
    /// `components` maps the names an assembly uses to the text of component
    /// documents. No file is opened.
    ///
    /// # Errors
    /// See [`Model::from_file`].
    #[staticmethod]
    #[pyo3(signature = (text, catalogue = None, options = None, components = None))]
    fn from_text(
        py: Python<'_>,
        text: &str,
        catalogue: Option<&Library>,
        options: Option<&Options>,
        components: Option<HashMap<String, String>>,
    ) -> PyResult<Self> {
        let document = parse_document(text, "the document")?;
        let components = match &document {
            Document::Component(_) => HashMap::new(),
            Document::Assembly(assembly) => load_components(
                assembly,
                &from_texts(&components.unwrap_or_default()),
                None,
                &read_component,
            )?,
        };
        Self::build(py, &document, &components, catalogue, options)
    }

    /// Reads a `ComponentDocument` or an `AssemblyDocument`.
    ///
    /// `components` maps the names an assembly uses to `ComponentDocument`
    /// objects. A path that is not among them starts at the folder the assembly
    /// was read from.
    ///
    /// # Errors
    /// See [`Model::from_file`].
    #[staticmethod]
    #[pyo3(signature = (document, catalogue = None, options = None, components = None))]
    fn from_document(
        py: Python<'_>,
        document: DocumentArgument<'_>,
        catalogue: Option<&Library>,
        options: Option<&Options>,
        components: Option<HashMap<String, PyRef<'_, format1::Component>>>,
    ) -> PyResult<Self> {
        let given = format1::given_components(components);
        let (document, components) = match document {
            DocumentArgument::Component(component) => {
                (Document::Component(Box::new(component.inner.clone())), HashMap::new())
            }
            DocumentArgument::Assembly(assembly) => (
                Document::Assembly(Box::new(assembly.inner.clone())),
                assembly.components(&given, None, true)?,
            ),
        };
        Self::build(py, &document, &components, catalogue, options)
    }

    /// The sampled errors.
    fn tolerances(&self) -> Vec<Tolerance> {
        self.inner
            .tolerances()
            .iter()
            .map(|tolerance| Tolerance {
                inner: tolerance.clone(),
            })
            .collect()
    }

    /// Every stated callout that is not sampled exactly as written.
    fn findings(&self) -> Vec<ToleranceFinding> {
        self.inner.findings().iter().map(ToleranceFinding::of_callout).collect()
    }

    /// What building the nominal system could not carry exactly.
    fn build_findings(&self) -> Vec<ToleranceFinding> {
        self.inner
            .build_findings()
            .iter()
            .map(ToleranceFinding::of_build)
            .collect()
    }

    /// The system without any error, with its image plane.
    #[getter]
    fn nominal(&self) -> System {
        System::wrap(self.inner.nominal().clone())
    }

    /// The document's design wavelength in nm, or the d line.
    #[getter]
    fn reference_wavelength_nm(&self) -> f64 {
        self.inner.reference_wavelength_nm()
    }

    /// Length of the list of errors that describes one build.
    #[getter]
    fn components(&self) -> usize {
        self.inner.components()
    }

    /// Sampling dimensions of one build.
    #[getter]
    fn dimensions(&self) -> usize {
        self.inner.dimensions()
    }

    /// The same model with every limit multiplied by `factor`.
    #[must_use]
    fn scaled(&self, factor: f64) -> Self {
        Self {
            inner: self.inner.scaled(factor),
        }
    }

    /// The system built with a list of errors, before any refocusing.
    ///
    /// `errors` has `components` entries, tolerance after tolerance, in the unit
    /// of each. It is what a row of `MonteCarloResult.errors` holds.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for a list of the wrong
    /// length, or an error a surface cannot take.
    #[allow(clippy::needless_pass_by_value)]
    fn system(&self, errors: Vec<f64>) -> PyResult<System> {
        Ok(System::wrap(self.inner.system(&errors).map_err(error::taffeta)?))
    }

    fn __str__(&self) -> String {
        let mut text = self.__repr__();
        for finding in self.findings().iter().chain(&self.build_findings()) {
            text.push_str(&format!("\n  {}: {}", finding.kind, finding.__str__()));
        }
        text
    }

    fn __repr__(&self) -> String {
        format!(
            "<ToleranceModel {}, {} dimensions, {}, {}>",
            count_of(self.inner.tolerances().len(), "tolerance"),
            self.inner.dimensions(),
            count_of(self.inner.findings().len(), "finding"),
            count_of(self.inner.build_findings().len(), "build finding"),
        )
    }
}

// ---------------------------------------------------------------- measurement

/// A figure measured on every build.
#[pyclass(module = "taffeta", name = "Metric", frozen)]
#[derive(Clone)]
pub struct Metric {
    /// The engine's metric.
    inner: engine::Metric,
}

#[pymethods]
impl Metric {
    /// RMS spot radius about the centroid, in mm, all wavelengths together.
    #[staticmethod]
    fn rms_spot(field: &Field, wavelengths_nm: Vec<f64>) -> Self {
        Self {
            inner: engine::Metric::RmsSpot {
                field: field.inner(),
                wavelengths_nm,
            },
        }
    }

    /// RMS wavefront error about its mean, in waves.
    #[staticmethod]
    fn rms_wavefront(field: &Field, wavelength_nm: f64) -> Self {
        Self {
            inner: engine::Metric::RmsWavefront {
                field: field.inner(),
                wavelength_nm,
            },
        }
    }

    /// Geometric MTF at one spatial frequency.
    ///
    /// # Errors
    /// `ValueError` for a direction other than `"tangential"`, `"sagittal"` or
    /// `"lowest"`.
    #[staticmethod]
    #[pyo3(signature = (field, wavelength_nm, frequency_cpmm, direction = "lowest"))]
    fn mtf(field: &Field, wavelength_nm: f64, frequency_cpmm: f64, direction: &str) -> PyResult<Self> {
        let direction = match direction {
            "tangential" => engine::MtfDirection::Tangential,
            "sagittal" => engine::MtfDirection::Sagittal,
            "lowest" => engine::MtfDirection::Lowest,
            other => {
                return Err(PyValueError::new_err(format!(
                    "unknown direction {other:?}: expected \"tangential\", \"sagittal\" or \"lowest\""
                )));
            }
        };
        Ok(Self {
            inner: engine::Metric::Mtf {
                field: field.inner(),
                wavelength_nm,
                frequency_cpmm,
                direction,
            },
        })
    }

    /// Effective focal length in mm.
    #[staticmethod]
    fn focal_length(wavelength_nm: f64) -> Self {
        Self {
            inner: engine::Metric::FocalLength { wavelength_nm },
        }
    }

    /// Distance from the last optical surface to the paraxial focus, in mm.
    #[staticmethod]
    fn back_focus(wavelength_nm: f64) -> Self {
        Self {
            inner: engine::Metric::BackFocus { wavelength_nm },
        }
    }

    /// Distance in mm the chief ray's image point moves from the nominal one.
    #[staticmethod]
    fn boresight(field: &Field, wavelength_nm: f64) -> Self {
        Self {
            inner: engine::Metric::Boresight {
                field: field.inner(),
                wavelength_nm,
            },
        }
    }

    /// The name of the constructor it came from.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::Metric::RmsSpot { .. } => "rms_spot",
            engine::Metric::RmsWavefront { .. } => "rms_wavefront",
            engine::Metric::Mtf { .. } => "mtf",
            engine::Metric::FocalLength { .. } => "focal_length",
            engine::Metric::BackFocus { .. } => "back_focus",
            engine::Metric::Boresight { .. } => "boresight",
        }
    }

    /// Whether a larger value is a better one.
    #[getter]
    fn larger_is_better(&self) -> bool {
        self.inner.larger_is_better()
    }

    fn __repr__(&self) -> String {
        format!("<Metric {:?}>", self.inner)
    }
}

/// Moves the image plane along the axis before a build is measured.
#[pyclass(module = "taffeta", name = "BackFocus", frozen)]
#[derive(Clone)]
pub struct Refocus {
    /// The engine's compensator.
    inner: engine::BackFocus,
}

#[pymethods]
impl Refocus {
    /// Follows the paraxial focus. It does not see irregularity.
    #[staticmethod]
    fn paraxial(wavelength_nm: f64) -> Self {
        Self {
            inner: engine::BackFocus::Paraxial { wavelength_nm },
        }
    }

    /// Searches for the image position with the best value of a spot, wavefront
    /// or MTF metric. The search starts within `range_mm` of the paraxial focus
    /// and widens by itself.
    #[staticmethod]
    #[pyo3(signature = (metric, range_mm = 0.1))]
    fn best(metric: &Metric, range_mm: f64) -> Self {
        Self {
            inner: engine::BackFocus::Best {
                metric: metric.inner.clone(),
                range_mm,
            },
        }
    }

    /// `"paraxial"` or `"best"`.
    fn kind(&self) -> &'static str {
        match self.inner {
            engine::BackFocus::Paraxial { .. } => "paraxial",
            engine::BackFocus::Best { .. } => "best",
        }
    }

    fn __repr__(&self) -> String {
        format!("<BackFocus {}>", self.kind())
    }
}

/// Leaves the image plane where the errors put it.
#[pyclass(module = "taffeta", name = "NoCompensation", frozen)]
#[derive(Clone, Copy)]
pub struct NoCompensation;

#[pymethods]
impl NoCompensation {
    #[new]
    fn new() -> Self {
        Self
    }

    #[allow(clippy::unused_self)] // a Python method needs its receiver
    fn __repr__(&self) -> &'static str {
        "<NoCompensation>"
    }
}

/// Either compensator, as an argument.
#[derive(FromPyObject)]
enum CompensatorArgument<'py> {
    /// A refocus.
    BackFocus(PyRef<'py, Refocus>),
    /// None at all.
    #[allow(dead_code)] // only its type matters
    NoCompensation(PyRef<'py, NoCompensation>),
}

/// The rays every build is measured with.
#[pyclass(module = "taffeta", name = "MetricRays", frozen)]
#[derive(Clone, Default)]
pub struct MetricRays {
    /// The engine's rays.
    inner: engine::MetricRays,
}

#[pymethods]
impl MetricRays {
    /// Every argument left out keeps the engine's default: 128 Sobol pupil
    /// points, paraxial aiming, and an MTF from 256 points in 2 scrambles.
    ///
    /// # Errors
    /// [`CoreError`][crate::error::CoreError] for an aiming mode other than
    /// `"paraxial"` or `"real"`.
    #[new]
    #[pyo3(signature = (pupil = None, aiming = "paraxial", mtf = None))]
    fn new(pupil: Option<&Pattern>, aiming: &str, mtf: Option<&Sampled>) -> PyResult<Self> {
        let default = engine::MetricRays::default();
        Ok(Self {
            inner: engine::MetricRays {
                pupil: pupil.map_or(default.pupil, Pattern::inner),
                aiming: aiming_mode(aiming)?,
                mtf: mtf.map_or(default.mtf, Sampled::inner),
            },
        })
    }

    /// `"paraxial"` or `"real"`.
    #[getter]
    fn aiming(&self) -> &'static str {
        aiming_name(self.inner.aiming)
    }

    /// Sampling of the MTF.
    #[getter]
    fn mtf(&self) -> Sampled {
        Sampled::wrap(self.inner.mtf)
    }

    /// How many pupil points a spot or a wavefront is measured with.
    #[getter]
    fn pupil_points(&self) -> usize {
        self.inner.pupil.count()
    }

    fn __repr__(&self) -> String {
        format!(
            "<MetricRays {} pupil points, {} aiming>",
            self.pupil_points(),
            self.aiming()
        )
    }
}

/// One measured build.
#[pyclass(module = "taffeta", name = "Measured", frozen)]
#[derive(Clone)]
pub struct Measured {
    /// The engine's measurement.
    inner: engine::Measured,
}

impl Measured {
    fn wrap(inner: &engine::Measured) -> Self {
        Self { inner: inner.clone() }
    }
}

#[pymethods]
impl Measured {
    /// One value per metric.
    #[getter]
    fn values(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.values.clone())
    }

    /// The compensator's adjustment in mm.
    #[getter]
    fn adjustment_mm(&self) -> f64 {
        self.inner.adjustment_mm
    }

    /// The smallest share of launched rays that reached the image.
    #[getter]
    fn transmitted(&self) -> f64 {
        self.inner.transmitted
    }

    fn __repr__(&self) -> String {
        format!(
            "<Measured {:?}, adjusted {:+.6} mm, transmitted {:.3}>",
            self.inner.values, self.inner.adjustment_mm, self.inner.transmitted
        )
    }
}

/// What to measure on every build, and what to adjust first.
#[pyclass(module = "taffeta", name = "Evaluation", frozen)]
#[derive(Clone)]
pub struct Evaluation {
    /// The engine's evaluation.
    inner: engine::Evaluation,
}

#[pymethods]
impl Evaluation {
    /// Measures `metrics` after `compensator` has adjusted the build.
    ///
    /// The compensator has no default: refocusing or not changes every result.
    #[new]
    #[pyo3(signature = (metrics, compensator, rays = None))]
    #[allow(clippy::needless_pass_by_value)]
    fn new(metrics: Vec<PyRef<'_, Metric>>, compensator: CompensatorArgument<'_>, rays: Option<&MetricRays>) -> Self {
        let metrics = metrics.iter().map(|metric| metric.inner.clone()).collect();
        // The wavelength belongs to the paraxial default, which is replaced here.
        let evaluation = engine::Evaluation::new(metrics, taffeta::core::material::lines::D);
        let mut inner = match compensator {
            CompensatorArgument::BackFocus(focus) => evaluation.with_compensator(focus.inner.clone()),
            CompensatorArgument::NoCompensation(_) => evaluation.with_compensator(engine::NoCompensation),
        };
        if let Some(rays) = rays {
            inner.rays = rays.inner.clone();
        }
        Self { inner }
    }

    /// The figures to measure.
    fn metrics(&self) -> Vec<Metric> {
        self.inner
            .metrics
            .iter()
            .map(|metric| Metric { inner: metric.clone() })
            .collect()
    }

    /// Measures one system by itself, as its own nominal. A boresight is then
    /// zero.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] when there is no metric, or
    /// one that cannot be measured.
    fn measure(&self, py: Python<'_>, system: &System) -> PyResult<Measured> {
        let system = system.inner().clone();
        let inner = py.detach(|| self.inner.measure(&system)).map_err(error::taffeta)?;
        Ok(Measured { inner })
    }

    /// The build as it is measured: refocused against `nominal`, with the size
    /// of the adjustment in mm.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] when the build cannot be
    /// adjusted.
    fn compensate(&self, py: Python<'_>, nominal: &System, build: &System) -> PyResult<(System, f64)> {
        let (nominal, build) = (nominal.inner().clone(), build.inner().clone());
        let (system, adjustment_mm) = py
            .detach(|| self.inner.compensator.compensate(&nominal, build, &self.inner.rays))
            .map_err(error::taffeta)?;
        Ok((System::wrap(system), adjustment_mm))
    }

    fn __repr__(&self) -> String {
        format!(
            "<Evaluation {}, {:?}>",
            count_of(self.inner.metrics.len(), "metric"),
            self.inner.compensator
        )
    }
}

// ---------------------------------------------------------------- sensitivity

/// The effect of one component of one tolerance.
#[pyclass(module = "taffeta", name = "Sensitivity", frozen, get_all)]
#[derive(Clone)]
pub struct Sensitivity {
    /// Index into `ToleranceModel.tolerances()`.
    tolerance: usize,
    /// Which component of it.
    component: usize,
    /// The build with only this error, at its lower limit.
    at_minus: Option<Measured>,
    /// The same at its upper limit.
    at_plus: Option<Measured>,
}

#[pymethods]
impl Sensitivity {
    fn __repr__(&self) -> String {
        format!(
            "<Sensitivity tolerance {}, component {}>",
            self.tolerance, self.component
        )
    }
}

/// What the sensitivities predict for a random build.
#[pyclass(module = "taffeta", name = "RssPrediction", frozen, get_all)]
#[derive(Clone, Copy)]
pub struct Rss {
    /// Expected value.
    mean: f64,
    /// Standard deviation: the root sum of squares of each error's own.
    std_dev: f64,
    /// Root sum of squares of the largest change each error makes at a limit.
    change_at_limits: f64,
}

#[pymethods]
impl Rss {
    fn __repr__(&self) -> String {
        format!("<RssPrediction {:.6} ± {:.6}>", self.mean, self.std_dev)
    }
}

/// The one-at-a-time pass over a model.
#[pyclass(module = "taffeta", name = "SensitivityReport", frozen)]
#[derive(Clone)]
pub struct Sensitivities {
    /// The engine's report.
    inner: engine::SensitivityReport,
}

impl Sensitivities {
    /// The engine panics on an unknown metric, so it is checked here.
    fn metric(&self, metric: usize) -> PyResult<usize> {
        let count = self.inner.nominal.values.len();
        if metric < count {
            Ok(metric)
        } else {
            Err(PyIndexError::new_err(format!(
                "metric {metric} does not exist: the evaluation has {}",
                count_of(count, "metric")
            )))
        }
    }
}

#[pymethods]
impl Sensitivities {
    /// Measures every error of the model alone, at both of its limits.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] when the nominal system
    /// cannot be measured.
    #[staticmethod]
    fn run(py: Python<'_>, model: &Model, evaluation: &Evaluation) -> PyResult<Self> {
        let inner = py
            .detach(|| engine::SensitivityReport::run(&model.inner, &evaluation.inner))
            .map_err(error::taffeta)?;
        Ok(Self { inner })
    }

    /// The nominal build.
    #[getter]
    fn nominal(&self) -> Measured {
        Measured::wrap(&self.inner.nominal)
    }

    /// One entry per component, in the order of the model's error list.
    fn entries(&self) -> Vec<Sensitivity> {
        self.inner
            .entries
            .iter()
            .map(|entry| Sensitivity {
                tolerance: entry.tolerance,
                component: entry.component,
                at_minus: entry.at_minus.as_ref().map(Measured::wrap),
                at_plus: entry.at_plus.as_ref().map(Measured::wrap),
            })
            .collect()
    }

    /// The tolerances by the largest change they make to one metric at a limit,
    /// largest first: `(index, change)`.
    ///
    /// # Errors
    /// `IndexError` for a metric the evaluation does not have.
    fn ranking(&self, metric: usize) -> PyResult<Vec<(usize, f64)>> {
        Ok(self.inner.ranking(self.metric(metric)?))
    }

    /// The tolerances by their share in all metrics together, largest first.
    fn order(&self) -> Vec<usize> {
        self.inner.order()
    }

    /// Adds the sensitivities up into a prediction for one metric.
    ///
    /// # Errors
    /// `IndexError` for a metric the evaluation does not have.
    fn rss(&self, metric: usize) -> PyResult<Rss> {
        let engine::RssPrediction {
            mean,
            std_dev,
            change_at_limits,
        } = self.inner.rss(self.metric(metric)?);
        Ok(Rss {
            mean,
            std_dev,
            change_at_limits,
        })
    }

    /// How many entries there are.
    fn __len__(&self) -> usize {
        self.inner.entries.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<SensitivityReport {} error components, {}>",
            self.inner.entries.len(),
            count_of(self.inner.nominal.values.len(), "metric")
        )
    }
}

// ---------------------------------------------------------------- Monte Carlo

/// What a metric must do for a build to pass.
#[pyclass(module = "taffeta", name = "Requirement", frozen)]
#[derive(Clone, Copy)]
pub struct Requirement {
    /// The engine's requirement.
    inner: engine::Requirement,
}

#[pymethods]
impl Requirement {
    /// At most this value.
    #[staticmethod]
    fn at_most(limit: f64) -> Self {
        Self {
            inner: engine::Requirement::AtMost(limit),
        }
    }

    /// At least this value.
    #[staticmethod]
    fn at_least(limit: f64) -> Self {
        Self {
            inner: engine::Requirement::AtLeast(limit),
        }
    }

    /// Between two values, both allowed.
    #[staticmethod]
    fn between(low: f64, high: f64) -> Self {
        Self {
            inner: engine::Requirement::Between(low, high),
        }
    }

    /// Whether a value meets it.
    fn is_met(&self, value: f64) -> bool {
        self.inner.is_met(value)
    }

    fn __repr__(&self) -> String {
        match self.inner {
            engine::Requirement::AtMost(limit) => format!("<Requirement at most {limit}>"),
            engine::Requirement::AtLeast(limit) => format!("<Requirement at least {limit}>"),
            engine::Requirement::Between(low, high) => format!("<Requirement between {low} and {high}>"),
        }
    }
}

/// A value and the interval it lies in at the run's confidence.
#[pyclass(module = "taffeta", name = "Interval", frozen, get_all)]
#[derive(Clone, Copy)]
pub struct Interval {
    /// The estimate.
    value: f64,
    /// Lower end.
    low: f64,
    /// Upper end.
    high: f64,
}

#[pymethods]
impl Interval {
    fn __repr__(&self) -> String {
        format!("<Interval {} [{}, {}]>", self.value, self.low, self.high)
    }
}

impl Interval {
    fn wrap(inner: engine::Interval) -> Self {
        let engine::Interval { value, low, high } = inner;
        Self { value, low, high }
    }
}

/// A share of passing builds.
#[pyclass(module = "taffeta", name = "Yield", frozen, get_all)]
#[derive(Clone, Copy)]
pub struct Yield {
    /// The share with its Wilson interval.
    share: Interval,
    /// Standard error of the share from the spread between scrambles.
    standard_error: f64,
}

#[pymethods]
impl Yield {
    fn __repr__(&self) -> String {
        let Interval { value, low, high } = self.share;
        format!(
            "<Yield {value:.4} [{low:.4}, {high:.4}], standard error {:.4}>",
            self.standard_error
        )
    }
}

impl Yield {
    fn wrap(inner: engine::Yield) -> Self {
        Self {
            share: Interval::wrap(inner.share),
            standard_error: inner.standard_error,
        }
    }
}

/// The distribution of one metric.
#[pyclass(module = "taffeta", name = "MetricSummary", frozen, get_all)]
#[derive(Clone)]
pub struct MetricSummary {
    /// Its value without errors.
    nominal: f64,
    /// Mean over the builds that could be measured.
    mean: f64,
    /// Standard deviation over the same builds.
    std_dev: f64,
    /// Each requested share and the value below which that share of builds lies.
    percentiles: Vec<(f64, Interval)>,
    /// The share of all builds that meet this metric's requirement.
    yielded: Option<Yield>,
}

#[pymethods]
impl MetricSummary {
    fn __repr__(&self) -> String {
        format!(
            "<MetricSummary nominal {:.6}, mean {:.6}, sd {:.6}>",
            self.nominal, self.mean, self.std_dev
        )
    }
}

impl MetricSummary {
    fn wrap(inner: &engine::MetricSummary) -> Self {
        Self {
            nominal: inner.nominal,
            mean: inner.mean,
            std_dev: inner.std_dev,
            percentiles: inner
                .percentiles
                .iter()
                .map(|&(share, interval)| (share, Interval::wrap(interval)))
                .collect(),
            yielded: inner.yielded.map(Yield::wrap),
        }
    }
}

/// One random build.
#[pyclass(module = "taffeta", name = "Trial", frozen)]
#[derive(Clone)]
pub struct Trial {
    /// The engine's trial.
    inner: engine::Trial,
}

#[pymethods]
impl Trial {
    /// Its number in the run.
    #[getter]
    fn index(&self) -> usize {
        self.inner.index
    }

    /// Its errors, as `ToleranceModel.system` takes them.
    #[getter]
    fn errors(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.errors.clone())
    }

    /// What was measured, or `None` for a build that could not be.
    #[getter]
    fn measured(&self) -> Option<Measured> {
        self.inner.outcome.as_ref().ok().map(Measured::wrap)
    }

    /// Why nothing could be measured, or `None`.
    #[getter]
    fn failure(&self) -> Option<String> {
        self.inner.outcome.as_ref().err().cloned()
    }

    fn __repr__(&self) -> String {
        match &self.inner.outcome {
            Ok(measured) => format!("<Trial {}: {:?}>", self.inner.index, measured.values),
            Err(reason) => format!("<Trial {} failed: {reason}>", self.inner.index),
        }
    }
}

/// A Monte Carlo run over the tolerances of a model.
#[pyclass(module = "taffeta", name = "MonteCarlo", frozen)]
#[derive(Clone)]
pub struct MonteCarlo {
    /// The engine's settings.
    inner: engine::MonteCarlo,
}

#[pymethods]
impl MonteCarlo {
    /// `requirements` has one entry per metric, `None` to only report it. Left
    /// out, no metric has one.
    #[new]
    #[pyo3(signature = (evaluation, requirements = None, *, trials = 1024, batches = 8, sequence = None, seed = 0,
                        percentiles = None, confidence = 0.95))]
    #[allow(clippy::too_many_arguments)] // one keyword per engine field
    fn new(
        evaluation: &Evaluation,
        requirements: Option<Vec<Option<PyRef<'_, Requirement>>>>,
        trials: usize,
        batches: usize,
        sequence: Option<&Sequence>,
        seed: u64,
        percentiles: Option<Vec<f64>>,
        confidence: f64,
    ) -> Self {
        let evaluation = evaluation.inner.clone();
        let requirements = match requirements {
            Some(given) => given.iter().map(|each| each.as_ref().map(|each| each.inner)).collect(),
            None => vec![None; evaluation.metrics.len()],
        };
        let mut inner = engine::MonteCarlo::new(evaluation, requirements);
        inner.trials = trials;
        inner.batches = batches;
        inner.seed = seed;
        inner.confidence = confidence;
        if let Some(sequence) = sequence {
            inner.sequence = sequence.inner();
        }
        if let Some(percentiles) = percentiles {
            inner.percentiles = percentiles;
        }
        Self { inner }
    }

    /// Number of builds.
    #[getter]
    fn trials(&self) -> usize {
        self.inner.trials
    }

    /// Independent scrambles of the sequence. Trial `i` belongs to batch
    /// `i % batches`.
    #[getter]
    fn batches(&self) -> usize {
        self.inner.batches
    }

    /// The point-sequence family.
    #[getter]
    fn sequence(&self) -> Sequence {
        Sequence::from_engine(self.inner.sequence)
    }

    /// Seed of the whole run.
    #[getter]
    fn seed(&self) -> u64 {
        self.inner.seed
    }

    /// Shares, from 0 to 1, at which percentiles are reported.
    #[getter]
    fn percentiles(&self) -> Vec<f64> {
        self.inner.percentiles.clone()
    }

    /// Confidence of the intervals.
    #[getter]
    fn confidence(&self) -> f64 {
        self.inner.confidence
    }

    /// Runs every trial and sums them up. The result does not depend on the
    /// number of threads.
    ///
    /// # Errors
    /// [`TaffetaError`][crate::error::TaffetaError] for settings that cannot be
    /// run, or a nominal system that cannot be measured. A trial that cannot be
    /// measured is a build that fails, not an error.
    fn run(&self, py: Python<'_>, model: &Model) -> PyResult<Outcome> {
        let inner = py.detach(|| self.inner.run(&model.inner)).map_err(error::taffeta)?;
        Ok(Outcome {
            inner,
            components: model.inner.components(),
            findings: model.all_findings(),
        })
    }

    /// Builds and measures one trial alone, exactly as the run does.
    ///
    /// Past 32 dimensions this repeats the sensitivity pass of the run.
    ///
    /// # Errors
    /// `IndexError` for a trial the run does not have, and the errors of
    /// [`MonteCarlo::run`].
    fn trial(&self, py: Python<'_>, model: &Model, index: usize) -> PyResult<Trial> {
        check_trial(index, self.inner.trials)?;
        let inner = py
            .detach(|| Ok(self.inner.prepare(&model.inner)?.trial(index)))
            .map_err(error::taffeta)?;
        Ok(Trial { inner })
    }

    fn __repr__(&self) -> String {
        format!(
            "<MonteCarlo {} trials in {} batches, {} sequence, seed {}>",
            self.inner.trials,
            self.inner.batches,
            self.sequence().label(),
            self.inner.seed
        )
    }
}

fn check_trial(index: usize, trials: usize) -> PyResult<()> {
    if index < trials {
        Ok(())
    } else {
        Err(PyIndexError::new_err(format!(
            "trial {index} does not exist: the run has {}",
            count_of(trials, "trial")
        )))
    }
}

/// The result of a Monte Carlo run.
#[pyclass(module = "taffeta", name = "MonteCarloResult", frozen)]
pub struct Outcome {
    /// The engine's result.
    inner: engine::MonteCarloResult,
    /// Length of one error list, for a run without trials to read it from.
    components: usize,
    /// Findings of the model that was run.
    findings: usize,
}

impl Outcome {
    /// One number per trial, NaN for a build that could not be measured.
    fn column(&self, py: Python<'_>, read: impl Fn(&engine::Measured) -> f64) -> Py<PyArray1<f64>> {
        let values = self
            .inner
            .trials
            .iter()
            .map(|trial| trial.outcome.as_ref().map_or(f64::NAN, &read));
        array1(py, values.collect())
    }
}

#[pymethods]
impl Outcome {
    /// The system without errors, compensated like every build.
    #[getter]
    fn nominal(&self) -> Measured {
        Measured::wrap(&self.inner.nominal)
    }

    /// One summary per metric.
    #[getter]
    fn metrics(&self) -> Vec<MetricSummary> {
        self.inner.metrics.iter().map(MetricSummary::wrap).collect()
    }

    /// The share of builds that meet every requirement.
    #[getter]
    fn yielded(&self) -> Yield {
        Yield::wrap(self.inner.yielded)
    }

    /// Builds that could not be measured. They count as failures in every yield.
    #[getter]
    fn failed(&self) -> usize {
        self.inner.failed
    }

    /// Dimensions sampled with Sobol points.
    #[getter]
    fn sobol_dimensions(&self) -> usize {
        self.inner.sobol_dimensions
    }

    /// Dimensions sampled pseudo-randomly.
    #[getter]
    fn pseudo_dimensions(&self) -> usize {
        self.inner.pseudo_dimensions
    }

    /// How many findings the model had, build findings included.
    #[getter]
    fn finding_count(&self) -> usize {
        self.findings
    }

    /// The measured values, `(trials, metrics)`. NaN for a failed build.
    #[getter]
    fn values(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let metrics = self.inner.metrics.len();
        let rows: Vec<Vec<f64>> = self
            .inner
            .trials
            .iter()
            .map(|trial| {
                trial
                    .outcome
                    .as_ref()
                    .map_or_else(|_| vec![f64::NAN; metrics], |measured| measured.values.clone())
            })
            .collect();
        array2(py, &rows, metrics)
    }

    /// The errors of every build, `(trials, components)`.
    #[getter]
    fn errors(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self.inner.trials.iter().map(|trial| trial.errors.clone()).collect();
        array2(py, &rows, self.components)
    }

    /// The compensator's adjustment of every build in mm. NaN for a failed build.
    #[getter]
    fn adjustments_mm(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        self.column(py, |measured| measured.adjustment_mm)
    }

    /// The smallest share of rays that reached the image, for every build. NaN
    /// for a failed build.
    #[getter]
    fn transmitted(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        self.column(py, |measured| measured.transmitted)
    }

    /// Whether each build could be measured.
    #[getter]
    fn measurable(&self, py: Python<'_>) -> Py<PyArray1<bool>> {
        array1_bool(
            py,
            self.inner.trials.iter().map(|trial| trial.outcome.is_ok()).collect(),
        )
    }

    /// The builds that could not be measured, and why.
    fn failures(&self) -> Vec<(usize, String)> {
        self.inner
            .trials
            .iter()
            .filter_map(|trial| Some((trial.index, trial.outcome.as_ref().err()?.clone())))
            .collect()
    }

    /// One build of the run.
    ///
    /// # Errors
    /// `IndexError` for a trial the run does not have.
    fn trial(&self, index: usize) -> PyResult<Trial> {
        check_trial(index, self.inner.trials.len())?;
        Ok(Trial {
            inner: self.inner.trials[index].clone(),
        })
    }

    /// How many builds there are.
    fn __len__(&self) -> usize {
        self.inner.trials.len()
    }

    fn __repr__(&self) -> String {
        let share = self.inner.yielded.share;
        format!(
            "<MonteCarloResult {} trials, {} failed, yield {:.4} [{:.4}, {:.4}], {}>",
            self.inner.trials.len(),
            self.inner.failed,
            share.value,
            share.low,
            share.high,
            count_of(self.findings, "model finding")
        )
    }
}

/// Registers the module's classes.
///
/// # Errors
/// Propagates a failed `add_class`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Distribution>()?;
    m.add_class::<Irregularity>()?;
    m.add_class::<Power>()?;
    m.add_class::<Centering>()?;
    m.add_class::<Melt>()?;
    m.add_class::<Options>()?;
    m.add_class::<ToleranceFinding>()?;
    m.add_class::<Tolerance>()?;
    m.add_class::<Model>()?;
    m.add_class::<Metric>()?;
    m.add_class::<Refocus>()?;
    m.add_class::<NoCompensation>()?;
    m.add_class::<MetricRays>()?;
    m.add_class::<Measured>()?;
    m.add_class::<Evaluation>()?;
    m.add_class::<Sensitivity>()?;
    m.add_class::<Rss>()?;
    m.add_class::<Sensitivities>()?;
    m.add_class::<Requirement>()?;
    m.add_class::<Interval>()?;
    m.add_class::<Yield>()?;
    m.add_class::<MetricSummary>()?;
    m.add_class::<Trial>()?;
    m.add_class::<MonteCarlo>()?;
    m.add_class::<Outcome>()?;
    budget::register(m)
}
