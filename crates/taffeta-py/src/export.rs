//! Writing a system for viewing and for mechanical work: glTF, 2-D sections,
//! STEP and STL.
//!
//! The writers are the crate `taffeta-export`. PNG and PDF are the cargo
//! features `png` and `pdf` of this crate; `export_formats` lists what the
//! installed wheel can write.

use std::path::PathBuf;

use pyo3::exceptions::{PyFileExistsError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyBytes;
use taffeta::core::Vec3;
use taffeta::seq::SequentialSystem;
use taffeta::seq::analysis::FanAxis;
use taffeta::waveguide::TraceConfig;
use taffeta_export::layout::{LayoutOptions, Plane};
use taffeta_export::rays::RaySet;
use taffeta_export::save::Encoded;
use taffeta_export::{Error, Format, Model, Options, encode, save, save_solids};

use crate::error;
use crate::format1::{AssemblyBuild, ComponentBuild};
use crate::sequential::System;
use crate::waveguide::{RayBatch, with_scene};

/// Branches below this share of the launched energy are not drawn.
const ENERGY_CUTOFF: f64 = 1e-4;
/// The most paths that one launched waveguide ray is drawn with.
const PATHS: usize = 1000;

/// An export error as a Python exception.
fn raise(error: Error) -> PyErr {
    match error {
        Error::Core(inner) => error::core(inner),
        Error::Seq(inner) => error::seq(inner),
        Error::Waveguide(inner) => error::waveguide(inner),
        Error::Taffeta(inner) => error::taffeta(inner),
        Error::Invalid(message) => PyValueError::new_err(message),
        Error::MissingFeature { format, feature } => error::TaffetaError::new_err(format!(
            "this wheel cannot write {format}: it was built without the `{feature}` feature. \
             Write SVG instead, or build the wheel with `maturin build --release --features {feature}`"
        )),
        Error::Exists(path) => PyFileExistsError::new_err(format!(
            "{}: the file exists; pass overwrite=True to replace it",
            path.display()
        )),
        failed @ Error::Io { .. } => error::format(failed),
    }
}

/// A section plane as Python gives it.
#[derive(FromPyObject)]
enum PlaneArgument {
    Name(String),
    Directions([f64; 3], [f64; 3], [f64; 3]),
}

/// What to show and how exactly. Every format reads the settings that concern
/// it.
#[pyclass(module = "taffeta", name = "ExportOptions", frozen)]
#[derive(Clone)]
pub struct Settings {
    name: String,
    options: Options,
    image_mm: Option<f64>,
    rays: usize,
    fields: Vec<f64>,
    wavelengths_nm: Vec<f64>,
    axis: FanAxis,
    launch: Vec<taffeta::core::Ray>,
}

#[pymethods]
impl Settings {
    /// The defaults show nine rays on axis in the YZ plane.
    #[new]
    #[pyo3(signature = (*, name = "System", tolerance_mm = 0.01, plane = None, curve_tolerance_mm = 0.001,
                        labels = true, pixels = 1600, solid = None, image_mm = None, rays = 9,
                        fields = vec![0.0], wavelengths_nm = vec![587.5618], launch = None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        name: &str,
        tolerance_mm: f64,
        plane: Option<PlaneArgument>,
        curve_tolerance_mm: f64,
        labels: bool,
        pixels: u32,
        solid: Option<String>,
        image_mm: Option<f64>,
        rays: usize,
        fields: Vec<f64>,
        wavelengths_nm: Vec<f64>,
        launch: Option<PyRef<'_, RayBatch>>,
    ) -> PyResult<Self> {
        for (setting, value) in [
            ("tolerance_mm", tolerance_mm),
            ("curve_tolerance_mm", curve_tolerance_mm),
        ] {
            if !(value.is_finite() && value > 0.0) {
                return Err(PyValueError::new_err(format!(
                    "{setting} must be positive and finite, got {value}"
                )));
            }
        }
        let (plane, axis) = match plane {
            None => (Plane::yz(), FanAxis::Tangential),
            Some(PlaneArgument::Name(name)) => match name.to_ascii_lowercase().as_str() {
                "yz" => (Plane::yz(), FanAxis::Tangential),
                "xz" => (Plane::xz(), FanAxis::Sagittal),
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "plane must be \"yz\", \"xz\" or (origin, right, up), got {name:?}"
                    )));
                }
            },
            Some(PlaneArgument::Directions(origin, right, up)) => {
                let plane = Plane::new(Vec3::from(origin), Vec3::from(right), Vec3::from(up)).map_err(raise)?;
                (plane, FanAxis::Tangential)
            }
        };
        Ok(Self {
            name: name.to_owned(),
            options: Options {
                tolerance_mm,
                layout: LayoutOptions {
                    plane,
                    curve_tolerance_mm,
                    labels,
                },
                pixels,
                solid,
            },
            image_mm,
            rays,
            fields,
            wavelengths_nm,
            axis,
            launch: launch.map(|batch| batch.rays().to_vec()).unwrap_or_default(),
        })
    }

    fn __repr__(&self) -> String {
        format!(
            "<ExportOptions {:?}, mesh within {} mm, {} rays>",
            self.name,
            self.options.tolerance_mm,
            if self.launch.is_empty() {
                self.rays
            } else {
                self.launch.len()
            }
        )
    }
}

impl Settings {
    fn or_default(given: Option<PyRef<'_, Self>>) -> PyResult<Self> {
        match given {
            Some(given) => Ok(given.clone()),
            None => Self::new(
                "System",
                0.01,
                None,
                0.001,
                true,
                1600,
                None,
                None,
                9,
                vec![0.0],
                vec![taffeta::core::material::lines::D],
                None,
            ),
        }
    }

    /// The system with the image plane that was asked for.
    fn imaged(&self, system: &SequentialSystem) -> PyResult<SequentialSystem> {
        match self.image_mm {
            Some(distance) => system.clone().with_image_plane(distance, None).map_err(error::seq),
            None => Ok(system.clone()),
        }
    }

    fn with_fan(&self, model: Model, system: &SequentialSystem, format: Format) -> PyResult<Model> {
        if self.rays == 0 || !format.shows_rays() {
            return Ok(model);
        }
        let rays = RaySet::through(system, &self.fields, &self.wavelengths_nm, self.axis, self.rays);
        Ok(model.with_rays(rays.map_err(|error| match error {
            Error::Invalid(why) => PyValueError::new_err(format!("{why}; rays=0 leaves them out")),
            other => raise(other),
        })?))
    }

    /// What to export of a Python object.
    fn model(&self, py: Python<'_>, source: &Bound<'_, PyAny>, format: Format) -> PyResult<Model> {
        if let Ok(build) = source.extract::<PyRef<'_, AssemblyBuild>>() {
            let mut build = build.engine().clone();
            return py.detach(|| {
                build.system = self.imaged(&build.system)?;
                let model = Model::from_assembly(&self.name, &build).map_err(raise)?;
                self.with_fan(model, &build.system, format)
            });
        }
        let system = if let Ok(system) = source.extract::<PyRef<'_, System>>() {
            Some(system.inner().clone())
        } else if let Ok(build) = source.extract::<PyRef<'_, ComponentBuild>>() {
            Some(build.engine().clone())
        } else {
            None
        };
        if let Some(system) = system {
            return py.detach(|| {
                let system = self.imaged(&system)?;
                let model = Model::from_system(&self.name, &system).map_err(raise)?;
                self.with_fan(model, &system, format)
            });
        }
        let built = with_scene(source, |scene| {
            py.detach(|| {
                let nm = self.launch.first().map_or_else(
                    || {
                        self.wavelengths_nm
                            .first()
                            .copied()
                            .unwrap_or(taffeta::core::material::lines::D)
                    },
                    |ray| ray.wavelength_nm,
                );
                let model = Model::from_waveguide(&self.name, scene, nm).map_err(raise)?;
                if self.launch.is_empty() || !format.shows_rays() {
                    return Ok(model);
                }
                let config = TraceConfig::deterministic()
                    .recording(PATHS)
                    .with_energy_cutoff(ENERGY_CUTOFF);
                let rays = RaySet::for_waveguide(scene, &self.launch, &config).map_err(error::waveguide)?;
                Ok(model.with_rays(rays))
            })
        });
        built.map_err(|_| {
            PyTypeError::new_err(
                "expected a System, a ComponentBuild, an AssemblyBuild, or a waveguide or prism from a builder",
            )
        })?
    }

    fn encode(&self, py: Python<'_>, source: &Bound<'_, PyAny>, format: Format) -> PyResult<Encoded> {
        if format == Format::Gltf {
            return Err(PyValueError::new_err(
                "gltf is two files; use \"glb\", or export_file with a path that ends in .gltf",
            ));
        }
        let model = self.model(py, source, format)?;
        py.detach(|| encode(&model, format, &self.options, "")).map_err(raise)
    }
}

/// Writes a system to a file, in the format that the file ending names.
///
/// Returns what the file leaves out, one sentence each.
#[pyfunction]
#[pyo3(signature = (source, path, options = None, *, overwrite = false))]
fn export_file(
    py: Python<'_>,
    source: &Bound<'_, PyAny>,
    path: PathBuf,
    options: Option<PyRef<'_, Settings>>,
    overwrite: bool,
) -> PyResult<Vec<String>> {
    let settings = Settings::or_default(options)?;
    let format = Format::from_path(&path).map_err(raise)?;
    let model = settings.model(py, source, format)?;
    py.detach(|| save(&path, &model, &settings.options, overwrite))
        .map_err(raise)
}

/// Writes each solid of a system to an STL file of its own.
///
/// Returns the files.
#[pyfunction]
#[pyo3(signature = (source, path, options = None, *, overwrite = false))]
fn export_solids(
    py: Python<'_>,
    source: &Bound<'_, PyAny>,
    path: PathBuf,
    options: Option<PyRef<'_, Settings>>,
    overwrite: bool,
) -> PyResult<Vec<PathBuf>> {
    let settings = Settings::or_default(options)?;
    let model = settings.model(py, source, Format::Stl)?;
    py.detach(|| save_solids(&path, &model, &settings.options, overwrite))
        .map(|(files, _)| files)
        .map_err(raise)
}

/// A system in a format such as `"glb"`, as the bytes of the file.
#[pyfunction]
#[pyo3(signature = (source, format, options = None))]
fn export_bytes<'py>(
    py: Python<'py>,
    source: &Bound<'py, PyAny>,
    format: &str,
    options: Option<PyRef<'_, Settings>>,
) -> PyResult<Bound<'py, PyBytes>> {
    let format = Format::from_name(format).map_err(raise)?;
    let encoded = Settings::or_default(options)?.encode(py, source, format)?;
    Ok(PyBytes::new(py, &encoded.bytes))
}

/// A system as the text of an `"svg"` or a `"dxf"` file.
#[pyfunction]
#[pyo3(signature = (source, format = "svg", options = None))]
fn export_text(
    py: Python<'_>,
    source: &Bound<'_, PyAny>,
    format: &str,
    options: Option<PyRef<'_, Settings>>,
) -> PyResult<String> {
    let format = Format::from_name(format).map_err(raise)?;
    if !matches!(format, Format::Svg | Format::Dxf) {
        return Err(PyValueError::new_err(
            "only \"svg\" and \"dxf\" are text; use export_bytes or export_file",
        ));
    }
    let encoded = Settings::or_default(options)?.encode(py, source, format)?;
    String::from_utf8(encoded.bytes).map_err(error::format)
}

/// The formats that this wheel can write.
#[pyfunction]
fn export_formats() -> Vec<&'static str> {
    Format::ALL
        .iter()
        .filter(|(_, format)| format.is_available())
        .map(|(name, _)| *name)
        .collect()
}

/// Adds the export functions to the module.
///
/// # Errors
/// Propagates a failed `add_class` or `add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Settings>()?;
    m.add_function(wrap_pyfunction!(export_file, m)?)?;
    m.add_function(wrap_pyfunction!(export_solids, m)?)?;
    m.add_function(wrap_pyfunction!(export_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(export_text, m)?)?;
    m.add_function(wrap_pyfunction!(export_formats, m)?)?;
    Ok(())
}
