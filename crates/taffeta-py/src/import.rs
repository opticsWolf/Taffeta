//! A `.zmx` design file becomes a sequential system, with the report of
//! everything the conversion approximated.
//!
//! `load_zmx` is `taffeta::import::from_zmx_file`: the same reader, the same
//! conversion and the same warnings the Rust tests pin. Nothing is re-interpreted
//! here — an empty report means the file was imported as it stands.

use pyo3::prelude::*;
use taffeta::import::{
    ImportReport as SeqReport, ImportWarning as SeqWarning, ImportWarningKind, ImportedSystem,
    from_zmx, from_zmx_file,
};

use crate::error;
use crate::materials::Library;
use crate::sequential::System;
use crate::studies::Fields;

/// One approximation the conversion had to make.
#[pyclass(module = "taffeta", name = "ImportWarning", frozen)]
#[derive(Clone)]
pub struct Warning {
    /// The file's own surface number, when the finding is about one.
    #[pyo3(get)]
    surface: Option<usize>,
    /// The 1-based line, when the finding is about one.
    #[pyo3(get)]
    line: Option<usize>,
    /// The finding's kind, as the engine names it.
    #[pyo3(get)]
    kind: String,
    /// What was approximated, in words.
    #[pyo3(get)]
    detail: String,
}

#[pymethods]
impl Warning {
    fn __str__(&self) -> String {
        self.text()
    }

    fn __repr__(&self) -> String {
        format!("<ImportWarning {}>", self.text())
    }
}

impl Warning {
    /// The one-line text the Rust type prints.
    fn text(&self) -> String {
        let mut line = format!("{}: {}", self.kind, self.detail);
        if let Some(surface) = self.surface {
            line.push_str(&format!(" (surface {surface})"));
        }
        if let Some(line_number) = self.line {
            line.push_str(&format!(" (line {line_number})"));
        }
        line
    }

    /// Wraps an engine warning.
    fn wrap(inner: &SeqWarning) -> Self {
        Self {
            surface: inner.surface,
            line: inner.line,
            kind: kind_name(&inner.kind),
            detail: inner.detail.clone(),
        }
    }
}

/// The engine's kind name, which is what the warning's own `Display` prints.
fn kind_name(kind: &ImportWarningKind) -> String {
    let text = kind.to_string();
    text.split(':').next().unwrap_or(&text).to_string()
}

/// Everything the conversion had to approximate.
#[pyclass(module = "taffeta", name = "ImportReport")]
#[derive(Clone)]
pub struct Report {
    /// The engine's report.
    inner: SeqReport,
}

#[pymethods]
impl Report {
    /// Every finding, in file order.
    fn warnings(&self) -> Vec<Warning> {
        self.inner.warnings.iter().map(Warning::wrap).collect()
    }

    /// How many findings there are.
    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Whether the file was imported with nothing approximated.
    fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// The findings about one surface.
    fn about(&self, surface: usize) -> Vec<Warning> {
        self.inner.about(surface).into_iter().map(Warning::wrap).collect()
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!("<ImportReport {} findings>", self.inner.len())
    }
}

/// A design file, imported: the system, its fields, its wavelengths and the
/// report.
#[pyclass(module = "taffeta", name = "ImportedSystem")]
pub struct Imported {
    /// The system the file became.
    #[pyo3(get)]
    system: System,
    /// The fields the file declares, or the ones the conversion could name.
    #[pyo3(get)]
    fields: Fields,
    /// The report of everything the conversion approximated.
    #[pyo3(get)]
    report: Report,
    /// The wavelengths in nm.
    wavelengths_nm: Vec<f64>,
    /// The index of the primary wavelength.
    #[pyo3(get)]
    primary_wavelength_index: usize,
    /// The name the file gives the design.
    #[pyo3(get)]
    name: String,
    /// The entrance pupil diameter the file declares, in mm.
    #[pyo3(get)]
    entrance_pupil_diameter_mm: Option<f64>,
    /// The f-number the file declares.
    #[pyo3(get)]
    f_number: Option<f64>,
    /// The stop's row index, as the file numbers it.
    #[pyo3(get)]
    stop_index: Option<usize>,
}

#[pymethods]
impl Imported {
    /// The wavelengths in nm.
    #[getter]
    fn wavelengths_nm(&self, py: Python<'_>) -> Py<numpy::PyArray1<f64>> {
        crate::convert::array1(py, self.wavelengths_nm.clone())
    }

    /// The primary wavelength in nm.
    #[getter]
    fn primary_wavelength_nm(&self) -> Option<f64> {
        self.wavelengths_nm.get(self.primary_wavelength_index).copied()
    }

    fn __repr__(&self) -> String {
        format!(
            "<ImportedSystem {:?}: {} surfaces, {} findings>",
            self.name,
            self.system.inner().len(),
            self.report.inner.len()
        )
    }
}

/// Unpacks an engine `ImportedSystem`.
fn unpack(imported: ImportedSystem) -> Imported {
    Imported {
        wavelengths_nm: imported.wavelengths_nm(),
        primary_wavelength_index: imported.primary_wavelength_index,
        name: imported.name.clone(),
        entrance_pupil_diameter_mm: imported.aperture.entrance_pupil_diameter_mm,
        f_number: imported.aperture.f_number,
        stop_index: imported.aperture.stop_index,
        system: System::wrap(imported.system),
        fields: Fields::wrap(imported.fields),
        report: Report { inner: imported.report },
    }
}

/// Reads a `.zmx` file and converts it to a sequential system.
///
/// `catalogue` defaults to the built-in presets; a design that names a glass the
/// catalogue lacks is refused rather than traced as air.
///
/// # Errors
/// [`TaffetaError`][crate::error::TaffetaError] for a file that cannot be read,
/// parsed or converted, with a message that names the surface or the line.
#[pyfunction]
#[pyo3(signature = (path, catalogue = None))]
fn load_zmx(path: &str, catalogue: Option<&Library>) -> PyResult<Imported> {
    let library = catalogue.map_or_else(taffeta::materials::presets::presets, Library::inner_clone);
    let imported = from_zmx_file(path, &library).map_err(error::taffeta)?;
    Ok(unpack(imported))
}

/// Converts the text of a `.zmx` file to a sequential system.
///
/// # Errors
/// See [`load_zmx`].
#[pyfunction]
#[pyo3(signature = (text, catalogue = None))]
fn load_zmx_text(text: &str, catalogue: Option<&Library>) -> PyResult<Imported> {
    let library = catalogue.map_or_else(taffeta::materials::presets::presets, Library::inner_clone);
    let imported = from_zmx(text, &library).map_err(error::taffeta)?;
    Ok(unpack(imported))
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Warning>()?;
    m.add_class::<Report>()?;
    m.add_class::<Imported>()?;
    m.add_function(wrap_pyfunction!(load_zmx, m)?)?;
    m.add_function(wrap_pyfunction!(load_zmx_text, m)?)?;
    Ok(())
}
