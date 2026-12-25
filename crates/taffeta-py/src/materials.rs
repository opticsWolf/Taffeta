//! Glass catalogues: the glass files, the `.agf` reader, the presets and the library a build
//! resolves glass names through.
//!
//! A `MaterialLibrary` is the only thing a build needs; `Material` is how a
//! constant index, a model glass or a catalogue entry gets into one. Nothing
//! here solves or traces.

use std::sync::{Arc, OnceLock};

use pyo3::prelude::*;
use taffeta::core::fresnel::Index;
use taffeta::core::material::{Constant, MaterialLibrary as CoreLibrary, Vacuum};
use taffeta::materials::adapter::NavetteMaterial;
use taffeta::materials::agf::{AgfRecords, read_agf, vendor_of};
use taffeta::materials::glass_record::load_glass_dir;
use taffeta::materials::model_glass::ModelGlass;

use crate::error;

/// One material: a constant index, a model glass or a catalogue entry.
#[pyclass(module = "taffeta", name = "Material", frozen)]
#[derive(Clone)]
pub struct Material {
    /// The engine's own handle.
    handle: Arc<dyn taffeta::core::Material>,
}

#[pymethods]
impl Material {
    /// An index that does not vary with wavelength, under a display name.
    ///
    /// `extinction` is the imaginary part: a positive `k` absorbs, which is what
    /// makes a film's two sides reflect differently — the premise the coating-side
    /// tests are built on, and what a dye or a metal layer is.
    #[staticmethod]
    #[pyo3(signature = (name, index, extinction = 0.0))]
    fn constant(name: &str, index: f64, extinction: f64) -> Self {
        Self {
            handle: if extinction == 0.0 {
                Arc::new(Constant::real(name, index))
            } else {
                Arc::new(Constant {
                    name: name.to_string(),
                    index: Index::new(index, extinction),
                })
            },
        }
    }

    /// Vacuum, `n = 1`.
    #[staticmethod]
    fn vacuum() -> Self {
        Self {
            handle: Arc::new(Vacuum),
        }
    }

    /// A Schott-style model glass from its `d`-line index and Abbe number.
    ///
    /// # Errors
    /// [`MaterialsError`][crate::error::MaterialsError] when `n_d` or `V_d` is not
    /// a glass: both must be finite and positive, and `V_d` non-zero.
    #[staticmethod]
    fn model_glass(name: &str, nd: f64, vd: f64) -> PyResult<Self> {
        let model = ModelGlass::new(nd, vd).map_err(error::materials)?;
        Ok(Self {
            handle: Arc::new(NavetteMaterial::new(name, model).with_stated_nd_vd(nd, vd)),
        })
    }

    /// The display name.
    #[getter]
    fn name(&self) -> String {
        self.handle.name().to_string()
    }

    /// The real index at a vacuum wavelength in nm.
    fn n(&self, wavelength_nm: f64) -> f64 {
        self.handle.n(wavelength_nm)
    }

    /// The complex index `(n, k)` at a vacuum wavelength in nm.
    fn nk(&self, wavelength_nm: f64) -> (f64, f64) {
        let index = self.handle.nk(wavelength_nm);
        (index.re, index.im)
    }

    /// The extinction coefficient `k` for absorption along a path, at a vacuum
    /// wavelength in nm: a length `L` transmits `exp(−4πk·L/λ)`.
    ///
    /// For a catalogue glass it comes from the measured internal transmittance,
    /// which `nk` does not include. Otherwise it is the `k` of `nk`. Outside the
    /// measured wavelengths it keeps the value at the nearest one.
    fn bulk_extinction(&self, wavelength_nm: f64) -> f64 {
        self.handle.bulk_extinction(wavelength_nm)
    }

    fn __repr__(&self) -> String {
        format!("<Material {:?}>", self.handle.name())
    }
}

impl Material {
    /// The engine's handle, for a builder that wants it.
    pub fn handle(&self) -> Arc<dyn taffeta::core::Material> {
        Arc::clone(&self.handle)
    }
}

/// A copy of the built-in presets that shares its materials with every other
/// copy. `export_system` names a glass by finding its material in the catalogue,
/// so a system built with one copy is written with glass names by another.
pub(crate) fn shared_presets() -> CoreLibrary {
    static PRESETS: OnceLock<CoreLibrary> = OnceLock::new();
    PRESETS.get_or_init(taffeta::materials::presets::presets).clone()
}

/// Named materials a build resolves glass names through.
#[pyclass(module = "taffeta", name = "MaterialLibrary")]
#[derive(Clone, Default)]
pub struct Library {
    /// The engine's catalogue.
    inner: CoreLibrary,
}

#[pymethods]
impl Library {
    /// An empty catalogue.
    #[new]
    fn new() -> Self {
        Self::default()
    }

    /// The built-in presets: the glasses the reference prescriptions name.
    #[staticmethod]
    fn presets() -> Self {
        Self {
            inner: shared_presets(),
        }
    }

    /// The built-in plastics, crystals, fused silicas, adhesives and liquids
    /// that have a dispersion formula.
    #[staticmethod]
    fn optical_materials() -> Self {
        Self {
            inner: taffeta::materials::optical_material_library(),
        }
    }

    /// Adds every material of `other`, replacing entries of the same name.
    fn extend(&mut self, other: &Self) {
        self.inner.extend(other.inner.clone());
    }

    /// Loads a directory of Taffeta glass files, `<root>/<vendor>/<glass>.json`,
    /// such as `crates/taffeta-materials/data/glass`.
    ///
    /// # Errors
    /// [`MaterialsError`][crate::error::MaterialsError] when the directory cannot
    /// be listed or any file in it is not a usable glass.
    #[staticmethod]
    fn from_glass_dir(path: &str) -> PyResult<Self> {
        let loaded = load_glass_dir(std::path::Path::new(path)).map_err(error::materials)?;
        if let Some((file, problem)) = loaded.skipped.first() {
            let count = loaded.skipped.len();
            return Err(error::materials(format!(
                "{count} unusable glass files, the first is {}: {problem}",
                file.display()
            )));
        }
        Ok(Self { inner: loaded.library })
    }

    /// Inserts a material under its own name, replacing any entry of that name.
    fn insert(&mut self, material: &Material) {
        self.inner.insert(material.handle());
    }

    /// Inserts a material under an explicit name, replacing any entry of it.
    fn insert_as(&mut self, name: &str, material: &Material) {
        self.inner.insert_as(name, material.handle());
    }

    /// Inserts a wavelength-independent index under `name`.
    fn insert_index(&mut self, name: &str, index: f64) {
        self.inner.insert(Arc::new(Constant::real(name, index)));
    }

    /// Inserts a model glass from its `d`-line index and Abbe number.
    ///
    /// # Errors
    /// See [`Material::model_glass`].
    fn insert_model_glass(&mut self, name: &str, nd: f64, vd: f64) -> PyResult<()> {
        let material = Material::model_glass(name, nd, vd)?;
        self.inner.insert(material.handle());
        Ok(())
    }

    /// The names the catalogue holds, sorted.
    fn names(&self) -> Vec<String> {
        let mut names: Vec<String> = self.inner.names().into_iter().map(str::to_string).collect();
        names.sort();
        names
    }

    /// Whether the catalogue holds the name.
    fn contains(&self, name: &str) -> bool {
        self.inner.get(name).is_some()
    }

    /// The material the name resolves to, or `None`.
    fn get(&self, name: &str) -> Option<Material> {
        self.inner.get(name).map(|handle| Material { handle })
    }

    /// The name a near miss most likely meant, or `None`.
    fn closest_name(&self, name: &str) -> Option<String> {
        self.inner.closest_name(name).map(str::to_string)
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __repr__(&self) -> String {
        format!("<MaterialLibrary {} materials>", self.inner.len())
    }
}

impl Library {
    /// The engine's catalogue.
    pub fn inner(&self) -> &CoreLibrary {
        &self.inner
    }

    /// A copy of the engine's catalogue.
    pub fn inner_clone(&self) -> CoreLibrary {
        self.inner.clone()
    }

    /// The engine's catalogue, taken over.
    pub fn into_inner(self) -> CoreLibrary {
        self.inner
    }

    /// Wraps a catalogue the engine produced.
    pub fn wrap(inner: CoreLibrary) -> Self {
        Self { inner }
    }
}

/// A parsed `.agf` glass catalogue.
#[pyclass(module = "taffeta", name = "AgfCatalog")]
pub struct Catalogue {
    /// The glasses and what could not be read.
    inner: AgfRecords,
    /// The glasses that have a usable dispersion formula.
    library: CoreLibrary,
}

impl Catalogue {
    fn read(vendor: &str, file: &str, text: &str) -> PyResult<Self> {
        let mut inner = read_agf(vendor, file, text);
        let (library, unusable) = inner.library();
        inner.findings.extend(unusable);
        if library.is_empty() && !inner.findings.is_empty() {
            return Err(error::materials(format!(
                "no usable glass; {}",
                inner.findings.join("; ")
            )));
        }
        Ok(Self { inner, library })
    }
}

#[pymethods]
impl Catalogue {
    /// Parses the text of an `.agf` file. `vendor` is the scope of the glasses;
    /// for the known vendors it also selects their meaning of the `ED` and `OD`
    /// slots.
    ///
    /// # Errors
    /// [`MaterialsError`][crate::error::MaterialsError] when lines are unreadable
    /// and no glass is usable. Otherwise the problems are in `findings()`.
    #[staticmethod]
    #[pyo3(signature = (text, vendor = "AGF"))]
    fn parse(text: &str, vendor: &str) -> PyResult<Self> {
        Self::read(vendor, "text", text)
    }

    /// Reads and parses an `.agf` file. Without `vendor` it is taken from the
    /// file name, which is itself the scope if it names no known vendor.
    ///
    /// # Errors
    /// As [`Self::parse`], and when the file cannot be read.
    #[staticmethod]
    #[pyo3(signature = (path, vendor = None))]
    fn from_file(path: &str, vendor: Option<&str>) -> PyResult<Self> {
        let failed = |message: String| error::materials(format!("{path}: {message}"));
        let bytes = std::fs::read(path).map_err(|error| failed(error.to_string()))?;
        let text = taffeta::io::text::decode(&bytes).map_err(|error| failed(error.to_string()))?;
        let path = std::path::Path::new(path);
        let file = path.file_name().unwrap_or_default().to_string_lossy();
        let stem = path.file_stem().unwrap_or_default().to_string_lossy();
        let vendor = vendor.or_else(|| vendor_of(&file)).unwrap_or(&stem);
        Self::read(vendor, &file, &text)
    }

    /// The glasses as a catalogue a build can resolve names through.
    fn library(&self) -> Library {
        Library::wrap(self.library.clone())
    }

    /// The glass names in file order.
    fn names(&self) -> Vec<String> {
        self.inner.glasses.iter().map(|glass| glass.name.clone()).collect()
    }

    /// What could not be read, and the glasses without a usable formula.
    fn findings(&self) -> Vec<String> {
        self.inner.findings.clone()
    }

    fn __len__(&self) -> usize {
        self.inner.glasses.len()
    }

    fn __repr__(&self) -> String {
        format!("<AgfCatalog {} glasses>", self.inner.glasses.len())
    }
}

/// The built-in presets, as a module-level function.
#[pyfunction]
fn presets() -> Library {
    Library::presets()
}

/// Parses the text of an `.agf` file into a catalogue.
///
/// # Errors
/// See [`Catalogue::parse`].
#[pyfunction]
#[pyo3(signature = (text, vendor = "AGF"))]
fn parse_agf_text(text: &str, vendor: &str) -> PyResult<Catalogue> {
    Catalogue::parse(text, vendor)
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Material>()?;
    m.add_class::<Library>()?;
    m.add_class::<Catalogue>()?;
    m.add_function(wrap_pyfunction!(presets, m)?)?;
    m.add_function(wrap_pyfunction!(parse_agf_text, m)?)?;
    Ok(())
}
