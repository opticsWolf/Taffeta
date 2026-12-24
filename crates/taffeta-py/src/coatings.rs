//! Layer stacks, the exact solve and the table that replaces it.
//!
//! `LayerStack` is the stack as plain data, `Coating` solves it through navette for
//! one angle and wavelength, and `CoatingLut` tabulates it so a trace can look it
//! up. `CoatingLut.response` is the vectorised door: `cos θ` and `λ` may be arrays,
//! and the answer comes back as four NumPy arrays. `LayerStack.reflectance_at` and
//! `LayerStack.transmittance_at` are the same door onto the exact solve, with no
//! table in between.

use std::sync::Arc;

use numpy::{PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;
use taffeta::coatings::{
    CoatingLut, CoatingLutBuilder, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating, quarter_wave_nm,
};
use taffeta::core::CoatingSide as SeqCoatingSide;
use taffeta::core::Vec3;
use taffeta::core::fresnel::{Index, Power};

use crate::convert::{ScalarOrArray, array1, broadcast, rows1};
use crate::error;
use crate::materials::Material;

/// Four parallel 1-D float arrays handed back to Python as a tuple.
type FourArrays = (
    Py<PyArray1<f64>>,
    Py<PyArray1<f64>>,
    Py<PyArray1<f64>>,
    Py<PyArray1<f64>>,
);

/// One film: a material name, a physical thickness and a coherence flag.
#[pyclass(module = "taffeta", name = "Layer")]
#[derive(Clone)]
pub struct Layer {
    /// The engine's film.
    inner: LayerSpec,
}

#[pymethods]
impl Layer {
    #[new]
    fn new(material: &str, thickness_nm: f64) -> Self {
        Self {
            inner: LayerSpec::new(material, thickness_nm),
        }
    }

    /// Treats the film as incoherent: intensities add, phases do not.
    #[must_use]
    fn incoherent(&self) -> Self {
        Self {
            inner: self.inner.clone().incoherent(),
        }
    }

    /// Névot–Croce roughness `σ` in nm at both interfaces of the film.
    #[must_use]
    fn with_roughness_nm(&self, sigma_nm: f64) -> Self {
        Self {
            inner: self.inner.clone().with_roughness_nm(sigma_nm),
        }
    }

    /// The material name the film was built with.
    #[getter]
    fn material(&self) -> String {
        self.inner.material.clone()
    }

    /// The physical thickness in nm.
    #[getter]
    fn thickness_nm(&self) -> f64 {
        self.inner.thickness_nm
    }

    fn __repr__(&self) -> String {
        format!("<Layer {} {:.3} nm>", self.inner.material, self.inner.thickness_nm)
    }
}

/// A stack of films, listed from the front side.
#[pyclass(module = "taffeta", name = "LayerStack")]
#[derive(Clone)]
pub struct Stack {
    /// The engine's stack.
    inner: LayerStack,
}

impl Stack {
    /// The engine's stack.
    pub(crate) fn inner(&self) -> &LayerStack {
        &self.inner
    }

    /// The wrapper around an engine stack.
    pub(crate) fn wrap(inner: LayerStack) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl Stack {
    #[new]
    fn new(layers: Vec<PyRef<'_, Layer>>) -> Self {
        Self {
            inner: LayerStack::new(layers.iter().map(|layer| layer.inner.clone()).collect()),
        }
    }

    /// A single quarter-wave anti-reflection film of `material` at `design_nm`.
    #[staticmethod]
    fn quarter_wave_ar(design_nm: f64, material: &Material) -> Self {
        Self {
            inner: LayerStack::quarter_wave_ar(design_nm, &*material.handle()),
        }
    }

    /// `pairs` of quarter-wave high/low films, the high one first.
    #[staticmethod]
    fn bragg_mirror(design_nm: f64, high: &Material, low: &Material, pairs: usize) -> Self {
        Self {
            inner: LayerStack::bragg_mirror(design_nm, &*high.handle(), &*low.handle(), pairs),
        }
    }

    /// A detuned partial mirror of `target_r`, tuned by thinning the front film.
    #[staticmethod]
    fn partial_mirror(
        design_nm: f64,
        target_r: f64,
        n_incident: f64,
        n_substrate: f64,
        angle_deg: f64,
        high: &Material,
        low: &Material,
    ) -> Self {
        Self {
            inner: LayerStack::partial_mirror(
                design_nm,
                target_r,
                n_incident,
                n_substrate,
                angle_deg,
                &*high.handle(),
                &*low.handle(),
            ),
        }
    }

    /// Appends a film.
    fn push(&mut self, layer: &Layer) {
        self.inner.push(layer.inner.clone());
    }

    /// The same stack, read from the other side.
    fn reversed(&self) -> Self {
        Self {
            inner: self.inner.reversed(),
        }
    }

    /// The total physical thickness in nm.
    #[getter]
    fn thickness_nm(&self) -> f64 {
        self.inner.thickness_nm()
    }

    /// The unpolarized reflectance of this stack, over arrays of `cos θ` and λ.
    ///
    /// The film materials are resolved against `registry`, and the two media
    /// around the stack are the real indices `n_incident` and `n_substrate`.
    /// `cos_theta` and `wavelength_nm` may each be a scalar or a 1-D array; a
    /// scalar spreads over the other, and two arrays must be the same length or
    /// one of them a single value. `front` False reads the films from the other
    /// side of the substrate.
    ///
    /// This is `LayerStack::reflectance_at`'s number — `(r_s + r_p)/2` from one
    /// exact solve per point — vectorised, with the medium indices passed rather
    /// than read from a table. For dispersive media use `CoatingLut`.
    ///
    /// # Errors
    /// [`CoatingError`][crate::error::CoatingError] when the stack cannot be
    /// solved (a film names a material the registry lacks, for one) or the two
    /// arguments do not broadcast.
    #[pyo3(signature = (
        cos_theta,
        wavelength_nm,
        registry,
        n_incident = 1.0,
        n_substrate = 1.0,
        front = true
    ))]
    #[allow(clippy::too_many_arguments)]
    fn reflectance_at(
        &self,
        py: Python<'_>,
        cos_theta: ScalarOrArray<'_>,
        wavelength_nm: ScalarOrArray<'_>,
        registry: &Registry,
        n_incident: f64,
        n_substrate: f64,
        front: bool,
    ) -> PyResult<Py<PyArray1<f64>>> {
        self.power_at(
            py,
            cos_theta,
            wavelength_nm,
            registry,
            n_incident,
            n_substrate,
            front,
            false,
        )
    }

    /// The unpolarized transmittance of this stack, `(t_s + t_p)/2`.
    ///
    /// Same arguments, same broadcasting and the same exact solve as
    /// [`Stack::reflectance_at`]. A lossless stack gives
    /// `spectrum.reflectance_at(...) + spectrum.transmittance_at(...) == 1`.
    ///
    /// # Errors
    /// See [`Stack::reflectance_at`].
    #[pyo3(signature = (
        cos_theta,
        wavelength_nm,
        registry,
        n_incident = 1.0,
        n_substrate = 1.0,
        front = true
    ))]
    #[allow(clippy::too_many_arguments)]
    fn transmittance_at(
        &self,
        py: Python<'_>,
        cos_theta: ScalarOrArray<'_>,
        wavelength_nm: ScalarOrArray<'_>,
        registry: &Registry,
        n_incident: f64,
        n_substrate: f64,
        front: bool,
    ) -> PyResult<Py<PyArray1<f64>>> {
        self.power_at(
            py,
            cos_theta,
            wavelength_nm,
            registry,
            n_incident,
            n_substrate,
            front,
            true,
        )
    }

    /// The material names, front first.
    fn materials(&self) -> Vec<String> {
        self.inner.layers().iter().map(|layer| layer.material.clone()).collect()
    }

    /// The physical thicknesses, front first.
    fn thicknesses_nm(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        array1(py, self.inner.layers().iter().map(|layer| layer.thickness_nm).collect())
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<LayerStack {} films, {:.3} nm>",
            self.inner.len(),
            self.inner.thickness_nm()
        )
    }
}

/// The quarter-wave thickness of a material at a design wavelength.
#[pyfunction]
fn quarter_wave(design_nm: f64, index: f64) -> f64 {
    quarter_wave_nm(design_nm, index)
}

impl Stack {
    /// One exact solve per point, outside the GIL, and one channel of the answer.
    ///
    /// `transmitted` picks `(t_s + t_p)/2` instead of `(r_s + r_p)/2`; the first
    /// is the number `LayerStack::reflectance_at` returns, and both come from the
    /// same `NavetteSample` so a lossless stack adds them to exactly one.
    #[allow(clippy::too_many_arguments)]
    fn power_at(
        &self,
        py: Python<'_>,
        cos_theta: ScalarOrArray<'_>,
        wavelength_nm: ScalarOrArray<'_>,
        registry: &Registry,
        n_incident: f64,
        n_substrate: f64,
        front: bool,
        transmitted: bool,
    ) -> PyResult<Py<PyArray1<f64>>> {
        let cosines = cos_theta.values("cos_theta")?;
        let wavelengths = wavelength_nm.values("wavelength_nm")?;
        let (cosines, wavelengths) = broadcast(cosines, wavelengths, "cos_theta", "wavelength_nm")
            .map_err(|error| error::coating(error.to_string()))?;
        let requested: Vec<(f64, f64)> = cosines.into_iter().zip(wavelengths).collect();
        let stack = Arc::new(self.inner.clone());
        let registry = Arc::new(registry.inner.clone());
        let solved = py.detach(move || -> Result<Vec<f64>, String> {
            // No cache: a scattered `(cos θ, λ)` pair has nothing to share, and an
            // unbounded one would keep the solve's answers alive past the call.
            let coating = NavetteCoating::new(stack, registry).with_cache_capacity(0);
            let mut powers = Vec::with_capacity(requested.len());
            for (cos_theta, wavelength_nm) in requested {
                let sample = coating
                    .sample(
                        cos_theta,
                        wavelength_nm,
                        Index::new(n_incident, 0.0),
                        Index::new(n_substrate, 0.0),
                        front,
                    )
                    .map_err(|error| error.to_string())?;
                let power = sample.power();
                powers.push(if transmitted {
                    0.5 * (power.ts + power.tp)
                } else {
                    0.5 * (power.rs + power.rp)
                });
            }
            Ok(powers)
        });
        Ok(array1(py, solved.map_err(error::coating)?))
    }
}

/// The materials a stack's film names are resolved against.
#[pyclass(module = "taffeta", name = "MaterialRegistry")]
#[derive(Clone, Default)]
pub struct Registry {
    /// The engine's registry.
    inner: MaterialRegistry,
}

impl Registry {
    /// The engine's registry.
    pub(crate) fn inner(&self) -> &MaterialRegistry {
        &self.inner
    }
}

#[pymethods]
impl Registry {
    #[new]
    fn new() -> Self {
        Self::default()
    }

    /// Inserts a material under its own name.
    fn insert(&mut self, material: &Material) {
        self.inner.insert(material.handle());
    }

    /// Inserts a material under an explicit name.
    fn insert_as(&mut self, name: &str, material: &Material) {
        self.inner.insert_as(name, material.handle());
    }

    /// The names the registry holds.
    fn names(&self) -> Vec<String> {
        let mut names: Vec<String> = self.inner.keys().map(str::to_string).collect();
        names.sort();
        names
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// What one angle and wavelength gives back: the four power coefficients.
#[pyclass(module = "taffeta", name = "CoatingSample", frozen)]
#[derive(Clone, Copy)]
pub struct Sample {
    /// s reflectance.
    #[pyo3(get)]
    rs: f64,
    /// p reflectance.
    #[pyo3(get)]
    rp: f64,
    /// s transmittance.
    #[pyo3(get)]
    ts: f64,
    /// p transmittance.
    #[pyo3(get)]
    tp: f64,
}

impl Sample {
    /// The wrapper around an engine answer.
    pub(crate) fn wrap(power: Power) -> Self {
        Self {
            rs: power.rs,
            rp: power.rp,
            ts: power.ts,
            tp: power.tp,
        }
    }
}

#[pymethods]
impl Sample {
    /// The unpolarized reflectance, `(rs + rp) / 2`.
    #[getter]
    fn r(&self) -> f64 {
        0.5 * (self.rs + self.rp)
    }

    /// The unpolarized transmittance, `(ts + tp) / 2`.
    #[getter]
    fn t(&self) -> f64 {
        0.5 * (self.ts + self.tp)
    }

    /// `1 − r − t`: what the stack absorbed.
    #[getter]
    fn absorptance(&self) -> f64 {
        (1.0 - self.r() - self.t()).max(0.0)
    }

    fn __repr__(&self) -> String {
        format!("<CoatingSample rs={:.6} rp={:.6}>", self.rs, self.rp)
    }
}

/// A layer stack solved exactly through navette.
#[pyclass(module = "taffeta", name = "Coating")]
pub struct Coat {
    /// The engine's coating.
    inner: Arc<NavetteCoating>,
}

#[pymethods]
impl Coat {
    #[new]
    fn new(stack: &Stack, registry: &Registry) -> Self {
        Self {
            inner: Arc::new(NavetteCoating::new(
                Arc::new(stack.inner.clone()),
                Arc::new(registry.inner.clone()),
            )),
        }
    }

    /// The power coefficients at an incidence cosine, a wavelength in nm and the
    /// two real indices. `front` False reads the stack from the other side.
    ///
    /// # Errors
    /// [`CoatingError`][crate::error::CoatingError] when the stack cannot be
    /// solved, e.g. a film names a material the registry lacks.
    fn sample(
        &self,
        cos_theta: f64,
        wavelength_nm: f64,
        n_incident: f64,
        n_substrate: f64,
        front: bool,
    ) -> PyResult<Sample> {
        let sample = self
            .inner
            .sample(
                cos_theta,
                wavelength_nm,
                Index::new(n_incident, 0.0),
                Index::new(n_substrate, 0.0),
                front,
            )
            .map_err(error::coating)?;
        let power = sample.power();
        Ok(Sample {
            rs: power.rs,
            rp: power.rp,
            ts: power.ts,
            tp: power.tp,
        })
    }

    /// How many solves the cache holds.
    #[getter]
    fn cache_len(&self) -> usize {
        self.inner.cache_len()
    }

    /// How many solves failed.
    #[getter]
    fn errors(&self) -> u64 {
        self.inner.errors()
    }

    /// Empties the cache.
    fn clear_cache(&self) {
        self.inner.clear_cache();
    }
}

impl Coat {
    /// The engine's coating as the surface-level trait object a waveguide
    /// builder installs on a face.
    pub fn engine(&self) -> Arc<dyn taffeta::core::Coating> {
        Arc::clone(&self.inner) as Arc<dyn taffeta::core::Coating>
    }
}

/// Which side of a surface a stack is listed from.
///
/// A coating calls a surface's **front** its local `-z` side — the side a ray
/// travelling along local `+z` arrives from — and the stack is listed first layer
/// first, so a ray that meets it from the back sees the films reversed. A facet's
/// local `+z` is its normal, which is why a beam arriving from the side the normal
/// points to meets the **back**.
///
/// `CoatingSide` names the side a stack was written from, and the builders apply
/// it without moving any geometry:
///
/// ```text
/// CoatingSide.front()        the surface's own front   (nothing reversed)
/// CoatingSide.back()         the surface's own back    (the stack is behind it)
/// CoatingSide.facing(v)      the side a ray travelling along v arrives from,
///                            i.e. the -v side: facing(normal) is front() and
///                            facing(-normal) is back()
/// ```
#[pyclass(module = "taffeta", name = "CoatingSide", frozen)]
#[derive(Clone, Copy)]
pub struct CoatingSide {
    /// The engine's side.
    inner: SeqCoatingSide,
}

#[pymethods]
impl CoatingSide {
    /// The surface's own front: local `-z`, the side a ray travelling along local
    /// `+z` arrives from. The stack is already listed from it.
    #[staticmethod]
    fn front() -> Self {
        Self {
            inner: SeqCoatingSide::Front,
        }
    }

    /// The surface's own back: local `+z`. The stack is listed from the far side,
    /// so a ray meeting the surface's front meets the stack's back.
    #[staticmethod]
    fn back() -> Self {
        Self {
            inner: SeqCoatingSide::Back,
        }
    }

    /// The side a ray travelling along `direction` arrives from: the `-direction`
    /// side. A ray travelling along a surface's normal arrives from the front,
    /// which is why `facing(spec.normal)` is `front()` for that facet.
    ///
    /// # Errors
    /// `ValueError` for a zero or non-finite direction, which names no side.
    #[staticmethod]
    fn facing(direction: (f64, f64, f64)) -> PyResult<Self> {
        let direction = Vec3::new(direction.0, direction.1, direction.2);
        if !direction.iter().all(|c| c.is_finite()) || direction.norm() <= 0.0 {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "a facing direction needs a length and finite components, got {direction:?}"
            )));
        }
        Ok(Self {
            inner: SeqCoatingSide::FacingDirection(direction),
        })
    }

    /// The same side seen from the other face of the surface: `front()` and
    /// `back()` trade places and a direction is negated.
    fn flipped(&self) -> Self {
        Self {
            inner: self.inner.flipped(),
        }
    }

    fn __repr__(&self) -> String {
        match self.inner {
            SeqCoatingSide::Front => "<CoatingSide front>".to_string(),
            SeqCoatingSide::Back => "<CoatingSide back>".to_string(),
            SeqCoatingSide::FacingDirection(direction) => {
                // A negated zero is a sign flip, not a coordinate: `-0.000` reads
                // as a third value where there are only two.
                let tidy = |value: f64| if value == 0.0 { 0.0 } else { value };
                format!(
                    "<CoatingSide facing ({:.3}, {:.3}, {:.3})>",
                    tidy(direction.x),
                    tidy(direction.y),
                    tidy(direction.z)
                )
            }
        }
    }
}

impl CoatingSide {
    /// The engine's side, for a builder in another module of this crate.
    pub(crate) fn engine(&self) -> SeqCoatingSide {
        self.inner
    }

    /// The engine's side, wrapped, for another module of this crate.
    pub(crate) fn from_engine(inner: SeqCoatingSide) -> Self {
        Self { inner }
    }
}

/// A builder for a tabulated stack.
#[pyclass(module = "taffeta", name = "CoatingLutBuilder")]
#[derive(Clone)]
pub struct LutBuilder {
    /// The stack the table tabulates.
    stack: Arc<LayerStack>,
    /// The registry the films resolve against.
    registry: Arc<MaterialRegistry>,
    /// The incident medium.
    front: Arc<dyn taffeta::core::Material>,
    /// The exit medium.
    back: Arc<dyn taffeta::core::Material>,
    /// The wavelength grid.
    wavelengths: Option<(f64, f64, f64)>,
    /// The angle grid, as uniform intervals.
    intervals: Option<usize>,
    /// The angle grid, as explicit cosines.
    cosines: Option<Vec<f64>>,
    /// The amplitude error the refinement aims at.
    target_error: Option<f64>,
}

#[pymethods]
impl LutBuilder {
    /// A uniform wavelength grid.
    #[must_use]
    fn wavelength_range_nm(&self, first_nm: f64, last_nm: f64, step_nm: f64) -> Self {
        Self {
            wavelengths: Some((first_nm, last_nm, step_nm)),
            ..self.clone()
        }
    }

    /// Uniform angle intervals between normal and grazing incidence.
    #[must_use]
    fn angle_intervals(&self, intervals: usize) -> Self {
        Self {
            intervals: Some(intervals),
            cosines: None,
            ..self.clone()
        }
    }

    /// An explicit list of incidence cosines.
    fn angles_cos(&self, values: PyReadonlyArray1<'_, f64>) -> PyResult<Self> {
        Ok(Self {
            cosines: Some(rows1(&values, "angles_cos")?),
            ..self.clone()
        })
    }

    /// The amplitude error the refinement aims at.
    #[must_use]
    fn target_error(&self, max_amplitude_error: f64) -> Self {
        Self {
            target_error: Some(max_amplitude_error),
            ..self.clone()
        }
    }

    /// Builds the table.
    ///
    /// # Errors
    /// [`CoatingError`][crate::error::CoatingError] when the grid is unusable or
    /// the solve fails.
    fn build(&self) -> PyResult<Lut> {
        let inner: CoatingLutBuilder<'_> = CoatingLut::builder(
            Arc::clone(&self.stack),
            Arc::clone(&self.registry),
            &*self.front,
            &*self.back,
        );
        let mut inner = inner;
        if let Some((first, last, step)) = self.wavelengths {
            inner = inner.wavelength_range_nm(first, last, step);
        }
        if let Some(intervals) = self.intervals {
            inner = inner.angle_intervals(intervals);
        }
        if let Some(cosines) = &self.cosines {
            inner = inner.angles_cos(cosines.iter().copied());
        }
        if let Some(error) = self.target_error {
            inner = inner.target_error(error);
        }
        Ok(Lut {
            inner: Arc::new(inner.build().map_err(error::coating)?),
            front: Arc::clone(&self.front),
            back: Arc::clone(&self.back),
        })
    }
}

/// A tabulated stack: interpolated answers without a solve per ray.
#[pyclass(module = "taffeta", name = "CoatingLut")]
pub struct Lut {
    /// The engine's table.
    inner: Arc<CoatingLut>,
    /// The incident medium the table was built for.
    front: Arc<dyn taffeta::core::Material>,
    /// The exit medium the table was built for.
    back: Arc<dyn taffeta::core::Material>,
}

#[pymethods]
impl Lut {
    /// A builder for `stack` between the media `front` and `back`.
    #[staticmethod]
    fn builder(stack: &Stack, registry: &Registry, front: &Material, back: &Material) -> LutBuilder {
        LutBuilder {
            stack: Arc::new(stack.inner.clone()),
            registry: Arc::new(registry.inner.clone()),
            front: front.handle(),
            back: back.handle(),
            wavelengths: None,
            intervals: None,
            cosines: None,
            target_error: None,
        }
    }

    /// The tabulated wavelength range in nm.
    #[getter]
    fn wavelength_range_nm(&self) -> (f64, f64) {
        self.inner.wavelength_range_nm()
    }

    /// The tabulated incidence-cosine range.
    #[getter]
    fn cos_range(&self) -> (f64, f64) {
        self.inner.cos_range()
    }

    /// The worst amplitude error on the grid.
    #[getter]
    fn max_error(&self) -> f64 {
        self.inner.max_error()
    }

    /// The worst phase error on the grid, radians.
    #[getter]
    fn max_phase_error(&self) -> f64 {
        self.inner.max_phase_error()
    }

    /// Whether the refinement met every target it was given.
    #[getter]
    fn target_met(&self) -> bool {
        self.inner.target_met()
    }

    /// How many queries fell back to an exact solve.
    #[getter]
    fn fallbacks(&self) -> u64 {
        self.inner.fallbacks()
    }

    /// The four power coefficients over arrays of `cos θ` and `λ`.
    ///
    /// Both arguments may be scalars or 1-D arrays; the media are the ones the
    /// table was built for, evaluated at each wavelength. Returns
    /// `(rs, rp, ts, tp)` as arrays the shape of the broadcast input.
    ///
    /// # Errors
    /// [`CoatingError`][crate::error::CoatingError] when the two inputs do not
    /// broadcast to the same length.
    #[pyo3(signature = (cos_theta, wavelength_nm, front = true))]
    fn response(
        &self,
        py: Python<'_>,
        cos_theta: PyReadonlyArray1<'_, f64>,
        wavelength_nm: PyReadonlyArray1<'_, f64>,
        front: bool,
    ) -> PyResult<FourArrays> {
        let cosines = rows1(&cos_theta, "cos_theta")?;
        let wavelengths = rows1(&wavelength_nm, "wavelength_nm")?;
        if cosines.len() != wavelengths.len() {
            return Err(error::coating(format!(
                "cos_theta has {} entries against {} wavelengths",
                cosines.len(),
                wavelengths.len()
            )));
        }
        let requested: Vec<(f64, f64)> = cosines.into_iter().zip(wavelengths).collect();
        let mut rs = Vec::with_capacity(requested.len());
        let mut rp = Vec::with_capacity(requested.len());
        let mut ts = Vec::with_capacity(requested.len());
        let mut tp = Vec::with_capacity(requested.len());
        // One exact solve per ray, outside the GIL: the fallback path is the
        // expensive one and it is the caller's to pay.
        let answers = py.detach(|| {
            requested
                .into_iter()
                .map(|(cos_theta, wavelength_nm)| {
                    let n1 = self.front.nk(wavelength_nm);
                    let n2 = self.back.nk(wavelength_nm);
                    self.inner.lookup(cos_theta, wavelength_nm, n1, n2, front)
                })
                .collect::<Vec<_>>()
        });
        for answer in answers {
            let power = answer.ok_or_else(|| error::coating("cos θ, λ or the media are outside the tabulated grid"))?;
            rs.push(power.rs);
            rp.push(power.rp);
            ts.push(power.ts);
            tp.push(power.tp);
        }
        Ok((array1(py, rs), array1(py, rp), array1(py, ts), array1(py, tp)))
    }

    /// The same coefficients at one angle and wavelength, as a `CoatingSample`.
    ///
    /// # Errors
    /// [`CoatingError`][crate::error::CoatingError] outside the grid.
    fn sample(&self, cos_theta: f64, wavelength_nm: f64, front: bool) -> PyResult<Sample> {
        let n1 = self.front.nk(wavelength_nm);
        let n2 = self.back.nk(wavelength_nm);
        let power = self
            .inner
            .lookup(cos_theta, wavelength_nm, n1, n2, front)
            .ok_or_else(|| error::coating("the query is outside the tabulated grid"))?;
        Ok(Sample {
            rs: power.rs,
            rp: power.rp,
            ts: power.ts,
            tp: power.tp,
        })
    }

    fn __repr__(&self) -> String {
        let (first, last) = self.inner.wavelength_range_nm();
        format!("<CoatingLut {first}–{last} nm, {} films>", self.inner.stack().len())
    }
}

impl Lut {
    /// The engine's tabulated coating as a surface-level trait object.
    pub fn engine(&self) -> Arc<dyn taffeta::core::Coating> {
        Arc::clone(&self.inner) as Arc<dyn taffeta::core::Coating>
    }
}

/// Registers the module's classes and functions.
///
/// # Errors
/// Propagates a failed `add_class`/`add_function`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Layer>()?;
    m.add_class::<Stack>()?;
    m.add_class::<Registry>()?;
    m.add_class::<Sample>()?;
    m.add_class::<Coat>()?;
    m.add_class::<CoatingSide>()?;
    m.add_class::<LutBuilder>()?;
    m.add_class::<Lut>()?;
    m.add_function(wrap_pyfunction!(quarter_wave, m)?)?;
    Ok(())
}
