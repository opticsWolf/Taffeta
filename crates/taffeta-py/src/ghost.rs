//! Ghosts of a lens: light reflected twice, or four times, between its surfaces.
//! Systems with mirrors, tilts and gratings are in [`route`].
//!
//! Every number comes from `taffeta::seq::analysis::ghost`. The binding converts
//! the settings, releases the interpreter lock and hands the results back.
//!
//! The paraxial screen is on axis, and of second order unless the fourth is asked for. `GhostOptions::field`,
//! `polarization` and `beam_radius_mm` change the traced rays only. Refused systems (mirrors, gratings, thin lenses,
//! gradient media, negative gaps, coordinate breaks, an astigmatic system) reach
//! Python as a `SeqError` with the Rust message.

pub mod route;

use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2};
use pyo3::prelude::*;
use taffeta::core::fresnel::Index;
use taffeta::core::polarization::JonesVector;
use taffeta::seq::analysis::ghost as engine;

use crate::convert::{array1, array2};
use crate::error;
use crate::gain::SystemGain;
use crate::sequential::{Field, System};

/// The leg names, as Python sees them.
fn leg_name(leg: engine::GhostLeg) -> &'static str {
    match leg {
        engine::GhostLeg::Outbound => "outbound",
        engine::GhostLeg::FirstReflection => "first_reflection",
        engine::GhostLeg::Return => "return",
        engine::GhostLeg::SecondReflection => "second_reflection",
        engine::GhostLeg::Between => "between",
        engine::GhostLeg::ThirdReflection => "third_reflection",
        engine::GhostLeg::SecondReturn => "second_return",
        engine::GhostLeg::FourthReflection => "fourth_reflection",
        engine::GhostLeg::Final => "final",
    }
}

/// What the real-ray pass traces and flags.
#[pyclass(module = "taffeta", name = "GhostOptions", frozen)]
#[derive(Clone, Copy)]
pub struct Options {
    /// The engine's options.
    inner: engine::GhostOptions,
}

#[pymethods]
impl Options {
    /// The settings of `taffeta_seq::analysis::GhostOptions`.
    ///
    /// The paraxial screen is second order and on axis. `field` affects only the
    /// traced rays, not the screen's ranking, and so do `polarization`, a pair
    /// `(E_x, E_y)`, and `beam_radius_mm`.
    #[new]
    #[pyo3(signature = (
        top_k = None, trace_internal_foci = None, field = None, pupil_radius_mm = None, rings = None,
        grid = None, surface_concentration_limit = None, polarization = None, beam_radius_mm = None,
        fourth_order_top_k = None, unlisted_orders = None, wrong_order_reflections = None,
        extra_mirror_passes = None
    ))]
    // One argument for each setting, as Python's keywords have it.
    #[allow(clippy::too_many_arguments)]
    fn new(
        top_k: Option<usize>,
        trace_internal_foci: Option<bool>,
        field: Option<&Field>,
        pupil_radius_mm: Option<f64>,
        rings: Option<usize>,
        grid: Option<usize>,
        surface_concentration_limit: Option<f64>,
        polarization: Option<(Index, Index)>,
        beam_radius_mm: Option<f64>,
        fourth_order_top_k: Option<usize>,
        unlisted_orders: Option<u32>,
        wrong_order_reflections: Option<bool>,
        extra_mirror_passes: Option<u32>,
    ) -> Self {
        let default = engine::GhostOptions::default();
        Self {
            inner: engine::GhostOptions {
                top_k: top_k.unwrap_or(default.top_k),
                trace_internal_foci: trace_internal_foci.unwrap_or(default.trace_internal_foci),
                fourth_order_top_k: fourth_order_top_k.unwrap_or(default.fourth_order_top_k),
                field: field.map(Field::inner),
                pupil_radius_mm,
                beam_radius_mm,
                polarization: polarization.map(|(x, y)| JonesVector::new(x, y)),
                rings: rings.unwrap_or(default.rings),
                grid: grid.unwrap_or(default.grid),
                surface_concentration_limit: surface_concentration_limit.unwrap_or(default.surface_concentration_limit),
                unlisted_orders: unlisted_orders.unwrap_or(default.unlisted_orders),
                wrong_order_reflections: wrong_order_reflections.unwrap_or(default.wrong_order_reflections),
                extra_mirror_passes: extra_mirror_passes.unwrap_or(default.extra_mirror_passes),
            },
        }
    }

    /// How many of the best-ranked second-order ghosts to trace.
    #[getter]
    fn top_k(&self) -> usize {
        self.inner.top_k
    }

    /// Whether to trace every second-order ghost that focuses inside an element
    /// too.
    #[getter]
    fn trace_internal_foci(&self) -> bool {
        self.inner.trace_internal_foci
    }

    /// How many fourth-order ghosts to trace; `0` leaves them out.
    #[getter]
    fn fourth_order_top_k(&self) -> usize {
        self.inner.fourth_order_top_k
    }

    /// The entrance pupil radius in mm, `None` for the stop's.
    #[getter]
    fn pupil_radius_mm(&self) -> Option<f64> {
        self.inner.pupil_radius_mm
    }

    /// The radius of the light entering the lens in mm, `None` for the pupil's.
    #[getter]
    fn beam_radius_mm(&self) -> Option<f64> {
        self.inner.beam_radius_mm
    }

    /// The polarization `(E_x, E_y)`, `None` for the mean of s and p at every
    /// surface.
    #[getter]
    fn polarization(&self) -> Option<(Index, Index)> {
        self.inner.polarization.map(|state| (state.ex, state.ey))
    }

    /// Rings of the hexapolar ray pattern in the entrance pupil.
    #[getter]
    fn rings(&self) -> usize {
        self.inner.rings
    }

    /// Cells along each side of an irradiance map.
    #[getter]
    fn grid(&self) -> usize {
        self.inner.grid
    }

    /// The concentration at which a surface is reported.
    #[getter]
    fn surface_concentration_limit(&self) -> f64 {
        self.inner.surface_concentration_limit
    }

    /// For routes only: follow grating orders up to this one that are not listed.
    #[getter]
    fn unlisted_orders(&self) -> u32 {
        self.inner.unlisted_orders
    }

    /// For routes only: also follow light with a wrong order and reflections.
    #[getter]
    fn wrong_order_reflections(&self) -> bool {
        self.inner.wrong_order_reflections
    }

    /// For routes only: how many more times than the main path light may cross a gap.
    #[getter]
    fn extra_mirror_passes(&self) -> u32 {
        self.inner.extra_mirror_passes
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostOptions top_k={} rings={} grid={}>",
            self.inner.top_k, self.inner.rings, self.inner.grid
        )
    }
}

/// The two surfaces a second-order ghost reflects at.
#[pyclass(module = "taffeta", name = "GhostPath", frozen)]
#[derive(Clone, Copy)]
pub struct Path {
    /// The engine's path.
    inner: engine::GhostPath,
}

#[pymethods]
impl Path {
    /// `first` is the later surface, `second` the earlier one, as indices in the
    /// nominal system.
    #[new]
    fn new(first: usize, second: usize) -> Self {
        Self {
            inner: engine::GhostPath { first, second },
        }
    }

    /// The first reflection, at the later surface.
    #[getter]
    fn first(&self) -> usize {
        self.inner.first
    }

    /// The second reflection, at the earlier surface.
    #[getter]
    fn second(&self) -> usize {
        self.inner.second
    }

    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __hash__(&self) -> u64 {
        ((self.inner.first as u64) << 32) | self.inner.second as u64
    }

    fn __repr__(&self) -> String {
        format!("<GhostPath {} then {}>", self.inner.first, self.inner.second)
    }
}

/// An axis crossing of a ghost between two surfaces.
#[pyclass(module = "taffeta", name = "GhostFocus", frozen)]
#[derive(Clone, Copy)]
pub struct Focus {
    /// The engine's focus.
    inner: engine::GhostFocus,
}

#[pymethods]
impl Focus {
    /// The surface the light left last, in the nominal system.
    #[getter]
    fn after_surface(&self) -> usize {
        self.inner.after_surface
    }

    /// The leg at that surface.
    #[getter]
    fn leg(&self) -> &'static str {
        leg_name(self.inner.leg)
    }

    /// Distance from that surface's vertex along the light, mm.
    #[getter]
    fn distance_mm(&self) -> f64 {
        self.inner.distance_mm
    }

    /// Whether the focus lies inside an element.
    #[getter]
    fn in_element(&self) -> bool {
        self.inner.in_element
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostFocus after {} at {} mm>",
            self.inner.after_surface, self.inner.distance_mm
        )
    }
}

/// The first-order description of one ghost.
#[pyclass(module = "taffeta", name = "ScreenedGhost", frozen)]
#[derive(Clone)]
pub struct Screened {
    /// The engine's ghost.
    inner: engine::ScreenedGhost,
}

#[pymethods]
impl Screened {
    /// Where it reflects.
    #[getter]
    fn path(&self) -> Path {
        Path { inner: self.inner.path }
    }

    /// Its third and fourth reflection, `None` for second order.
    #[getter]
    fn again(&self) -> Option<Path> {
        self.inner.again.map(|inner| Path { inner })
    }

    /// Power reflectance at the first and at the second reflection.
    #[getter]
    fn reflectance(&self) -> (f64, f64) {
        self.inner.reflectance
    }

    /// The same at the third and at the fourth reflection.
    #[getter]
    fn again_reflectance(&self) -> Option<(f64, f64)> {
        self.inner.again_reflectance
    }

    /// Mean factor by which pumped elements change the power on the way to the
    /// image. One without any.
    #[getter]
    fn gain(&self) -> f64 {
        self.inner.gain
    }

    /// Estimated peak of its brightest focus inside an element, 1/mm² for unit
    /// launched power, `0` without one.
    #[getter]
    fn internal_peak(&self) -> f64 {
        self.inner.internal_peak
    }

    /// Paraxial beam radius at the image, mm.
    #[getter]
    fn image_radius_mm(&self) -> f64 {
        self.inner.image_radius_mm
    }

    /// Spot area at the image, mm², never smaller than the Airy disc's.
    #[getter]
    fn image_area_mm2(&self) -> f64 {
        self.inner.image_area_mm2
    }

    /// Distance from the image plane to the ghost's focus, mm. `None` when the
    /// ghost arrives collimated.
    #[getter]
    fn image_defocus_mm(&self) -> Option<f64> {
        self.inner.image_defocus_mm
    }

    /// Real foci after the first reflection and before the image, in path order.
    #[getter]
    fn foci(&self) -> Vec<Focus> {
        self.inner.foci.iter().map(|&inner| Focus { inner }).collect()
    }

    /// The ranking figure, the product of the reflectances and `gain` over
    /// `image_area_mm2`, 1/mm².
    #[getter]
    fn score(&self) -> f64 {
        self.inner.score
    }

    /// Whether any paraxial focus lies inside an element.
    fn focuses_in_element(&self) -> bool {
        self.inner.focuses_in_element()
    }

    fn __repr__(&self) -> String {
        format!(
            "<ScreenedGhost {} then {} score={:e}>",
            self.inner.path.first, self.inner.path.second, self.inner.score
        )
    }
}

/// The paraxial screen of every ghost, best-ranked first.
#[pyclass(module = "taffeta", name = "GhostScreen", frozen)]
#[derive(Clone)]
pub struct Screen {
    /// The engine's screen.
    inner: engine::GhostScreen,
}

impl Screen {
    /// The per-ghost array of one number.
    fn column(&self, py: Python<'_>, value: impl Fn(&engine::ScreenedGhost) -> f64) -> Py<PyArray1<f64>> {
        array1(py, self.inner.ghosts.iter().map(value).collect())
    }
}

#[pymethods]
impl Screen {
    /// Screens `system` at a vacuum wavelength in nm.
    ///
    /// The screen is on axis: the beam is the one that fills the entrance pupil,
    /// or `pupil_radius_mm`. With `fourth_order`, the ghosts that reflect four
    /// times are in [`Self::fourth_order`]. `gain` pumps elements of the system.
    ///
    /// # Errors
    /// `SeqError` for a system the analysis does not cover, or with no stop.
    #[staticmethod]
    #[pyo3(signature = (system, wavelength_nm, pupil_radius_mm = None, fourth_order = false, gain = None))]
    fn compute(
        py: Python<'_>,
        system: &System,
        wavelength_nm: f64,
        pupil_radius_mm: Option<f64>,
        fourth_order: bool,
        gain: Option<&SystemGain>,
    ) -> PyResult<Self> {
        let screen = if fourth_order {
            engine::GhostScreen::with_fourth_order
        } else {
            engine::GhostScreen::with_pupil_radius
        };
        let system = system.inner().clone();
        let gain = gain.map(SystemGain::engine);
        let inner = py.detach(move || match gain {
            None => screen(&system, wavelength_nm, pupil_radius_mm),
            Some(gain) => engine::GhostScreen::with_gain(&system, wavelength_nm, pupil_radius_mm, fourth_order, gain),
        });
        let inner = inner.map_err(error::seq)?;
        Ok(Self { inner })
    }

    /// Vacuum wavelength, nm.
    #[getter]
    fn wavelength_nm(&self) -> f64 {
        self.inner.wavelength_nm
    }

    /// Radius of the entrance pupil the beam fills, mm.
    #[getter]
    fn pupil_radius_mm(&self) -> f64 {
        self.inner.pupil_radius_mm
    }

    /// The number of refracting surfaces in front of the image.
    #[getter]
    fn surfaces(&self) -> usize {
        self.inner.surfaces
    }

    /// The fourth-order ghosts by falling score; empty unless asked for.
    #[getter]
    fn fourth_order(&self) -> Vec<Screened> {
        self.inner
            .fourth_order
            .iter()
            .map(|g| Screened { inner: g.clone() })
            .collect()
    }

    /// All second-order ghosts, by falling score.
    #[getter]
    fn ghosts(&self) -> Vec<Screened> {
        self.inner
            .ghosts
            .iter()
            .map(|g| Screened { inner: g.clone() })
            .collect()
    }

    /// The ghost along `path`, or `None`.
    fn get(&self, path: &Path) -> Option<Screened> {
        self.inner.get(path.inner).map(|g| Screened { inner: g.clone() })
    }

    /// `(n, 2)` int64 of `(first, second)` surfaces, in rank order.
    #[getter]
    fn paths(&self, py: Python<'_>) -> Py<PyArray2<i64>> {
        let flat: Vec<i64> = self
            .inner
            .ghosts
            .iter()
            .flat_map(|g| [g.path.first as i64, g.path.second as i64])
            .collect();
        // The shape matches the length by construction.
        #[allow(clippy::expect_used)]
        let array = Array2::from_shape_vec((self.inner.ghosts.len(), 2), flat).expect("two indices a ghost");
        array.into_pyarray(py).unbind()
    }

    /// `(n, 2)` reflectances at the two reflections, in rank order.
    #[getter]
    fn reflectances(&self, py: Python<'_>) -> PyResult<Py<PyArray2<f64>>> {
        let rows: Vec<Vec<f64>> = self
            .inner
            .ghosts
            .iter()
            .map(|g| vec![g.reflectance.0, g.reflectance.1])
            .collect();
        array2(py, &rows, 2)
    }

    /// The scores, in rank order.
    #[getter]
    fn scores(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        self.column(py, |g| g.score)
    }

    /// The image radii in mm, in rank order.
    #[getter]
    fn image_radii_mm(&self, py: Python<'_>) -> Py<PyArray1<f64>> {
        self.column(py, |g| g.image_radius_mm)
    }

    fn __len__(&self) -> usize {
        self.inner.ghosts.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostScreen {} ghosts of {} surfaces at {} nm>",
            self.inner.ghosts.len(),
            self.inner.surfaces,
            self.inner.wavelength_nm
        )
    }
}

/// Light level of a ghost on one plane or surface.
#[pyclass(module = "taffeta", name = "GhostLight", frozen)]
#[derive(Clone, Copy)]
pub struct Light {
    /// The engine's light.
    inner: engine::GhostLight,
}

#[pymethods]
impl Light {
    /// Power arriving, as a fraction of the power launched into the entrance
    /// pupil.
    #[getter]
    fn power(&self) -> f64 {
        self.inner.power
    }

    /// RMS radius about the centroid, mm.
    #[getter]
    fn rms_radius_mm(&self) -> f64 {
        self.inner.rms_radius_mm
    }

    /// Peak of the ray-tube map, per mm² and unit launched power. Infinite when
    /// the rays meet in a point.
    #[getter]
    fn geometric_peak(&self) -> f64 {
        self.inner.geometric_peak
    }

    /// The diffraction limit of the peak, or `None` far from a focus.
    #[getter]
    fn diffraction_peak(&self) -> Option<f64> {
        self.inner.diffraction_peak
    }

    /// Peak irradiance over the mean irradiance of the launched beam.
    #[getter]
    fn concentration(&self) -> f64 {
        self.inner.concentration
    }

    /// The ray-tube peak, capped by diffraction near a focus.
    fn peak(&self) -> f64 {
        self.inner.peak()
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostLight power={:e} peak={:e} /mm2>",
            self.inner.power,
            self.inner.peak()
        )
    }
}

/// A real-ray result at one place on a ghost's path.
#[pyclass(module = "taffeta", name = "GhostStation", frozen)]
#[derive(Clone, Copy)]
pub struct Station {
    /// The engine's station.
    inner: engine::GhostStation,
}

#[pymethods]
impl Station {
    /// `"surface"` or `"in_element"`.
    #[getter]
    fn kind(&self) -> &'static str {
        match self.inner.site {
            engine::GhostSite::Surface { .. } => "surface",
            engine::GhostSite::InElement(_) => "in_element",
        }
    }

    /// The nominal surface index, `None` for a focus inside an element.
    #[getter]
    fn surface(&self) -> Option<usize> {
        match self.inner.site {
            engine::GhostSite::Surface { surface, .. } => Some(surface),
            engine::GhostSite::InElement(_) => None,
        }
    }

    /// The leg on which the ghost is there.
    #[getter]
    fn leg(&self) -> &'static str {
        match self.inner.site {
            engine::GhostSite::Surface { leg, .. } => leg_name(leg),
            engine::GhostSite::InElement(focus) => leg_name(focus.leg),
        }
    }

    /// The focus inside an element, `None` for a surface.
    #[getter]
    fn focus(&self) -> Option<Focus> {
        match self.inner.site {
            engine::GhostSite::Surface { .. } => None,
            engine::GhostSite::InElement(inner) => Some(Focus { inner }),
        }
    }

    /// The light there.
    #[getter]
    fn light(&self) -> Light {
        Light {
            inner: self.inner.light,
        }
    }

    fn __repr__(&self) -> String {
        format!("<GhostStation {} peak={:e} /mm2>", self.kind(), self.inner.light.peak())
    }
}

/// One ghost traced with real rays.
#[pyclass(module = "taffeta", name = "TracedGhost", frozen)]
#[derive(Clone)]
pub struct Traced {
    /// The engine's traced ghost.
    inner: engine::TracedGhost,
}

#[pymethods]
impl Traced {
    /// Where it reflects.
    #[getter]
    fn path(&self) -> Path {
        Path { inner: self.inner.path }
    }

    /// Its third and fourth reflection, `None` for second order.
    #[getter]
    fn again(&self) -> Option<Path> {
        self.inner.again.map(|inner| Path { inner })
    }

    /// The light on the image, `None` when no ray gets there.
    #[getter]
    fn image(&self) -> Option<Light> {
        self.inner.image.map(|inner| Light { inner })
    }

    /// The light on every surface after the first reflection and at every focus
    /// inside an element, in path order.
    #[getter]
    fn stations(&self) -> Vec<Station> {
        self.inner.stations.iter().map(|&inner| Station { inner }).collect()
    }

    fn __repr__(&self) -> String {
        format!(
            "<TracedGhost {} then {}, {} stations>",
            self.inner.path.first,
            self.inner.path.second,
            self.inner.stations.len()
        )
    }
}

/// A place where a ghost may damage the lens.
#[pyclass(module = "taffeta", name = "GhostFinding", frozen)]
#[derive(Clone, Copy)]
pub struct Found {
    /// The engine's finding.
    inner: engine::GhostFinding,
}

#[pymethods]
impl Found {
    /// The ghost.
    #[getter]
    fn path(&self) -> Path {
        Path { inner: self.inner.path }
    }

    /// Its third and fourth reflection, `None` for second order.
    #[getter]
    fn again(&self) -> Option<Path> {
        self.inner.again.map(|inner| Path { inner })
    }

    /// Where, and how bright it is there.
    #[getter]
    fn station(&self) -> Station {
        Station {
            inner: self.inner.station,
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostFinding {} then {}: {} peak={:e} /mm2>",
            self.inner.path.first,
            self.inner.path.second,
            self.station().kind(),
            self.inner.station.light.peak()
        )
    }
}

/// The screen, the traced ghosts and the damage risks found among them.
#[pyclass(module = "taffeta", name = "GhostAnalysis", frozen)]
pub struct Analysis {
    /// The engine's analysis.
    inner: engine::GhostAnalysis,
}

#[pymethods]
impl Analysis {
    /// Screens `system`, then traces the ghosts `options` selects.
    ///
    /// The screen is on axis. `options.field` affects only the traced rays. A finding is a place to check against the material's damage
    /// threshold, not a verdict. `gain` pumps elements of the system.
    ///
    /// # Errors
    /// `SeqError` for a system the analysis does not cover, options that ask for
    /// no rays or cells, or a launch, trace or estimator error.
    #[staticmethod]
    #[pyo3(signature = (system, wavelength_nm, options = None, gain = None))]
    fn compute(
        py: Python<'_>,
        system: &System,
        wavelength_nm: f64,
        options: Option<&Options>,
        gain: Option<&SystemGain>,
    ) -> PyResult<Self> {
        let system = system.inner().clone();
        let options = options.map_or_else(engine::GhostOptions::default, |o| o.inner);
        let gain = gain.map(SystemGain::engine);
        let inner = py.detach(move || match gain {
            None => engine::GhostAnalysis::compute(&system, wavelength_nm, &options),
            Some(gain) => engine::GhostAnalysis::compute_with_gain(&system, wavelength_nm, &options, gain),
        });
        Ok(Self {
            inner: inner.map_err(error::seq)?,
        })
    }

    /// Every ghost, to first order.
    #[getter]
    fn screen(&self) -> Screen {
        Screen {
            inner: self.inner.screen.clone(),
        }
    }

    /// The traced ghosts in the screen's order, second order first.
    #[getter]
    fn traced(&self) -> Vec<Traced> {
        self.inner.traced.iter().map(|g| Traced { inner: g.clone() }).collect()
    }

    /// Every focus inside an element, and every surface at or above the
    /// concentration limit, brightest first.
    #[getter]
    fn findings(&self) -> Vec<Found> {
        self.inner.findings.iter().map(|&inner| Found { inner }).collect()
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostAnalysis {} ghosts, {} traced, {} findings>",
            self.inner.screen.ghosts.len(),
            self.inner.traced.len(),
            self.inner.findings.len()
        )
    }
}

/// The unfolded sequential system of one ghost: the nominal surfaces in the order
/// the light meets them, the two reflecting ones turned into mirrors.
///
/// Launch into it with the *nominal* system's `Launcher`: when the stop comes
/// after a reflection, the ghost system's own entrance pupil is a different one.
/// `again` is the third and fourth reflection of a fourth-order ghost.
///
/// # Errors
/// `SeqError` when `path` does not name two refracting surfaces in front of the
/// image, later one first, when `again` does not start behind the end of `path`,
/// or when the system is one the analysis does not cover.
#[pyfunction]
#[pyo3(signature = (system, path, again = None))]
fn ghost_system(system: &System, path: &Path, again: Option<&Path>) -> PyResult<System> {
    let ghost = match again {
        None => engine::ghost_system(system.inner(), path.inner),
        Some(again) => engine::fourth_order_ghost_system(system.inner(), path.inner, again.inner),
    };
    Ok(System::wrap(ghost.map_err(error::seq)?))
}

/// Registers the classes and the function.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Options>()?;
    m.add_class::<Path>()?;
    m.add_class::<Focus>()?;
    m.add_class::<Screened>()?;
    m.add_class::<Screen>()?;
    m.add_class::<Light>()?;
    m.add_class::<Station>()?;
    m.add_class::<Traced>()?;
    m.add_class::<Found>()?;
    m.add_class::<Analysis>()?;
    m.add_function(wrap_pyfunction!(ghost_system, m)?)?;
    route::register(m)
}
