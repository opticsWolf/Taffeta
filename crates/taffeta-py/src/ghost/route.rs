//! Ghosts of systems with mirrors, tilts, gratings and thin lenses.
//!
//! Every number comes from `taffeta::seq::analysis::ghost::route`.

use std::hash::{DefaultHasher, Hash, Hasher};

use pyo3::prelude::*;
use taffeta::seq::analysis::ghost::route as engine;

use super::{Light, Options};
use crate::error;
use crate::sequential::System;

/// The names of the kinds, as Python sees them.
fn kind_name(kind: engine::RouteKind) -> &'static str {
    match kind {
        engine::RouteKind::Reflections => "reflections",
        engine::RouteKind::WrongOrder => "wrong_order",
        engine::RouteKind::WrongOrderAndReflections => "wrong_order_and_reflections",
        engine::RouteKind::OtherWay => "other_way",
    }
}

/// One surface of a route.
#[pyclass(module = "taffeta", name = "GhostRouteStep", frozen)]
#[derive(Clone, Copy)]
pub struct Step {
    /// The engine's step.
    inner: engine::RouteStep,
}

#[pymethods]
impl Step {
    /// Row of the prescription.
    #[getter]
    fn surface(&self) -> usize {
        self.inner.surface
    }

    /// `"transmit"`, `"mirror"`, `"reflect"` (not intended), `"diffract"`,
    /// `"pass"` or `"arrive"`.
    #[getter]
    fn event(&self) -> &'static str {
        match self.inner.event {
            engine::RouteEvent::Transmit => "transmit",
            engine::RouteEvent::Mirror => "mirror",
            engine::RouteEvent::Reflect => "reflect",
            engine::RouteEvent::Diffract { .. } => "diffract",
            engine::RouteEvent::Pass => "pass",
            engine::RouteEvent::Arrive => "arrive",
        }
    }

    /// The order taken at a grating, `None` elsewhere.
    #[getter]
    fn order(&self) -> Option<i32> {
        match self.inner.event {
            engine::RouteEvent::Diffract { order, .. } => Some(order),
            _ => None,
        }
    }

    /// Whether the light arrives against the order of the prescription.
    #[getter]
    fn backward(&self) -> bool {
        self.inner.backward
    }

    fn __repr__(&self) -> String {
        let order = self.order().map_or_else(String::new, |order| format!(" order {order}"));
        format!("<GhostRouteStep {} at {}{order}>", self.event(), self.inner.surface)
    }
}

/// The way of one ghost from the object to the image.
#[pyclass(module = "taffeta", name = "GhostRoute", frozen)]
#[derive(Clone)]
pub struct Route {
    /// The engine's route.
    inner: engine::GhostRoute,
}

#[pymethods]
impl Route {
    /// Every surface the light meets, in order. The last is the image.
    #[getter]
    fn steps(&self) -> Vec<Step> {
        self.inner.steps().iter().map(|&inner| Step { inner }).collect()
    }

    /// The rows it reflects at without being asked to, in order.
    #[getter]
    fn reflections(&self) -> Vec<usize> {
        self.inner.reflections()
    }

    /// The gratings it passes: `(surface, order)`.
    #[getter]
    fn orders(&self) -> Vec<(usize, i32)> {
        self.inner.orders()
    }

    /// The part of `orders` that is not the design's.
    #[getter]
    fn wrong_orders(&self) -> Vec<(usize, i32)> {
        self.inner.wrong_orders()
    }

    /// Whether every grating on the way knows the efficiency of its order.
    #[getter]
    fn has_known_power(&self) -> bool {
        self.inner.has_known_power()
    }

    /// `"reflections"`, `"wrong_order"`, `"wrong_order_and_reflections"` or
    /// `"other_way"`.
    #[getter]
    fn kind(&self) -> &'static str {
        kind_name(self.inner.kind())
    }

    fn __eq__(&self, other: PyRef<'_, Self>) -> bool {
        self.inner == other.inner
    }

    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.inner.hash(&mut hasher);
        hasher.finish()
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostRoute {} reflections={:?} wrong_orders={:?}>",
            self.kind(),
            self.inner.reflections(),
            self.inner.wrong_orders()
        )
    }
}

/// A focus or a focal line of a route.
#[pyclass(module = "taffeta", name = "GhostRouteFocus", frozen)]
#[derive(Clone, Copy)]
pub struct Focus {
    /// The engine's focus.
    inner: engine::RouteFocus,
}

#[pymethods]
impl Focus {
    /// The step of `GhostRoute.steps` the light left last.
    #[getter]
    fn after_step(&self) -> usize {
        self.inner.after_step
    }

    /// The row of that step.
    #[getter]
    fn after_surface(&self) -> usize {
        self.inner.after_surface
    }

    /// Distance along the light from where the beam's middle left that surface, mm.
    #[getter]
    fn distance_mm(&self) -> f64 {
        self.inner.distance_mm
    }

    /// Where it is, global mm.
    #[getter]
    fn point(&self) -> (f64, f64, f64) {
        (self.inner.point.x, self.inner.point.y, self.inner.point.z)
    }

    /// Whether it lies inside an element.
    #[getter]
    fn in_element(&self) -> bool {
        self.inner.in_element
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostRouteFocus after {} at {} mm>",
            self.inner.after_surface, self.inner.distance_mm
        )
    }
}

/// Where the rays of a route land on the image.
#[pyclass(module = "taffeta", name = "GhostRouteSpot", frozen)]
#[derive(Clone, Copy)]
pub struct Spot {
    /// The engine's spot.
    inner: engine::RouteSpot,
}

#[pymethods]
impl Spot {
    /// The centroid in the image's own frame, mm.
    #[getter]
    fn centroid_mm(&self) -> (f64, f64) {
        (self.inner.centroid_mm.x, self.inner.centroid_mm.y)
    }

    /// RMS radius about it, mm.
    #[getter]
    fn rms_radius_mm(&self) -> f64 {
        self.inner.rms_radius_mm
    }

    /// How many of the launched rays arrive.
    #[getter]
    fn rays(&self) -> usize {
        self.inner.rays
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostRouteSpot ({}, {}) mm rms={} mm>",
            self.inner.centroid_mm.x, self.inner.centroid_mm.y, self.inner.rms_radius_mm
        )
    }
}

/// The light of a route at one place.
#[pyclass(module = "taffeta", name = "GhostRouteStation", frozen)]
#[derive(Clone, Copy)]
pub struct Station {
    /// The engine's station.
    inner: engine::RouteStation,
}

#[pymethods]
impl Station {
    /// `"surface"` or `"in_element"`.
    #[getter]
    fn kind(&self) -> &'static str {
        match self.inner.site {
            engine::RouteSite::Surface { .. } => "surface",
            engine::RouteSite::InElement(_) => "in_element",
        }
    }

    /// The step on that surface, or the one before the focus.
    #[getter]
    fn step(&self) -> usize {
        match self.inner.site {
            engine::RouteSite::Surface { step, .. } => step,
            engine::RouteSite::InElement(focus) => focus.after_step,
        }
    }

    /// The row, `None` for a focus inside an element.
    #[getter]
    fn surface(&self) -> Option<usize> {
        match self.inner.site {
            engine::RouteSite::Surface { surface, .. } => Some(surface),
            engine::RouteSite::InElement(_) => None,
        }
    }

    /// The focus inside an element, `None` for a surface.
    #[getter]
    fn focus(&self) -> Option<Focus> {
        match self.inner.site {
            engine::RouteSite::Surface { .. } => None,
            engine::RouteSite::InElement(inner) => Some(Focus { inner }),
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
        format!(
            "<GhostRouteStation {} peak={:e} /mm2>",
            self.kind(),
            self.inner.light.peak()
        )
    }
}

/// A route as the coarse ray pattern sees it.
#[pyclass(module = "taffeta", name = "ScreenedGhostRoute", frozen)]
#[derive(Clone)]
pub struct Screened {
    /// The engine's route.
    inner: engine::ScreenedRoute,
}

#[pymethods]
impl Screened {
    /// The way of the light.
    #[getter]
    fn route(&self) -> Route {
        Route {
            inner: self.inner.route.clone(),
        }
    }

    /// Power on the image as a fraction of the power in the entrance pupil, `None`
    /// when a grating does not know the efficiency of the order taken.
    #[getter]
    fn power(&self) -> Option<f64> {
        self.inner.power
    }

    /// Where the pattern lands, `None` when no ray of it arrives.
    #[getter]
    fn spot(&self) -> Option<Spot> {
        self.inner.spot.map(|inner| Spot { inner })
    }

    /// Area of the ellipse the light fills on the image, mm².
    #[getter]
    fn image_area_mm2(&self) -> Option<f64> {
        self.inner.image_area_mm2
    }

    /// Foci and focal lines from where the light is the route's own, in order.
    #[getter]
    fn foci(&self) -> Vec<Focus> {
        self.inner.foci.iter().map(|&inner| Focus { inner }).collect()
    }

    /// The ranking figure, power over `image_area_mm2`, 1/mm²; `None` without a
    /// power.
    #[getter]
    fn score(&self) -> Option<f64> {
        self.inner.score
    }

    /// Estimated peak of its brightest focus inside an element, 1/mm² for unit
    /// launched power, `0` without one.
    #[getter]
    fn internal_peak(&self) -> f64 {
        self.inner.internal_peak
    }

    /// Whether any focus lies inside an element.
    fn focuses_in_element(&self) -> bool {
        self.inner.focuses_in_element()
    }

    fn __repr__(&self) -> String {
        format!(
            "<ScreenedGhostRoute {} score={:?}>",
            self.route().__repr__(),
            self.inner.score
        )
    }
}

/// A route traced with the full ray pattern.
#[pyclass(module = "taffeta", name = "TracedGhostRoute", frozen)]
#[derive(Clone)]
pub struct Traced {
    /// The engine's route.
    inner: engine::TracedRoute,
}

#[pymethods]
impl Traced {
    /// The way of the light.
    #[getter]
    fn route(&self) -> Route {
        Route {
            inner: self.inner.route.clone(),
        }
    }

    /// Where it lands on the image, `None` when no ray gets there.
    #[getter]
    fn spot(&self) -> Option<Spot> {
        self.inner.spot.map(|inner| Spot { inner })
    }

    /// The light on the image. `None` when no light gets there or its power is not
    /// known.
    #[getter]
    fn image(&self) -> Option<Light> {
        self.inner.image.map(|inner| Light { inner })
    }

    /// The light on every surface and at every focus inside an element, from where
    /// the light is the route's own.
    #[getter]
    fn stations(&self) -> Vec<Station> {
        self.inner.stations.iter().map(|&inner| Station { inner }).collect()
    }

    fn __repr__(&self) -> String {
        format!(
            "<TracedGhostRoute {}, {} stations>",
            self.route().__repr__(),
            self.inner.stations.len()
        )
    }
}

/// A place where a route may damage the system.
#[pyclass(module = "taffeta", name = "GhostRouteFinding", frozen)]
#[derive(Clone)]
pub struct Found {
    /// The engine's finding.
    inner: engine::RouteFinding,
}

#[pymethods]
impl Found {
    /// The way of the light.
    #[getter]
    fn route(&self) -> Route {
        Route {
            inner: self.inner.route.clone(),
        }
    }

    /// Where, and how bright it is there.
    #[getter]
    fn station(&self) -> Station {
        Station {
            inner: self.inner.station,
        }
    }

    fn __repr__(&self) -> String {
        format!("<GhostRouteFinding {}>", self.station().__repr__())
    }
}

/// The ghosts of a system that may have mirrors, tilts, gratings and thin lenses.
#[pyclass(module = "taffeta", name = "GhostRouteAnalysis", frozen)]
pub struct Analysis {
    /// The engine's analysis.
    inner: engine::RouteAnalysis,
}

#[pymethods]
impl Analysis {
    /// Finds every route, screens it with a coarse ray pattern and traces the best.
    /// `gain` pumps elements of the system.
    ///
    /// # Errors
    /// `SeqError` for a system the analysis does not cover, options that ask for
    /// no rays or cells, too many routes, or a launch, trace or estimator error.
    #[staticmethod]
    #[pyo3(signature = (system, wavelength_nm, options = None, gain = None))]
    fn compute(
        py: Python<'_>,
        system: &System,
        wavelength_nm: f64,
        options: Option<&Options>,
        gain: Option<&crate::gain::SystemGain>,
    ) -> PyResult<Self> {
        let system = system.inner().clone();
        let options = options.map(|o| o.inner).unwrap_or_default();
        let gain = gain.map(crate::gain::SystemGain::engine);
        let inner = py.detach(move || match gain {
            None => engine::RouteAnalysis::compute(&system, wavelength_nm, &options),
            Some(gain) => engine::RouteAnalysis::compute_with_gain(&system, wavelength_nm, &options, gain),
        });
        Ok(Self {
            inner: inner.map_err(error::seq)?,
        })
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

    /// Every route to the image, by falling score, those without a power last.
    #[getter]
    fn screened(&self) -> Vec<Screened> {
        let all = self.inner.screened.iter();
        all.map(|g| Screened { inner: g.clone() }).collect()
    }

    /// The traced ones, in the same order.
    #[getter]
    fn traced(&self) -> Vec<Traced> {
        self.inner.traced.iter().map(|g| Traced { inner: g.clone() }).collect()
    }

    /// Every focus inside an element, and every surface at or above the
    /// concentration limit, brightest first.
    #[getter]
    fn findings(&self) -> Vec<Found> {
        self.inner.findings.iter().map(|f| Found { inner: f.clone() }).collect()
    }

    /// Rows after which the light runs through a gradient medium. No focus was
    /// looked for there.
    #[getter]
    fn gradient_gaps(&self) -> Vec<usize> {
        self.inner.gradient_gaps.clone()
    }

    fn __repr__(&self) -> String {
        format!(
            "<GhostRouteAnalysis {} routes, {} traced, {} findings>",
            self.inner.screened.len(),
            self.inner.traced.len(),
            self.inner.findings.len()
        )
    }
}

/// The unfolded sequential system of one route.
///
/// # Errors
/// `SeqError` when `route` does not belong to `system`, when it crosses a gradient
/// medium, or when the system is not covered.
#[pyfunction]
fn ghost_route_system(system: &System, wavelength_nm: f64, route: &Route) -> PyResult<System> {
    let unfolded = engine::route_system(system.inner(), wavelength_nm, &route.inner);
    Ok(System::wrap(unfolded.map_err(error::seq)?))
}

/// Registers the classes and the function.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Step>()?;
    m.add_class::<Route>()?;
    m.add_class::<Focus>()?;
    m.add_class::<Spot>()?;
    m.add_class::<Station>()?;
    m.add_class::<Screened>()?;
    m.add_class::<Traced>()?;
    m.add_class::<Found>()?;
    m.add_class::<Analysis>()?;
    m.add_function(wrap_pyfunction!(ghost_route_system, m)?)?;
    Ok(())
}
