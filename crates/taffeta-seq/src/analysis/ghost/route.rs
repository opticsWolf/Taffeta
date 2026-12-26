//! Ghosts of systems with mirrors, tilted parts, gratings and thin lenses.
//!
//! [`GhostAnalysis`](super::GhostAnalysis) names a ghost by the two surfaces it
//! reflects at, which is enough in a straight lens. Here a ghost is a
//! [`GhostRoute`]: every surface the light meets, in order, and what it does
//! there.
//!
//! # Which routes there are
//!
//! The prescription lists the surfaces in the order the *main path* meets them.
//! Rows at the same place, with a mirror between them, are one physical surface.
//! It has one coating, and rows that disagree about it are refused. A route
//! starts at the object and at every surface takes one of these ways:
//!
//! - **A refracting surface** lets it through, or reflects it. That reflection is
//!   unintended, on whichever pass it happens.
//! - **A mirror** reflects it, each time it comes back, with the reflectance of
//!   the mirror's coating. *Light a mirror lets through is lost*: it leaves the
//!   system and is not followed.
//! - **A grating** sends it into its design order, or into a wrong one. The model
//!   of a grating has no specular reflection besides its orders, so none is
//!   followed.
//! - **An ideal thin lens** bends it and reflects nothing.
//!
//! The light then crosses a gap of the main path, in either direction. Where one
//! side of a surface faces several others, each is a route of its own. In a
//! Cassegrain the light from the primary mirror goes to the secondary, or past it
//! back to the corrector.
//!
//! A route that reaches the image and is not the main path is a ghost. Because a
//! mirror can send light back to where it came from, *one* unintended reflection
//! is enough in some systems, and three count with four.
//!
//! What is not a route: light that jumps over a surface to one it has no gap to,
//! such as sky light that falls through the hole of a primary mirror. That is a
//! matter for baffles. Nor is light followed over the same gap more often than on the
//! main path until it is reflected again, which ends the ways between two mirrors
//! that face each other. [`GhostOptions::extra_mirror_passes`] goes further.
//!
//! # Obstructions
//!
//! Every surface of a route blocks what its aperture blocks, and so does every
//! stop or reference plane in the gaps it crosses, as in the main trace. A
//! secondary mirror casts a shadow only if the prescription has one, as an annular
//! aperture on a reference plane. Without it, light that hits the secondary is also
//! counted on the way past it.
//!
//! A stop or reference plane that the prescription puts outside its gap, with a
//! negative thickness, stands for a pupil. It acts on light that crosses the gap
//! forward, on the straight continuation of the ray, and not on the way back.
//!
//! # Rating
//!
//! No paraxial formula is used, since a tilted system has no common axis. The
//! screen sends a coarse pattern of real rays along every route, and the best are
//! traced again with [`GhostOptions::rings`]. Foci come from the best linear map
//! between the rays' heights and slopes about the beam's own axis, in two planes,
//! so an astigmatic beam has two focal lines. All of that holds for any beam.
//!
//! Foci are not looked for inside a gradient medium, where rays are not straight.
//! [`RouteAnalysis::gradient_gaps`] lists those gaps.
//!
//! # Absorption
//!
//! In a system [with bulk absorption](SequentialSystem::with_bulk_absorption)
//! every crossing of a medium costs light, on any way. In a gradient medium the
//! length is that of the chord.
//!
//! # Laser gain
//!
//! [`RouteAnalysis::compute_with_gain`] takes a system with pumped elements. Every
//! crossing of one counts, in either direction, and since the screen sends real
//! rays it ranks with the gain. An element that the main path crosses several
//! times fills several gaps, and all of them have to be named.

use std::sync::Arc;

use rayon::prelude::*;
use taffeta_core::coating::FresnelCoating;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{BranchKind, Diffractive, Reflective};
use taffeta_core::polarization::ComplexField;
use taffeta_core::surface::Surface;
use taffeta_core::types::{Ray, Vec2, Vec3};
use taffeta_core::{CoordinateBreak, Frame};

use super::layout::{Gap, Layout, Reach};
use super::{
    AFOCAL_SLOPE, Arrival, Beam, ELEMENT_INDEX, GhostLight, GhostOptions, SCREEN_RINGS, TOUCHING_MM, airy_peak,
    airy_radius_mm, arrived_gain, check_options, extent, interact_polarized, launcher,
};
use crate::approach;
use crate::error::{Result, SeqError};
use crate::gain::{SystemGain, Way, WayGain};
use crate::polarized::Polarization;
use crate::system::{AxisConvention, ResolvedSystem, SeqSurface, SequentialSystem, SurfaceRole};

/// Rays of the pattern's centre and first ring.
const INNER_RAYS: usize = 7;

/// Relative difference of the two focal powers below which a beam is stigmatic.
const STIGMATIC: f64 = 0.02;

/// What the light does at one surface of a route.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RouteEvent {
    /// Refracts, or is bent by a thin lens.
    Transmit,
    /// Reflects at a mirror, as intended.
    Mirror,
    /// Reflects at a refracting surface, which nobody asked for.
    Reflect,
    /// Leaves a grating in an order.
    Diffract {
        /// The order, counted as in the grating's own row.
        order: i32,
        /// Whether it is not the order the prescription uses.
        wrong: bool,
        /// Whether the grating knows the efficiency of this order.
        known: bool,
    },
    /// Passes a stop or a reference plane.
    Pass,
    /// Arrives on the image.
    Arrive,
}

/// One surface of a route.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RouteStep {
    /// Row of the prescription. A surface the main path passes twice has two
    /// rows; the route names the one that follows from its last step.
    pub surface: usize,
    /// What happens there.
    pub event: RouteEvent,
    /// Whether the light arrives against the order of the prescription.
    pub backward: bool,
}

/// Why a route is not the main path.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum RouteKind {
    /// Reflections at refracting surfaces.
    Reflections,
    /// A grating order that is not the design's.
    WrongOrder,
    /// Both of these.
    WrongOrderAndReflections,
    /// Neither: the light takes the mirrors in another order.
    OtherWay,
}

/// The way of one ghost from the object to the image.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct GhostRoute {
    steps: Vec<RouteStep>,
}

impl GhostRoute {
    pub(super) fn new(steps: Vec<RouteStep>) -> Self {
        Self { steps }
    }

    /// Every surface the light meets, in order. The last is the image.
    #[must_use]
    pub fn steps(&self) -> &[RouteStep] {
        &self.steps
    }

    /// The rows it reflects at without being asked to, in order.
    #[must_use]
    pub fn reflections(&self) -> Vec<usize> {
        let unintended = self.steps.iter().filter(|s| s.event == RouteEvent::Reflect);
        unintended.map(|s| s.surface).collect()
    }

    /// The gratings it passes, in order: the row and the order taken there.
    #[must_use]
    pub fn orders(&self) -> Vec<(usize, i32)> {
        self.steps
            .iter()
            .filter_map(|s| match s.event {
                RouteEvent::Diffract { order, .. } => Some((s.surface, order)),
                _ => None,
            })
            .collect()
    }

    /// The part of [`Self::orders`] that is not the design's.
    #[must_use]
    pub fn wrong_orders(&self) -> Vec<(usize, i32)> {
        self.steps
            .iter()
            .filter_map(|s| match s.event {
                RouteEvent::Diffract { order, wrong: true, .. } => Some((s.surface, order)),
                _ => None,
            })
            .collect()
    }

    /// Whether every grating on the way knows the efficiency of its order, so
    /// that the route has a power.
    #[must_use]
    pub fn has_known_power(&self) -> bool {
        !self
            .steps
            .iter()
            .any(|s| matches!(s.event, RouteEvent::Diffract { known: false, .. }))
    }

    /// Why this is not the main path.
    #[must_use]
    pub fn kind(&self) -> RouteKind {
        match (self.reflections().is_empty(), self.wrong_orders().is_empty()) {
            (false, true) => RouteKind::Reflections,
            (true, false) => RouteKind::WrongOrder,
            (false, false) => RouteKind::WrongOrderAndReflections,
            (true, true) => RouteKind::OtherWay,
        }
    }

    /// Whether it reflects three or four times unasked.
    fn is_fourth_order(&self) -> bool {
        self.steps.iter().filter(|s| s.event == RouteEvent::Reflect).count() > 2
    }

    /// The step from which on the light is this route's own. Before, it is the
    /// main beam or a ghost with fewer reflections.
    fn own(&self, main: &[RouteStep]) -> usize {
        let parting = self
            .steps
            .iter()
            .zip(main)
            .position(|(a, b)| a != b)
            .unwrap_or(main.len());
        let elsewhere = self
            .steps
            .get(parting)
            .zip(main.get(parting))
            .is_none_or(|(a, b)| a.surface != b.surface);
        let parting = if elsewhere { parting.saturating_sub(1) } else { parting };
        let mut reflections = (0..self.steps.len()).filter(|&at| self.steps[at].event == RouteEvent::Reflect);
        reflections.nth(2).unwrap_or(parting)
    }
}

/// A place where a ghost comes to a focus, or an astigmatic one to a focal line.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RouteFocus {
    /// The step of [`GhostRoute::steps`] the light left last.
    pub after_step: usize,
    /// The row of that step.
    pub after_surface: usize,
    /// Distance along the light from where the middle of the beam left that
    /// surface, in mm.
    pub distance_mm: f64,
    /// Where it is, in global mm.
    pub point: Vec3,
    /// Whether it lies in a medium denser than [`ELEMENT_INDEX`].
    pub in_element: bool,
}

/// Where a route was looked at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RouteSite {
    /// On a surface.
    Surface {
        /// The step of [`GhostRoute::steps`].
        step: usize,
        /// The row of that step.
        surface: usize,
    },
    /// At a focus inside an element.
    InElement(RouteFocus),
}

/// The light of a route at one place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RouteStation {
    /// The place.
    pub site: RouteSite,
    /// The light there.
    pub light: GhostLight,
}

/// Where the rays of a route land on the image.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RouteSpot {
    /// Their centroid in the image's own frame, in mm.
    pub centroid_mm: Vec2,
    /// Their root-mean-square radius about it, in mm.
    pub rms_radius_mm: f64,
    /// How many of the launched rays arrive.
    pub rays: usize,
}

/// A route as the coarse ray pattern sees it.
#[derive(Debug, Clone, PartialEq)]
pub struct ScreenedRoute {
    /// The way of the light.
    pub route: GhostRoute,
    /// Power on the image as a fraction of the power in the entrance pupil.
    /// `None` when a grating on the way does not know the efficiency of the order
    /// taken.
    pub power: Option<f64>,
    /// Where the pattern lands. `None` when no ray of it arrives; a narrow part of
    /// the beam between its rays still may.
    pub spot: Option<RouteSpot>,
    /// Area of the ellipse the light fills on the image in mm², never smaller than
    /// the Airy disc.
    pub image_area_mm2: Option<f64>,
    /// Foci from where the light is the route's own, in order.
    pub foci: Vec<RouteFocus>,
    /// The ranking figure, the power over [`Self::image_area_mm2`], in 1/mm².
    /// `None` without a power, zero when nothing arrives.
    pub score: Option<f64>,
    /// Estimate of the brightest of [`Self::foci`] inside an element, in 1/mm² for
    /// unit launched power. Zero when there is none or no power is known.
    pub internal_peak: f64,
    /// [`Self::score`], with 1 for an efficiency that is not known.
    rank: f64,
}

impl ScreenedRoute {
    /// Whether any focus lies inside an element.
    #[must_use]
    pub fn focuses_in_element(&self) -> bool {
        self.foci.iter().any(|f| f.in_element)
    }
}

/// A route traced with the full ray pattern.
#[derive(Debug, Clone, PartialEq)]
pub struct TracedRoute {
    /// The way of the light.
    pub route: GhostRoute,
    /// Where it lands on the image; `None` when no ray gets there.
    pub spot: Option<RouteSpot>,
    /// The light on the image. `None` when no light gets there or its power is not
    /// known, see [`GhostRoute::has_known_power`].
    pub image: Option<GhostLight>,
    /// The light on every lens surface, mirror and grating and at every focus
    /// inside an element, from where the light is the route's own. Empty when the
    /// power is not known.
    pub stations: Vec<RouteStation>,
}

/// A place where a ghost may do damage.
#[derive(Debug, Clone, PartialEq)]
pub struct RouteFinding {
    /// The ghost.
    pub route: GhostRoute,
    /// Where, and how bright it is there.
    pub station: RouteStation,
}

/// The ghosts of a system that may have mirrors, tilts, gratings and thin lenses.
///
/// See the [module](self) for what is followed. It takes straight lenses too, and
/// astigmatic ones, which [`GhostAnalysis`](super::GhostAnalysis) refuses.
#[derive(Debug, Clone, PartialEq)]
pub struct RouteAnalysis {
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Radius of the entrance pupil the beam fills, in mm.
    pub pupil_radius_mm: f64,
    /// Every route to the image, by falling score; those without a power are last.
    /// A route whose wrong order is evanescent for every ray does not exist and is
    /// left out.
    pub screened: Vec<ScreenedRoute>,
    /// The traced ones, in the same order.
    pub traced: Vec<TracedRoute>,
    /// Every focus inside an element, and every surface at or above
    /// [`GhostOptions::surface_concentration_limit`], brightest first.
    pub findings: Vec<RouteFinding>,
    /// Rows after which the light runs through a gradient medium. No focus was
    /// looked for in these gaps.
    pub gradient_gaps: Vec<usize>,
}

impl RouteAnalysis {
    /// Finds every route, screens it with a coarse ray pattern and traces the best.
    ///
    /// [`GhostOptions::top_k`] counts for each [`RouteKind`] by itself, and again
    /// for the routes without a known power. Three and four reflections are followed
    /// when [`GhostOptions::fourth_order_top_k`] is not zero, and are ranked by
    /// themselves.
    ///
    /// # Errors
    /// [`SeqError::InvalidSurface`] for a system this [module](self) does not
    /// cover, [`SeqError::NoStop`] or [`SeqError::Analysis`] when nothing defines
    /// the pupil, [`SeqError::Analysis`] for the options
    /// [`GhostAnalysis::compute`](super::GhostAnalysis::compute) refuses and for too
    /// many routes, and any launch, trace or estimator error.
    pub fn compute(system: &SequentialSystem, wavelength_nm: f64, options: &GhostOptions) -> Result<Self> {
        Self::compute_any(system, wavelength_nm, options, None)
    }

    /// [`Self::compute`] for a system with pumped gaps. `gain` is set up for
    /// `system`, resolved.
    ///
    /// # Errors
    /// As [`Self::compute`], and [`SeqError::Gain`] for what [`crate::gain`]
    /// refuses.
    pub fn compute_with_gain(
        system: &SequentialSystem,
        wavelength_nm: f64,
        options: &GhostOptions,
        gain: &SystemGain,
    ) -> Result<Self> {
        Self::compute_any(system, wavelength_nm, options, Some(gain))
    }

    fn compute_any(
        system: &SequentialSystem,
        wavelength_nm: f64,
        options: &GhostOptions,
        gain: Option<&SystemGain>,
    ) -> Result<Self> {
        check_options(options)?;
        let resolved = system.resolve()?;
        let gain = WayGain::of(&resolved, gain, wavelength_nm)?;
        let gain = gain.as_ref();
        let layout = Layout::new(&resolved, wavelength_nm)?;
        let launcher = launcher(&resolved, wavelength_nm, options.pupil_radius_mm)?;
        if options.pupil_radius_mm.is_none() && launcher.paraxial().is_astigmatic() {
            return Err(SeqError::Analysis(
                "an astigmatic system has no single entrance pupil; give the pupil radius".into(),
            ));
        }
        let pupil_radius_mm = launcher.pupil_radius()?;
        let fourth_order = options.fourth_order_top_k > 0;
        let routes = layout.routes(Reach {
            reflections: if fourth_order { 4 } else { 2 },
            unlisted_orders: options.unlisted_orders,
            mixed: options.wrong_order_reflections,
            extra_passes: options.extra_mirror_passes as usize,
        })?;
        let main = layout.main_steps();
        let coarse = Beam::new(
            &resolved,
            &launcher,
            &GhostOptions {
                rings: SCREEN_RINGS,
                ..*options
            },
        )?;
        let screened = routes
            .into_par_iter()
            .map(|route| screen(&coarse, &layout, route, &main, gain))
            .collect::<Result<Vec<_>>>()?;
        let mut screened: Vec<ScreenedRoute> = screened.into_iter().flatten().collect();
        screened.sort_by(|a, b| {
            let known = |r: &ScreenedRoute| r.score.is_some();
            known(b).cmp(&known(a)).then(b.rank.total_cmp(&a.rank))
        });
        let beam = Beam::new(&resolved, &launcher, options)?;
        let traced = choose(&screened, options)
            .par_iter()
            .map(|ghost| trace_route(&beam, &layout, &ghost.route, &main, gain))
            .collect::<Result<Vec<_>>>()?;
        let mut findings: Vec<RouteFinding> = traced
            .iter()
            .flat_map(|ghost| ghost.stations.iter().map(move |&station| (ghost, station)))
            .filter(|(_, station)| match station.site {
                RouteSite::InElement(_) => true,
                RouteSite::Surface { .. } => station.light.concentration >= options.surface_concentration_limit,
            })
            .map(|(ghost, station)| RouteFinding {
                route: ghost.route.clone(),
                station,
            })
            .collect();
        findings.sort_by(|a, b| b.station.light.peak().total_cmp(&a.station.light.peak()));
        Ok(Self {
            wavelength_nm,
            pupil_radius_mm,
            screened,
            traced,
            findings,
            gradient_gaps: layout.gradient_gaps(),
        })
    }

    /// The traced routes of one kind, in order.
    pub fn of_kind(&self, kind: RouteKind) -> impl Iterator<Item = &TracedRoute> {
        self.traced.iter().filter(move |g| g.route.kind() == kind)
    }
}

/// The routes `options` selects, in the order of the screen.
fn choose<'s>(screened: &'s [ScreenedRoute], options: &GhostOptions) -> Vec<&'s ScreenedRoute> {
    let mut counts: Vec<((RouteKind, bool, bool), usize)> = Vec::new();
    // As many fourth-order ghosts again, by their brightest focus inside glass.
    let mut inside: Vec<(usize, f64)> = screened
        .iter()
        .enumerate()
        .filter(|(_, g)| g.route.is_fourth_order() && g.focuses_in_element())
        .map(|(at, g)| (at, g.internal_peak))
        .collect();
    inside.sort_by(|a, b| b.1.total_cmp(&a.1));
    inside.truncate(options.fourth_order_top_k);
    screened
        .iter()
        .enumerate()
        .filter(|(at, ghost)| {
            let fourth = ghost.route.is_fourth_order();
            let key = (ghost.route.kind(), fourth, ghost.score.is_some());
            let seen = match counts.iter_mut().find(|(k, _)| *k == key) {
                Some((_, count)) => {
                    *count += 1;
                    *count - 1
                }
                None => {
                    counts.push((key, 1));
                    0
                }
            };
            if fourth {
                let bright = options.trace_internal_foci && inside.iter().any(|(i, _)| i == at);
                seen < options.fourth_order_top_k || bright
            } else {
                seen < options.top_k || (options.trace_internal_foci && ghost.focuses_in_element())
            }
        })
        .map(|(_, ghost)| ghost)
        .collect()
}

/// The sequential system a route sees: the surfaces in the order the light meets
/// them, each where it is, reflecting surfaces turned into mirrors and gratings set
/// to the order taken.
///
/// It suits any other analysis. Launch into it with the *nominal* system's
/// [`Launcher`](crate::aiming::Launcher), as for
/// [`ghost_system`](super::ghost_system). An order whose efficiency is not known
/// carries all the light here.
///
/// # Errors
/// [`SeqError::InvalidSurface`] when `route` does not belong to `system`, when it
/// crosses a gradient medium, whose index a prescription can only measure from the
/// surface in front, or when the system is not covered.
pub fn route_system(system: &SequentialSystem, wavelength_nm: f64, route: &GhostRoute) -> Result<SequentialSystem> {
    let resolved = system.resolve()?;
    let layout = Layout::new(&resolved, wavelength_nm)?;
    let mut unfolded = SequentialSystem::new(Arc::clone(&system.object), system.conjugate)
        .with_axis_convention(AxisConvention::AsWritten);
    unfolded.bulk_absorption = system.bulk_absorption;
    let mut previous = Frame::identity();
    let mut stop_seen = false;
    for placed in place(&resolved, &layout, route)? {
        let step = placed.step;
        if placed.near.medium.gradient().is_some() || placed.far.medium.gradient().is_some() {
            return Err(SeqError::surface(
                step.surface,
                "a ghost through a gradient medium cannot be written as a sequential system",
            ));
        }
        let frame = placed.surface.frame;
        let medium = match step.event {
            RouteEvent::Mirror | RouteEvent::Arrive => Arc::clone(&resolved.surfaces()[step.surface].medium_after),
            RouteEvent::Diffract { .. } if resolved.surfaces()[step.surface].is_reflective() => {
                Arc::clone(&placed.near.medium)
            }
            _ => Arc::clone(&placed.far.medium),
        };
        let mut row = SeqSurface::new(placed.surface, medium, 0.0).with_role(placed.role);
        if row.role == SurfaceRole::Stop && std::mem::replace(&mut stop_seen, true) {
            row.role = SurfaceRole::Normal;
        }
        let relative = previous.inverse().then(&frame);
        let along = relative.origin();
        let straight = along.x == 0.0 && along.y == 0.0 && relative == Frame::translation(along)?;
        match unfolded.surfaces.last_mut() {
            Some(last) if straight => last.thickness_mm = along.z,
            _ => row.break_before = Some(CoordinateBreak::from_frame(&relative)),
        }
        unfolded.push(row);
        previous = frame;
    }
    Ok(unfolded)
}

/// A step with everything the trace needs.
struct Placed<'l> {
    step: RouteStep,
    /// The surface with the interaction the step asks for.
    surface: Surface,
    role: SurfaceRole,
    /// The gap the light arrives through, and the one on the other side.
    near: &'l Gap,
    far: &'l Gap,
    /// The index behind the surface when it is a mirror.
    behind: Option<Index>,
    /// Whether the row lies outside the gap it is in.
    outside: bool,
}

impl Placed<'_> {
    /// Whether the light is acted on here, rather than let past.
    fn acts(&self) -> bool {
        self.step.event != RouteEvent::Pass
    }
}

/// Sets every surface of `route` to what the light does there.
fn place<'l>(resolved: &ResolvedSystem, layout: &'l Layout<'_>, route: &GhostRoute) -> Result<Vec<Placed<'l>>> {
    let foreign = |k: usize| SeqError::surface(k, "the ghost route does not belong to this system");
    let mut placed = Vec::with_capacity(route.steps.len());
    for step in &route.steps {
        let k = step.surface;
        if !layout.allows(step) {
            return Err(foreign(k));
        }
        let row = &resolved.surfaces()[k];
        let mut surface = row.surface.clone();
        match step.event {
            RouteEvent::Reflect => {
                let coating = surface
                    .interaction
                    .coating_arc()
                    .or_else(|| surface.coating.clone())
                    .unwrap_or_else(|| Arc::new(FresnelCoating));
                surface.coating = Some(coating);
                surface.interaction = Arc::new(Reflective::default());
            }
            RouteEvent::Diffract { order, known, .. } => {
                let grating = surface.interaction.diffractive().ok_or_else(|| foreign(k))?;
                let efficiency = grating.efficiency.clone().filter(|_| known);
                surface.interaction = Arc::new(Diffractive {
                    phase: Arc::clone(&grating.phase),
                    side: grating.side,
                    design_order: order,
                    orders: Vec::new(),
                    efficiency,
                    guided_order0: false,
                });
            }
            _ => {}
        }
        let near = &layout.gaps[Layout::arrival_gap(step)];
        let last = layout.gaps.len() - 1;
        placed.push(Placed {
            step: *step,
            surface,
            role: row.role,
            near,
            far: &layout.gaps[Layout::far_gap(step).min(last)],
            behind: (step.event == RouteEvent::Mirror).then(|| row.medium_after.nk(layout.wavelength_nm())),
            outside: layout.outside.get(k).copied().unwrap_or(false),
        });
    }
    Ok(placed)
}

/// How a ray's way ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ending {
    /// On the image, or blocked, or lost at a surface.
    Ordinary,
    /// At a grating whose order does not propagate for this ray.
    Evanescent,
}

/// The index of a gap's medium at a global point.
fn index_at(gap: &Gap, point: Vec3) -> Index {
    match gap.medium.gradient() {
        Some(profile) => approach::local_index(profile, gap.index, &gap.frame.to_local_point(point)),
        None => gap.index,
    }
}

/// Follows one ray along a route, reporting each arrival with the power it brings.
///
/// The counterpart of [`super::follow`] for a route: it also crosses gradient
/// media in either direction and reads stops outside their gap on the straight
/// continuation of the ray.
fn follow_route(
    route: &[Placed<'_>],
    ray: &Ray,
    (power, field, way): (f64, Option<ComplexField>, Option<&Way<'_>>),
    mut arrive: impl FnMut(usize, Arrival),
) -> Result<Ending> {
    let mut pumped = way.map(Way::start);
    let mut current = *ray;
    let launched = ray.energy;
    let mut out = Vec::with_capacity(1);
    let mut branches = Vec::new();
    let mut light = field.map(|field| Polarization::new(Some(field), None));
    // Rays start in front of the pupil. When the lens begins before it, they start
    // on the same line further back.
    if let Some(first) = route.iter().find(|placed| !placed.outside) {
        let axis = first.surface.frame.axis();
        let reach = (first.surface.frame.origin() - ray.origin).dot(&axis) / ray.direction.dot(&axis);
        if reach < 0.0 && reach.is_finite() {
            current = Ray::new(ray.at(reach - 1.0), ray.direction, ray.wavelength_nm, ray.energy)?;
        }
    }
    for (at, placed) in route.iter().enumerate() {
        out.clear();
        if placed.outside {
            // The ray itself stays where it is: the plane is not on its way.
            let frame = &placed.surface.frame;
            let along = current.direction.dot(&frame.axis());
            let reach = (frame.origin() - current.origin).dot(&frame.axis()) / along;
            if !reach.is_finite() {
                continue;
            }
            let from = Ray::new(
                current.at(reach - 1.0),
                current.direction,
                current.wavelength_nm,
                current.energy,
            )?;
            match placed.surface.intersect(&from, 0.0)? {
                Some(hit) if hit.vignetted => break,
                _ => continue,
            }
        }
        let mut near = placed.near.index;
        if let Some(profile) = placed.near.medium.gradient() {
            let bent = approach::bend(profile, &placed.near.frame, &placed.surface, &current, near)?;
            match bent {
                Some(bent) => {
                    current = bent.ray;
                    near = bent.n_before;
                    if let (Some(light), Some(turn)) = (&mut light, &bent.transport) {
                        light.turn(turn);
                    }
                }
                None if placed.role == SurfaceRole::Dummy => continue,
                None => break,
            }
        }
        let hit = match placed.surface.intersect(&current, 0.0)? {
            Some(hit) if hit.global.t >= -TOUCHING_MM => hit,
            _ if placed.role == SurfaceRole::Dummy => continue,
            _ => break,
        };
        let far = placed.behind.unwrap_or_else(|| index_at(placed.far, hit.global.point));
        let gain = arrived_gain(pumped.as_mut(), at, hit.global.point)?;
        arrive(
            at,
            Arrival {
                local: Vec2::new(hit.local.point.x, hit.local.point.y),
                point: hit.global.point,
                direction: current.direction,
                power: gain
                    * match &light {
                        Some(light) => power * light.carried_power.unwrap_or(1.0),
                        None => power * current.energy / launched,
                    },
                vignetted: hit.vignetted,
            },
        );
        let next = match &mut light {
            Some(light) => interact_polarized(&placed.surface, &hit, &current, (near, far), &mut branches, light)?,
            None => {
                placed.surface.interact(&hit, near, far, &mut out)?;
                out.first().map(|next| (next.ray, next.kind))
            }
        };
        let diffracts = matches!(placed.step.event, RouteEvent::Diffract { .. });
        let Some((next, kind)) = next else {
            return Ok(if diffracts {
                Ending::Evanescent
            } else {
                Ending::Ordinary
            });
        };
        if kind == BranchKind::TotalInternalReflection {
            // An order that cannot leave the grating does not exist behind it.
            return Ok(if diffracts {
                Ending::Evanescent
            } else {
                Ending::Ordinary
            });
        }
        if hit.vignetted {
            break;
        }
        if let Some(pumped) = &mut pumped {
            pumped.leave(kind);
        }
        current = next;
    }
    Ok(Ending::Ordinary)
}

/// `arrivals[step][ray]`.
type Arrivals = Vec<Vec<Option<Arrival>>>;

/// Sends the whole beam along a route. `None` when an order on the way is
/// evanescent for every ray that gets to its grating.
fn send(beam: &Beam, route: &[Placed<'_>], gain: Option<&WayGain<'_>>) -> Result<Option<Arrivals>> {
    let way = gain.map(|gain| {
        gain.way(route.iter().map(|placed| {
            // Gap 0 of the layout is the object space.
            let gap = Layout::arrival_gap(&placed.step).checked_sub(1);
            (gap, placed.near.extinction)
        }))
    });
    let mut arrivals: Arrivals = vec![vec![None; beam.rays.len()]; route.len()];
    // The furthest step rays reach, and the furthest at which one finds no order.
    let mut furthest = None;
    let mut dead_end = None;
    for (index, (ray, &power)) in beam.rays.iter().zip(&beam.powers).enumerate() {
        let Some(ray) = ray else {
            continue;
        };
        let field = beam.fields.as_ref().and_then(|fields| fields[index]);
        let mut last = 0;
        let ending = follow_route(route, ray, (power, field, way.as_ref()), |step, arrival| {
            arrivals[step][index] = Some(arrival);
            last = step;
        })?;
        match ending {
            Ending::Ordinary => furthest = furthest.max(Some(last)),
            Ending::Evanescent => dead_end = dead_end.max(Some(last)),
        }
    }
    Ok((furthest >= dead_end).then_some(arrivals))
}

/// One ray between two acting surfaces.
#[derive(Clone, Copy)]
struct Segment {
    from: Vec3,
    to: Vec3,
    direction: Vec3,
    power: f64,
}

/// A plane across a beam in which it comes to a focus or a focal line.
struct Crossing {
    distance_mm: f64,
    point: Vec3,
    axis: Vec3,
}

/// Where a bundle of straight rays crosses between its two surfaces.
///
/// About the beam's own axis a ray has a height `p` and a slope `m`. The best
/// linear map `m = G·p` turns heights at distance `s` into `(1 + s·G)·p`, which
/// loses a dimension at `s = −1/g` for each eigenvalue `g`: two focal lines, or one
/// focus. This is the first-order optics about the main ray in two planes, taken
/// from the rays themselves.
fn crossings(segments: &[Segment]) -> Vec<Crossing> {
    let weight: f64 = segments.iter().map(|s| s.power).sum();
    let mean = |value: &dyn Fn(&Segment) -> Vec3| -> Vec3 {
        segments.iter().fold(Vec3::zeros(), |sum, s| sum + value(s) * s.power) / weight
    };
    if segments.len() < 3 || weight.is_nan() || weight <= 0.0 {
        return Vec::new();
    }
    let Some(axis) = mean(&|s| s.direction).try_normalize(1e-9) else {
        return Vec::new();
    };
    let centre = mean(&|s| s.from);
    let length = (mean(&|s| s.to) - centre).dot(&axis);
    let (e1, e2) = across(axis);
    let lines: Vec<(Vec2, Vec2, f64)> = segments
        .iter()
        .filter(|s| s.direction.dot(&axis) > 1e-6)
        .map(|s| {
            let along = s.direction.dot(&axis);
            let from = s.from - centre;
            let at = from - s.direction * (from.dot(&axis) / along);
            let slope = Vec2::new(s.direction.dot(&e1), s.direction.dot(&e2)) / along;
            (Vec2::new(at.dot(&e1), at.dot(&e2)), slope, s.power)
        })
        .collect();
    let average = |value: &dyn Fn(&(Vec2, Vec2, f64)) -> Vec2| -> Vec2 {
        lines.iter().fold(Vec2::zeros(), |sum, l| sum + value(l) * l.2) / weight
    };
    let (p0, m0) = (average(&|l| l.0), average(&|l| l.1));
    let zero = taffeta_core::nalgebra::Matrix2::<f64>::zeros();
    let (mut pp, mut mp, mut mm) = (zero, zero, zero);
    for (p, m, w) in &lines {
        let (p, m) = (p - p0, m - m0);
        pp += p * p.transpose() * *w;
        mp += m * p.transpose() * *w;
        mm += m * m.transpose() * *w;
    }
    if mm.trace() <= AFOCAL_SLOPE * AFOCAL_SLOPE * weight {
        return Vec::new();
    }
    // A beam that starts as a line has no map from its heights.
    let Some(inverse) = pp
        .try_inverse()
        .filter(|_| pp.determinant() > 1e-18 * pp.trace().powi(2))
    else {
        return Vec::new();
    };
    let map = mp * inverse;
    let half = 0.5 * map.trace();
    let split = (half * half - map.determinant()).max(0.0).sqrt();
    let distances = if split <= STIGMATIC * half.abs() {
        vec![-mp.trace() / mm.trace()]
    } else {
        vec![-1.0 / (half + split), -1.0 / (half - split)]
    };
    distances
        .into_iter()
        .filter(|s| (0.0..=length).contains(s))
        .map(|distance_mm| Crossing {
            distance_mm,
            point: centre + e1 * (p0.x + m0.x * distance_mm) + e2 * (p0.y + m0.y * distance_mm) + axis * distance_mm,
            axis,
        })
        .collect()
}

/// Two unit vectors across `axis`.
fn across(axis: Vec3) -> (Vec3, Vec3) {
    let helper = if axis.x.abs() < 0.9 { Vec3::x() } else { Vec3::y() };
    let e1 = (helper - axis * helper.dot(&axis)).normalize();
    (e1, axis.cross(&e1))
}

/// The foci between two acting steps, from all rays or, when aberrations push them
/// out of the gap, from the innermost ones.
fn foci_between(from: &[Option<Arrival>], to: &[Option<Arrival>]) -> Vec<Crossing> {
    let segment = |(a, b): (&Option<Arrival>, &Option<Arrival>)| {
        a.zip(*b).map(|(a, b)| Segment {
            from: a.point,
            to: b.point,
            direction: b.direction,
            power: b.power,
        })
    };
    let segments: Vec<Segment> = from.iter().zip(to).filter_map(segment).collect();
    let found = crossings(&segments);
    if !found.is_empty() {
        return found;
    }
    let inner: Vec<Segment> = from.iter().zip(to).take(INNER_RAYS).filter_map(segment).collect();
    if inner.len() < INNER_RAYS.min(from.len()) {
        return found;
    }
    crossings(&inner)
}

/// Calls `visit` for every pair of neighbouring acting steps from `own` on.
fn each_gap(route: &[Placed<'_>], own: usize, mut visit: impl FnMut(usize, usize) -> Result<()>) -> Result<()> {
    let mut last: Option<usize> = None;
    for (at, placed) in route.iter().enumerate() {
        if !placed.acts() {
            continue;
        }
        if let Some(last) = last.filter(|_| at > own) {
            visit(last, at)?;
        }
        last = Some(at);
    }
    Ok(())
}

/// Rays that arrive within the aperture.
fn unblocked(arrivals: &[Option<Arrival>]) -> Vec<Option<Arrival>> {
    arrivals.iter().map(|a| a.filter(|a| !a.vignetted)).collect()
}

fn spot(hits: &[Option<Arrival>]) -> Option<RouteSpot> {
    let rays = hits.iter().flatten().count();
    let weight: f64 = hits.iter().flatten().map(|a| a.power).sum();
    if rays == 0 || weight <= 0.0 {
        return None;
    }
    let centroid_mm = hits
        .iter()
        .flatten()
        .fold(Vec2::zeros(), |sum, a| sum + a.local * a.power)
        / weight;
    let square: f64 = hits
        .iter()
        .flatten()
        .map(|a| (a.local - centroid_mm).norm_squared() * a.power)
        .sum();
    Some(RouteSpot {
        centroid_mm,
        rms_radius_mm: (square / weight).sqrt(),
        rays,
    })
}

/// Largest sine of a ray's angle to the mean direction.
fn cone(hits: &[Option<Arrival>]) -> f64 {
    let sum = hits
        .iter()
        .flatten()
        .fold(Vec3::zeros(), |sum, a| sum + a.direction * a.power);
    let axis = sum.try_normalize(f64::MIN_POSITIVE).unwrap_or_else(Vec3::z);
    hits.iter()
        .flatten()
        .map(|a| a.direction.cross(&axis).norm())
        .fold(0.0, f64::max)
}

/// Rates a route with the coarse beam; `None` when it does not exist.
fn screen(
    beam: &Beam,
    layout: &Layout<'_>,
    route: GhostRoute,
    main: &[RouteStep],
    gain: Option<&WayGain<'_>>,
) -> Result<Option<ScreenedRoute>> {
    let placed = place(layout.system(), layout, &route)?;
    let Some(arrivals) = send(beam, &placed, gain)? else {
        return Ok(None);
    };
    let known = route.has_known_power();
    let mut foci = Vec::new();
    let mut internal_peak = 0.0_f64;
    each_gap(&placed, route.own(main), |from, to| {
        let near = placed[to].near;
        if near.medium.gradient().is_some() {
            return Ok(());
        }
        let in_element = near.index.re > ELEMENT_INDEX;
        for crossing in foci_between(&arrivals[from], &arrivals[to]) {
            if in_element && known {
                let power: f64 = arrivals[to].iter().flatten().map(|a| a.power).sum();
                let na = near.index.re * cone(&arrivals[to]);
                internal_peak = internal_peak.max(power * airy_peak(beam.wavelength_nm, na));
            }
            foci.push(focus(&crossing, from, &placed, in_element));
        }
        Ok(())
    })?;
    let last = placed.len() - 1;
    let hits = unblocked(&arrivals[last]);
    let spot = spot(&hits);
    // An empty sum is −0, which would show in the result.
    let power = hits.iter().flatten().map(|a| a.power).sum::<f64>() + 0.0;
    let image_area_mm2 = spot.map(|spot| {
        let mut spread = taffeta_core::nalgebra::Matrix2::<f64>::zeros();
        for a in hits.iter().flatten() {
            let off = a.local - spot.centroid_mm;
            spread += off * off.transpose() * (a.power / power);
        }
        // An evenly filled ellipse has half-axes of twice its deviations. A half-axis
        // is no smaller than the Airy disc's, nor is that larger than the beam before.
        let na = placed[last].near.index.re * cone(&hits);
        let before = placed
            .iter()
            .rposition(|p| p.acts() && p.step.event != RouteEvent::Arrive);
        let widest = before.map_or(f64::INFINITY, |at| extent(&arrivals[at]));
        let least = airy_radius_mm(beam.wavelength_nm, na)
            .min(widest)
            .max(f64::MIN_POSITIVE.sqrt());
        let axes = spread
            .symmetric_eigenvalues()
            .map(|v| (2.0 * v.max(0.0).sqrt()).max(least));
        std::f64::consts::PI * axes.x * axes.y
    });
    let rank = image_area_mm2.map_or(0.0, |area| power / area);
    Ok(Some(ScreenedRoute {
        power: known.then_some(power),
        spot,
        image_area_mm2,
        foci,
        score: known.then_some(rank),
        internal_peak,
        rank,
        route,
    }))
}

fn focus(crossing: &Crossing, from: usize, placed: &[Placed<'_>], in_element: bool) -> RouteFocus {
    RouteFocus {
        after_step: from,
        after_surface: placed[from].step.surface,
        distance_mm: crossing.distance_mm,
        point: crossing.point,
        in_element,
    }
}

/// Traces the full beam along a route.
fn trace_route(
    beam: &Beam,
    layout: &Layout<'_>,
    route: &GhostRoute,
    main: &[RouteStep],
    gain: Option<&WayGain<'_>>,
) -> Result<TracedRoute> {
    let placed = place(layout.system(), layout, route)?;
    let arrivals = send(beam, &placed, gain)?.unwrap_or_else(|| vec![vec![None; beam.rays.len()]; placed.len()]);
    let last = placed.len() - 1;
    let landed = unblocked(&arrivals[last]);
    let mut traced = TracedRoute {
        route: route.clone(),
        spot: spot(&landed),
        image: None,
        stations: Vec::new(),
    };
    if !route.has_known_power() {
        return Ok(traced);
    }
    each_gap(&placed, route.own(main), |from, to| {
        let near = placed[to].near;
        let upstream = extent(&arrivals[from]).max(extent(&arrivals[to]));
        if near.medium.gradient().is_none() && near.index.re > ELEMENT_INDEX {
            for crossing in foci_between(&arrivals[from], &arrivals[to]) {
                let hits = cut(&arrivals[to], &crossing);
                if let Some(light) = beam.light(to, &hits, near.index.re, upstream)? {
                    traced.stations.push(RouteStation {
                        site: RouteSite::InElement(focus(&crossing, from, &placed, true)),
                        light,
                    });
                }
            }
        }
        // In a gradient the index differs a little over the beam; the limit of
        // diffraction takes the one at the vertex.
        let light = beam.light(to, &unblocked(&arrivals[to]), near.index.re, upstream)?;
        if to == last {
            traced.image = light;
        } else if let Some(light) = light {
            let site = RouteSite::Surface {
                step: to,
                surface: placed[to].step.surface,
            };
            traced.stations.push(RouteStation { site, light });
        }
        Ok(())
    })?;
    Ok(traced)
}

/// The arrivals moved along their rays to the plane of a crossing.
fn cut(arrivals: &[Option<Arrival>], crossing: &Crossing) -> Vec<Option<Arrival>> {
    let (e1, e2) = across(crossing.axis);
    let to_plane = |a: Arrival| {
        let along = a.direction.dot(&crossing.axis);
        let point = a.point + a.direction * ((crossing.point - a.point).dot(&crossing.axis) / along);
        let off = point - crossing.point;
        Arrival {
            local: Vec2::new(off.dot(&e1), off.dot(&e2)),
            point,
            vignetted: false,
            ..a
        }
    };
    arrivals.iter().map(|a| a.map(to_plane)).collect()
}
