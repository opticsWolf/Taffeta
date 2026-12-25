//! Ghosts of a lens: light reflected twice, or four times, between its surfaces.
//!
//! A lens of `N` refracting surfaces has `N(N−1)/2` such ghosts. Each reflects
//! at a surface `i`, runs back to a surface `j < i`, reflects again and goes on
//! to the image. Nothing here runs unless it is asked for, and the nominal trace
//! is untouched.
//!
//! # Two passes
//!
//! 1. [`GhostScreen`] follows the paraxial marginal ray along every path with
//!    the [`crate::abcd`] matrices. It gives each ghost's focus and its spot at
//!    the image, and ranks them by `R_i·R_j / spot area`, with `R` from the
//!    surface's own coating or, bare, from Fresnel.
//! 2. [`GhostAnalysis`] traces real rays along the best-ranked paths and
//!    estimates the light level on the image, on every surface the ghost
//!    crosses, and at any focus inside an element, with the
//!    [`RayTubes`] estimator.
//!
//! The image ranking is a flare ranking. A ghost can focus inside a lens and
//! still be spread thin at the image, so the second pass also traces every
//! ghost whose paraxial focus lies inside an element
//! ([`GhostOptions::trace_internal_foci`]).
//!
//! # Units
//!
//! Irradiance is per mm² for **one unit of launched power** filling the entrance
//! pupil: multiply by watts for W/mm² or by joules for J/mm². *Concentration* is
//! that irradiance over the mean irradiance of the launched beam in the entrance
//! pupil, so `1` means as bright as the incoming beam.
//!
//! # Fourth order
//!
//! Light reflected four times makes two such round trips. It is off by default,
//! because behind ordinary coatings it is far weaker. It counts where
//! surfaces reflect strongly, and [`GhostOptions::fourth_order_top_k`] turns it
//! on. Each of these ghosts has a second [`GhostPath`] in its `again` field.
//! Until its third reflection the light is that of the second-order ghost along
//! the first path, so its foci and stations are given from there on only.
//!
//! There are many: 1695 for ten surfaces against 45 of second order. The
//! screen covers them all, but only the best-ranked are traced.
//!
//! # Polarization
//!
//! By default every surface acts with the mean of its s and p powers, as the
//! scalar trace does. That is right near normal incidence. At a steep angle a
//! polarized laser can put far more or far less light into a ghost, and
//! [`GhostOptions::polarization`] carries its field through every coating of the
//! path instead. For unpolarized light at steep angles, average the powers of two
//! orthogonal states: the mean at each surface alone misses that the light left
//! by the first reflection is already partly polarized.
//!
//! The screen keeps the mean in either case. Its beam is centred on the axis,
//! where the planes of incidence point every way and any state is half s and
//! half p.
//!
//! # Light outside the entrance pupil
//!
//! The beam fills the nominal entrance pupil. A lens is often lit more widely.
//! The stop blocks the rest on the direct path, but a ghost that reflects in
//! front of the stop can bend it back through. [`GhostOptions::beam_radius_mm`]
//! launches it. Give every lens its clear aperture then, because a surface
//! without one lets light through at any height.
//!
//! # Absorption
//!
//! In a system [with bulk absorption](SequentialSystem::with_bulk_absorption)
//! every crossing of a medium costs light, in either direction, from the first
//! surface on. [`ScreenedGhost::gain`] is then a loss.
//!
//! # Laser gain
//!
//! [`GhostAnalysis::compute_with_gain`] and [`GhostScreen::with_gain`] take a
//! system with pumped elements. A ghost gains on every crossing of one, in either
//! direction, so it can win against the main beam where a passive ghost never
//! does. The screen follows a coarse pattern of rays along the paraxial path and
//! ranks by the reflectances times the mean gain. Powers stay fractions of the
//! launched power, and may then exceed one.
//!
//! Each ghost is a number of its own. If light gains more on a round trip between
//! two surfaces than it loses, their sum over all orders has no limit and the
//! system oscillates by itself. The analysis does not look for that; the
//! non-sequential tracer does.
//!
//! # Limits
//!
//! - [`GhostAnalysis`] and [`GhostScreen`] take refracting lenses on one straight
//!   axis. They refuse mirrors, gratings, thin lenses, gradient media, negative
//!   gaps, coordinate breaks and surface-local breaks, and an astigmatic system.
//!   [`RouteAnalysis`] takes these; see [`route`].
//! - Ghosts are incoherent, one at a time, and of fourth order at most.

mod layout;
pub mod route;

pub use route::{
    GhostRoute, RouteAnalysis, RouteEvent, RouteFinding, RouteFocus, RouteKind, RouteSite, RouteSpot, RouteStation,
    RouteStep, ScreenedRoute, TracedRoute, route_system,
};

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::sync::Arc;

use rayon::prelude::*;
use taffeta_core::coating::FresnelCoating;
use taffeta_core::fresnel::{self, Index};
use taffeta_core::interaction::{Branch, BranchKind, Context, InteractionKind, Reflective};
use taffeta_core::irradiance::{RaySample, RayTubes, TubeMesh};
use taffeta_core::material::Material;
use taffeta_core::nalgebra::Vector2;
use taffeta_core::polarization::{ComplexField, JonesVector, branch_amplitudes};
use taffeta_core::surface::{Surface, SurfaceHit};
use taffeta_core::types::{Ray, Vec2, Vec3};
use taffeta_gain::GainError;

use super::irradiance::{DEFAULT_AUTO_GRID_PADDING, IrradianceSamples};
use super::sampling::PupilPattern;
use crate::abcd;
use crate::aiming::Launcher;
use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};
use crate::gain::{SystemGain, Way, WayGain, WayWalk};
use crate::polarized::{Polarization, check_indices};
use crate::system::{AxisConvention, ResolvedSystem, SeqSurface, SequentialSystem, SurfaceRole};

/// Real index above which a gap counts as the inside of an element.
///
/// It separates gases from glasses and liquids.
pub const ELEMENT_INDEX: f64 = 1.1;

/// Rings of the ray pattern a screen uses where it needs one.
const SCREEN_RINGS: usize = 6;

/// Slope below which a paraxial ray is taken as parallel to the axis.
const AFOCAL_SLOPE: f64 = 1e-14;

/// Rounding, in mm, by which a hit may lie behind its ray: two surfaces with no
/// gap between them can swap order in the last digit.
const TOUCHING_MM: f64 = 1e-9;

/// The two surfaces a second-order ghost reflects at, as indices in the nominal
/// system.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct GhostPath {
    /// The first reflection, at the later surface.
    pub first: usize,
    /// The second reflection, at the earlier surface.
    pub second: usize,
}

/// Which part of its path a ghost is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GhostLeg {
    /// Forward, before the first reflection: still the nominal beam.
    Outbound,
    /// At the first reflection.
    FirstReflection,
    /// Backward, between the reflections.
    Return,
    /// At the second reflection.
    SecondReflection,
    /// Forward, between the second and the third reflection of a fourth-order
    /// ghost.
    Between,
    /// At the third reflection.
    ThirdReflection,
    /// Backward, between the third and the fourth reflection.
    SecondReturn,
    /// At the fourth reflection.
    FourthReflection,
    /// Forward again, after the last reflection.
    Final,
}

impl GhostLeg {
    /// Whether the light leaves the surface it is at toward the object.
    fn leaves_backward(self) -> bool {
        matches!(
            self,
            Self::FirstReflection | Self::Return | Self::ThirdReflection | Self::SecondReturn
        )
    }

    /// Whether the light reaches the surface it is at from the image side.
    fn arrives_backward(self) -> bool {
        matches!(
            self,
            Self::Return | Self::SecondReflection | Self::SecondReturn | Self::FourthReflection
        )
    }

    /// Whether the ghost reflects at this step.
    fn reflects(self) -> bool {
        matches!(
            self,
            Self::FirstReflection | Self::SecondReflection | Self::ThirdReflection | Self::FourthReflection
        )
    }
}

/// Every reflection of a ghost: one round trip, or two for a fourth-order one.
#[derive(Debug, Clone, Copy)]
struct Route {
    path: GhostPath,
    again: Option<GhostPath>,
}

impl Route {
    /// The surfaces the ghost visits up to `image`, in order.
    fn steps(self, image: usize) -> impl Iterator<Item = (usize, GhostLeg)> {
        (0..self.path.first)
            .map(|k| (k, GhostLeg::Outbound))
            .chain(self.steps_from_first(image))
    }

    /// [`Self::steps`] without the nominal surfaces before the first reflection.
    fn steps_from_first(self, image: usize) -> impl Iterator<Item = (usize, GhostLeg)> {
        let GhostPath { first, second } = self.path;
        let (between, last) = match self.again {
            None => (second + 1, second),
            Some(again) => (again.first, again.second),
        };
        std::iter::once((first, GhostLeg::FirstReflection))
            .chain((second + 1..first).rev().map(|k| (k, GhostLeg::Return)))
            .chain(std::iter::once((second, GhostLeg::SecondReflection)))
            .chain((second + 1..between).map(|k| (k, GhostLeg::Between)))
            .chain(self.again.into_iter().flat_map(|GhostPath { first, second }| {
                std::iter::once((first, GhostLeg::ThirdReflection))
                    .chain((second + 1..first).rev().map(|k| (k, GhostLeg::SecondReturn)))
                    .chain(std::iter::once((second, GhostLeg::FourthReflection)))
            }))
            .chain((last + 1..=image).map(|k| (k, GhostLeg::Final)))
    }

    /// The reflection that sets this ghost apart from one of lower order. Until
    /// then a fourth-order ghost is the same light as the second-order one.
    fn own(self) -> GhostLeg {
        match self.again {
            None => GhostLeg::FirstReflection,
            Some(_) => GhostLeg::ThirdReflection,
        }
    }
}

/// An axis crossing of a ghost between two surfaces.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GhostFocus {
    /// The surface the light left last, in the nominal system.
    pub after_surface: usize,
    /// The leg at that surface.
    pub leg: GhostLeg,
    /// Distance from that surface's vertex along the light, in mm.
    pub distance_mm: f64,
    /// Whether the focus lies inside an element, i.e. in a medium denser than
    /// [`ELEMENT_INDEX`].
    pub in_element: bool,
}

/// First-order description of one ghost.
#[derive(Debug, Clone, PartialEq)]
pub struct ScreenedGhost {
    /// Where it reflects.
    pub path: GhostPath,
    /// Where it reflects the third and fourth time; `None` for second order.
    pub again: Option<GhostPath>,
    /// Power reflectance at the first and at the second reflection, at the
    /// paraxial angle of the ray that halves the beam's area.
    pub reflectance: (f64, f64),
    /// The same at the third and at the fourth reflection.
    pub again_reflectance: Option<(f64, f64)>,
    /// Mean factor by which pumped elements, and in a system with bulk absorption
    /// all media, change the power on the way to the image. One without either.
    pub gain: f64,
    /// Paraxial beam radius at the image, in mm.
    pub image_radius_mm: f64,
    /// Spot area at the image in mm², never smaller than the Airy disc's.
    pub image_area_mm2: f64,
    /// Distance from the image plane to the ghost's focus in mm, positive
    /// beyond it. `None` when the ghost arrives collimated.
    pub image_defocus_mm: Option<f64>,
    /// Real foci after the first reflection and before the image, in path order.
    /// For fourth order, after the third reflection.
    pub foci: Vec<GhostFocus>,
    /// The ranking figure, the product of the reflectances and [`Self::gain`]
    /// over `image_area_mm2`, in 1/mm².
    pub score: f64,
    /// Estimate of the brightest of [`Self::foci`] inside an element, in 1/mm² for
    /// unit launched power: the reflectances and the gain up to there times the
    /// peak of an aberration-free focus. Zero when there is none.
    pub internal_peak: f64,
}

impl ScreenedGhost {
    /// Whether any paraxial focus lies inside an element.
    #[must_use]
    pub fn focuses_in_element(&self) -> bool {
        self.foci.iter().any(|f| f.in_element)
    }
}

/// The paraxial screen of every ghost, best-ranked first.
#[derive(Debug, Clone, PartialEq)]
pub struct GhostScreen {
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Radius of the entrance pupil the beam fills, in mm.
    pub pupil_radius_mm: f64,
    /// Number `N` of refracting surfaces in front of the image.
    pub surfaces: usize,
    /// All `N(N−1)/2` second-order ghosts, by falling [`ScreenedGhost::score`]. Ties keep
    /// path order.
    pub ghosts: Vec<ScreenedGhost>,
    /// The fourth-order ghosts in the same order, when they were asked for.
    pub fourth_order: Vec<ScreenedGhost>,
}

impl GhostScreen {
    /// Screens `system` at a vacuum wavelength in nm, for the on-axis beam that
    /// fills the entrance pupil.
    ///
    /// # Errors
    /// [`SeqError::InvalidSurface`] or [`SeqError::Analysis`] for a system the
    /// [module](self) does not cover, [`SeqError::NoStop`] when nothing defines
    /// the pupil, and any resolve error.
    pub fn new(system: &SequentialSystem, wavelength_nm: f64) -> Result<Self> {
        Self::with_pupil_radius(system, wavelength_nm, None)
    }

    /// [`Self::new`] with the entrance pupil radius given, in mm, instead of
    /// taken from the stop.
    ///
    /// # Errors
    /// As [`Self::new`].
    pub fn with_pupil_radius(
        system: &SequentialSystem,
        wavelength_nm: f64,
        pupil_radius_mm: Option<f64>,
    ) -> Result<Self> {
        let image = check_lens(system)?;
        let resolved = system.resolve()?;
        let media = WayGain::of(&resolved, None, wavelength_nm)?;
        let launcher = launcher(&resolved, wavelength_nm, pupil_radius_mm)?;
        Self::from_launcher(&launcher, image, false, media.as_ref())
    }

    /// [`Self::with_pupil_radius`] with every fourth-order ghost as well.
    ///
    /// # Errors
    /// As [`Self::new`].
    pub fn with_fourth_order(
        system: &SequentialSystem,
        wavelength_nm: f64,
        pupil_radius_mm: Option<f64>,
    ) -> Result<Self> {
        let image = check_lens(system)?;
        let resolved = system.resolve()?;
        let media = WayGain::of(&resolved, None, wavelength_nm)?;
        let launcher = launcher(&resolved, wavelength_nm, pupil_radius_mm)?;
        Self::from_launcher(&launcher, image, true, media.as_ref())
    }

    /// [`Self::with_pupil_radius`], or [`Self::with_fourth_order`] when asked, for
    /// a system with pumped gaps. `gain` is set up for `system`, resolved.
    ///
    /// # Errors
    /// As [`Self::new`], and [`SeqError::Gain`] for what [`crate::gain`] refuses.
    pub fn with_gain(
        system: &SequentialSystem,
        wavelength_nm: f64,
        pupil_radius_mm: Option<f64>,
        fourth_order: bool,
        gain: &SystemGain,
    ) -> Result<Self> {
        let image = check_lens(system)?;
        let resolved = system.resolve()?;
        let gain = WayGain::new(&resolved, gain, wavelength_nm)?;
        let launcher = launcher(&resolved, wavelength_nm, pupil_radius_mm)?;
        Self::from_launcher(&launcher, image, fourth_order, Some(&gain))
    }

    fn from_launcher(
        launcher: &Launcher<'_>,
        image: usize,
        with_fourth_order: bool,
        gain: Option<&WayGain<'_>>,
    ) -> Result<Self> {
        let model = Model::new(launcher, image, gain)?;
        let reflecting: Vec<usize> = (0..image).filter(|&k| model.rows[k].refracts).collect();
        let n = reflecting.len();
        let mut ghosts = Vec::with_capacity(n * n.saturating_sub(1) / 2);
        let mut fourth_order = Vec::new();
        for (order, &first) in reflecting.iter().enumerate() {
            // The beam at the first reflection is the nominal one, so its
            // reflectance is shared by every ghost that starts here.
            let r_first = model.reflectance(first, model.arriving[first], false)?;
            for (turn, &second) in reflecting[..order].iter().enumerate() {
                let path = GhostPath { first, second };
                ghosts.push(model.ghost(Route { path, again: None }, r_first)?);
                if !with_fourth_order {
                    continue;
                }
                for (last, &first) in reflecting.iter().enumerate().skip(turn + 1) {
                    for &second in &reflecting[..last] {
                        let again = Some(GhostPath { first, second });
                        fourth_order.push(model.ghost(Route { path, again }, r_first)?);
                    }
                }
            }
        }
        ghosts.sort_by(|a, b| b.score.total_cmp(&a.score));
        fourth_order.sort_by(|a, b| b.score.total_cmp(&a.score));
        Ok(Self {
            wavelength_nm: launcher.wavelength_nm(),
            pupil_radius_mm: launcher.pupil_radius()?,
            surfaces: n,
            ghosts,
            fourth_order,
        })
    }

    /// The second-order ghost along `path`, if the system has it.
    #[must_use]
    pub fn get(&self, path: GhostPath) -> Option<&ScreenedGhost> {
        self.ghosts.iter().find(|g| g.path == path)
    }
}

/// One nominal surface as the screen needs it.
struct ScreenRow {
    /// Whether it refracts; a stop or dummy only passes the light on.
    refracts: bool,
    curvature: f64,
    /// Gap to the next vertex, in mm.
    gap: f64,
    /// Index in front and behind.
    before: Index,
    after: Index,
}

/// The gain as the screen sees it: a pattern of rays, each at a fixed share of
/// the marginal ray's height.
struct PumpedRays<'a> {
    gain: &'a WayGain<'a>,
    /// Places in the unit pupil.
    places: Vec<Vec2>,
    /// Shares of the power; the sum is one.
    shares: Vec<f64>,
    /// The factor of each ray where the nominal beam arrives at each surface.
    arriving: Vec<Vec<f64>>,
}

impl PumpedRays<'_> {
    /// Mean of the rays' factors over the beam.
    fn mean(&self, factors: &[f64]) -> f64 {
        factors.iter().zip(&self.shares).map(|(f, share)| f * share).sum()
    }
}

/// A run through a gap along the paraxial path.
struct ScreenRun {
    /// The gap, and the one before it.
    gap: usize,
    before: Option<usize>,
    /// The surface it starts from and the marginal ray's height there.
    from: (usize, f64),
    to: (usize, f64),
    /// Whether the light went straight on at the start.
    straight: bool,
}

/// The nominal lens, with the marginal ray at every surface.
struct Model<'a> {
    system: &'a ResolvedSystem,
    wavelength_nm: f64,
    image: usize,
    rows: Vec<ScreenRow>,
    /// Marginal `(y, u)` arriving at each surface on the direct path.
    arriving: Vec<Vector2<f64>>,
    pumped: Option<PumpedRays<'a>>,
}

impl<'a> Model<'a> {
    fn new(launcher: &'a Launcher<'_>, image: usize, gain: Option<&'a WayGain<'a>>) -> Result<Self> {
        let paraxial = launcher.paraxial();
        if paraxial.is_astigmatic() {
            return Err(SeqError::Analysis(
                "the ghost screen needs a system with one power in x and y".into(),
            ));
        }
        let system = launcher.system();
        let wavelength_nm = launcher.wavelength_nm();
        let mut before = system.object().nk(wavelength_nm);
        let mut rows = Vec::with_capacity(image + 1);
        for (surface, first_order) in system.surfaces().iter().zip(paraxial.surfaces()).take(image + 1) {
            let after = surface.medium_after.nk(wavelength_nm);
            rows.push(ScreenRow {
                refracts: surface.kind() == InteractionKind::Refract,
                curvature: first_order.curvature_mm,
                gap: first_order.thickness_mm,
                before,
                after,
            });
            before = after;
        }
        let mut model = Self {
            system,
            wavelength_nm,
            image,
            rows,
            arriving: Vec::with_capacity(image + 1),
            pumped: None,
        };
        let mut state = launch_state(launcher)?;
        for k in 0..=image {
            model.arriving.push(state);
            state = abcd::free_space(model.rows[k].gap) * model.act(k, GhostLeg::Outbound, state);
        }
        if let Some(gain) = gain {
            let places: Vec<Vec2> = PupilPattern::hexapolar(SCREEN_RINGS)
                .points()
                .iter()
                .map(|p| p.to_vec2())
                .collect();
            let areas = TubeMesh::hexapolar(SCREEN_RINGS).source_areas(&places);
            let total: f64 = areas.iter().sum();
            let mut factors = vec![1.0; places.len()];
            let mut pumped = PumpedRays {
                gain,
                places,
                shares: areas.iter().map(|area| area / total).collect(),
                arriving: vec![factors.clone()],
            };
            for k in 0..image {
                let run = ScreenRun {
                    gap: k,
                    before: k.checked_sub(1),
                    from: (k, model.arriving[k][0]),
                    to: (k + 1, model.arriving[k + 1][0]),
                    straight: !model.rows[k].refracts,
                };
                model.amplify(&pumped, &mut factors, &run)?;
                pumped.arriving.push(factors.clone());
            }
            model.pumped = Some(pumped);
        }
        Ok(model)
    }

    /// Takes the factor of every ray through a gap. The surfaces count as planes
    /// at their vertices, as everywhere in the screen.
    fn amplify(&self, pumped: &PumpedRays<'_>, factors: &mut [f64], run: &ScreenRun) -> Result<()> {
        let host = &self.system.surfaces()[run.gap].medium_after;
        let k = self.system.host_extinction(host, self.wavelength_nm);
        let at = |(surface, height): (usize, f64), place: &Vec2| {
            let local = Vec3::new(place.x * height, place.y * height, 0.0);
            self.system.surfaces()[surface].frame().to_global_point(local)
        };
        for (factor, place) in factors.iter_mut().zip(&pumped.places) {
            let ends = (&at(run.from, place), &at(run.to, place));
            *factor *= pumped.gain.run(run.gap, run.before, ends, k, run.straight)?;
        }
        Ok(())
    }

    /// The state leaving surface `k`. A surface met from behind has the opposite
    /// curvature.
    fn act(&self, k: usize, leg: GhostLeg, state: Vector2<f64>) -> Vector2<f64> {
        let row = &self.rows[k];
        if !row.refracts {
            return state;
        }
        let (n1, n2, c) = if leg.arrives_backward() {
            (row.after.re, row.before.re, -row.curvature)
        } else {
            (row.before.re, row.after.re, row.curvature)
        };
        if leg.reflects() {
            abcd::mirror(c) * state
        } else {
            abcd::refracting_surface(n1, n2, c) * state
        }
    }

    /// The gap the light enters on leaving surface `k`: its length and index.
    fn gap_after(&self, k: usize, leg: GhostLeg) -> (f64, f64) {
        if leg.leaves_backward() {
            // The gap in front of `k` belongs to the row before it. The second
            // reflection is in front of `k`, so there always is one.
            (self.rows[k - 1].gap, self.rows[k].before.re)
        } else {
            (self.rows[k].gap, self.rows[k].after.re)
        }
    }

    /// Unpolarized reflectance of surface `k` for the ray at `1/√2` of the
    /// marginal ray `state`, which has half the beam inside it.
    fn reflectance(&self, k: usize, state: Vector2<f64>, from_behind: bool) -> Result<f64> {
        let row = &self.rows[k];
        let (n1, n2, c) = if from_behind {
            (row.after, row.before, -row.curvature)
        } else {
            (row.before, row.after, row.curvature)
        };
        let angle = (state[1] + c * state[0]).abs() * FRAC_1_SQRT_2;
        let cos_i = angle.min(FRAC_PI_2).cos();
        let surface = &self.system.surfaces()[k].surface;
        match surface.interaction.coating().or(surface.coating.as_deref()) {
            Some(coating) => coating
                .try_response(cos_i, self.wavelength_nm, n1, n2, !from_behind)
                .map(|power| power.r())
                .map_err(|error| SeqError::surface(k, format!("ghost coating response failed: {error}"))),
            None => Ok(fresnel::power(n1.re, n2, cos_i).r()),
        }
    }

    fn ghost(&self, route: Route, r_first: f64) -> Result<ScreenedGhost> {
        let mut state = self.arriving[route.path.first];
        let mut reflectances = [r_first, 1.0, 1.0, 1.0];
        let mut reflections = 0;
        // The product of the reflectances so far.
        let mut kept = 1.0;
        let mut own = false;
        let mut internal_peak = 0.0_f64;
        let mut foci = Vec::new();
        let mut last_height = state[0];
        let mut n_image = 1.0;
        let pumped = self.pumped.as_ref();
        let mut factors = pumped.map(|pumped| pumped.arriving[route.path.first].clone());
        let mut gain = 1.0;
        let mut before = route.path.first.checked_sub(1);
        for (k, leg) in route.steps_from_first(self.image) {
            if k == self.image {
                break;
            }
            if leg.reflects() {
                if leg != GhostLeg::FirstReflection {
                    reflectances[reflections] = self.reflectance(k, state, leg.arrives_backward())?;
                }
                kept *= reflectances[reflections];
                reflections += 1;
            }
            own |= leg == route.own();
            state = self.act(k, leg, state);
            last_height = state[0];
            let (gap, index) = self.gap_after(k, leg);
            n_image = index;
            let next = abcd::free_space(gap) * state;
            if let (Some(pumped), Some(factors)) = (pumped, &mut factors) {
                let (gap, to) = if leg.leaves_backward() {
                    (k - 1, k - 1)
                } else {
                    (k, k + 1)
                };
                let run = ScreenRun {
                    gap,
                    before,
                    from: (k, state[0]),
                    to: (to, next[0]),
                    straight: !self.rows[k].refracts,
                };
                self.amplify(pumped, factors, &run)?;
                gain = pumped.mean(factors);
                before = Some(gap);
            }
            if own && state[1].abs() > AFOCAL_SLOPE {
                let distance_mm = -state[0] / state[1];
                if (0.0..=gap).contains(&distance_mm) {
                    let in_element = index > ELEMENT_INDEX;
                    if in_element {
                        let power = kept * gain;
                        internal_peak =
                            internal_peak.max(power * airy_peak(self.wavelength_nm, index * state[1].abs()));
                    }
                    foci.push(GhostFocus {
                        after_surface: k,
                        leg,
                        distance_mm,
                        in_element,
                    });
                }
            }
            state = next;
        }
        if !gain.is_finite() {
            return Err(GainError::Diverges("the gain of a ghost is no longer a finite number".into()).into());
        }
        let (y, u) = (state[0].abs(), state[1]);
        // At a focus the spot is the Airy disc, not a point. A beam that hardly
        // converges has no focus nearby, and its spot is never larger than the
        // beam on the last surface for that reason alone.
        let airy = airy_radius_mm(self.wavelength_nm, n_image * u.abs()).min(last_height.abs());
        let radius = y.max(airy).max(f64::MIN_POSITIVE.sqrt());
        let image_area_mm2 = PI * radius * radius;
        Ok(ScreenedGhost {
            path: route.path,
            again: route.again,
            reflectance: (reflectances[0], reflectances[1]),
            again_reflectance: route.again.map(|_| (reflectances[2], reflectances[3])),
            gain,
            image_radius_mm: y,
            image_area_mm2,
            image_defocus_mm: (u.abs() > AFOCAL_SLOPE).then(|| -state[0] / u),
            foci,
            score: kept * gain / image_area_mm2,
            internal_peak,
        })
    }
}

/// Radius of the first dark ring of the Airy pattern at the numerical aperture
/// `na`, in mm; infinite for a collimated beam.
fn airy_radius_mm(wavelength_nm: f64, na: f64) -> f64 {
    0.61 * wavelength_nm * 1e-6 / na
}

/// Peak irradiance of an aberration-free focus of unit power at the numerical
/// aperture `na`, in 1/mm².
fn airy_peak(wavelength_nm: f64, na: f64) -> f64 {
    PI * (na / (wavelength_nm * 1e-6)).powi(2)
}

/// The marginal ray at the first vertex, from the ray the launcher aims at the
/// pupil's rim, so both passes start from the same beam.
fn launch_state(launcher: &Launcher<'_>) -> Result<Vector2<f64>> {
    let field = match launcher.system().conjugate() {
        crate::system::Conjugate::Infinite => Field::on_axis(),
        crate::system::Conjugate::Finite { .. } => Field::height(0.0, 0.0),
    };
    let aim = launcher.aim(field, Pupil { px: 0.0, py: 1.0 })?;
    if launcher.unreachable_reason(&aim).is_some() {
        return Err(SeqError::Analysis(
            "the marginal ray is unreachable: real aiming found no ray through the edge of the stop".into(),
        ));
    }
    let ray = aim.ray;
    let frame = launcher.system().surfaces()[0].frame();
    let point = frame.to_local_point(ray.origin);
    let direction = frame.to_local_direction(ray.direction);
    let slope = direction.y / direction.z;
    Ok(Vector2::new(point.y - point.z * slope, slope))
}

fn launcher(resolved: &ResolvedSystem, wavelength_nm: f64, pupil_radius_mm: Option<f64>) -> Result<Launcher<'_>> {
    let launcher = Launcher::new(resolved, wavelength_nm)?;
    match pupil_radius_mm {
        None => Ok(launcher),
        Some(radius) if radius.is_finite() && radius > 0.0 => Ok(launcher.with_pupil_radius(radius)),
        Some(radius) => Err(SeqError::Analysis(format!(
            "the pupil radius must be positive and finite, got {radius} mm"
        ))),
    }
}

/// Checks that a ghost path through `system` can be built, and returns the index
/// of its image surface.
fn check_lens(system: &SequentialSystem) -> Result<usize> {
    let last = system.surfaces.len().checked_sub(1).ok_or(SeqError::NoSurfaces)?;
    let image = system.image_index().unwrap_or(last);
    if system.image_index().is_none() && system.surfaces[last].surface.interaction.kind() == InteractionKind::Refract {
        return Err(SeqError::surface(
            last,
            "a ghost analysis needs an image surface after the last lens surface",
        ));
    }
    if system.object.gradient().is_some() {
        return Err(SeqError::surface(0, "ghosts in a gradient medium are not supported"));
    }
    for (index, row) in system.surfaces.iter().enumerate().take(image + 1) {
        let kind = row.surface.interaction.kind();
        let passes = matches!(kind, InteractionKind::Refract | InteractionKind::PassThrough);
        if index != image && !passes {
            return Err(SeqError::surface(
                index,
                format!(
                    "ghosts are followed through refracting surfaces only, not {kind:?}; the route analysis takes \
                     this system"
                ),
            ));
        }
        if row.break_before.is_some() || row.local_break.is_some() {
            return Err(SeqError::surface(
                index,
                "ghosts across a coordinate break are not supported here; the route analysis takes this system",
            ));
        }
        if index != image && row.thickness_mm < 0.0 {
            return Err(SeqError::surface(
                index,
                "ghosts across a negative gap are not supported",
            ));
        }
        if index != image && row.medium_after.gradient().is_some() {
            return Err(SeqError::surface(
                index,
                "ghosts in a gradient medium are not supported",
            ));
        }
    }
    Ok(image)
}

/// The sequential system a ghost sees: the nominal surfaces in the order the
/// light meets them, with the two reflecting ones turned into mirrors.
///
/// It ends at the image. The surfaces keep their positions, apertures and
/// coatings; a bare reflecting surface gets its Fresnel reflectance. The stop
/// role stays on the first visit to the stop only. Because the stop may come
/// after a reflection, launch with the *nominal* system's
/// [`Launcher`]; a launcher built on the ghost system would
/// aim at another pupil.
///
/// # Errors
/// [`SeqError::IndexOutOfRange`] or [`SeqError::InvalidSurface`] when `path` does
/// not name two refracting surfaces in front of the image, later one first, or
/// when the system is one the [module](self) does not cover.
pub fn ghost_system(system: &SequentialSystem, path: GhostPath) -> Result<SequentialSystem> {
    let image = check_lens(system)?;
    check_path(system, path, image)?;
    Ok(build_ghost(system, Route { path, again: None }, image))
}

/// [`ghost_system`] for the fourth-order ghost that reflects along `path` and then
/// along `again`.
///
/// # Errors
/// As [`ghost_system`] for either path, and [`SeqError::InvalidSurface`] when the
/// third reflection is not behind the second.
pub fn fourth_order_ghost_system(
    system: &SequentialSystem,
    path: GhostPath,
    again: GhostPath,
) -> Result<SequentialSystem> {
    let image = check_lens(system)?;
    check_path(system, path, image)?;
    check_path(system, again, image)?;
    if again.first <= path.second {
        return Err(SeqError::surface(
            again.first,
            "a ghost's third reflection must be behind its second",
        ));
    }
    let again = Some(again);
    Ok(build_ghost(system, Route { path, again }, image))
}

/// Checks that `path` names two refracting surfaces in front of the image, later
/// one first.
fn check_path(system: &SequentialSystem, path: GhostPath, image: usize) -> Result<()> {
    for index in [path.first, path.second] {
        if index >= image {
            return Err(SeqError::IndexOutOfRange { index, count: image });
        }
        if system.surfaces[index].surface.interaction.kind() != InteractionKind::Refract {
            return Err(SeqError::surface(index, "a ghost reflects at refracting surfaces only"));
        }
    }
    if path.second >= path.first {
        return Err(SeqError::surface(
            path.second,
            "a ghost's second reflection must be in front of its first",
        ));
    }
    Ok(())
}

fn build_ghost(system: &SequentialSystem, route: Route, image: usize) -> SequentialSystem {
    let medium_before = |k: usize| -> &Arc<dyn Material> {
        match k.checked_sub(1) {
            None => &system.object,
            Some(previous) => &system.surfaces[previous].medium_after,
        }
    };
    let mut ghost = SequentialSystem::new(Arc::clone(&system.object), system.conjugate)
        .with_axis_convention(AxisConvention::AsWritten);
    ghost.bulk_absorption = system.bulk_absorption;
    let mut stop_seen = false;
    for (k, leg) in route.steps(image) {
        let mut row: SeqSurface = system.surfaces[k].clone();
        if row.role == SurfaceRole::Stop && std::mem::replace(&mut stop_seen, true) {
            row.role = SurfaceRole::Normal;
        }
        if leg.reflects() {
            // The mirror's own coating door is asked with the medium behind it,
            // which is what `medium_after` stays (or becomes) here; the light
            // itself never enters it.
            let coating = row
                .surface
                .interaction
                .coating_arc()
                .or_else(|| row.surface.coating.clone())
                .unwrap_or_else(|| Arc::new(FresnelCoating));
            row.surface.coating = Some(coating);
            row.surface.interaction = Arc::new(Reflective::default());
        }
        if leg.arrives_backward() {
            row.medium_after = Arc::clone(medium_before(k));
        }
        if leg.leaves_backward() {
            row.thickness_mm = -system.surfaces[k - 1].thickness_mm;
        }
        ghost.push(row);
    }
    ghost
}

/// What the real-ray pass traces and flags.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GhostOptions {
    /// How many of the best-ranked second-order ghosts to trace.
    pub top_k: usize,
    /// Whether to trace, besides those, every second-order ghost with a paraxial focus inside
    /// an element.
    pub trace_internal_foci: bool,
    /// How many fourth-order ghosts to trace. `0` leaves the fourth order out
    /// altogether.
    ///
    /// They are ranked among themselves by [`ScreenedGhost::score`]. With
    /// [`Self::trace_internal_foci`], as many again are traced by
    /// [`ScreenedGhost::internal_peak`], and not all that focus inside an
    /// element, because there can be thousands.
    pub fourth_order_top_k: usize,
    /// Field the beam comes from. `None` is the axis. The screen is on-axis
    /// either way.
    pub field: Option<Field>,
    /// Entrance pupil radius in mm; `None` takes it from the stop.
    pub pupil_radius_mm: Option<f64>,
    /// Radius of the light that enters the lens, in mm in the plane of the
    /// entrance pupil. `None` fills the pupil and no more.
    ///
    /// The extra light is as bright as the light in the pupil. Powers stay
    /// fractions of the power that enters the *pupil*, so they compare with those
    /// of the default, and a ghost that gathers light from outside can exceed its
    /// reflectances' product.
    pub beam_radius_mm: Option<f64>,
    /// Polarization of the light, or `None` for the mean of s and p at every
    /// surface.
    ///
    /// The first component is along the lens's `x` axis made perpendicular to
    /// the ray, and the second completes the right-handed set, so it is along
    /// `y` on the axis. The length of the vector does not matter.
    pub polarization: Option<JonesVector>,
    /// Rings of the hexapolar ray pattern in the entrance pupil. A wider beam
    /// gets more, at the same spacing.
    pub rings: usize,
    /// Cells along each side of an irradiance map.
    pub grid: usize,
    /// Concentration at which a surface is reported as a damage risk.
    pub surface_concentration_limit: f64,
    /// For [`RouteAnalysis`] only: follow every grating order from minus to plus
    /// this one, besides those the grating lists. If the grating's model gives such
    /// an order nothing, its efficiency is not known and its route has no power.
    pub unlisted_orders: u32,
    /// For [`RouteAnalysis`] only: also follow light that both takes a wrong order
    /// and reflects without being asked to. There can be many such routes.
    pub wrong_order_reflections: bool,
    /// How many more times than on the main path light is followed over the same
    /// gap without an unintended reflection in between. Two mirrors that face each
    /// other can pass light to and fro for long. Used by [`RouteAnalysis`] only.
    pub extra_mirror_passes: u32,
}

impl Default for GhostOptions {
    fn default() -> Self {
        Self {
            top_k: 5,
            trace_internal_foci: true,
            fourth_order_top_k: 0,
            field: None,
            pupil_radius_mm: None,
            beam_radius_mm: None,
            polarization: None,
            rings: 16,
            grid: 64,
            surface_concentration_limit: 1.0,
            unlisted_orders: 0,
            wrong_order_reflections: false,
            extra_mirror_passes: 0,
        }
    }
}

/// Light level of a ghost on one plane or surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GhostLight {
    /// Power arriving, as a fraction of the power launched into the entrance
    /// pupil.
    pub power: f64,
    /// Root-mean-square radius of the light about its centroid, in mm.
    pub rms_radius_mm: f64,
    /// Peak irradiance of the ray-tube map, per mm² and unit launched power.
    /// Infinite when the rays meet in a point.
    pub geometric_peak: f64,
    /// Peak irradiance of the aberration-free focus with the beam's power and
    /// cone angle, which no real focus exceeds. `None` where the beam is too far
    /// from a focus for that limit to apply.
    pub diffraction_peak: Option<f64>,
    /// Peak irradiance over the mean irradiance of the launched beam.
    pub concentration: f64,
}

impl GhostLight {
    /// Peak irradiance per mm² and unit launched power: the ray-tube peak,
    /// capped by diffraction near a focus.
    #[must_use]
    pub fn peak(&self) -> f64 {
        self.diffraction_peak
            .map_or(self.geometric_peak, |limit| self.geometric_peak.min(limit))
    }
}

/// Where along its path a ghost was looked at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GhostSite {
    /// On a surface.
    Surface {
        /// Index in the nominal system.
        surface: usize,
        /// Leg on which the ghost arrives there.
        leg: GhostLeg,
    },
    /// At a focus inside an element.
    InElement(GhostFocus),
}

/// A real-ray result at one place on a ghost's path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GhostStation {
    /// The place.
    pub site: GhostSite,
    /// The light there.
    pub light: GhostLight,
}

/// One ghost traced with real rays.
#[derive(Debug, Clone, PartialEq)]
pub struct TracedGhost {
    /// Where it reflects.
    pub path: GhostPath,
    /// Where it reflects the third and fourth time; `None` for second order.
    pub again: Option<GhostPath>,
    /// The light on the image; `None` when no ray gets there.
    pub image: Option<GhostLight>,
    /// The light on every refracting surface after the first reflection and at
    /// every focus inside an element, in path order. For fourth order, after the
    /// third reflection.
    pub stations: Vec<GhostStation>,
}

/// A place where a ghost may damage the lens.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GhostFinding {
    /// The ghost.
    pub path: GhostPath,
    /// Its third and fourth reflection; `None` for second order.
    pub again: Option<GhostPath>,
    /// Where, and how bright it is there.
    pub station: GhostStation,
}

/// The screen, the traced ghosts and the damage risks found among them.
#[derive(Debug, Clone, PartialEq)]
pub struct GhostAnalysis {
    /// Every ghost, to first order.
    pub screen: GhostScreen,
    /// The traced ones in the screen's order, second order first.
    pub traced: Vec<TracedGhost>,
    /// Every focus inside an element, and every surface at or above
    /// [`GhostOptions::surface_concentration_limit`], brightest first.
    ///
    /// A finding is a place to check against the material's damage threshold,
    /// not a verdict: compare [`GhostLight::peak`] times the laser's power.
    pub findings: Vec<GhostFinding>,
}

impl GhostAnalysis {
    /// Screens `system`, then traces the ghosts `options` selects.
    ///
    /// # Errors
    /// As [`GhostScreen::new`], plus [`SeqError::Analysis`] for options that ask
    /// for no rays or no cells, a beam narrower than the entrance pupil or a
    /// polarization without a direction, and any launch, trace or estimator
    /// error.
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
        let image = check_lens(system)?;
        let resolved = system.resolve()?;
        let gain = WayGain::of(&resolved, gain, wavelength_nm)?;
        let gain = gain.as_ref();
        let launcher = launcher(&resolved, wavelength_nm, options.pupil_radius_mm)?;
        let screen = GhostScreen::from_launcher(&launcher, image, options.fourth_order_top_k > 0, gain)?;
        let beam = Beam::new(&resolved, &launcher, options)?;
        let internal_limit = options
            .trace_internal_foci
            .then(|| nth_largest_peak(&screen.fourth_order, options.fourth_order_top_k))
            .flatten();
        let fourth_order = screen.fourth_order.iter().enumerate().filter(|(rank, g)| {
            *rank < options.fourth_order_top_k || internal_limit.is_some_and(|limit| g.internal_peak >= limit)
        });
        let chosen: Vec<&ScreenedGhost> = screen
            .ghosts
            .iter()
            .enumerate()
            .filter(|(rank, g)| *rank < options.top_k || (options.trace_internal_foci && g.focuses_in_element()))
            .chain(fourth_order)
            .map(|(_, g)| g)
            .collect();
        let traced = chosen
            .par_iter()
            .map(|ghost| beam.trace_ghost(system, ghost, image, gain))
            .collect::<Result<Vec<_>>>()?;
        let mut findings: Vec<GhostFinding> = traced
            .iter()
            .flat_map(|ghost| ghost.stations.iter().map(move |&station| (ghost, station)))
            .filter(|(_, station)| match station.site {
                GhostSite::InElement(_) => true,
                GhostSite::Surface { .. } => station.light.concentration >= options.surface_concentration_limit,
            })
            .map(|(ghost, station)| GhostFinding {
                path: ghost.path,
                again: ghost.again,
                station,
            })
            .collect();
        findings.sort_by(|a, b| b.station.light.peak().total_cmp(&a.station.light.peak()));
        Ok(Self {
            screen,
            traced,
            findings,
        })
    }
}

/// Refuses options that ask for no rays or no cells.
fn check_options(options: &GhostOptions) -> Result<()> {
    if options.rings == 0 || options.grid == 0 || options.surface_concentration_limit.is_nan() {
        return Err(SeqError::Analysis(
            "a ghost analysis needs at least one ring, one cell and a concentration limit".into(),
        ));
    }
    Ok(())
}

/// The `count`-th largest positive [`ScreenedGhost::internal_peak`], or the smallest
/// one when there are fewer.
fn nth_largest_peak(ghosts: &[ScreenedGhost], count: usize) -> Option<f64> {
    let mut peaks: Vec<f64> = ghosts.iter().map(|g| g.internal_peak).filter(|&p| p > 0.0).collect();
    peaks.sort_by(|a, b| b.total_cmp(a));
    peaks.truncate(count);
    peaks.last().copied()
}

/// A ray arriving at a surface of the ghost system.
#[derive(Debug, Clone, Copy)]
struct Arrival {
    /// Hit in the surface's own frame.
    local: Vec2,
    /// Hit in global mm.
    point: Vec3,
    direction: Vec3,
    /// Power carried, before the surface acts.
    power: f64,
    vignetted: bool,
}

/// The launched beam, shared by every ghost.
struct Beam {
    field: Field,
    wavelength_nm: f64,
    pattern: PupilPattern,
    pupil_radius_mm: f64,
    beam_radius_mm: f64,
    grid: usize,
    sources: Vec<Vec2>,
    mesh: TubeMesh,
    rays: Vec<Option<Ray>>,
    /// The unit field on each ray in global coordinates, for a polarized beam.
    fields: Option<Vec<Option<ComplexField>>>,
    /// Launched power per ray; the sum is 1 for a beam that fills the pupil.
    powers: Vec<f64>,
    /// Area of the source cells over the beam's. The outermost cells reach half a
    /// ring past the rim, so the light level needs this factor and the power, which
    /// has the right sum as it is, does not.
    cell_excess: f64,
}

/// `ray`, started further back when it begins behind the first surface.
///
/// A launch starts 1 mm in front of the first vertex. The rim of a surface that is
/// concave to the object can lie before that, and a ray from inside the glass would
/// be lost.
fn before_the_glass(system: &ResolvedSystem, ray: Ray, beam_radius_mm: f64) -> Result<Ray> {
    let first = &system.surfaces()[0].surface;
    let infinite = matches!(system.conjugate(), crate::system::Conjugate::Infinite);
    if !infinite || first.intersect(&ray, 0.0)?.is_some_and(|hit| hit.global.t >= 0.0) {
        return Ok(ray);
    }
    // No sphere is deeper than the height the ray has on it.
    let back = Ray::new(
        ray.at(-(1.0 + beam_radius_mm)),
        ray.direction,
        ray.wavelength_nm,
        ray.energy,
    )?;
    let reaches = first.intersect(&back, 0.0)?.is_some_and(|hit| hit.global.t >= 0.0);
    Ok(if reaches { back } else { ray })
}

impl Beam {
    fn new(resolved: &ResolvedSystem, nominal: &Launcher<'_>, options: &GhostOptions) -> Result<Self> {
        let field = options.field.unwrap_or(match resolved.conjugate() {
            crate::system::Conjugate::Infinite => Field::on_axis(),
            crate::system::Conjugate::Finite { .. } => Field::height(0.0, 0.0),
        });
        let pupil_radius_mm = nominal.pupil_radius()?;
        let beam_radius_mm = options.beam_radius_mm.unwrap_or(pupil_radius_mm);
        if !(beam_radius_mm.is_finite() && beam_radius_mm >= pupil_radius_mm) {
            return Err(SeqError::Analysis(format!(
                "the beam radius must be finite and at least the entrance pupil's {pupil_radius_mm} mm, \
                 got {beam_radius_mm} mm"
            )));
        }
        let widening = beam_radius_mm / pupil_radius_mm;
        // The same spacing as in the pupil alone.
        let rings = (options.rings as f64 * widening).ceil() as usize;
        let launcher = launcher(resolved, nominal.wavelength_nm(), Some(beam_radius_mm))?;
        let pattern = PupilPattern::hexapolar(rings);
        let pupils = pattern.points();
        let sources: Vec<Vec2> = pupils.iter().map(|p| p.to_vec2() * beam_radius_mm).collect();
        let mesh = TubeMesh::hexapolar(rings);
        let areas = mesh.source_areas(&sources);
        let total: f64 = areas.iter().sum();
        let launches = launcher.for_field(field)?;
        let rays = pupils
            .iter()
            .map(|&pupil| {
                let aim = launches.aim(pupil)?;
                if launcher.unreachable_reason(&aim).is_some() {
                    Ok(None)
                } else {
                    before_the_glass(resolved, aim.ray, beam_radius_mm).map(Some)
                }
            })
            .collect::<Result<Vec<_>>>()?;
        let fields = options
            .polarization
            .map(|state| launch_fields(resolved, &rays, &state))
            .transpose()?;
        Ok(Self {
            field,
            wavelength_nm: launcher.wavelength_nm(),
            pattern,
            pupil_radius_mm,
            beam_radius_mm,
            grid: options.grid,
            sources,
            mesh,
            rays,
            fields,
            powers: areas.iter().map(|area| area / total * widening * widening).collect(),
            cell_excess: total / (PI * beam_radius_mm * beam_radius_mm),
        })
    }

    fn trace_ghost(
        &self,
        system: &SequentialSystem,
        ghost: &ScreenedGhost,
        image: usize,
        gain: Option<&WayGain<'_>>,
    ) -> Result<TracedGhost> {
        let route = Route {
            path: ghost.path,
            again: ghost.again,
        };
        let resolved = build_ghost(system, route, image).resolve()?;
        let steps: Vec<(usize, GhostLeg)> = route.steps(image).collect();
        // The reflection from which this ghost's light is its own.
        let own = steps.iter().position(|&(_, leg)| leg == route.own()).unwrap_or(0);
        let media: Vec<Index> = resolved
            .surfaces()
            .iter()
            .map(|s| s.medium_after.nk(self.wavelength_nm))
            .collect();
        // The gap in front of a surface belongs to the row before it.
        let way = gain.map(|gain| {
            gain.way(steps.iter().map(|&(k, leg)| {
                let gap = if leg.arrives_backward() {
                    Some(k)
                } else {
                    k.checked_sub(1)
                };
                let host = gap.map_or(&system.object, |gap| &system.surfaces[gap].medium_after);
                (gap, resolved.host_extinction(host, self.wavelength_nm))
            }))
        });
        // arrivals[step][ray]
        let mut arrivals = vec![vec![None; self.rays.len()]; steps.len()];
        for (index, (ray, &power)) in self.rays.iter().zip(&self.powers).enumerate() {
            let Some(ray) = ray else {
                continue;
            };
            let field = self.fields.as_ref().and_then(|fields| fields[index]);
            follow(&resolved, &media, ray, (power, field, way.as_ref()), |step, arrival| {
                arrivals[step][index] = Some(arrival);
            })?;
        }

        let mut stations = Vec::new();
        let mut image_light = None;
        let mut medium = resolved.object().nk(self.wavelength_nm).re;
        for (at, &(surface, leg)) in steps.iter().enumerate() {
            // The gap that ends at this surface. Before the light is the ghost's
            // own, it is the nominal beam's or a lower ghost's.
            if at > own {
                let (from, from_leg) = steps[at - 1];
                let upstream = extent(&arrivals[at - 1]).max(extent(&arrivals[at]));
                if medium > ELEMENT_INDEX {
                    let ends = (
                        resolved.surfaces()[at - 1].vertex().z,
                        resolved.surfaces()[at].vertex().z,
                    );
                    let paraxial = ghost
                        .foci
                        .iter()
                        .find(|f| f.after_surface == from && f.leg == from_leg)
                        .map(|f| f.distance_mm);
                    if let Some(distance_mm) = focus_in_gap(&arrivals[at], ends, paraxial) {
                        let z = ends.0 + distance_mm * (ends.1 - ends.0).signum();
                        let hits = arrivals[at].iter().map(|a| a.map(|a| slide(a, z))).collect::<Vec<_>>();
                        if let Some(light) = self.light(at, &hits, medium, upstream)? {
                            stations.push(GhostStation {
                                site: GhostSite::InElement(GhostFocus {
                                    after_surface: from,
                                    leg: from_leg,
                                    distance_mm,
                                    in_element: true,
                                }),
                                light,
                            });
                        }
                    }
                }
                let hits: Vec<_> = arrivals[at].iter().map(|a| a.filter(|a| !a.vignetted)).collect();
                let refracts = system.surfaces[surface].surface.interaction.kind() == InteractionKind::Refract;
                if surface == image {
                    image_light = self.light(at, &hits, medium, upstream)?;
                } else if refracts && let Some(light) = self.light(at, &hits, medium, upstream)? {
                    stations.push(GhostStation {
                        site: GhostSite::Surface { surface, leg },
                        light,
                    });
                }
            }
            if !leg.reflects() {
                medium = media[at].re;
            }
        }
        Ok(TracedGhost {
            path: ghost.path,
            again: ghost.again,
            image: image_light,
            stations,
        })
    }

    /// The light level of `hits` on their surface, in a medium of index `n`.
    /// `upstream` is the beam's size away from any focus, in mm.
    fn light(&self, surface: usize, hits: &[Option<Arrival>], n: f64, upstream: f64) -> Result<Option<GhostLight>> {
        let power: f64 = hits.iter().flatten().map(|a| a.power).sum();
        if power <= 0.0 {
            return Ok(None);
        }
        let samples = IrradianceSamples {
            field: self.field,
            wavelength_nm: self.wavelength_nm,
            surface,
            pupil_radius_mm: self.beam_radius_mm,
            pattern: self.pattern,
            samples: self
                .sources
                .iter()
                .zip(hits)
                .map(|(&source, hit)| RaySample {
                    source,
                    hit: hit.map(|a| a.local),
                    energy: hit.map_or(0.0, |a| a.power * self.cell_excess),
                    sheet: 0,
                })
                .collect(),
            mesh: Some(self.mesh.clone()),
        };
        let grid = samples.auto_grid(self.grid, self.grid, DEFAULT_AUTO_GRID_PADDING)?;
        let map = samples.estimate(&grid, &RayTubes::default())?;
        // Rays that meet in a point leave no tube with an area to divide by.
        let collapsed = map.energy_report.unmeshed_energy > 0.5 * map.energy_report.hit_energy;
        let geometric_peak = if collapsed { f64::INFINITY } else { map.peak() };

        let mean = |value: &dyn Fn(&Arrival) -> Vec3| -> Vec3 {
            hits.iter()
                .flatten()
                .fold(Vec3::zeros(), |sum, a| sum + value(a) * a.power)
                / power
        };
        let centre = mean(&|a| Vec3::new(a.local.x, a.local.y, 0.0));
        let spread = mean(&|a| {
            let off = Vec2::new(a.local.x - centre.x, a.local.y - centre.y);
            Vec3::new(off.norm_squared(), 0.0, 0.0)
        });
        let axis = mean(&|a| a.direction).normalize();
        let sin = hits
            .iter()
            .flatten()
            .map(|a| a.direction.cross(&axis).norm())
            .fold(0.0, f64::max);
        // The cone's own focus is only within reach when its Airy disc is
        // smaller than the beam that makes it.
        let na = n * sin;
        let lambda_mm = self.wavelength_nm * 1e-6;
        let diffraction_peak =
            (airy_radius_mm(self.wavelength_nm, na) < upstream).then(|| power * PI * (na / lambda_mm).powi(2));
        let mut light = GhostLight {
            power,
            rms_radius_mm: spread.x.sqrt(),
            geometric_peak,
            diffraction_peak,
            concentration: 0.0,
        };
        light.concentration = light.peak() * PI * self.pupil_radius_mm * self.pupil_radius_mm;
        Ok(Some(light))
    }
}

/// Follows one ray through a ghost system, reporting each arrival with the power
/// it brings.
///
/// [`crate::trace`] keeps only the throughput of the whole path. The light that
/// falls *on* an inner surface has not paid for the later ones yet, among them
/// the second reflection, so it needs the running power. A ray totally reflected
/// where the ghost should refract has left the path and stops there.
///
/// With a unit `field`, in global coordinates, the running power is the field's.
/// With a `way` it includes the gain up to the arrival.
fn follow(
    system: &ResolvedSystem,
    media: &[Index],
    ray: &Ray,
    (power, field, way): (f64, Option<ComplexField>, Option<&Way<'_>>),
    mut arrive: impl FnMut(usize, Arrival),
) -> Result<()> {
    let mut pumped = way.map(Way::start);
    let mut current = *ray;
    let launched = ray.energy;
    let mut n = system.object().nk(ray.wavelength_nm);
    let mut out = Vec::with_capacity(1);
    let mut branches = Vec::new();
    let mut light = field.map(|field| Polarization::new(Some(field), None));
    for (step, (row, &n_after)) in system.surfaces().iter().zip(media).enumerate() {
        out.clear();
        let hit = match row.surface.intersect(&current, 0.0)? {
            Some(hit) if hit.global.t >= -TOUCHING_MM => hit,
            _ if row.role == SurfaceRole::Dummy => continue,
            _ => break,
        };
        let gain = arrived_gain(pumped.as_mut(), step, hit.global.point)?;
        arrive(
            step,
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
            Some(light) => interact_polarized(&row.surface, &hit, &current, (n, n_after), &mut branches, light)?,
            None => {
                row.surface.interact(&hit, n, n_after, &mut out)?;
                out.first().map(|next| (next.ray, next.kind))
            }
        };
        let Some((next, kind)) = next else { break };
        if hit.vignetted || kind == BranchKind::TotalInternalReflection {
            break;
        }
        if kind.crosses() {
            n = n_after;
        }
        if let Some(pumped) = &mut pumped {
            pumped.leave(kind);
        }
        current = next;
    }
    Ok(())
}

/// The gain of a ray up to where it arrives now; one without pumped gaps.
fn arrived_gain(pumped: Option<&mut WayWalk<'_>>, step: usize, point: Vec3) -> Result<f64> {
    pumped.map_or(Ok(1.0), |pumped| pumped.arrive(step, point))
}

/// [`Surface::interact`] for a ray that carries a field: the primary branch, with
/// `light` taken through it.
fn interact_polarized(
    surface: &Surface,
    hit: &SurfaceHit,
    ray: &Ray,
    (n, n_after): (Index, Index),
    branches: &mut Vec<Branch>,
    light: &mut Polarization,
) -> Result<Option<(Ray, BranchKind)>> {
    check_indices(n, n_after)?;
    let coating = surface.interaction.coating().or(surface.coating.as_deref());
    let ctx = Context::new(
        hit.local_ray.direction,
        &hit.local,
        n,
        n_after,
        ray.wavelength_nm,
        coating,
    )
    .with_amplitudes();
    branches.clear();
    surface.interaction.interact(&ctx, branches);
    let Some(branch) = branches.first() else {
        return Ok(None);
    };
    let direction = surface.frame.to_global_direction(branch.direction);
    let amplitudes = branch_amplitudes(&ctx, branch, surface.interaction.kind());
    light.apply::<false>(&ray.direction, &hit.global.normal, &direction, Some(amplitudes));
    let next = Ray::new(
        hit.global.point,
        direction,
        ray.wavelength_nm,
        ray.energy * branch.weight,
    )?;
    Ok(Some((next, branch.kind)))
}

/// `state` on every ray, as a unit field in global coordinates. See
/// [`GhostOptions::polarization`] for its axes.
fn launch_fields(
    system: &ResolvedSystem,
    rays: &[Option<Ray>],
    state: &JonesVector,
) -> Result<Vec<Option<ComplexField>>> {
    let length = state.intensity().sqrt();
    if !(length.is_finite() && length > 0.0) {
        return Err(SeqError::Analysis(
            "the polarization must be finite and not zero".into(),
        ));
    }
    let state = JonesVector::new(state.ex / length, state.ey / length);
    let x = system.surfaces()[0].frame().to_global_direction(Vec3::x());
    rays.iter()
        .map(|ray| {
            let Some(ray) = ray else {
                return Ok(None);
            };
            let k = ray.direction;
            let along = (x - k * x.dot(&k))
                .try_normalize(1e-6)
                .ok_or_else(|| SeqError::Analysis("a ray along x has no polarization axis x".into()))?;
            Ok(Some(state.to_field(&along, &k.cross(&along))))
        })
        .collect()
}

/// Largest distance of an arrival from the surface's vertex, in mm.
fn extent(arrivals: &[Option<Arrival>]) -> f64 {
    arrivals.iter().flatten().map(|a| a.local.norm()).fold(0.0, f64::max)
}

/// The arrival moved along its ray to the plane at global `z`.
fn slide(arrival: Arrival, z: f64) -> Arrival {
    let point = arrival.point + arrival.direction * ((z - arrival.point.z) / arrival.direction.z);
    Arrival {
        local: Vec2::new(point.x, point.y),
        point,
        ..arrival
    }
}

/// Where in the gap between two vertices the rays are tightest, as a distance
/// from the first along the light.
///
/// The plane of least mean-square radius wins when it lies in the gap. If
/// aberrations push it out while the paraxial focus is inside, the paraxial one
/// stands: the inner rays do meet there.
fn focus_in_gap(arrivals: &[Option<Arrival>], ends: (f64, f64), paraxial: Option<f64>) -> Option<f64> {
    let length = (ends.1 - ends.0).abs();
    let sense = (ends.1 - ends.0).signum();
    let mut weight = 0.0;
    let (mut mean_p, mut mean_m) = (Vec2::zeros(), Vec2::zeros());
    let line = |a: &Arrival| {
        let at = slide(*a, ends.0).local;
        let slope = Vec2::new(a.direction.x, a.direction.y) / a.direction.z;
        (at, slope)
    };
    for a in arrivals.iter().flatten() {
        let (p, m) = line(a);
        weight += a.power;
        mean_p += p * a.power;
        mean_m += m * a.power;
    }
    if weight <= 0.0 {
        return None;
    }
    mean_p /= weight;
    mean_m /= weight;
    let (mut cov, mut var) = (0.0, 0.0);
    for a in arrivals.iter().flatten() {
        let (p, m) = line(a);
        cov += a.power * (p - mean_p).dot(&(m - mean_m));
        var += a.power * (m - mean_m).norm_squared();
    }
    let best = (var > AFOCAL_SLOPE * AFOCAL_SLOPE * weight).then(|| -cov / var * sense);
    best.filter(|d| (0.0..=length).contains(d)).or(paraxial)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_path_visits_the_surfaces_in_the_order_the_light_meets_them() {
        let path = Route {
            path: GhostPath { first: 3, second: 1 },
            again: None,
        };
        let order: Vec<usize> = path.steps(4).map(|(k, _)| k).collect();
        assert_eq!(order, [0, 1, 2, 3, 2, 1, 2, 3, 4]);
        let legs: Vec<GhostLeg> = path.steps_from_first(4).map(|(_, leg)| leg).collect();
        assert_eq!(
            legs,
            [
                GhostLeg::FirstReflection,
                GhostLeg::Return,
                GhostLeg::SecondReflection,
                GhostLeg::Final,
                GhostLeg::Final,
                GhostLeg::Final
            ]
        );
    }

    #[test]
    fn neighbouring_surfaces_have_no_return_leg() {
        let mut route = Route {
            path: GhostPath { first: 1, second: 0 },
            again: None,
        };
        let order = |route: Route| route.steps(2).map(|(k, _)| k).collect::<Vec<_>>();
        assert_eq!(order(route), [0, 1, 0, 1, 2]);
        route.again = Some(route.path);
        assert_eq!(order(route), [0, 1, 0, 1, 0, 1, 2]);
    }

    #[test]
    fn a_fourth_order_path_makes_two_round_trips() {
        let route = Route {
            path: GhostPath { first: 2, second: 0 },
            again: Some(GhostPath { first: 3, second: 1 }),
        };
        use GhostLeg::*;
        let steps: Vec<_> = route.steps(4).collect();
        assert_eq!(
            steps,
            [
                (0, Outbound),
                (1, Outbound),
                (2, FirstReflection),
                (1, Return),
                (0, SecondReflection),
                (1, Between),
                (2, Between),
                (3, ThirdReflection),
                (2, SecondReturn),
                (1, FourthReflection),
                (2, Final),
                (3, Final),
                (4, Final)
            ]
        );
    }
}
