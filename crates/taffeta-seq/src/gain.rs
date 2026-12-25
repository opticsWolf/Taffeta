//! Laser gain in a sequential system: which gaps are pumped, and the traces that
//! apply it.
//!
//! A gap is the space between a surface and the next one, named by the surface
//! in front of it: gap `i` holds
//! [`medium_after`](crate::ResolvedSurface::medium_after) of row `i`. A
//! [`SystemGain`] fills gaps with pumped media. It is not part of the system: the
//! system stays the hardware, and an operating point is handed to the trace that
//! should see it.
//!
//! Gain changes the energy of a ray and never its path. So the traces here give
//! the same geometry as [`trace`](crate::trace::trace),
//! [`trace_polarized`](crate::trace_polarized) and
//! [`trace_differential`](crate::trace_differential). Besides these only the two
//! ghost analyses take a gain, with
//! [`GhostAnalysis::compute_with_gain`](crate::analysis::GhostAnalysis::compute_with_gain)
//! and
//! [`RouteAnalysis::compute_with_gain`](crate::analysis::RouteAnalysis::compute_with_gain).
//! Aiming, spots, wavefronts and the packet tracer cannot be handed one by mistake.
//!
//! These traces refuse a medium that saturates, because one ray does not know the
//! fluence of the beam. [`pulse`](crate::pulse) takes a whole beam instead.
//!
//! A system that folds back through the same rod lists the rod once per
//! crossing, so all of its gaps belong to one element and every crossing counts.
//!
//! # Absorption
//!
//! A pumped element brings the loss of its host along, see
//! [`HostLoss`]. The other media absorb only in a system
//! [with bulk absorption](crate::SequentialSystem::with_bulk_absorption), and the
//! traces here then book that loss in [`GainTrace::absorbed`] as well.
//!
//! # What is refused
//!
//! A pumped gap with a gradient index, whose ray is bent, and a pumped gap that
//! runs backwards against the light are errors.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::Arc;

use taffeta_core::differential::RayDifferential;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::BranchKind;
use taffeta_core::material::Material;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Frame, Ray, Vec3};
use taffeta_gain::scenario::unknown_element;
use taffeta_gain::{Booked, GainError, HostLoss, Pass, PlacedGain, Scenario};

use crate::error::Result;
use crate::polarized::{PolarizedTrace, trace_polarized_with};
use crate::system::ResolvedSystem;
use crate::trace::{Bulk, DifferentialTraceResult, Indices, TraceResult, trace_all_with, trace_with_differential};

/// The place of an element that a scenario may pump.
#[derive(Debug, Clone)]
pub struct GapBody {
    /// The element's own frame. The pump's axis is its `z`.
    pub frame: Frame,
    /// Every gap the element fills, one per crossing.
    pub gaps: Vec<usize>,
}

impl GapBody {
    /// The element that fills `gaps`, with the frame of the surface in front of
    /// the first one: the origin is the vertex of the face the light enters by.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if `gaps` is empty or names no row.
    pub fn at_entrance(system: &ResolvedSystem, gaps: &[usize]) -> Result<Self> {
        let first = gaps
            .first()
            .and_then(|&gap| system.surfaces().get(gap))
            .ok_or_else(|| GainError::InvalidParameter("a pumped element needs a gap of the system".into()))?;
        Ok(Self {
            frame: *first.frame(),
            gaps: gaps.to_vec(),
        })
    }
}

/// The row whose `medium_after` the light in `gap` is in, `None` for the object
/// space. A mirror keeps the light in the medium in front of it, and its own row
/// may name what is behind it.
pub(crate) fn medium_row(system: &ResolvedSystem, gap: usize) -> Option<usize> {
    (0..=gap).rev().find(|&row| !system.surfaces()[row].is_reflective())
}

/// The pumped gaps of one resolved system at one operating point.
#[derive(Debug, Clone)]
pub struct SystemGain {
    gaps: Vec<Option<usize>>,
    elements: Vec<PlacedGain>,
}

impl SystemGain {
    /// No pumped gap in `system` yet.
    #[must_use]
    pub fn new(system: &ResolvedSystem) -> Self {
        Self {
            gaps: vec![None; system.len()],
            elements: Vec::new(),
        }
    }

    /// Fills `gaps` with a pumped medium.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if the list is empty, names a gap the
    /// system does not have, or names one that is already pumped.
    pub fn fill(mut self, medium: PlacedGain, gaps: &[usize]) -> Result<Self> {
        let element = self.elements.len();
        if gaps.is_empty() {
            return Err(GainError::InvalidParameter(format!("'{}' has no gaps", medium.name)).into());
        }
        for &gap in gaps {
            let slot = self
                .gaps
                .get_mut(gap)
                .ok_or_else(|| GainError::InvalidParameter(format!("'{}': there is no gap {gap}", medium.name)))?;
            if let Some(other) = *slot {
                let other = self.elements.get(other).map_or(&medium.name, |e| &e.name);
                return Err(GainError::InvalidParameter(format!(
                    "gap {gap} belongs to both '{other}' and '{}'",
                    medium.name
                ))
                .into());
            }
            *slot = Some(element);
        }
        self.elements.push(medium);
        Ok(self)
    }

    /// Pumps the elements of `bodies` that `scenario` names.
    ///
    /// # Errors
    /// [`GainError::Unknown`] if the scenario names an element that is not in
    /// `bodies`, and as [`Self::fill`].
    pub fn from_scenario(
        system: &ResolvedSystem,
        scenario: &Scenario,
        bodies: &BTreeMap<String, GapBody>,
    ) -> Result<Self> {
        let mut gain = Self::new(system);
        for (name, medium) in scenario.iter() {
            let body = bodies.get(name).ok_or_else(|| unknown_element(name, bodies.keys()))?;
            gain = gain.fill(PlacedGain::new(name, medium.clone(), body.frame), &body.gaps)?;
        }
        Ok(gain)
    }

    /// The pumped elements.
    #[must_use]
    pub fn elements(&self) -> &[PlacedGain] {
        &self.elements
    }

    /// The element in `gap`, as an index into [`Self::elements`].
    #[must_use]
    pub fn element_in(&self, gap: usize) -> Option<usize> {
        self.gaps.get(gap).copied().flatten()
    }

    /// The straight pass between two global points in `gap`, in a host of
    /// extinction coefficient `k`; `None` when the gap is not pumped.
    ///
    /// # Errors
    /// As [`PlacedGain::pass`].
    pub fn pass(&self, gap: usize, from: &Vec3, to: &Vec3, wavelength_nm: f64, k: f64) -> Result<Option<Pass>> {
        let Some(element) = self.element_in(gap).and_then(|e| self.elements.get(e)) else {
            return Ok(None);
        };
        Ok(Some(element.pass(from, to, wavelength_nm, k)?))
    }

    /// Checks that this was made for a system of the same length.
    pub(crate) fn check(&self, system: &ResolvedSystem) -> Result<()> {
        if self.gaps.len() == system.len() {
            return Ok(());
        }
        Err(GainError::InvalidParameter(format!(
            "the gain was set up for {} surfaces, the system has {}",
            self.gaps.len(),
            system.len()
        ))
        .into())
    }
}

/// One crossing of a pumped element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GainPass {
    /// The surface the crossing started from.
    pub gap: usize,
    /// The element, as an index into [`SystemGain::elements`].
    pub element: usize,
    /// Start in global coordinates.
    pub from: Vec3,
    /// End in global coordinates.
    pub to: Vec3,
    /// Energy entering the medium.
    pub energy: f64,
    /// The gain and loss of the pass.
    pub pass: Pass,
    /// Energy leaving the medium, and what was exchanged with it.
    pub booked: Booked,
}

/// A trace through a system with pumped gaps.
///
/// The energy ledger along the ray is `launched + gained = absorbed + what the
/// surfaces took + exit energy`.
#[derive(Debug, Clone)]
pub struct GainTrace<T = TraceResult> {
    /// The trace. Its energies, throughput and fields include the gain.
    pub trace: T,
    /// Every crossing of a pumped element, in order.
    pub passes: Vec<GainPass>,
    /// Energy the ray took from pumped elements.
    pub gained: f64,
    /// Energy the hosts of the pumped elements took from the ray, and in a system
    /// with bulk absorption all other media as well.
    pub absorbed: f64,
}

impl<T> GainTrace<T> {
    /// Product of the factors of all passes.
    #[must_use]
    pub fn factor(&self) -> f64 {
        self.passes.iter().map(|p| p.pass.factor()).product()
    }
}

/// Follows a ray from hit to hit and applies the gain of the gaps in between.
struct GainWalk<'a> {
    system: &'a ResolvedSystem,
    gain: &'a SystemGain,
    wavelength_nm: f64,
    /// The last hit; `None` in front of the first surface.
    last: Option<(usize, Vec3)>,
    /// The element the ray is in.
    element: Option<usize>,
    /// The row whose `medium_after` the ray is in; `None` for the object space.
    medium: Option<usize>,
    /// The ray came straight on through a plane inside its element, so the
    /// crossing goes on.
    continued: bool,
    /// Only write the crossings down, and leave the energy alone.
    paths_only: bool,
    passes: Vec<GainPass>,
    /// Energy the media outside the pumped elements took.
    absorbed: f64,
}

impl<'a> GainWalk<'a> {
    fn new(system: &'a ResolvedSystem, gain: &'a SystemGain, wavelength_nm: f64) -> Result<Self> {
        gain.check(system)?;
        for element in &gain.elements {
            element.medium.require_small_signal(&element.name)?;
        }
        Self::paths(system, gain, wavelength_nm).map(|walk| Self {
            paths_only: false,
            ..walk
        })
    }

    /// A walk that finds the crossings of any medium and changes nothing.
    fn paths(system: &'a ResolvedSystem, gain: &'a SystemGain, wavelength_nm: f64) -> Result<Self> {
        gain.check(system)?;
        Ok(Self {
            system,
            gain,
            wavelength_nm,
            last: None,
            element: None,
            medium: None,
            continued: false,
            paths_only: true,
            passes: Vec::new(),
            absorbed: 0.0,
        })
    }

    fn material(&self, medium: Option<usize>) -> &'a Arc<dyn Material> {
        medium.map_or(self.system.object(), |row| &self.system.surfaces()[row].medium_after)
    }

    fn index_in(&self, medium: Option<usize>) -> Index {
        self.material(medium).nk(self.wavelength_nm)
    }

    fn unsupported<T>(&self, element: usize, what: &str) -> Result<T> {
        let name = &self.gain.elements[element].name;
        Err(GainError::Unsupported(format!("the pumped element '{name}' {what}")).into())
    }

    /// The run to row `index`, met at `point`.
    fn run(&self, index: usize, point: Vec3, segment_mm: f64, energy: f64) -> Result<Option<GainPass>> {
        let Some((gap, from)) = self.last else {
            return Ok(None);
        };
        for skipped in gap + 1..index {
            let other = self.gain.element_in(skipped);
            if other != self.element
                && let Some(element) = self.element.or(other)
            {
                return self.unsupported(element, "is bounded by a reference plane that the ray does not meet");
            }
        }
        let Some(element) = self.element else {
            return Ok(None);
        };
        let is_gradient = |row: usize| self.system.surfaces()[row].medium_after.gradient().is_some();
        if is_gradient(gap) || self.medium.is_some_and(is_gradient) {
            return self.unsupported(element, "has a gradient index; its bent rays are not followed");
        }
        if segment_mm < 0.0 {
            return self.unsupported(element, "fills a gap that runs against the light");
        }
        let placed = &self.gain.elements[element];
        let mut pass = if self.paths_only {
            Pass::default()
        } else {
            let k = self
                .system
                .host_extinction(self.material(self.medium), self.wavelength_nm);
            placed.pass(&from, &point, self.wavelength_nm, k)?
        };
        if self.continued && placed.medium.counts_passes() {
            pass.gain = 0.0;
        }
        let booked = pass.apply(energy);
        if !booked.energy.is_finite() {
            return Err(GainError::Diverges("the energy of a ray is no longer a finite number".into()).into());
        }
        Ok(Some(GainPass {
            gap,
            element,
            from,
            to: point,
            energy,
            pass,
            booked,
        }))
    }
}

impl Bulk for GainWalk<'_> {
    fn cross(
        &mut self,
        index: usize,
        point: &Vec3,
        segment_mm: f64,
        kind: Option<BranchKind>,
        energy: f64,
    ) -> Result<f64> {
        let pass = self.run(index, *point, segment_mm, energy)?;
        self.passes.extend(pass);
        let factor = pass.map_or_else(
            || {
                let alpha = self
                    .system
                    .absorbed_per_mm(self.material(self.medium), self.wavelength_nm);
                let booked = absorption(alpha * segment_mm).apply(energy);
                self.absorbed += booked.absorbed - booked.gained;
                absorption(alpha * segment_mm).factor()
            },
            |p| p.pass.factor(),
        );

        // Total reflection where the design expected refraction keeps the light
        // in the medium it was in.
        let stays = kind == Some(BranchKind::TotalInternalReflection)
            && self.index_in(self.medium) != self.index_in(Some(index));
        if !stays {
            let next = self.gain.element_in(index);
            self.continued = next.is_some() && next == self.element && kind == Some(BranchKind::Transmitted);
            self.element = next;
        } else {
            self.continued = false;
        }
        if kind.is_some_and(|kind| kind.crosses()) {
            self.medium = Some(index);
        }
        self.last = Some((index, *point));
        Ok(factor)
    }
}

/// A pass that only absorbs, with `loss = ∫α ds`.
fn absorption(loss: f64) -> Pass {
    Pass {
        loss,
        ..Pass::default()
    }
}

/// The gain and the absorption for ways that do not follow the order of the
/// system, such as a ghost's: light may run through a gap in either direction and
/// as often as it likes, and every crossing counts.
pub(crate) struct WayGain<'a> {
    gain: Cow<'a, SystemGain>,
    wavelength_nm: f64,
    /// Whether media that are not pumped absorb.
    absorbs: bool,
}

impl<'a> WayGain<'a> {
    /// `None` for a system whose media do nothing to the light.
    pub(crate) fn of(
        system: &ResolvedSystem,
        gain: Option<&'a SystemGain>,
        wavelength_nm: f64,
    ) -> Result<Option<Self>> {
        match gain {
            Some(gain) => Self::new(system, gain, wavelength_nm).map(Some),
            None => Ok(system.bulk_absorption().then(|| Self {
                gain: Cow::Owned(SystemGain::new(system)),
                wavelength_nm,
                absorbs: true,
            })),
        }
    }

    /// Refuses what [`GainWalk`] refuses, for every pumped gap at once.
    pub(crate) fn new(system: &ResolvedSystem, gain: &'a SystemGain, wavelength_nm: f64) -> Result<Self> {
        gain.check(system)?;
        for element in &gain.elements {
            element.medium.require_small_signal(&element.name)?;
        }
        let rows = system.surfaces();
        for (gap, element) in gain.gaps.iter().enumerate() {
            let Some(element) = element else { continue };
            let is_gradient = |row: usize| rows[row].medium_after.gradient().is_some();
            let what = if is_gradient(gap) || medium_row(system, gap).is_some_and(is_gradient) {
                "has a gradient index; its bent rays are not followed"
            } else if rows[gap].light_distance_mm < 0.0 {
                "fills a gap that runs against the light"
            } else {
                continue;
            };
            let name = &gain.elements[*element].name;
            return Err(GainError::Unsupported(format!("the pumped element '{name}' {what}")).into());
        }
        Ok(Self {
            gain: Cow::Borrowed(gain),
            wavelength_nm,
            absorbs: system.bulk_absorption(),
        })
    }

    /// The factor of a straight run through `gap`, whose medium has the
    /// extinction coefficient `k`. `continued` says that the light came straight
    /// on from the gap `before`; within one element that is one pass.
    pub(crate) fn run(
        &self,
        gap: usize,
        before: Option<usize>,
        (from, to): (&Vec3, &Vec3),
        k: f64,
        continued: bool,
    ) -> Result<f64> {
        let Some(element) = self.gain.element_in(gap) else {
            return Ok(self.passive(from, to, k));
        };
        let same = before.and_then(|gap| self.gain.element_in(gap)) == Some(element);
        self.factor(element, from, to, k, continued && same)
    }

    /// The factor of a straight run through a medium that is not pumped.
    fn passive(&self, from: &Vec3, to: &Vec3, k: f64) -> f64 {
        if !self.absorbs {
            return 1.0;
        }
        absorption(HostLoss::Material.per_mm(k, self.wavelength_nm) * (to - from).norm()).factor()
    }

    fn factor(&self, element: usize, from: &Vec3, to: &Vec3, k: f64, continued: bool) -> Result<f64> {
        let placed = &self.gain.elements[element];
        let mut pass = placed.pass(from, to, self.wavelength_nm, k)?;
        if continued && placed.medium.counts_passes() {
            pass.gain = 0.0;
        }
        Ok(pass.factor())
    }

    /// The way whose steps the light reaches through `gaps`, each with the
    /// extinction coefficient of its medium. `None` is the object space.
    pub(crate) fn way(&self, gaps: impl Iterator<Item = (Option<usize>, f64)>) -> Way<'_> {
        Way {
            gain: self,
            steps: gaps
                .map(|(gap, k)| (gap.and_then(|gap| self.gain.element_in(gap)), k))
                .collect(),
        }
    }
}

/// The elements a way runs through.
pub(crate) struct Way<'a> {
    gain: &'a WayGain<'a>,
    /// For every step the element the light arrives through, and the extinction
    /// coefficient there.
    steps: Vec<(Option<usize>, f64)>,
}

impl Way<'_> {
    /// Starts a ray along the way.
    pub(crate) fn start(&self) -> WayWalk<'_> {
        WayWalk {
            way: self,
            last: None,
            straight: false,
            factor: 1.0,
        }
    }
}

/// One ray on its [`Way`].
pub(crate) struct WayWalk<'a> {
    way: &'a Way<'a>,
    /// The last step it met, and where.
    last: Option<(usize, Vec3)>,
    /// Whether it went straight on there.
    straight: bool,
    factor: f64,
}

impl WayWalk<'_> {
    /// Arrives at `step`, and returns the product of all factors so far.
    pub(crate) fn arrive(&mut self, step: usize, point: Vec3) -> Result<f64> {
        let steps = &self.way.steps;
        if let Some((last, from)) = self.last {
            let (element, k) = steps[step];
            // Steps in between are planes the ray ran past.
            if let Some(other) = steps[last + 1..step].iter().find(|s| s.0 != element) {
                let elements = &self.way.gain.gain.elements;
                let name = element.or(other.0).map_or("", |e| &elements[e].name);
                return Err(GainError::Unsupported(format!(
                    "the pumped element '{name}' is bounded by a reference plane that the ray does not meet"
                ))
                .into());
            }
            if let Some(element) = element {
                let continued = self.straight && steps[last].0 == Some(element);
                self.factor *= self.way.gain.factor(element, &from, &point, k, continued)?;
                if !self.factor.is_finite() {
                    return Err(GainError::Diverges("the energy of a ray is no longer a finite number".into()).into());
                }
            } else {
                self.factor *= self.way.gain.passive(&from, &point, k);
            }
        }
        self.last = Some((step, point));
        Ok(self.factor)
    }

    /// Leaves the step it arrived at last.
    pub(crate) fn leave(&mut self, kind: BranchKind) {
        self.straight = kind == BranchKind::Transmitted;
    }
}

fn finish<T>(trace: T, walk: GainWalk<'_>) -> GainTrace<T> {
    let absorbed: f64 = walk.passes.iter().map(|p| p.booked.absorbed).sum();
    GainTrace {
        trace,
        gained: walk.passes.iter().map(|p| p.booked.gained).sum(),
        absorbed: absorbed + walk.absorbed,
        passes: walk.passes,
    }
}

/// [`trace`](crate::trace::trace) with the gain of the pumped gaps.
///
/// # Errors
/// As [`trace`](crate::trace::trace), and [`SeqError::Gain`](crate::SeqError::Gain)
/// for what the [module](self) refuses.
pub fn trace_with_gain(system: &ResolvedSystem, ray: &Ray, gain: &SystemGain) -> Result<GainTrace> {
    scalar(system, ray, GainWalk::new(system, gain, ray.wavelength_nm)?)
}

/// The passive trace with the crossings of the pumped gaps written down.
pub(crate) fn scalar_paths(system: &ResolvedSystem, ray: &Ray, gain: &SystemGain) -> Result<GainTrace> {
    scalar(system, ray, GainWalk::paths(system, gain, ray.wavelength_nm)?)
}

fn scalar(system: &ResolvedSystem, ray: &Ray, mut walk: GainWalk<'_>) -> Result<GainTrace> {
    let indices = Indices::new(system, ray.wavelength_nm);
    let trace = trace_all_with(system, ray, &indices, &mut walk)?;
    Ok(finish(trace, walk))
}

/// [`trace_polarized_recording`](crate::trace_polarized_recording) with the gain
/// of the pumped gaps.
///
/// Gain does not depend on the polarization, so every field scales with the
/// square root of the factor and the state is the passive one. The energies in
/// [`GainTrace::passes`] are powers of the field.
///
/// # Errors
/// As [`trace_with_gain`].
pub fn trace_polarized_with_gain(
    system: &ResolvedSystem,
    ray: &Ray,
    input: &JonesVector,
    gain: &SystemGain,
) -> Result<GainTrace<PolarizedTrace>> {
    polarized(system, ray, input, GainWalk::new(system, gain, ray.wavelength_nm)?)
}

/// [`scalar_paths`] for light in one state of polarization.
pub(crate) fn polarized_paths(
    system: &ResolvedSystem,
    ray: &Ray,
    input: &JonesVector,
    gain: &SystemGain,
) -> Result<GainTrace<PolarizedTrace>> {
    polarized(system, ray, input, GainWalk::paths(system, gain, ray.wavelength_nm)?)
}

fn polarized(
    system: &ResolvedSystem,
    ray: &Ray,
    input: &JonesVector,
    mut walk: GainWalk<'_>,
) -> Result<GainTrace<PolarizedTrace>> {
    let trace = trace_polarized_with(system, ray, input, &mut walk)?;
    Ok(finish(trace, walk))
}

/// [`trace_differential`](crate::trace_differential) with the gain of the pumped
/// gaps.
///
/// The footprints are the passive ones: a gain that varies across the beam
/// changes the energy a ray stands for, not the area.
///
/// # Errors
/// As [`trace_differential`](crate::trace_differential) and [`trace_with_gain`].
pub fn trace_differential_with_gain(
    system: &ResolvedSystem,
    ray: &Ray,
    differential: RayDifferential,
    gain: &SystemGain,
) -> Result<GainTrace<DifferentialTraceResult>> {
    let indices = Indices::new(system, ray.wavelength_nm);
    let mut result = trace_with_differential(system, ray, differential, &indices)?;
    let pumped = trace_with_gain(system, ray, gain)?;
    result.trace = pumped.trace;
    Ok(GainTrace {
        trace: result,
        passes: pumped.passes,
        gained: pumped.gained,
        absorbed: pumped.absorbed,
    })
}
