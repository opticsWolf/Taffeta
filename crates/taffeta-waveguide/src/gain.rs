//! Laser gain in a scene: which faces bound a pumped element.
//!
//! The tracer knows the medium of a straight run from the surface it ends on
//! and the side it arrives on. A [`SceneGain`] therefore marks *sides of
//! surfaces*: every side that looks into a pumped body belongs to that body.
//! It is attached to one tracer with [`Tracer::with_gain`](crate::Tracer::with_gain),
//! so the scene stays the hardware and the operating point stays out of it.
//!
//! # What a run with gain does differently
//!
//! - Every run between two surfaces inside a pumped element multiplies the
//!   branch by the gain and by the host's loss. Fields scale with the square
//!   root, so the polarization state is untouched.
//! - The light taken from the medium is booked in
//!   [`TraceResult::gained`](crate::TraceResult::gained) and the host's loss in
//!   `absorbed`. The ledger closes as `input + gained = everything else`.
//! - A branch may grow. [`TraceConfig::max_depth`](crate::TraceConfig::max_depth)
//!   and [`TraceConfig::max_interactions`](crate::TraceConfig::max_interactions)
//!   then no longer drop a small rest. See *Convergence*.
//! - The eyebox look-ahead books a branch bound for an absorbing wall without
//!   tracing it. With gain such a branch is traced, because it may still be
//!   amplified on the way.
//!
//! Outside the pumped elements a medium absorbs only with
//! [`TraceConfig::with_bulk_absorption`](crate::TraceConfig::with_bulk_absorption).
//! That setting also gives a pumped element the bulk extinction of its host,
//! which for a catalogue glass is the measured one, unless the element states
//! its own loss.
//!
//! # The energy cutoff
//!
//! The cutoff looks at a branch *before* its next pass. A weak ghost that is
//! about to run back through a strong amplifier can be cut although it would
//! have mattered. What is cut is booked in `cutoff` as usual, at its weight
//! before the pass. [`SceneGain::with_cutoff_headroom`] lowers the cutoff by the
//! gain that is still to come.
//!
//! # Convergence
//!
//! A closed path whose round trip multiplies the light by one or more has no
//! finite answer. The tracer returns [`GainError::Diverges`] or
//! [`GainError::Unfinished`] instead of a number when
//!
//! - a branch reaches the depth limit, has crossed a pumped element since
//!   half-way there, and carries at least as much weight as it did then,
//!   sampling weights left out;
//! - in a deterministic trace, the light leaving pumped passes in the last
//!   quarter of the depth levels is not less than in the quarter before. This
//!   also catches several closed paths that only grow together;
//! - the interaction cap stops the trace with light still waiting.
//!
//! The first test cannot tell a resonator from a long path that is simply not
//! finished, so the message names both.
//!
//! Roulette follows one branch at a time and all but never walks a closed path
//! down to the depth limit, so its own tests see next to nothing. Every batch
//! under roulette therefore starts with a deterministic trace of its first,
//! middle and last ray, up to a fixed number of interactions, and stops with the
//! same error. A single [`Tracer::trace_one`](crate::Tracer::trace_one) has no
//! such probe, and neither does a closed path that only other rays reach.
//!
//! # Roulette needs a weight window
//!
//! Roulette picks a branch with probability `R` and does not change its weight;
//! the gain does. On a closed path with reflectance `R` and gain `G` per leg the
//! mean converges when `R·G < 1`, but the variance only when `R·G² < 1`. Between
//! the two the estimate is unbiased and its error bar is worthless. Use a
//! [weight window](crate::WeightWindowConfig), which splits a heavy branch, or a
//! deterministic trace there.

use std::collections::BTreeMap;

use taffeta_core::{Frame, Ray, Vec3};
use taffeta_gain::scenario::unknown_element;
use taffeta_gain::{GainError, Pass, PlacedGain, Scenario};

use crate::error::{Error, Result};
use crate::scene::Scene;

/// One side of a surface, in the sense of
/// [`Hit::front_face`](taffeta_core::Hit::front_face).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Side {
    /// The local −z side.
    Front,
    /// The local +z side.
    Back,
}

/// The place of an element that a scenario may pump.
#[derive(Debug, Clone)]
pub struct GainBody {
    /// The element's own frame. The pump's axis is its `z`.
    pub frame: Frame,
    /// Every side of a surface that looks into the element.
    pub sides: Vec<(usize, Side)>,
}

impl GainBody {
    /// The element whose material is called `material`: every side of a surface
    /// of `scene` that has it.
    ///
    /// Two elements of the same material cannot be told apart this way. List
    /// their sides instead.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if no side has that material.
    pub fn of_material(scene: &Scene, material: &str, frame: Frame) -> Result<Self> {
        let mut sides = Vec::new();
        for (id, surface) in scene.surfaces().iter().enumerate() {
            for (side, medium) in [(Side::Front, &surface.front), (Side::Back, &surface.back)] {
                if medium.name() == material {
                    sides.push((id, side));
                }
            }
        }
        if sides.is_empty() {
            return Err(GainError::InvalidParameter(format!("no surface borders on '{material}'")).into());
        }
        Ok(Self { frame, sides })
    }
}

/// The pumped elements of one scene at one operating point.
#[derive(Debug, Clone)]
pub struct SceneGain {
    /// The element on the front and on the back of every surface.
    sides: Vec<[Option<usize>; 2]>,
    elements: Vec<PlacedGain>,
    headroom: f64,
}

impl SceneGain {
    /// No pumped element in `scene` yet.
    #[must_use]
    pub fn new(scene: &Scene) -> Self {
        Self {
            sides: vec![[None; 2]; scene.len()],
            elements: Vec::new(),
            headroom: 1.0,
        }
    }

    /// Fills the space behind `sides` with a pumped medium.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if the list is empty, names a surface that
    /// is not in the scene, or names a side that is already pumped.
    /// [`GainError::Unsupported`] for a medium that saturates: its gain depends
    /// on the light level, which one ray does not know.
    pub fn fill(mut self, medium: PlacedGain, sides: &[(usize, Side)]) -> Result<Self> {
        let element = self.elements.len();
        medium.medium.require_small_signal(&medium.name)?;
        if sides.is_empty() {
            return Err(GainError::InvalidParameter(format!("'{}' has no faces", medium.name)).into());
        }
        for &(id, side) in sides {
            let slot = self
                .sides
                .get_mut(id)
                .ok_or_else(|| GainError::InvalidParameter(format!("'{}': no surface with id {id}", medium.name)))?;
            let slot = &mut slot[side as usize];
            if let Some(other) = *slot {
                let other = self.elements.get(other).map_or(&medium.name, |e| &e.name);
                return Err(GainError::InvalidParameter(format!(
                    "the {side:?} side of surface {id} belongs to both '{other}' and '{}'",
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
    pub fn from_scenario(scene: &Scene, scenario: &Scenario, bodies: &BTreeMap<String, GainBody>) -> Result<Self> {
        let mut gain = Self::new(scene);
        for (name, medium) in scenario.iter() {
            let body = bodies.get(name).ok_or_else(|| unknown_element(name, bodies.keys()))?;
            gain = gain.fill(PlacedGain::new(name, medium.clone(), body.frame), &body.sides)?;
        }
        Ok(gain)
    }

    /// Divides the energy cutoff by `factor`, the largest gain a weak branch may
    /// still pick up. The default is 1.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if `factor` is below 1 or not finite.
    pub fn with_cutoff_headroom(mut self, factor: f64) -> Result<Self> {
        if !(factor.is_finite() && factor >= 1.0) {
            return Err(
                GainError::InvalidParameter(format!("the cutoff headroom must be at least 1, got {factor}")).into(),
            );
        }
        self.headroom = factor;
        Ok(self)
    }

    /// The factor the energy cutoff is divided by.
    #[must_use]
    pub fn cutoff_headroom(&self) -> f64 {
        self.headroom
    }

    /// The pumped elements.
    #[must_use]
    pub fn elements(&self) -> &[PlacedGain] {
        &self.elements
    }

    /// The pass that ends on `surface`, arriving on its front if `front_face`,
    /// or `None` when that side is not pumped.
    ///
    /// # Errors
    /// As [`PlacedGain::pass`].
    pub fn pass(
        &self,
        surface: usize,
        front_face: bool,
        from: &Vec3,
        to: &Vec3,
        wavelength_nm: f64,
        k: f64,
    ) -> Result<Option<Pass>> {
        let Some(element) = self.element(surface, front_face) else {
            return Ok(None);
        };
        Ok(Some(element.pass(from, to, wavelength_nm, k)?))
    }

    fn element(&self, surface: usize, front_face: bool) -> Option<&PlacedGain> {
        let slot = self.sides.get(surface)?[usize::from(!front_face)]?;
        self.elements.get(slot)
    }

    /// Checks that this was made for a scene of the same size.
    pub(crate) fn check(&self, scene: &Scene) -> Result<()> {
        if self.sides.len() == scene.len() {
            Ok(())
        } else {
            Err(Error::ShapeMismatch(format!(
                "the gain was set up for {} surfaces, the scene has {}",
                self.sides.len(),
                scene.len()
            )))
        }
    }

    /// Refuses a ray that left the scene from inside a pumped element: its faces
    /// do not close it, so its last run has no length.
    #[cold]
    pub(crate) fn check_closed(&self, scene: &Scene, from: Option<usize>, ray: &Ray) -> Result<()> {
        let Some((id, surface)) = from.and_then(|id| Some((id, &scene.surface(id)?.surface))) else {
            return Ok(());
        };
        let point = surface.frame.to_local_point(ray.origin);
        let direction = surface.frame.to_local_direction(ray.direction);
        let (sx, sy) = surface.geometry.sag_gradient(point.x, point.y).unwrap_or((0.0, 0.0));
        // The light is now on the back side if it moves along the +z normal.
        let on_back = direction.z - sx * direction.x - sy * direction.y > 0.0;
        match self.element(id, !on_back) {
            Some(element) => Err(GainError::InvalidParameter(format!(
                "a ray left the scene from inside the pumped element '{}'; its faces do not close it",
                element.name
            ))
            .into()),
            None => Ok(()),
        }
    }
}

/// The weight a branch has collected, sampling corrections left out.
///
/// One entry per launched wavelength; a plain ray has one.
#[derive(Debug, Clone, Copy)]
struct PathGrowth<const N: usize> {
    weight: [f64; N],
    /// The weight half-way to the depth limit.
    half_way: [f64; N],
    /// Whether the path has crossed a pumped element since half-way.
    pumped: bool,
}

impl<const N: usize> PathGrowth<N> {
    const ROOT: Self = Self {
        weight: [1.0; N],
        half_way: [1.0; N],
        pumped: false,
    };

    /// Whether some wavelength has not lost weight since half-way.
    fn persists(&self) -> bool {
        self.pumped
            && self
                .weight
                .iter()
                .zip(&self.half_way)
                .any(|(&now, &then)| now > 0.0 && now >= then * (1.0 - 1e-9))
    }
}

/// Watches a trace with gain for light that does not die out.
///
/// It mirrors the tracer's pending stack instead of adding a field to it, so a
/// passive trace carries nothing. A child is recognised by its direction and
/// its wavelength slot.
#[derive(Debug)]
pub(crate) struct Growth<const N: usize> {
    waiting: Vec<PathGrowth<N>>,
    fresh: Vec<(Vec3, usize, PathGrowth<N>)>,
    current: PathGrowth<N>,
    depth: usize,
    /// Light that left a pumped pass at each depth. Light trapped in a passive
    /// part does not count: it cannot grow.
    levels: Vec<f64>,
    /// Light dropped at the depth limit.
    at_limit: f64,
    /// Light dropped at the interaction cap.
    at_cap: f64,
    pumped: bool,
}

impl<const N: usize> Growth<N> {
    pub(crate) fn new() -> Self {
        Self {
            waiting: Vec::new(),
            fresh: Vec::new(),
            current: PathGrowth::ROOT,
            depth: 0,
            levels: Vec::new(),
            at_limit: 0.0,
            at_cap: 0.0,
            pumped: false,
        }
    }

    fn lookup(&self, (direction, slot): (Vec3, usize)) -> PathGrowth<N> {
        self.fresh
            .iter()
            .find(|(d, s, _)| *d == direction && *s == slot)
            .map_or(PathGrowth::ROOT, |(_, _, path)| *path)
    }

    /// Follows the tracer to the branch `item` it has just taken off `pending`.
    pub(crate) fn enter<P>(
        &mut self,
        pending: &[P],
        key: impl Fn(&P) -> (Vec3, usize),
        item: &P,
        (depth, max_depth): (u32, u32),
    ) {
        for branch in pending.iter().skip(self.waiting.len()) {
            let path = self.lookup(key(branch));
            self.waiting.push(path);
        }
        self.current = if self.waiting.len() > pending.len() {
            self.waiting.pop().unwrap_or(PathGrowth::ROOT)
        } else {
            self.lookup(key(item))
        };
        self.fresh.clear();
        if depth == max_depth.div_ceil(2) {
            self.current.half_way = self.current.weight;
            self.current.pumped = false;
        }
        self.depth = depth as usize;
        if self.levels.len() <= self.depth {
            self.levels.resize(self.depth + 1, 0.0);
        }
    }

    /// The current branch crossed a pumped element or, if not `pumped`, a medium
    /// that absorbs.
    ///
    /// # Errors
    /// [`GainError::Diverges`] when the light has outgrown an `f64`.
    pub(crate) fn crossed(&mut self, slot: usize, factor: f64, energy: f64, pumped: bool) -> Result<()> {
        self.current.weight[slot] *= factor;
        if !pumped {
            return Ok(());
        }
        self.current.pumped = true;
        self.pumped = true;
        self.levels[self.depth] += energy;
        if energy.is_finite() {
            Ok(())
        } else {
            Err(GainError::Diverges("the energy of a branch is no longer a finite number".into()).into())
        }
    }

    /// The current branch has a child that keeps `share[k]` of slot `k`.
    pub(crate) fn branch(&mut self, direction: Vec3, slot: usize, share: [f64; N]) {
        let mut path = self.current;
        for (weight, share) in path.weight.iter_mut().zip(share) {
            *weight *= share;
        }
        self.fresh.push((direction, slot, path));
    }

    /// The tracer drops the current branch at the depth limit or, if `capped`,
    /// at the interaction cap.
    ///
    /// # Errors
    /// [`GainError::Diverges`] when the branch has not lost weight.
    pub(crate) fn dropped(&mut self, energy: f64, capped: bool, max_depth: u32) -> Result<()> {
        if capped {
            self.at_cap += energy;
            return Ok(());
        }
        self.at_limit += energy;
        if energy > 0.0 && self.current.persists() {
            return Err(diverges(max_depth));
        }
        Ok(())
    }

    /// Judges the whole trace.
    ///
    /// # Errors
    /// [`GainError::Diverges`] as the [module](self) says.
    pub(crate) fn finish(&self, deterministic: bool, max_depth: u32) -> Result<()> {
        if !self.pumped {
            return Ok(());
        }
        if self.at_cap > 0.0 {
            return Err(GainError::Unfinished(format!(
                "the interaction cap stopped the trace with energy {:e} still waiting, which may yet grow; raise \
                 max_interactions or the energy cutoff",
                self.at_cap
            ))
            .into());
        }
        // Whole multiples of four levels, so that a round trip of one, two or
        // four runs weighs the same in both windows.
        let window = self.levels.len() / 16 * 4;
        if deterministic && self.at_limit > 0.0 && window > 0 {
            let end = self.levels.len();
            let last: f64 = self.levels[end - window..].iter().sum();
            let before: f64 = self.levels[end - 2 * window..end - window].iter().sum();
            if last > 0.0 && last >= before * (1.0 - 1e-9) {
                return Err(diverges(max_depth));
            }
        }
        Ok(())
    }
}

#[cold]
fn diverges(max_depth: u32) -> Error {
    GainError::Diverges(format!(
        "the light had not decayed at the depth limit of {max_depth}. Either a closed path has a round-trip gain of \
         one or more, or the path is longer than max_depth"
    ))
    .into()
}
