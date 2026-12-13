//! Frozen continuation scores for eyebox roulette.
//!
//! A score estimates the root-mean-square return per unit branch power.
//! The draw uses it only to choose a probability. The sample is always weighted
//! by the reciprocal of the probability actually used.

use std::collections::BTreeMap;

use taffeta_core::Vec3;
use taffeta_core::interaction::BranchKind;

const ANGLES: usize = 8;
const KINDS: usize = 4;
const STRIDE: usize = 2 * ANGLES * KINDS;
const NO_LINK: usize = usize::MAX;
const MIN_PILOT_SAMPLES: u32 = 4;
const LEARNED_MIX: f64 = 0.2;
const FLOOR_MIX: f64 = 0.001;
const BASELINE_MIX: f64 = 1.0 - LEARNED_MIX - FLOOR_MIX;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct HitKey {
    surface: usize,
    angle: usize,
}

impl HitKey {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn new(surface: usize, front_face: bool, cosine: f64) -> Self {
        let cosine = (cosine.abs().min(1.0) * 8.0) as usize;
        let angle = usize::from(front_face) * ANGLES + cosine.min(ANGLES - 1);
        Self { surface, angle }
    }

    pub(crate) fn of(surface: usize, front_face: bool, direction: &Vec3, normal: &Vec3) -> Self {
        Self::new(surface, front_face, direction.dot(normal))
    }

    fn dense_index(self, kind: BranchKind) -> Option<usize> {
        let channel = match kind {
            BranchKind::Refracted => 0,
            BranchKind::Reflected => 1,
            BranchKind::TotalInternalReflection => 2,
            BranchKind::Transmitted => 3,
            BranchKind::Diffracted { .. } => return None,
        };
        Some(self.surface * STRIDE + self.angle * KINDS + channel)
    }
}

/// A reusable, frozen table of eyebox continuation scores.
///
/// The dense part costs 256 bytes per surface. Diffraction orders use sparse
/// entries, keyed by side and order. Each side of a surface has eight equal
/// bins in absolute incidence cosine.
#[derive(Debug, Clone)]
pub struct RouletteGuide {
    dense: Vec<f32>,
    orders: BTreeMap<(HitKey, bool, i32), f32>,
    /// Mean eyebox return per unit branch power (`E[delivered / power]`) for
    /// ADRRS weight windows. Populated by [`Pilot::freeze`]; falls back to
    /// [`Self::dense`] / [`Self::orders`] when entries were set manually via
    /// [`Self::set_score`].
    mean_dense: Vec<f32>,
    mean_orders: BTreeMap<(HitKey, bool, i32), f32>,
    /// Mean eyebox power per unit input power observed during pilot training.
    launch_return: Option<f64>,
}

impl RouletteGuide {
    /// An empty table for a scene with `surfaces` surface IDs.
    #[must_use]
    pub fn new(surfaces: usize) -> Self {
        Self {
            dense: vec![f32::NAN; surfaces * STRIDE],
            orders: BTreeMap::new(),
            mean_dense: vec![f32::NAN; surfaces * STRIDE],
            mean_orders: BTreeMap::new(),
            launch_return: None,
        }
    }

    /// Sets a continuation score for the given incidence cosine. Scores must
    /// be finite and nonnegative. Invalid scores are treated as unknown.
    pub fn set_score(&mut self, surface: usize, kind: BranchKind, front_face: bool, cosine: f64, score: f32) {
        if surface < self.dense.len() / STRIDE {
            self.insert(HitKey::new(surface, front_face, cosine), kind, score);
        }
    }

    fn insert(&mut self, hit: HitKey, kind: BranchKind, score: f32) {
        if let Some(index) = hit.dense_index(kind) {
            if let Some(cell) = self.dense.get_mut(index) {
                *cell = score;
            }
            if let Some(cell) = self.mean_dense.get_mut(index) {
                *cell = score;
            }
        } else if let BranchKind::Diffracted { order, .. } = kind {
            self.orders.insert((hit, kind.crosses(), order), score);
            self.mean_orders.insert((hit, kind.crosses(), order), score);
        }
    }

    /// Mean eyebox return per unit branch power (`E[delivered / power]`) at
    /// `(surface, kind, front_face, cosine)`, or `None` if unknown.
    #[must_use]
    pub fn expected_return(&self, surface: usize, kind: BranchKind, front_face: bool, cosine: f64) -> Option<f64> {
        let hit = HitKey::new(surface, front_face, cosine);
        let value = if let Some(index) = hit.dense_index(kind) {
            *self.mean_dense.get(index)?
        } else if let BranchKind::Diffracted { order, .. } = kind {
            *self.mean_orders.get(&(hit, kind.crosses(), order))?
        } else {
            return None;
        };
        (value.is_finite() && value >= 0.0).then(|| f64::from(value))
    }

    /// Mean eyebox power per unit input power observed during pilot training,
    /// if trained with at least one ray.
    #[must_use]
    pub fn launch_return(&self) -> Option<f64> {
        self.launch_return
    }

    fn score(&self, hit: HitKey, kind: BranchKind) -> Option<f64> {
        let score = if let Some(index) = hit.dense_index(kind) {
            *self.dense.get(index)?
        } else if let BranchKind::Diffracted { order, .. } = kind {
            *self.orders.get(&(hit, kind.crosses(), order))?
        } else {
            return None;
        };
        (score.is_finite() && score >= 0.0).then(|| f64::from(score))
    }

    /// Mixes the ordinary drawable-power proposal, a learned proposal, and a
    /// small uniform component over branches with positive power.
    pub(crate) fn pick(
        &self,
        hit: impl FnOnce() -> HitKey,
        u: f64,
        mut choices: impl Iterator<Item = (usize, BranchKind, f64)> + Clone,
    ) -> Option<(usize, f64)> {
        let first = choices.next()?;
        if choices.clone().next().is_none() {
            return Some((first.0, 1.0));
        }
        let choices = std::iter::once(first).chain(choices);
        let hit = hit();
        let mut total = 0.0;
        let mut known_power = 0.0;
        let mut known_score = 0.0;
        let mut count = 0_u32;
        let mut last = 0;
        for (index, kind, power) in choices.clone() {
            total += power;
            if let Some(score) = self.score(hit, kind) {
                known_power += power;
                known_score += power * score;
            }
            count += 1;
            last = index;
        }
        let average = known_score / known_power;
        let has_learned = average > 0.0 && average.is_finite();
        let floor = if has_learned { FLOOR_MIX / f64::from(count) } else { 0.0 };
        let mut lower = 0.0;
        for (index, kind, power) in choices {
            let baseline = power / total;
            let probability = if has_learned {
                let learned = baseline * (self.score(hit, kind).unwrap_or(average) / average);
                BASELINE_MIX * baseline + LEARNED_MIX * learned + floor
            } else {
                baseline
            };
            let upper = if index == last { 1.0 } else { lower + probability };
            if u < upper {
                return Some((index, upper - lower));
            }
            lower = upper;
        }
        None
    }
}

/// A node in a pilot ray's tree of sampled decisions. Split branches inherit
/// their parent's link and contribute to it too.
struct Decision {
    parent: usize,
    hit: HitKey,
    kind: BranchKind,
    power: f64,
    delivered: f64,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Sample {
    link: usize,
}

impl Sample {
    pub(crate) const ROOT: Self = Self { link: NO_LINK };
}

/// Temporary scores and one ray's reusable history. Returns are propagated
/// once from leaves to root, in reverse creation order.
pub(crate) struct Pilot {
    dense: Vec<ReturnMoment>,
    orders: BTreeMap<(HitKey, bool, i32), ReturnMoment>,
    path: Vec<Decision>,
    total_delivered: f64,
    total_input: f64,
    ray_delivered: f64,
}

#[derive(Clone, Default)]
struct ReturnMoment {
    sum: f64,
    squared_sum: f64,
    count: u32,
}

impl ReturnMoment {
    #[allow(clippy::cast_possible_truncation)]
    fn score(&self) -> f32 {
        if self.count < MIN_PILOT_SAMPLES {
            return f32::NAN;
        }
        (self.squared_sum / f64::from(self.count)).sqrt() as f32
    }

    #[allow(clippy::cast_possible_truncation)]
    fn mean(&self) -> f32 {
        if self.count < MIN_PILOT_SAMPLES {
            return f32::NAN;
        }
        (self.sum / f64::from(self.count)) as f32
    }
}

impl Pilot {
    pub(crate) fn new(surfaces: usize) -> Self {
        Self {
            dense: vec![ReturnMoment::default(); surfaces * STRIDE],
            orders: BTreeMap::new(),
            path: Vec::new(),
            total_delivered: 0.0,
            total_input: 0.0,
            ray_delivered: 0.0,
        }
    }

    fn choose(&mut self, hit: HitKey, kind: BranchKind, sample: Sample, power: f64) -> usize {
        let link = self.path.len();
        self.path.push(Decision {
            parent: sample.link,
            hit,
            kind,
            power,
            delivered: 0.0,
        });
        link
    }

    pub(crate) fn finish_ray_with_input(&mut self, input_energy: f64) {
        self.total_input += input_energy;
        self.total_delivered += self.ray_delivered;
        self.ray_delivered = 0.0;
        while let Some(node) = self.path.pop() {
            if let Some(parent) = self.path.get_mut(node.parent) {
                parent.delivered += node.delivered;
            }
            let returned = node.delivered / node.power;
            if !returned.is_finite() {
                continue;
            }
            let moment = if let Some(index) = node.hit.dense_index(node.kind) {
                &mut self.dense[index]
            } else if let BranchKind::Diffracted { order, .. } = node.kind {
                self.orders.entry((node.hit, node.kind.crosses(), order)).or_default()
            } else {
                continue;
            };
            moment.sum += returned;
            moment.squared_sum += returned * returned;
            moment.count += 1;
        }
    }

    pub(crate) fn freeze(self) -> RouletteGuide {
        let launch_return = (self.total_input > 0.0).then_some(self.total_delivered / self.total_input);
        let mean_dense = self.dense.iter().map(ReturnMoment::mean).collect();
        let dense = self.dense.iter().map(ReturnMoment::score).collect();
        let mut orders = BTreeMap::new();
        let mut mean_orders = BTreeMap::new();
        for (key, moment) in self.orders {
            orders.insert(key, moment.score());
            mean_orders.insert(key, moment.mean());
        }
        RouletteGuide {
            dense,
            orders,
            mean_dense,
            mean_orders,
            launch_return,
        }
    }
}

pub(crate) enum Sampling<'a> {
    Legacy,
    Training(&'a mut Pilot),
    Guided(&'a RouletteGuide),
}

impl Sampling<'_> {
    pub(crate) fn weighted(&self) -> bool {
        !matches!(self, Self::Legacy)
    }

    /// Records a sampled decision during pilot training; the branch already
    /// carries its reweighted (transported) power.
    pub(crate) fn choose(&mut self, sample: Sample, hit: HitKey, kind: BranchKind, power: f64) -> Sample {
        let link = if let Self::Training(pilot) = self {
            pilot.choose(hit, kind, sample, power)
        } else {
            sample.link
        };
        Sample { link }
    }

    pub(crate) fn deliver(&mut self, sample: Sample, energy: f64) {
        if let Self::Training(pilot) = self {
            pilot.ray_delivered += energy;
            if let Some(node) = pilot.path.get_mut(sample.link) {
                node.delivered += energy;
            }
        }
    }
}
