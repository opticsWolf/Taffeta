// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/nseq.rs (MIT OR Apache-2.0)
// for the roulette branch selection, and from OpticsLab @ c17e08a,
// crates/optics-nonseq/src/trace.rs (MIT OR Apache-2.0) for the ledger.
//! The branching tracer: a work stack of weighted rays.
//!
//! One input ray becomes a tree. Every interaction returns *all* of its
//! weighted branches (Taffeta's [`Interaction`](taffeta_core::Interaction)
//! contract), and the tracer pushes each of them back onto a stack with its
//! weight already folded into the ray's energy. Nothing is thrown away and
//! nothing is guessed, so a trace is an exact statement about the geometry —
//! which is what makes the energy ledger close in [`TraceMode::Deterministic`]
//! mode:
//!
//! ```text
//! delivered + absorbed + cutoff + escaped + edge = input
//! ```
//!
//! With a pumped element ([`Tracer::with_gain`]) the light it adds is booked in
//! `gained`, and the sum equals `input + gained`.
//!
//! `delivered` is energy removed at a [`SurfaceRole::Detector`] surface,
//! `absorbed` is energy removed at any other optical surface (an absorbing
//! interaction, a coating's `R + T < 1`, an interaction that produced no
//! branch at all),
//! `edge` is energy removed at a [`SurfaceRole::Edge`] side wall — light the
//! slab lost through its own rim, reported on its own so an absorbing wall
//! does not look like a coating loss — `cutoff` is energy dropped because a
//! branch fell below [`TraceConfig::energy_cutoff`] or the depth limit, and
//! `escaped` is energy that left the scene. Because each split deposits
//! `parent − Σ children` in the bucket of the surface it happened on, the five
//! numbers add up to the input whatever the interactions do, up to `f64`
//! rounding of the summation.
//!
//! # Two modes
//!
//! [`TraceMode::Deterministic`] follows every branch: the result is exact and
//! the cost is exponential in the branching depth.
//!
//! [`TraceMode::RussianRoulette`] follows one branch per interaction: the
//! branches are drawn with probability proportional to their weight and the
//! chosen one carries the *whole* non-absorbed energy, exactly the scheme of
//! the collected `nseq.rs`. Its expectation is the deterministic result and
//! its variance falls as `1/√n`; the absorbed share of each split is deposited
//! deterministically, so the ledger still closes for every individual trace.
//! Each ray draws from its own xoshiro256\*\* stream seeded from
//! [`TraceConfig::seed`] and the ray index, so a batch is reproducible
//! whatever the thread count.
//!
//! Declaring the eyebox — [`TraceConfig::with_eyebox`] — makes that draw
//! importance-sampled, and nothing about it is a guess. Before it draws, the
//! tracer looks one surface ahead for each branch, which is the query the branch
//! would have needed anyway, and settles the branches whose fate it already
//! knows: one that ends on the eyebox is **followed exactly**, because a terminal
//! delivery has no variance to sample and costs a branch rather than a tree; one
//! that is absorbed at a side wall, or that leaves the scene, is **booked** in the
//! bucket the deterministic trace would have used. Only the branches that are
//! still undetermined are drawn for, carrying what the drawn set was collectively
//! worth. The estimate stays unbiased, the ledger keeps closing per trace, and the
//! eyebox map of the plate fixture comes out exact rather than sampled
//! (`tests/roulette.rs`, report §10.3). Where a branch really is undetermined the
//! draw is a draw: on a 30-bounce plate whose out-coupler also sends a weak order
//! back into the plate, the look-ahead settles the deliveries and the tree stays
//! 14× the draw's cost (`tests/roulette_deep.rs`, report §11).
//!
//! [`RouletteSampling::Guided`] uses the same look-ahead and learns continuation
//! scores for the remaining choices. It reweights each chosen branch by the
//! reciprocal of its selection probability, so the transported weight sees the
//! same energy cutoff as the other roulette modes. The ledger includes
//! [`TraceResult::roulette_adjustment`], a signed balance for the realized
//! change in transported weight.
//!
//! A settled branch is terminal — a delivery, an absorbing wall, or nothing in
//! front of it — so what a roulette trace *follows* is bounded by the branch count
//! of the hits it draws for, never by the deterministic tree's size.
//!
//! # Polarized mode
//!
//! [`Tracer::trace`] follows power weights, which is all a scalar ledger needs.
//! [`Tracer::trace_one_polarized`] follows the **field**: every branch carries a
//! complex 3-vector, its operator comes from
//! [`branch_amplitudes`] — the
//! coating's `r_s, r_p` and `t_s, t_p`, or the bare interface's — and its
//! **energy is `|E|²`** rather than the interaction's scalar weight. The ledger is
//! the same five buckets computed the same way, so
//! `delivered + absorbed + edge + cutoff + escaped = input` still holds; what
//! changes is that the two polarizations of one geometry no longer share a
//! number, and [`PathStep::field`](crate::path::PathStep::field) and
//! [`DetectorHit::stokes`] record which light went where.
//!
//! The input is a [`JonesVector`] written in the `(ŝ, p̂_in)` pair of the first
//! surface the ray meets, or a world-frame field through
//! [`Tracer::trace_one_polarized_field`]; an **unpolarized** beam is the
//! incoherent sum of [`JonesVector::orthogonal_pair`], which
//! [`Tracer::trace_polarized_unpolarized`] runs for you. Both modes work in
//! [`TraceMode::Deterministic`] and [`TraceMode::RussianRoulette`], whose draw is
//! proportional to the branch's field power and whose chosen branch is
//! renormalized to the whole non-absorbed energy, keeping its state. With an eyebox
//! declared the polarized draw runs the scalar draw's look-ahead: a delivery is
//! followed with its own field and never renormalized, a dead branch is booked, and
//! only the rest is drawn — unbiased in the Stokes parameters, and bit for bit the
//! plain draw when no eyebox is set (`tests/roulette_deep.rs`).
//!
//! An *uncoated* refracting surface is the bare Fresnel interface in both modes:
//! the scalar weight is the unpolarized Fresnel split and the polarized field
//! carries the Fresnel amplitudes, so the two agree there. The plate faces
//! branch, so the reflected share is traced as light, not booked as absorbed.
//!
//! # The readout pair is carried along the beam
//!
//! Reading an accumulated matrix back as a 2×2 needs a pair at each end, and
//! taking each end's own surface pair is wrong across a fold: the convention
//! carries `p̂` unflipped through a reflection while the next hit *names* it as
//! `ŝ × k̂`, so an even number of reflections reverses the name and the readout
//! picks that up as a π of basis — not of light — in the retardance
//! (`step-4b-part2-report.md` §4/§7). The tracer therefore carries one pair along
//! each branch, [`BeamFrame`], starting as the first hit's own `(ŝ, p̂_in)` and
//! transported through every hit by the change of basis the hit implies. A slab's
//! zig-zag then reads out like the straight path its bounces unfold to: `N`
//! total internal reflections report `N` times the per-bounce s−p phase, and
//! nothing else.
//!
//! # Parallelism
//!
//! [`Tracer::trace`] maps over the input rays with rayon and collects in input
//! order, so results are in a fixed order and — with per-ray streams — bitwise
//! identical from run to run.

use std::cell::RefCell;
use std::time::{Duration, Instant};

use rayon::prelude::*;

use taffeta_core::differential::{Footprint2D, RayDifferential};
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{Branch, BranchKind, Context, InteractionKind};
use taffeta_core::nalgebra::Matrix3;
use taffeta_core::polarization::{BeamFrame, ComplexField, JonesMatrix, JonesVector, Stokes, branch_amplitudes};
use taffeta_core::{Frame, Outgoing, Ray, SurfaceHit, Vec3};

use crate::error::{Error, Result};
use crate::eyebox::{
    Eyebox, MIN_UNIFORMITY_BATCHES, MapSpread, Uniformity, UniformityEstimate, UniformityMetric, UniformitySpread,
};
use crate::gain::{Growth, SceneGain};
use crate::guide::{HitKey, Pilot, RouletteGuide, Sample, Sampling};
use crate::path::{PATH_KEY_SEED, PathRecord, PathStep, mix_path_key_with_region};
use crate::rng::Rng;
use crate::scene::{Scene, SurfaceRole};
use crate::source::StochasticSource;
use crate::weight_window::{ImportanceQuery, SplitStats, WeightWindowConfig, WindowDecision};

/// How much branching the tracer performs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TraceMode {
    /// Follow every branch: exact, and exponential in the branching depth.
    #[default]
    Deterministic,
    /// Sample branches and correct for their selection probabilities.
    RussianRoulette,
}

/// Proposal used by [`TraceMode::RussianRoulette`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RouletteSampling {
    /// Draw in proportion to branch power.
    Plain,
    /// Follow terminal deliveries using the two-step look-ahead when an
    /// eyebox detector is configured. Draw remaining branches by power.
    #[default]
    EyeboxAware,
    /// Keep the look-ahead and consult a pilot-trained table for the remaining
    /// choices. A fixed-size bundle uses one pilot ray per 32 input
    /// rays in addition to its input rays. To budget the pilot within a single
    /// ray cap, use [`Tracer::trace_to_target`].
    Guided,
}

/// Policy applied when a branch's energy (or field power) falls below
/// [`TraceConfig::energy_cutoff`].
///
/// Defaults to [`Self::Roulette`] so [`TraceMode::RussianRoulette`] is
/// unbiased down to arbitrary error targets. [`TraceMode::Deterministic`]
/// always truncates regardless of this setting. The [`TraceConfig::max_depth`]
/// and [`TraceConfig::max_interactions`] caps also remain hard truncations
/// under both policies: they are limits of the trace, not of the estimator.
///
/// Under [`CutoffReference::Launch`] the level is `energy_cutoff` times the
/// launch weight, and both policies work at that level.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum CutoffPolicy {
    /// Drop every branch below [`TraceConfig::energy_cutoff`] and book its
    /// energy into [`TraceResult::cutoff`].
    Truncate,
    /// In [`TraceMode::RussianRoulette`], play Russian roulette at the cutoff:
    /// a branch with energy `E < energy_cutoff` survives with probability
    /// `p = E / energy_cutoff`, carrying `energy_cutoff` (weight `1/p`, and
    /// field amplitude scaled by `sqrt(1/p)` in polarized mode), and is
    /// otherwise booked into [`TraceResult::cutoff`].
    ///
    /// This is the default for [`TraceMode::RussianRoulette`]: it removes the
    /// deterministic cutoff bias floor while keeping the per-ray ledger exact
    /// through [`TraceResult::roulette_adjustment`]. Survival draws use the
    /// per-ray PRNG stream.
    #[default]
    Roulette,
}

/// What [`TraceConfig::energy_cutoff`] is measured against.
///
/// The reference is the **launch weight of the light a branch carries**, per
/// wavelength:
///
/// - **Plain ray** (scalar or polarized): the launched [`Ray::energy`]. Each of
///   the two states of an unpolarized trace is a launch of its own.
/// - **Hero bundle**: the launch weight of each wavelength slot,
///   [`HeroRay::weights`](crate::HeroRay::weights)`[k]`. A bundle that is still
///   whole is compared through `max_k(w_k / w0_k)`, so it is cut only when
///   *every* wavelength is below its own cutoff.
/// - **Split child**: the launch weight of the one wavelength it carries. So a
///   child obeys the same rule as a single-wavelength trace of that
///   wavelength.
/// - **[`DispersionPolicy::Terminate`](crate::DispersionPolicy::Terminate)**:
///   the surviving hero is scaled by `N`, and its reference is scaled with it.
///
/// Weight-window copies and roulette survivors keep the reference of the
/// launch. A launch of zero weight has no scale to measure against, so its
/// cutoff stays absolute.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum CutoffReference {
    /// The cutoff is an absolute weight. The default.
    #[default]
    Absolute,
    /// The cutoff is a fraction of the launch weight.
    Launch,
}

/// Limits and mode of a trace.
#[derive(Debug, Clone, PartialEq)]
pub struct TraceConfig {
    /// Branching mode.
    pub mode: TraceMode,
    /// Proposal used in roulette mode. The default preserves the eyebox-aware
    /// draw when a detector is set, and the plain draw otherwise.
    pub roulette_sampling: RouletteSampling,
    /// Policy applied to branches below [`TraceConfig::energy_cutoff`].
    /// Defaults to [`CutoffPolicy::Roulette`] for [`TraceMode::RussianRoulette`];
    /// ignored in [`TraceMode::Deterministic`], which always truncates.
    pub cutoff_policy: CutoffPolicy,
    /// A branch carrying less than this energy is subject to
    /// [`TraceConfig::cutoff_policy`]. It is an absolute weight, or a fraction
    /// of the launch weight, as [`TraceConfig::cutoff_reference`] says.
    ///
    /// An absolute cutoff depends on how much weight each launch carries. The
    /// same light split over more rays is cut harder. It also cuts **wide hero
    /// bundles** harder: each of the `N` wavelengths, whole or split off, carries
    /// about `1/N` of the bundle's launch weight. A four-mirror N-BK7 cascade
    /// with 8192 bundles of unit total flux and a cutoff of `1e-6` dropped 0.8 %
    /// of the input at `N = 4` and 13 % at `N = 8`, where `Y` came out 38 % low.
    /// The loss is booked in [`TraceResult::cutoff`], so check it, or use
    /// [`CutoffReference::Launch`].
    pub energy_cutoff: f64,
    /// What [`TraceConfig::energy_cutoff`] is measured against. The default is
    /// [`CutoffReference::Absolute`].
    pub cutoff_reference: CutoffReference,
    /// Maximum number of interactions along one branch.
    pub max_depth: u32,
    /// A fixed floor, in mm, on the distance to the next surface — or zero, the
    /// default, for the automatic rule.
    ///
    /// Before Phase I this was `1e-9` and was the *only* guard against a ray
    /// re-hitting the surface it had just left. A fixed epsilon is wrong at both
    /// ends: it skips a real hit across a gap thinner than itself (a cemented
    /// interface, a thin film, a facet ending on a face), and it fails to
    /// separate a genuine re-hit from rounding a long way from the origin. The
    /// default is now the surface's **identity** — a surface that cannot be met
    /// twice by a straight ray is left out of the search by id
    /// ([`Rehit`](crate::scene::Rehit)) — plus, only for a surface that can be
    /// met again, [`Ray::origin_resolution`]: eight ulps of the hit point's own
    /// largest coordinate, and at least 1e-8 mm. `tests/self_intersection.rs` has both regressions.
    ///
    /// Set a positive value to get the old behaviour back exactly: one fixed
    /// floor and every surface considered. That is kept as an override because
    /// it is also the A/B switch — the two rules answer bit-identically on the
    /// builders in this crate, and a scene that relied on the floor still has
    /// it.
    pub t_min: f64,
    /// Base seed of the per-ray random streams.
    pub seed: u64,
    /// Interactions recorded in [`TraceResult::paths`]; 0 records nothing.
    pub max_paths: usize,
    /// Safety cap on the interactions of one trace; the branches left when it
    /// is reached count as cutoff.
    pub max_interactions: usize,
    /// The detector surface an eyebox sits on, for
    /// [`TraceMode::RussianRoulette`].
    ///
    /// Eyebox-aware and guided roulette use this detector for the two-step
    /// look-ahead. For a guided target-error trace, the supplied [`Eyebox`]
    /// provides the detector and map extent.
    pub eyebox: Option<usize>,
    /// Whether the media absorb along the path; see
    /// [`TraceConfig::with_bulk_absorption`]. Off by default.
    pub bulk_absorption: bool,
}

impl Default for TraceConfig {
    fn default() -> Self {
        Self {
            mode: TraceMode::Deterministic,
            roulette_sampling: RouletteSampling::EyeboxAware,
            cutoff_policy: CutoffPolicy::Roulette,
            energy_cutoff: 1e-12,
            cutoff_reference: CutoffReference::Absolute,
            max_depth: 64,
            t_min: 0.0,
            seed: 0x5EED_0001,
            max_paths: 0,
            max_interactions: 1_000_000,
            eyebox: None,
            bulk_absorption: false,
        }
    }
}

impl TraceConfig {
    /// A deterministic configuration with the default limits.
    #[must_use]
    pub fn deterministic() -> Self {
        Self::default()
    }

    /// A roulette configuration with the given base seed.
    #[must_use]
    pub fn roulette(seed: u64) -> Self {
        Self {
            mode: TraceMode::RussianRoulette,
            seed,
            ..Self::default()
        }
    }

    /// Records up to `count` paths per trace.
    #[must_use]
    pub fn recording(mut self, count: usize) -> Self {
        self.max_paths = count;
        self
    }

    /// Sets the depth limit.
    #[must_use]
    pub fn with_max_depth(mut self, depth: u32) -> Self {
        self.max_depth = depth;
        self
    }

    /// Sets the energy below which a branch is dropped (and booked as
    /// cutoff). The default, `1e-12`, follows a 4 % Fresnel reflection for
    /// about eight bounces; design studies rarely need more than `1e-4`.
    ///
    /// The value is an absolute weight unless
    /// [`TraceConfig::with_relative_cutoff`] is set; see
    /// [`TraceConfig::energy_cutoff`] for what that means on wide hero bundles.
    #[must_use]
    pub fn with_energy_cutoff(mut self, cutoff: f64) -> Self {
        self.energy_cutoff = cutoff;
        self
    }

    /// Measures [`TraceConfig::energy_cutoff`] against the launch weight
    /// ([`CutoffReference::Launch`]), so the value is a fraction.
    ///
    /// Scaling the source power then scales every result and changes no share.
    /// Both [`CutoffPolicy`] values keep their meaning.
    ///
    /// The beam tracer takes a [`BeamConfig`](crate::BeamConfig), whose cutoff
    /// is always relative to the launch power; this setting does not reach it.
    #[must_use]
    pub fn with_relative_cutoff(mut self) -> Self {
        self.cutoff_reference = CutoffReference::Launch;
        self
    }

    /// Lets the media absorb along the path.
    ///
    /// A run of length `L` that ends on a surface then multiplies the light by
    /// `exp(−4πk·L/λ)`, where `k` is the medium's
    /// [`Material::bulk_extinction`](taffeta_core::Material::bulk_extinction):
    /// for a catalogue glass its measured internal transmittance. The loss is
    /// booked in [`TraceResult::absorbed`]. Without this a medium costs no
    /// light, whatever its `k`, except inside a pumped element.
    ///
    /// Scalar, polarized and hero traces follow it, with or without
    /// differentials. A ray that leaves the scene through no surface has no
    /// length for its last run and pays nothing there. Control variates follow it
    /// too; their control map must then come from a trace that absorbs as well.
    /// The beam tracer and its re-weighting tables have their own switch,
    /// [`BeamConfig::with_bulk_absorption`](crate::BeamConfig::with_bulk_absorption).
    #[must_use]
    pub fn with_bulk_absorption(mut self) -> Self {
        self.bulk_absorption = true;
        self
    }

    /// The weight below which a branch of a launch of weight `launch` is cut.
    #[inline]
    pub(crate) fn cutoff_floor(&self, launch: f64) -> f64 {
        match self.cutoff_reference {
            CutoffReference::Launch if launch > 0.0 => self.energy_cutoff * launch,
            _ => self.energy_cutoff,
        }
    }

    /// Declares the detector surface an eyebox sits on, so a roulette trace can
    /// follow the branches that reach it instead of drawing for them; see
    /// [`TraceConfig::eyebox`].
    #[must_use]
    pub fn with_eyebox(mut self, detector: usize) -> Self {
        self.eyebox = Some(detector);
        self
    }

    /// Selects the roulette proposal.
    #[must_use]
    pub fn with_roulette_sampling(mut self, sampling: RouletteSampling) -> Self {
        self.roulette_sampling = sampling;
        self
    }

    /// Selects the policy applied when a branch falls below
    /// [`TraceConfig::energy_cutoff`]. Ignored in [`TraceMode::Deterministic`],
    /// which always truncates.
    #[must_use]
    pub fn with_cutoff_policy(mut self, policy: CutoffPolicy) -> Self {
        self.cutoff_policy = policy;
        self
    }

    pub(crate) fn look_ahead(&self) -> bool {
        self.eyebox.is_some() && self.roulette_sampling != RouletteSampling::Plain
    }

    pub(crate) fn roulette_cutoff(&self) -> bool {
        self.mode == TraceMode::RussianRoulette && self.cutoff_policy == CutoffPolicy::Roulette
    }
}

/// Stopping rule for [`Tracer::trace_to_target`] and
/// [`Tracer::trace_to_target_polarized`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum StopRule {
    /// Stop as soon as the uninflated standard-error estimate `s / sqrt(B)` is
    /// at or below [`TargetError::rms`], after [`TargetError::min_batches`].
    ///
    /// This is the Phase H default: median-calibrated with the lowest ray cost,
    /// though individual runs can exceed the request because a 1σ point
    /// estimate covers roughly two thirds of realizations and first-crossing
    /// selection favours low draws of `s`.
    #[default]
    Estimate,
    /// Stop only once an inflated upper bound on the relative RMS error clears
    /// [`TargetError::rms`]: `1.40 * rms <= target` at
    /// [`TargetError::min_batches`], and
    /// `1.50 * (1 + 1 / sqrt(2 * (B - 1))) * rms <= target` for three
    /// consecutive batches once `batches > min_batches`.
    ///
    /// Gives high per-run coverage (at least 80 % of seeds within 1.1× of the
    /// request on the waveguide benchmarks) at roughly 2.4× the ray count of
    /// [`Self::Estimate`]. [`TargetedTrace::rms`] still reports the uninflated
    /// standard error estimate.
    Conservative,
}

/// Which error metric a sampled target-error loop stops on.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum StopMetric {
    /// Energy-weighted relative RMS error of the eyebox map (default).
    #[default]
    MapRms,
    /// Relative jackknife standard error of a [`UniformityMetric`] on the
    /// pooled eyebox map (`SE(metric) / |metric| <= target.rms`).
    UniformityRelative(UniformityMetric),
    /// Absolute jackknife standard error of a [`UniformityMetric`] on the
    /// pooled eyebox map (`SE(metric) <= target.rms`).
    UniformityAbsolute(UniformityMetric),
}

/// A target relative RMS error on an eyebox map, and the limits of the loop that
/// reaches it.
///
/// [`Tracer::trace_to_target`] traces batches of [`TargetError::batch_rays`]
/// roulette rays, averages their maps, and stops when the *estimated* error —
/// the standard error of that mean, taken from the spread between the batches
/// and from nothing else — is at or below [`TargetError::rms`]. The RMS is over
/// the bins holding at least 1 % of the map
/// ([`REPORT_THRESHOLD`](crate::eyebox::REPORT_THRESHOLD)), the definition the
/// report's §17 tables use, so the number a loop reports and the number a bench
/// measures are the same number.
///
/// # The defaults, and why `min_batches` is 16
///
/// The estimated standard error of `B` batches is `s/√B` with `s` a sample
/// standard deviation over `B` batches, so the estimate is itself a random
/// variable with a relative 1σ of about `1/√(2(B − 1))`: **27 % at 8 batches,
/// 24 % at 10, 21 % at 12, 18 % at 16, 13 % at 32**. Sixteen is the smallest
/// default whose own noise is under a fifth of a 1 % target, i.e. the smallest
/// count at which "met" is a statement about the map rather than about the draw
/// that happened to come out low. Stopping earlier is allowed — set `min_batches` — at the
/// cost of that trustworthiness, and it is the reason a target that exactly
/// matches the achievable error is met on about half of the runs and not on the
/// other half: the estimate straddles it, by construction and not by defect.
///
/// The defaults are 1 % RMS, 25 rays a batch, 16 batches, 100 000 rays and no
/// time cap; [`TargetError::new`] and the `with_*` setters change them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TargetError {
    /// Target relative RMS error, as a fraction: `0.01` is 1 %.
    pub rms: f64,
    /// Rays in one batch. A batch is the same launch rays every time, cycled
    /// from the start of the bundle if it is shorter, so the spread between
    /// batches is the sampler's variance and not the source's.
    pub batch_rays: usize,
    /// Batches traced before the estimate is trusted; at least two, since one
    /// batch has no spread.
    pub min_batches: usize,
    /// Hard cap on the rays the loop traces.
    pub max_rays: usize,
    /// Hard cap on the loop's wall-clock time; `None` for no time cap.
    pub max_time: Option<Duration>,
    /// Rule used to decide when the tracked error has cleared [`Self::rms`].
    /// Defaults to [`StopRule::Estimate`].
    pub stop_rule: StopRule,
    /// Metric tracked against [`Self::rms`] in sampled target loops.
    /// Defaults to [`StopMetric::MapRms`].
    pub stop_metric: StopMetric,
}

impl Default for TargetError {
    fn default() -> Self {
        Self {
            rms: 0.01,
            batch_rays: 25,
            min_batches: 16,
            max_rays: 100_000,
            max_time: None,
            stop_rule: StopRule::Estimate,
            stop_metric: StopMetric::MapRms,
        }
    }
}

impl TargetError {
    /// A target of `rms` with the default loop (25 rays a batch, 16 batches,
    /// 100 000 rays, no time cap); see [`TargetError`] for the fields.
    #[must_use]
    pub fn new(rms: f64) -> Self {
        Self { rms, ..Self::default() }
    }

    /// A target configured for [`Tracer::trace_to_target_sampled`]: power-of-two
    /// batches of `256` rays (preserving Sobol stratification), `min_batches = 4`,
    /// `max_rays = 100_000`, `StopRule::Estimate`, and `StopMetric::MapRms`.
    ///
    /// At `batch_rays = 256` and `min_batches = 4`, the minimum ray count is
    /// `1,024`. On a small array or a loose target (for example 1 % on the 2-D
    /// facet array) both `Pseudo` and `Sobol` can clear the target at that
    /// floor; pass a smaller power-of-two batch (such as `64`) via
    /// [`Self::with_batch_rays`] to realize the Sobol ray reduction there.
    ///
    /// When [`Self::with_stop_metric`] selects a uniformity metric, at least
    /// [`MIN_UNIFORMITY_BATCHES`] (`8`) batches are required so the jackknife
    /// standard error is calibrated.
    #[must_use]
    pub fn sampled(rms: f64) -> Self {
        Self {
            rms,
            batch_rays: 256,
            min_batches: 4,
            max_rays: 100_000,
            max_time: None,
            stop_rule: StopRule::Estimate,
            stop_metric: StopMetric::MapRms,
        }
    }

    /// The rays of one batch.
    #[must_use]
    pub fn with_batch_rays(mut self, rays: usize) -> Self {
        self.batch_rays = rays;
        self
    }

    /// The batches to trace before the estimate is trusted.
    #[must_use]
    pub fn with_min_batches(mut self, batches: usize) -> Self {
        self.min_batches = batches;
        self
    }

    /// The ray cap.
    #[must_use]
    pub fn with_max_rays(mut self, rays: usize) -> Self {
        self.max_rays = rays;
        self
    }

    /// The wall-clock cap.
    #[must_use]
    pub fn with_max_time(mut self, time: Duration) -> Self {
        self.max_time = Some(time);
        self
    }

    /// Selects the stopping rule; defaults to [`StopRule::Estimate`].
    #[must_use]
    pub fn with_stop_rule(mut self, rule: StopRule) -> Self {
        self.stop_rule = rule;
        self
    }

    /// Selects the metric tracked against [`Self::rms`] in
    /// [`Tracer::trace_to_target_sampled`]; defaults to [`StopMetric::MapRms`].
    ///
    /// Selecting a uniformity metric raises [`Self::min_batches`] to at least
    /// [`MIN_UNIFORMITY_BATCHES`] (`8`) so the jackknife standard error is
    /// calibrated.
    #[must_use]
    pub fn with_stop_metric(mut self, metric: StopMetric) -> Self {
        self.stop_metric = metric;
        if !matches!(metric, StopMetric::MapRms) && self.min_batches < MIN_UNIFORMITY_BATCHES {
            self.min_batches = MIN_UNIFORMITY_BATCHES;
        }
        self
    }

    /// Checks the loop can run at all.
    ///
    /// [`Tracer::trace_to_target`] checks this itself; calling it up front only
    /// moves the error.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `rms` is not positive and finite, if a
    /// batch holds no rays, if fewer than two batches are asked for (a spread
    /// needs two), or if the ray cap is below one batch.
    pub fn validate(&self) -> Result<()> {
        crate::error::positive(self.rms, "target relative rms")?;
        if self.batch_rays == 0 {
            return Err(Error::InvalidParameter("a batch needs at least one ray".into()));
        }
        if self.min_batches < 2 {
            return Err(Error::InvalidParameter(format!(
                "a spread needs at least two batches, got {}",
                self.min_batches
            )));
        }
        if self.max_rays < self.batch_rays {
            return Err(Error::InvalidParameter(format!(
                "max_rays {} is below one batch of {} rays",
                self.max_rays, self.batch_rays
            )));
        }
        Ok(())
    }
}

/// Why a [`Tracer::trace_to_target`] loop stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TargetOutcome {
    /// The estimated relative RMS is at or below the target.
    Met,
    /// The loop reached [`TargetError::max_rays`] first.
    RayCap,
    /// The loop reached [`TargetError::max_time`] first.
    TimeCap,
}

impl TargetOutcome {
    /// Whether the target was met rather than capped.
    #[must_use]
    pub fn met(&self) -> bool {
        matches!(self, Self::Met)
    }
}

/// What a trace to a target error produced.
///
/// The map is the mean over the batches, and the error is the estimated standard
/// error of that mean — an internal consistency statement, not a bound on the
/// sampler's bias.
#[derive(Debug, Clone, PartialEq)]
pub struct TargetedTrace {
    /// The mean map over the batches, laid out like
    /// [`Eyebox::bins`]: `[slot][iy * bins_x + ix]`, or the `S₀` bins of a
    /// polarized run.
    pub map: Vec<f64>,
    /// Estimated standard error of the mean, per bin, in energy.
    pub error: Vec<f64>,
    /// The same relative to each bin's mean, zero where the mean is not positive.
    pub relative: Vec<f64>,
    /// Estimated relative RMS error over the bins holding at least 1 % of the
    /// map; [`f64::INFINITY`] when it cannot be estimated.
    pub rms: f64,
    /// Bins that RMS was taken over.
    pub bins: usize,
    /// Total rays traced, including the pilot.
    pub rays: usize,
    /// Rays spent on training the guide, excluded from the error estimate.
    pub pilot_rays: usize,
    /// Main batches contributing to the map and its error estimate.
    pub batches: usize,
    /// Whether the target was met, or which cap stopped the loop.
    pub outcome: TargetOutcome,
    /// Wall-clock seconds the loop took, accumulation included.
    pub seconds: f64,
}

impl TargetedTrace {
    /// Whether the target was met rather than capped; the short form of
    /// [`TargetedTrace::outcome`].
    #[must_use]
    pub fn met(&self) -> bool {
        self.outcome.met()
    }
}

/// The map, uniformity figures with jackknife error bars, and work summary of
/// [`Tracer::trace_to_target_sampled`] and
/// [`Tracer::trace_to_target_sampled_polarized`].
#[derive(Debug, Clone, PartialEq)]
pub struct SampledTrace {
    /// Mean eyebox map across the independent scrambled batches, normalized to
    /// [`StochasticSource::total_flux`].
    pub map: Vec<f64>,
    /// Estimated standard error of `map`, bin by bin.
    pub error: Vec<f64>,
    /// Estimated relative standard error of `map`, bin by bin.
    pub relative: Vec<f64>,
    /// Estimated relative RMS error of `map` over the reported bins.
    pub rms: f64,
    /// Number of reported bins (carrying at least 1 % of the mean map).
    pub bins: usize,
    /// Pooled-map uniformity (`min/max`, `nine_point`, `cv`) with
    /// leave-one-batch-out jackknife standard errors.
    pub uniformity: UniformityEstimate,
    /// Per-batch uniformity figures in batch order.
    pub per_batch_uniformity: Vec<Uniformity>,
    /// Total rays traced across all batches (including any guided pilot rays).
    pub rays: usize,
    /// Guided pilot rays included in `rays` (`0` unless guided roulette ran).
    pub pilot_rays: usize,
    /// Independent scrambled batches traced.
    pub batches: usize,
    /// Why the loop stopped.
    pub outcome: TargetOutcome,
    /// Wall-clock time of the loop, seconds.
    pub seconds: f64,
}

impl SampledTrace {
    /// Whether the target error was met before either cap bit.
    #[must_use]
    pub fn met(&self) -> bool {
        self.outcome.met()
    }
}

/// One eye-pupil position's map, uniformity with jackknife error bars, and
/// efficiency from [`Tracer::trace_sampled_positions`].
#[derive(Debug, Clone, PartialEq)]
pub struct SampledPosition {
    /// Mean eyebox map at this position, normalized to
    /// [`StochasticSource::total_flux`].
    pub map: Vec<f64>,
    /// Estimated standard error of `map`, bin by bin.
    pub error: Vec<f64>,
    /// Estimated relative standard error of `map`, bin by bin.
    pub relative: Vec<f64>,
    /// Estimated relative RMS error of `map` over the reported bins.
    pub rms: f64,
    /// Number of reported bins.
    pub bins: usize,
    /// Pooled-map uniformity with leave-one-batch-out jackknife standard errors.
    pub uniformity: UniformityEstimate,
    /// Mean efficiency (total delivered energy inside this eyebox divided by
    /// `source.total_flux`).
    pub efficiency: f64,
    /// Number of independent batches accumulated.
    pub batches: usize,
}

/// Energy that reached a detector surface.
#[derive(Debug, Clone, PartialEq)]
pub struct DetectorHit {
    /// Surface index in the scene.
    pub surface: usize,
    /// Global hit point in mm.
    pub point: Vec3,
    /// Incident unit propagation direction in world coordinates.
    pub direction: Vec3,
    /// Energy removed at the detector.
    pub energy: f64,
    /// Total-internal-reflection steps before it arrived.
    pub tir_count: u32,
    /// Number of interactions before it arrived.
    pub depth: u32,
    /// The incident field in world coordinates, when the trace was
    /// polarized; `None` in a scalar trace.
    pub field: Option<ComplexField>,
    /// The Stokes parameters of that field in the hit's `(ŝ, p̂)` pair, when the
    /// trace was polarized. Use [`crate::Eyebox::stokes_map`] to sum hits in
    /// detector coordinates.
    pub stokes: Option<Stokes>,
    /// Incremental 64-bit path key mixed from `(surface, interaction kind,
    /// branch kind, diffraction order)` at every interaction along the branch.
    ///
    /// Always populated even when [`TraceConfig::max_paths`] is `0`, so
    /// [`crate::Eyebox::irradiance_map`] can group hits into ray-tube sheets
    /// without allocating [`PathRecord`]s.
    pub path_key: u64,
}

/// What one input ray became.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TraceResult {
    /// Energy of the input ray.
    pub input: f64,
    /// Energy removed at a detector surface.
    pub delivered: f64,
    /// Energy removed at an optical surface that is not a detector or a side
    /// wall, and by the media with [`TraceConfig::with_bulk_absorption`].
    pub absorbed: f64,
    /// Energy removed at a side wall of the plate, i.e. light the slab lost
    /// through its edge. Kept apart from [`TraceResult::absorbed`] so an
    /// absorbing rim does not read as a coating loss.
    pub edge: f64,
    /// Energy dropped below the cutoff, past the depth limit or past the
    /// interaction cap.
    pub cutoff: f64,
    /// Energy that left the scene.
    pub escaped: f64,
    /// Energy the light took from pumped elements ([`Tracer::with_gain`]). Zero
    /// in a passive trace. [`Self::absorbed`] then also holds the bulk loss
    /// inside those elements.
    pub gained: f64,
    /// Signed correction for guided sampling and [`CutoffPolicy::Roulette`].
    /// At each reweighted draw this books the pre-draw power minus the
    /// realized survivor power, so [`Self::accounted`] still closes to the
    /// input energy for every ray.
    pub roulette_adjustment: f64,
    /// Every detector hit, in the order the tracer resolved them.
    pub detector_hits: Vec<DetectorHit>,
    /// Projected 2-D ray-differential footprints parallel to
    /// [`Self::detector_hits`] when traced with [`Tracer::with_differentials`],
    /// [`Tracer::with_differential_cell_area`], or
    /// [`Tracer::trace_with_differentials`]; `None` (zero allocation, 8 bytes)
    /// when differentials are off.
    pub detector_footprints: Option<Box<Vec<Footprint2D>>>,
    /// The paths that led to the first [`TraceConfig::max_paths`] detector
    /// hits, up to the terminal absorption.
    pub paths: Vec<PathRecord>,
    /// Total-internal-reflection branches the trace followed.
    pub tir_count: u32,
    /// Interactions the trace performed.
    pub interactions: u32,
    /// Deepest interaction of the trace.
    pub max_depth: u32,
    /// Splitting and weight-window diagnostics (all zeros unless
    /// [`Tracer::with_weight_window`] is enabled).
    pub split_stats: SplitStats,
}

impl TraceResult {
    /// The sum of the energy buckets and the roulette adjustment.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.delivered + self.absorbed + self.edge + self.cutoff + self.escaped + self.roulette_adjustment
    }

    /// Energy unaccounted for, `input + gained − accounted`; zero in exact
    /// arithmetic.
    #[must_use]
    pub fn imbalance(&self) -> f64 {
        self.input + self.gained - self.accounted()
    }

    /// Projected 2-D ray-differential footprints parallel to
    /// [`Self::detector_hits`], or empty when differentials were off.
    #[must_use]
    pub fn detector_footprints(&self) -> &[Footprint2D] {
        self.detector_footprints.as_deref().map_or(&[], Vec::as_slice)
    }

    /// Whether the ledger closes within `tolerance` absolute energy.
    #[must_use]
    pub fn closes(&self, tolerance: f64) -> bool {
        self.imbalance().abs() <= tolerance
    }
}

/// Where one step of a recorded path sits in [`LoopScratch::paths`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PathLink(usize);

impl PathLink {
    /// No step at all: the launch state.
    const NONE: Self = Self(usize::MAX);
}

/// One recorded step, and the step before it.
///
/// A recorded branch is a chain of steps, and every child extends its parent's
/// chain by one. Keeping the steps in one array and linking each to its parent
/// means a branching trace records its paths without a heap vector per child.
#[derive(Debug, Clone)]
struct PathNode {
    /// The interaction itself.
    step: PathStep,
    /// The step before it, or [`PathLink::NONE`] at the launch.
    parent: PathLink,
}

/// Per-branch RNG stream and split depth carried in parallel with the pending
/// stack when [`Tracer::with_weight_window`] is active.
#[derive(Debug, Clone)]
pub(crate) struct WwState {
    pub(crate) sample_id: u64,
    pub(crate) rng: Rng,
    pub(crate) path_splits: u32,
}

/// The buffers one trace reuses across the rays it traces.
///
/// Every ray of a batch runs the same loop, so the pending stack, the branch
/// lists and the recorded paths are grown once and cleared between rays: a
/// trace allocates for the tree it explores, not once per ray it starts.
#[derive(Debug, Default)]
pub(crate) struct LoopScratch {
    /// Candidate list of the surface search.
    candidates: Vec<usize>,
    /// Branches of one interaction.
    branches: Vec<Branch>,
    /// Outgoing rays of one interaction, as `Surface::interact` builds them.
    outgoing: Vec<Outgoing>,
    /// Children of one interaction, with their fields (roulette mode only).
    children: Vec<ChildState>,
    /// What a roulette hit is worth doing with each of its branches.
    plans: Vec<Worth>,
    /// First look-ahead hits, in outgoing and pending order respectively.
    planned_hits: Vec<Option<(usize, SurfaceHit)>>,
    pending_hits: Vec<Option<(usize, SurfaceHit)>>,
    /// The scalar pending stack.
    pending: Vec<Pending>,
    /// The polarized pending stack.
    polarized: Vec<PolarizedPending>,
    /// Parallel per-branch weight-window RNG state (unused unless weight windows
    /// are enabled).
    pending_ww: Vec<WwState>,
    /// Path nodes, linked into the recorded chains.
    paths: Vec<PathNode>,
    /// Operators of the polarized trace, linked into per-state chains.
    prt_nodes: Vec<PrtNode>,
    /// The links of one chain, while it is being multiplied out.
    prt_walk: Vec<usize>,
}

impl LoopScratch {
    /// Empty buffers.
    fn new() -> Self {
        Self::default()
    }
}

thread_local! {
    /// The buffers of the calling thread, grown once and reused by every trace
    /// it runs.
    ///
    /// A batch hands each ray a slice of one thread's work, so the buffers of a
    /// thread outlive its rays; keeping them here rather than in the loop is
    /// what makes a trace allocate for the tree it explores instead of for
    /// every ray it starts. Re-entry would borrow twice, which no tracer path
    /// does: a trace never calls another trace.
    static SCRATCH: RefCell<LoopScratch> = RefCell::new(LoopScratch::new());
}

/// Runs `body` with the calling thread's buffers.
fn with_scratch<T>(body: impl FnOnce(&mut LoopScratch) -> T) -> T {
    SCRATCH.with(|cell| body(&mut cell.borrow_mut()))
}

/// The steps of the chain ending at `link`, first step first.
fn recorded(paths: &[PathNode], link: PathLink) -> PathRecord {
    let mut steps = Vec::new();
    let mut cursor = link;
    while let Some(node) = paths.get(cursor.0) {
        steps.push(node.step.clone());
        cursor = node.parent;
    }
    steps.reverse();
    PathRecord { steps }
}

/// Records `step` behind `parent` and returns the new link.
fn push_path(paths: &mut Vec<PathNode>, parent: PathLink, step: PathStep) -> PathLink {
    paths.push(PathNode { step, parent });
    PathLink(paths.len() - 1)
}

/// Where one branch operator of a polarized trace sits in
/// [`LoopScratch::prt_nodes`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PrtLink(usize);

impl PrtLink {
    /// No operator behind it: the launch, whose operator is the identity.
    const NONE: Self = Self(usize::MAX);
}

/// One branch's operator, and the operator before it.
///
/// The accumulated operator of a state is `P_n···P_1` — one matrix product per
/// branch on the chain. Carrying the chain instead of the product means the
/// product happens once, for the one state the result reports, and in the same
/// order it did when it was accumulated hit by hit: the same bits, not the same
/// arithmetic done twice.
#[derive(Debug, Clone)]
struct PrtNode {
    /// The operator this branch applied.
    matrix: Matrix3<Index>,
    /// The operator before it, or [`PrtLink::NONE`] at the launch.
    parent: PrtLink,
}

/// Records `matrix` behind `parent` and returns the new link.
fn push_prt(nodes: &mut Vec<PrtNode>, parent: PrtLink, matrix: Matrix3<Index>) -> PrtLink {
    nodes.push(PrtNode { matrix, parent });
    PrtLink(nodes.len() - 1)
}

/// `P_n···P_1` of the chain ending at `link`, walking it once.
fn recorded_prt(nodes: &[PrtNode], link: PrtLink, walk: &mut Vec<usize>) -> Matrix3<Index> {
    walk.clear();
    let mut cursor = link;
    while let Some(node) = nodes.get(cursor.0) {
        walk.push(cursor.0);
        cursor = node.parent;
    }
    let mut acc = Matrix3::<Index>::identity();
    for &index in walk.iter().rev() {
        acc = nodes[index].matrix * acc;
    }
    acc
}

/// Whether both indices are finite, as
/// [`Surface::interact`](taffeta_core::Surface::interact) asks before it
/// interacts.
///
/// [`Surface::interact`](taffeta_core::Surface::interact) is not used by the hot
/// loop (it allocates a branch list per call), so its guard is asked here, with
/// its own message.
pub(crate) fn check_indices(n1: Index, n2: Index) -> Result<()> {
    for (name, index) in [("n1", n1), ("n2", n2)] {
        if !(index.re.is_finite() && index.im.is_finite()) {
            return Err(taffeta_core::Error::InvalidParameter(format!(
                "{name} is not a finite index: {index}; the material has no value here"
            ))
            .into());
        }
    }
    Ok(())
}

/// One ray waiting to be traced.
#[derive(Debug, Clone)]
struct Pending {
    /// The ray, energy included.
    ray: Ray,
    /// Interactions behind it.
    depth: u32,
    /// TIR steps behind it.
    tir: u32,
    /// The last step of its path, or [`PathLink::NONE`] unless recording.
    path: PathLink,
    /// Incremental 64-bit path key mixed at every interaction.
    path_key: u64,
    /// The surface it has just left, if any: the one the next search keeps out
    /// unless it can be met again (see [`Forward`]).
    from: Option<usize>,
    /// Likelihood and pilot history of this branch.
    sample: Sample,
}

/// Shortest distance, in mm, to the next surface after a curved one.
///
/// A hit near a vertex at the scene's origin has coordinates near zero and the
/// rounding of the millimetres or metres it was computed over, so
/// [`Ray::origin_resolution`] alone is too short there and the ray meets the
/// surface it stands on. The rounding of a sphere's hit grows with the square of
/// the hop over the radius: 1e-10 mm after 5 m onto a radius of 60 mm. The floor is
/// a tenth of an atom's size, so it hides no real gap.
const CURVED_FLOOR_MM: f64 = 1e-8;

/// How far the next surface must be, and which one to leave out.
///
/// The pair the tracer hands the search at every hop, resolved once from the
/// configuration and the ray that is standing on the surface it has just left:
///
/// - an explicit [`TraceConfig::t_min`] is the caller's floor and every surface
///   is considered, which is the behaviour before Phase I, kept as an override;
/// - otherwise the surface just left is skipped by id when it cannot be met
///   again ([`Rehit::Never`] — a plane, and that is every builder in this
///   crate), and the floor is zero: nothing else needs one, and a zero floor is
///   what lets a second surface at the same vertex — a cemented interface, a
///   facet ending on a face — be met at `t = 0`;
/// - a surface that *can* be met again stays in the search, held off by
///   [`Ray::origin_resolution`], eight ulps of the hit point's own magnitude, and
///   never by less than [`CURVED_FLOOR_MM`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Forward {
    /// Nearest parameter the search may answer with, mm.
    pub(crate) t_min: f64,
    /// Surface to leave out of the search.
    pub(crate) skip: Option<usize>,
}

impl Forward {
    /// The rule for a ray whose next hit is being searched.
    ///
    /// `from` is the surface the ray has just left, or `None` at the launch.
    pub(crate) fn of(scene: &Scene, config: &TraceConfig, from: Option<usize>, ray: &Ray) -> Self {
        if config.t_min > 0.0 {
            // The override: one fixed floor, every surface considered, as before
            // Phase I. `tests/self_intersection.rs` uses it as the A/B switch,
            // and a caller that relied on the old bound keeps it.
            return Self {
                t_min: config.t_min,
                skip: None,
            };
        }
        match from {
            Some(id) if scene.surface(id).is_some_and(|surface| !surface.rejoinable()) => {
                // Nothing else is within reach of the floor at this point, and a
                // zero floor is what lets the surface *behind* this one — a
                // cemented interface, a facet ending on a face — be met at `t = 0`.
                Self {
                    t_min: 0.0,
                    skip: Some(id),
                }
            }
            Some(_) => Self {
                t_min: ray.origin_resolution().max(CURVED_FLOOR_MM),
                skip: None,
            },
            None => Self {
                t_min: ray.origin_resolution(),
                skip: None,
            },
        }
    }
}

/// A tracer over one scene with one configuration.
#[derive(Debug)]
pub struct Tracer<'a> {
    /// Scene being traced.
    pub(crate) scene: &'a Scene,
    /// Limits and mode.
    pub(crate) config: &'a TraceConfig,
    guide: Option<&'a RouletteGuide>,
    /// Optional opt-in ADRRS weight-window configuration (M3).
    pub(crate) weight_window: Option<&'a WeightWindowConfig>,
    /// Optional opt-in ray-differential cell area in mm² (L4). `None` keeps
    /// differentials compiled out of the hot loop.
    pub(crate) differential_cell_area: Option<f64>,
    /// Optional pumped elements of the scene.
    pub(crate) gain: Option<&'a SceneGain>,
}

impl<'a> Tracer<'a> {
    /// A tracer of `scene` under `config`.
    #[must_use]
    pub fn new(scene: &'a Scene, config: &'a TraceConfig) -> Self {
        Self {
            scene,
            config,
            guide: None,
            weight_window: None,
            differential_cell_area: None,
            gain: None,
        }
    }

    /// Pumps the elements `gain` names, so light that crosses them is amplified;
    /// see [`crate::gain`].
    ///
    /// Held on [`Tracer`] because it is an operating point and not part of the
    /// scene. Without it every trace is the passive one, bit for bit.
    /// Plain, polarized and hero traces, ray differentials, weight windows and
    /// the target-error loops all apply it. The control-variate methods refuse
    /// it.
    #[must_use]
    pub fn with_gain(mut self, gain: &'a SceneGain) -> Self {
        self.gain = Some(gain);
        self
    }

    /// A tracer of the same scene with this one's operating point under another
    /// configuration.
    pub(crate) fn sibling<'b>(&self, config: &'b TraceConfig) -> Tracer<'b>
    where
        'a: 'b,
    {
        Tracer {
            gain: self.gain,
            ..Tracer::new(self.scene, config)
        }
    }

    /// Enables opt-in first-order ray differentials (L4) with a unit-area
    /// (`1.0 mm²`) collimated launch basis per ray.
    ///
    /// Held on [`Tracer`] (like [`Self::with_weight_window`]) rather than on
    /// [`TraceConfig`] so the default loops compile without differential state
    /// when off. For explicit per-ray source cell areas, see
    /// [`Self::with_differential_cell_area`] or
    /// [`Self::trace_with_differentials`].
    #[must_use]
    pub fn with_differentials(mut self) -> Self {
        self.differential_cell_area = Some(1.0);
        self
    }

    /// Enables opt-in first-order ray differentials (L4) with an isotropic
    /// collimated launch basis of area `cell_area_mm2` per ray.
    #[must_use]
    pub fn with_differential_cell_area(mut self, cell_area_mm2: f64) -> Self {
        self.differential_cell_area = Some(cell_area_mm2);
        self
    }

    /// Supplies a frozen guide for guided roulette. This skips automatic
    /// training. Reuse a table with the same scene, detector and launch setup.
    #[must_use]
    pub fn with_guide(mut self, guide: &'a RouletteGuide) -> Self {
        self.guide = Some(guide);
        self
    }

    /// Enables opt-in ADRRS weight windows (Russian roulette + splitting) in
    /// [`TraceMode::RussianRoulette`].
    ///
    /// Held on [`Tracer`] (like [`Self::with_guide`]) rather than on
    /// [`TraceConfig`] so [`TraceConfig`] keeps all-`Copy` fields and zero
    /// breaking API changes.
    #[must_use]
    pub fn with_weight_window(mut self, window: &'a WeightWindowConfig) -> Self {
        self.weight_window = Some(window);
        self
    }

    /// Internal helper to forward an optional weight-window reference across
    /// per-batch sub-tracers.
    #[must_use]
    pub(crate) fn with_weight_window_opt(mut self, window: Option<&'a WeightWindowConfig>) -> Self {
        self.weight_window = window;
        self
    }

    pub(crate) fn has_weight_window(&self) -> bool {
        self.config.mode == TraceMode::RussianRoulette && self.weight_window.is_some()
    }

    fn guided(&self) -> bool {
        self.config.mode == TraceMode::RussianRoulette && self.config.roulette_sampling == RouletteSampling::Guided
    }

    fn main_sampling<'guide>(&self, guide: &'guide RouletteGuide) -> Sampling<'guide> {
        if self.guided() {
            Sampling::Guided(guide)
        } else {
            Sampling::Legacy
        }
    }

    /// Traces one ray from an explicit stream seed. A single-ray trace uses
    /// a supplied guide or the baseline proposal without a training pass.
    ///
    /// # Errors
    /// Propagates surface intersection, interaction and ray construction
    /// errors from `taffeta-core`.
    pub fn trace_one(&self, ray: &Ray, seed: u64) -> Result<TraceResult> {
        let empty = RouletteGuide::new(0);
        let sampling = self.main_sampling(self.guide.unwrap_or(&empty));
        with_scratch(|scratch| self.trace_one_with(scratch, ray, seed, sampling, None))
    }

    /// Traces one ray with an explicit initial [`RayDifferential`] and stream
    /// seed.
    ///
    /// # Errors
    /// Propagates surface intersection, interaction and ray construction
    /// errors from `taffeta-core`.
    pub fn trace_one_with_differential(
        &self,
        ray: &Ray,
        differential: RayDifferential,
        seed: u64,
    ) -> Result<TraceResult> {
        let empty = RouletteGuide::new(0);
        let sampling = self.main_sampling(self.guide.unwrap_or(&empty));
        with_scratch(|scratch| self.trace_one_with_diff_cold(scratch, ray, &differential, seed, sampling, None))
    }

    /// Traces a batch of rays with matching initial [`RayDifferential`]s, in
    /// input order.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if `rays.len() != differentials.len()`, or the
    /// first ray's tracing error.
    pub fn trace_with_differentials(
        &self,
        rays: &[Ray],
        differentials: &[RayDifferential],
    ) -> Result<Vec<TraceResult>> {
        if rays.len() != differentials.len() {
            return Err(Error::ShapeMismatch(format!(
                "{} rays against {} differentials",
                rays.len(),
                differentials.len()
            )));
        }
        let guide = self.bundle_guide(rays, None)?;
        let guide = self.guide.unwrap_or(&guide);
        rays.par_iter()
            .zip(differentials.par_iter())
            .enumerate()
            .map(|(index, (ray, &diff))| {
                #[allow(clippy::cast_possible_truncation)]
                let index = index as u64;
                with_scratch(|scratch| {
                    self.trace_one_with_diff_cold(
                        scratch,
                        ray,
                        &diff,
                        Rng::stream_seed(self.config.seed, index),
                        self.main_sampling(guide),
                        None,
                    )
                })
            })
            .collect()
    }

    /// [`Tracer::trace_one`], into buffers that outlive the call.
    ///
    /// The loop is the same either way; sharing the buffers between the rays of
    /// a batch is what keeps it off the heap.
    fn trace_one_with(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        seed: u64,
        sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<TraceResult> {
        if let Some(area) = self.differential_cell_area {
            let init_diff = RayDifferential::collimated_isotropic(&ray.direction, area);
            return self.trace_one_with_diff_cold(scratch, ray, &init_diff, seed, sampling, eyebox);
        }
        if self.acts_in_bulk() {
            return self.trace_one_with_gain_cold(scratch, ray, None, seed, sampling, eyebox);
        }
        match (self.config.roulette_cutoff(), self.has_weight_window()) {
            (true, false) => {
                self.trace_one_loop::<true, false, false, false>(scratch, ray, None, seed, sampling, eyebox)
            }
            (false, false) => {
                self.trace_one_loop::<false, false, false, false>(scratch, ray, None, seed, sampling, eyebox)
            }
            (true, true) => self.trace_one_loop::<true, true, false, false>(scratch, ray, None, seed, sampling, eyebox),
            (false, true) => {
                self.trace_one_loop::<false, true, false, false>(scratch, ray, None, seed, sampling, eyebox)
            }
        }
    }

    pub(crate) fn trace_one_loop<
        const ROULETTE_CUTOFF: bool,
        const WEIGHT_WINDOW: bool,
        const DIFFERENTIALS: bool,
        const GAIN: bool,
    >(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        initial_diff: Option<&RayDifferential>,
        seed: u64,
        mut sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<TraceResult> {
        let cfg = self.config;
        let gain = if GAIN { self.gain } else { None };
        let mut growth = Growth::<1>::new();
        let cutoff = match gain {
            Some(gain) if GAIN => cfg.cutoff_floor(ray.energy) / gain.cutoff_headroom(),
            _ => cfg.cutoff_floor(ray.energy),
        };
        let ww_cfg = if WEIGHT_WINDOW { self.weight_window } else { None };
        let record = cfg.max_paths > 0;
        let mut rng = Rng::new(seed);
        let LoopScratch {
            candidates,
            branches,
            outgoing,
            pending,
            pending_ww,
            paths,
            plans,
            planned_hits,
            pending_hits,
            ..
        } = scratch;
        let mut pending_diff: Vec<RayDifferential> = Vec::new();
        let cache_hits = !WEIGHT_WINDOW && sampling.weighted() && cfg.look_ahead();
        pending.clear();
        pending_hits.clear();
        if cache_hits {
            pending_hits.push(None);
        }
        if WEIGHT_WINDOW {
            pending_ww.clear();
            pending_ww.push(WwState {
                sample_id: seed,
                rng: Rng::new(seed),
                path_splits: 0,
            });
        }
        if DIFFERENTIALS && let Some(&d) = initial_diff {
            pending_diff.push(d);
        }
        paths.clear();
        pending.push(Pending {
            ray: *ray,
            depth: 0,
            tir: 0,
            path: PathLink::NONE,
            path_key: PATH_KEY_SEED,
            from: None,
            sample: Sample::ROOT,
        });
        let mut out = TraceResult {
            input: ray.energy,
            ..TraceResult::default()
        };
        if WEIGHT_WINDOW {
            out.split_stats.peak_pending = 1;
        }

        while let Some(item) = pending.pop() {
            if GAIN {
                let limits = (item.depth, cfg.max_depth);
                growth.enter(pending, |p| (p.ray.direction, 0), &item, limits);
            }
            let cached = if cache_hits { pending_hits.pop().flatten() } else { None };
            let mut item_ww = if WEIGHT_WINDOW { pending_ww.pop() } else { None };
            let mut item_diff = if DIFFERENTIALS { pending_diff.pop() } else { None };
            let parent_sample_id = item_ww.as_ref().map_or(seed, |st| st.sample_id);
            let parent_path_splits = item_ww.as_ref().map_or(0, |st| st.path_splits);
            let active_rng: &mut Rng = if WEIGHT_WINDOW {
                if let Some(ref mut st) = item_ww {
                    &mut st.rng
                } else {
                    &mut rng
                }
            } else {
                &mut rng
            };
            let mut energy = item.ray.energy;
            if energy < cutoff {
                if ROULETTE_CUTOFF {
                    if item.depth > cfg.max_depth
                        || out.interactions as usize >= cfg.max_interactions
                        || !cutoff_survives(active_rng, energy, cutoff)
                    {
                        out.cutoff += energy;
                        continue;
                    }
                    out.roulette_adjustment += energy - cutoff;
                    energy = cutoff;
                } else {
                    out.cutoff += energy;
                    continue;
                }
            }
            #[allow(clippy::cast_possible_truncation)]
            let capped = out.interactions as usize >= cfg.max_interactions;
            if item.depth > cfg.max_depth || capped {
                if GAIN {
                    growth.dropped(energy, capped, cfg.max_depth)?;
                }
                out.cutoff += energy;
                continue;
            }
            let next = if cached.is_some() {
                cached
            } else {
                let forward = Forward::of(self.scene, cfg, item.from, &item.ray);
                self.scene
                    .nearest_avoiding(&item.ray, forward.t_min, forward.skip, candidates)?
            };
            let Some((id, hit)) = next else {
                if let Some(gain) = gain {
                    gain.check_closed(self.scene, item.from, &item.ray)?;
                }
                out.escaped += energy;
                continue;
            };
            if DIFFERENTIALS && let Some(ref mut diff) = item_diff {
                diff.transfer(hit.global.t, &item.ray.direction, &hit.global.normal);
            }
            let scene_surface = &self.scene.surfaces()[id];
            let (n1, n2) = scene_surface.media(hit.global.front_face, item.ray.wavelength_nm);
            let surface = &scene_surface.surface;
            // The interaction and its outgoing rays, resolved here rather than
            // through `Surface::interact`: that one builds a branch list of its
            // own on every call, which is a heap allocation per hit.
            check_indices(n1, n2)?;
            if GAIN
                && let Some((pass, pumped)) = self.medium_pass(
                    id,
                    hit.global.front_face,
                    (&item.ray.origin, &hit.global.point),
                    item.ray.wavelength_nm,
                    n1.im,
                )?
            {
                let booked = pass.apply(energy);
                out.gained += booked.gained;
                out.absorbed += booked.absorbed;
                energy = booked.energy;
                growth.crossed(0, pass.factor(), energy, pumped)?;
            }
            // The scalar trace reads branch weights only: powers, no field.
            let ctx = Context::new(
                hit.local_ray.direction,
                &hit.local,
                n1,
                n2,
                item.ray.wavelength_nm,
                surface.interaction.coating().or(surface.coating.as_deref()),
            );
            branches.clear();
            let (interaction_kind, region) = if scene_surface.is_regional() {
                surface.interaction.interact_with_region(&ctx, branches)
            } else {
                surface.interaction.interact(&ctx, branches);
                (scene_surface.interaction_kind, 0)
            };
            outgoing.clear();
            for branch in branches.iter() {
                let direction = surface.frame.to_global_direction(branch.direction);
                let child = Ray::new(
                    hit.global.point,
                    direction,
                    hit.local_ray.wavelength_nm,
                    energy * branch.weight,
                )?;
                outgoing.push(Outgoing {
                    ray: child,
                    kind: branch.kind,
                });
            }
            if GAIN {
                for branch in outgoing.iter() {
                    growth.branch(branch.ray.direction, 0, [branch.ray.energy / energy]);
                }
            }
            out.interactions += 1;
            out.max_depth = out.max_depth.max(item.depth + 1);

            // Whatever the branches do not carry was removed at this surface:
            // a coating's absorption, an absorbing interaction, a blocked ray.
            let carried: f64 = outgoing.iter().map(|b| b.ray.energy).sum();
            let removed = (energy - carried).max(0.0);
            if sampling.weighted() || WEIGHT_WINDOW {
                out.roulette_adjustment += (energy - carried).min(0.0);
            }
            if removed > 0.0 {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        if cfg.eyebox == Some(id) && eyebox.is_none_or(|eye| eye.contains(&hit.local.point)) {
                            sampling.deliver(item.sample, removed);
                        }
                        out.delivered += removed;
                        out.detector_hits.push(DetectorHit {
                            surface: id,
                            point: hit.global.point,
                            direction: item.ray.direction,
                            energy: removed,
                            tir_count: item.tir,
                            depth: item.depth,
                            field: None,
                            stokes: None,
                            path_key: item.path_key,
                        });
                        if DIFFERENTIALS && let Some(d) = item_diff {
                            out.detector_footprints
                                .get_or_insert_with(|| Box::new(Vec::new()))
                                .push(d.project_to_detector(&surface.frame, &item.ray.direction));
                        }
                        if record && out.paths.len() < cfg.max_paths {
                            out.paths.push(recorded(paths, item.path));
                        }
                    }
                    SurfaceRole::Optical => out.absorbed += removed,
                    SurfaceRole::Edge => out.edge += removed,
                }
            }

            if outgoing.is_empty() {
                continue;
            }
            let (dn_du, dn_dv) = if DIFFERENTIALS {
                item_diff.map_or((Vec3::zeros(), Vec3::zeros()), |d| {
                    d.normal_differentials(surface, &hit)
                })
            } else {
                (Vec3::zeros(), Vec3::zeros())
            };
            // `energy − removed` rather than `carried`, so an interaction whose
            // weights overshoot 1.0 cannot invent energy along the roulette path.
            let full = energy - removed;
            // The roulette's look-ahead, which only a declared eyebox turns on:
            // one nearest-hit query per branch — the query the branch would need
            // anyway — saying which branches are worth following exactly, which
            // are worth drawing for, and which are worth neither (see `Worth`).
            // Without an eyebox every branch is drawn for, exactly as before.
            let (mut split_energy, mut dropped_energy, mut drawable) = (0.0_f64, 0.0_f64, 0.0_f64);
            plans.clear();
            planned_hits.clear();
            let chosen =
                match cfg.mode {
                    TraceMode::Deterministic => None,
                    TraceMode::RussianRoulette => {
                        for branch in outgoing.iter() {
                            let plan = if cfg.look_ahead() {
                                let cache = if cache_hits {
                                    planned_hits.push(None);
                                    planned_hits.last_mut()
                                } else {
                                    None
                                };
                                plan_roulette(self.scene, cfg, &branch.ray, id, candidates, cache)?.with_gain::<GAIN>()
                            } else {
                                Worth::Draw
                            };
                            plans.push(plan);
                            match plan {
                                Worth::Split => split_energy += branch.ray.energy,
                                Worth::Edge | Worth::Escape => dropped_energy += branch.ray.energy,
                                Worth::Draw => drawable += branch.ray.energy,
                            }
                        }
                        if !WEIGHT_WINDOW && drawable > 0.0 {
                            let u = active_rng.next_f64();
                            match &sampling {
                                Sampling::Guided(guide) => guide.pick(
                                    || HitKey::of(id, hit.global.front_face, &ctx.direction, &hit.local.normal),
                                    u,
                                    outgoing.iter().enumerate().zip(plans.iter()).filter_map(
                                        |((index, branch), plan)| {
                                            (*plan == Worth::Draw && branch.ray.energy > 0.0).then_some((
                                                index,
                                                branch.kind,
                                                branch.ray.energy,
                                            ))
                                        },
                                    ),
                                ),
                                Sampling::Training(_) => {
                                    let index = roulette_pick(outgoing, plans, u, drawable);
                                    Some((index, outgoing[index].ray.energy / drawable))
                                }
                                Sampling::Legacy => Some((roulette_pick(outgoing, plans, u, drawable), 1.0)),
                            }
                        } else {
                            None
                        }
                    }
                };
            for (i, branch) in outgoing.drain(..).enumerate() {
                let plan = match cfg.mode {
                    TraceMode::Deterministic => Worth::Split,
                    TraceMode::RussianRoulette => plans.get(i).copied().unwrap_or(Worth::Draw),
                };
                if matches!(plan, Worth::Edge | Worth::Escape) {
                    // Booked where the deterministic trace would have booked it,
                    // without tracing the branch to find out: the wall it is
                    // about to be absorbed at, or the scene's own edge. The energy
                    // is not sampled, so this removes variance rather than adding
                    // it. The cutoff and depth limits that the branch would have
                    // met on the stack are applied here instead.
                    let waste = branch.ray.energy;
                    if item.depth >= cfg.max_depth || capped {
                        out.cutoff += waste;
                    } else if waste < cutoff {
                        if ROULETTE_CUTOFF && cutoff_survives(active_rng, waste, cutoff) {
                            out.roulette_adjustment += waste - cutoff;
                            if plan == Worth::Edge {
                                out.edge += cutoff;
                            } else {
                                out.escaped += cutoff;
                            }
                        } else {
                            out.cutoff += waste;
                        }
                    } else if plan == Worth::Edge {
                        out.edge += waste;
                    } else {
                        out.escaped += waste;
                    }
                    continue;
                }
                if WEIGHT_WINDOW && let Some(ww) = ww_cfg {
                    let mut child = branch.ray;
                    let mut copies = 1_usize;
                    let mut next_path_splits = parent_path_splits;
                    if plan == Worth::Draw && branches.len() > 1 {
                        let query = ImportanceQuery {
                            surface: id,
                            front_face: hit.global.front_face,
                            outgoing_front: branches.get(i).is_none_or(|b| b.direction.z >= 0.0),
                            incident_cos: ctx.direction.dot(&hit.local.normal),
                            direction: child.direction,
                            kind: branch.kind,
                            region,
                        };
                        match ww.decide(child.energy, out.input, &query, active_rng) {
                            WindowDecision::Keep => {}
                            WindowDecision::Kill => {
                                out.roulette_adjustment += child.energy;
                                continue;
                            }
                            WindowDecision::Survive { inv_p } => {
                                let weighted = child.energy * inv_p;
                                out.roulette_adjustment += child.energy - weighted;
                                child.energy = weighted;
                            }
                            WindowDecision::Split {
                                copies: n,
                                capped: hit_cap,
                            } => {
                                copies = n;
                                out.split_stats.split_events += 1;
                                #[allow(clippy::cast_possible_truncation)]
                                {
                                    out.split_stats.copies_spawned += (n - 1) as u32;
                                }
                                if hit_cap {
                                    out.split_stats.cap_hits += 1;
                                }
                                next_path_splits = parent_path_splits.saturating_add(1);
                                out.split_stats.max_splits_on_path =
                                    out.split_stats.max_splits_on_path.max(next_path_splits);
                                #[allow(clippy::cast_precision_loss)]
                                {
                                    child.energy /= n as f64;
                                }
                            }
                        }
                    }
                    let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                    if is_tir {
                        out.tir_count += 1;
                    }
                    let path = if record {
                        push_path(
                            paths,
                            item.path,
                            PathStep {
                                surface: id,
                                kind: branch.kind,
                                energy: child.energy,
                                point: hit.global.point,
                                direction: child.direction,
                                segment_mm: (hit.global.point - item.ray.origin).norm(),
                                n_before: n1.re,
                                field: None,
                            },
                        )
                    } else {
                        PathLink::NONE
                    };
                    let path_key = mix_path_key_with_region(item.path_key, id, region, interaction_kind, branch.kind);
                    let event_id = u64::from(item.depth);
                    #[allow(clippy::cast_possible_truncation)]
                    let branch_idx = i as u64;
                    let child_diff = if DIFFERENTIALS {
                        item_diff.map(|mut d| {
                            d.apply_branch(
                                surface,
                                &hit,
                                &item.ray.direction,
                                &child.direction,
                                branch.kind,
                                n1.re,
                                n2.re,
                                item.ray.wavelength_nm,
                                &dn_du,
                                &dn_dv,
                            );
                            d
                        })
                    } else {
                        None
                    };
                    for copy_idx in 0..copies {
                        #[allow(clippy::cast_possible_truncation)]
                        let copy_id = Rng::split_seed(parent_sample_id, event_id, branch_idx, copy_idx as u64);
                        pending.push(Pending {
                            ray: child,
                            depth: item.depth + 1,
                            tir: item.tir + u32::from(is_tir),
                            path,
                            path_key,
                            from: Some(id),
                            sample: item.sample,
                        });
                        pending_ww.push(WwState {
                            sample_id: copy_id,
                            rng: Rng::new(copy_id),
                            path_splits: next_path_splits,
                        });
                        if DIFFERENTIALS && let Some(d) = child_diff {
                            pending_diff.push(d);
                        }
                    }
                    out.split_stats.peak_pending = out.split_stats.peak_pending.max(pending.len());
                    continue;
                }
                // Only the drawn set is reduced to one branch: a split branch is
                // followed whatever the draw said, and carries its own weight.
                let mut child = branch.ray;
                let mut sample = item.sample;
                if plan == Worth::Draw
                    && let Some((pick, probability)) = chosen
                {
                    if pick != i {
                        continue;
                    }
                    if sampling.weighted() {
                        if probability < 1.0 {
                            let weighted = child.energy / probability;
                            out.roulette_adjustment += drawable - weighted;
                            child.energy = weighted;
                            sample = sampling.choose(
                                item.sample,
                                HitKey::of(id, hit.global.front_face, &ctx.direction, &hit.local.normal),
                                branch.kind,
                                weighted,
                            );
                        }
                    } else {
                        child.energy = full - split_energy - dropped_energy;
                    }
                }
                let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                if is_tir {
                    out.tir_count += 1;
                }
                let path = if record {
                    push_path(
                        paths,
                        item.path,
                        PathStep {
                            surface: id,
                            kind: branch.kind,
                            energy: child.energy,
                            point: hit.global.point,
                            direction: child.direction,
                            segment_mm: (hit.global.point - item.ray.origin).norm(),
                            n_before: n1.re,
                            field: None,
                        },
                    )
                } else {
                    PathLink::NONE
                };
                pending.push(Pending {
                    ray: child,
                    depth: item.depth + 1,
                    tir: item.tir + u32::from(is_tir),
                    path,
                    path_key: mix_path_key_with_region(item.path_key, id, region, interaction_kind, branch.kind),
                    from: Some(id),
                    sample,
                });
                if DIFFERENTIALS && let Some(mut d) = item_diff {
                    d.apply_branch(
                        surface,
                        &hit,
                        &item.ray.direction,
                        &child.direction,
                        branch.kind,
                        n1.re,
                        n2.re,
                        item.ray.wavelength_nm,
                        &dn_du,
                        &dn_dv,
                    );
                    pending_diff.push(d);
                }
                if cache_hits {
                    pending_hits.push(planned_hits[i]);
                }
            }
        }

        if GAIN {
            growth.finish(cfg.mode == TraceMode::Deterministic, cfg.max_depth)?;
        }
        Ok(out)
    }

    /// Traces a batch of rays, in input order.
    ///
    /// # Errors
    /// Fails with the first ray's error; see [`Tracer::trace_one`].
    pub fn trace(&self, rays: &[Ray]) -> Result<Vec<TraceResult>> {
        let guide = self.bundle_guide(rays, None)?;
        let guide = self.guide.unwrap_or(&guide);
        rays.par_iter()
            .enumerate()
            .map(|(index, ray)| {
                #[allow(clippy::cast_possible_truncation)]
                let index = index as u64;
                with_scratch(|scratch| {
                    self.trace_one_with(
                        scratch,
                        ray,
                        Rng::stream_seed(self.config.seed, index),
                        self.main_sampling(guide),
                        None,
                    )
                })
            })
            .collect()
    }

    /// What a batch needs before its first ray: the guide, and with gain the
    /// probe for a runaway.
    fn bundle_guide(&self, rays: &[Ray], state: Option<JonesVector>) -> Result<RouletteGuide> {
        self.probe_gain(rays.len(), state.as_ref(), |i| rays[i])?;
        let count = if self.guided() && self.guide.is_none() && self.config.eyebox.is_some() {
            rays.len() / 32
        } else {
            0
        };
        self.train_guide(rays, None, state, count, None).map(|(guide, _)| guide)
    }

    /// Trains a frozen [`RouletteGuide`] from `count` pilot rays sampled evenly
    /// from `rays`.
    ///
    /// Useful for building a [`GuideAdjointImportance`](crate::GuideAdjointImportance)
    /// on curved or non-planar scenes that M1 beam tracing refuses.
    ///
    /// # Errors
    /// Propagates any tracing error from the pilot rays.
    pub fn train_roulette_guide(
        &self,
        rays: &[Ray],
        eyebox: Option<&Eyebox>,
        state: Option<JonesVector>,
        count: usize,
    ) -> Result<RouletteGuide> {
        if rays.is_empty() || count == 0 {
            return Ok(RouletteGuide::new(self.scene.surfaces().len()));
        }
        let mut pilot_cfg = self.config.clone();
        pilot_cfg.mode = TraceMode::RussianRoulette;
        if let Some(eye) = eyebox {
            pilot_cfg.eyebox = Some(eye.detector);
        }
        self.sibling(&pilot_cfg)
            .train_guide(rays, eyebox, state, count, None)
            .map(|(guide, _)| guide)
    }

    fn train_guide(
        &self,
        rays: &[Ray],
        eyebox: Option<&Eyebox>,
        state: Option<JonesVector>,
        count: usize,
        time_cap: Option<(Instant, Duration)>,
    ) -> Result<(RouletteGuide, usize)> {
        let out_of_time = || time_cap.is_some_and(|(started, limit)| started.elapsed() >= limit);
        if count == 0 || out_of_time() {
            return Ok((RouletteGuide::new(0), 0));
        }
        let mut pilot = Pilot::new(self.scene.surfaces().len());
        // Even coverage over the bundle. This domain is independent of the
        // bundle's main streams and all target batches.
        let pilot_seed = Rng::stream_seed(self.config.seed, u64::MAX);
        let step = (rays.len() / count).max(1);
        with_scratch(|scratch| {
            let mut traced = 0;
            for index in 0..count {
                if out_of_time() {
                    break;
                }
                let source = index % rays.len() * step;
                let seed = Rng::stream_seed(pilot_seed, index as u64);
                let sampling = Sampling::Training(&mut pilot);
                if state.is_some() {
                    self.trace_polarized_with(scratch, &rays[source], state, None, seed, sampling, eyebox)?;
                } else {
                    self.trace_one_with(scratch, &rays[source], seed, sampling, eyebox)?;
                }
                pilot.finish_ray_with_input(rays[source].energy);
                traced += 1;
            }
            Ok((pilot.freeze(), traced))
        })
    }

    /// Traces batches of roulette rays until the eyebox map's **estimated**
    /// relative RMS error is at or below `target.rms`, or a cap is reached.
    ///
    /// Each batch is traced under a seed of its own and binned into an empty
    /// accumulator of the supplied eyebox's shape. Guided roulette trains once
    /// on a separate stream and holds that guide fixed for every measured
    /// batch. Pilot rays count toward both caps. The mean and the standard
    /// error of the mean are updated batch by
    /// batch ([`MapSpread`]), and once [`TargetError::min_batches`] batches are in,
    /// the loop stops as soon as that standard error's relative RMS is at or
    /// below the target. There is no reference map here: the loop knows nothing
    /// but its own batches, which is what makes it usable on a design whose
    /// deterministic trace is too expensive to be the answer.
    ///
    /// Every traced ray is booked to field 0 and wavelength 0 of `eyebox`, as the
    /// report's bench does, so the call is for one field and wavelength at a
    /// time. Eyebox-aware roulette takes its look-ahead detector from
    /// [`TraceConfig::with_eyebox`], while guided roulette takes it from
    /// `eyebox`.
    ///
    /// The rays of a batch are the first [`TargetError::batch_rays`] of `rays`,
    /// cycled when the bundle is shorter, so every batch has the same launch
    /// composition and the spread between batches is the sampler's alone.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `target` does not validate or the
    /// configuration is not [`TraceMode::RussianRoulette`]; and whatever the
    /// traces raise.
    pub fn trace_to_target(&self, rays: &[Ray], eyebox: &Eyebox, target: &TargetError) -> Result<TargetedTrace> {
        self.to_target(rays, eyebox, target, None)
    }

    /// [`Tracer::trace_to_target`] on the **field**, stopping on the map's
    /// `S₀` — the energy it delivers, cell by cell.
    ///
    /// `state` is carried through every batch, so this reaches a target for one
    /// input state; an unpolarized beam is the incoherent sum of the two states
    /// of [`JonesVector::orthogonal_pair`], which is two loops and an addition.
    /// The accumulator is given a Stokes map whatever the caller's `eyebox` was
    /// built with, and the estimate is taken from `S₀`, not from the scalar
    /// branch weights.
    ///
    /// # Errors
    /// As [`Tracer::trace_to_target`], plus the polarized trace's own.
    pub fn trace_to_target_polarized(
        &self,
        rays: &[Ray],
        eyebox: &Eyebox,
        state: &JonesVector,
        target: &TargetError,
    ) -> Result<TargetedTrace> {
        self.to_target(rays, eyebox, target, Some(*state))
    }

    /// The loop both target methods share: one batch, one map, one update.
    ///
    fn to_target(
        &self,
        rays: &[Ray],
        eyebox: &Eyebox,
        target: &TargetError,
        state: Option<JonesVector>,
    ) -> Result<TargetedTrace> {
        target.validate()?;
        if let Some(ww) = self.weight_window {
            ww.validate()?;
        }
        if self.config.mode != TraceMode::RussianRoulette {
            return Err(Error::InvalidParameter(format!(
                "a target error is a roulette option, but the mode is {:?}",
                self.config.mode
            )));
        }
        let started = Instant::now();
        let batch = batch_of(rays, target)?;
        self.probe_gain(batch.len(), state.as_ref(), |i| batch[i])?;
        let mut config = self.config.clone();
        if self.guided() {
            config.eyebox = Some(eyebox.detector);
        }
        let pilot_budget = if self.guided() && self.guide.is_none() {
            // Reserve room for the first measured batch and limit start-up
            // work on requests whose ray cap is much greater than their need.
            (target.max_rays / 32)
                .min(target.batch_rays.saturating_mul(2).max(64))
                .min(target.max_rays - target.batch_rays)
        } else {
            0
        };
        let (trained, pilot_rays) = self.sibling(&config).train_guide(
            &batch,
            Some(eyebox),
            state,
            pilot_budget,
            target.max_time.map(|limit| (started, limit)),
        )?;
        let guide = self.guide.unwrap_or(&trained);
        let mut spread = MapSpread::new(eyebox.bins().len());
        let mut accumulator = if state.is_some() {
            eyebox.clone().with_stokes()
        } else {
            eyebox.clone()
        };
        let mut stokes_power = Vec::new();
        let mut rays = pilot_rays;
        let mut batches = 0;
        let mut streak = 0_usize;
        let outcome = loop {
            // The caps are checked before a batch, not during it: a loop over a
            // target always traces at least one batch, so a zero time cap still
            // answers with a map and a spread.
            if batches > 0
                && let Some(limit) = target.max_time
                && started.elapsed() >= limit
            {
                break TargetOutcome::TimeCap;
            }
            if target.batch_rays > target.max_rays - rays {
                break TargetOutcome::RayCap;
            }
            #[allow(clippy::cast_possible_truncation)]
            let seed = Rng::stream_seed(self.config.seed, batches as u64);
            config.seed = seed;
            let tracer = self
                .sibling(&config)
                .with_guide(guide)
                .with_weight_window_opt(self.weight_window);
            accumulator.clear();
            if let Some(state) = state {
                for result in tracer.trace_polarized(&batch, &state)? {
                    accumulator.accumulate(self.scene, &result.trace, 0, 0)?;
                }
                stokes_power.clear();
                stokes_power.extend(accumulator.stokes_bins().into_iter().flatten().map(|s| s.s0));
                spread.push(&stokes_power)?;
            } else {
                for result in tracer.trace(&batch)? {
                    accumulator.accumulate(self.scene, &result, 0, 0)?;
                }
                spread.push(accumulator.bins())?;
            }
            batches += 1;
            rays += target.batch_rays;
            if batches >= target.min_batches {
                match target.stop_rule {
                    StopRule::Estimate => {
                        if spread.rms() <= target.rms {
                            break TargetOutcome::Met;
                        }
                    }
                    StopRule::Conservative => {
                        let sequential = batches > target.min_batches;
                        if stopping_rms(spread.rms(), batches, sequential) <= target.rms {
                            streak += 1;
                            if !sequential || streak >= 3 {
                                break TargetOutcome::Met;
                            }
                        } else {
                            streak = 0;
                        }
                    }
                }
            }
        };
        Ok(TargetedTrace {
            map: spread.mean().to_vec(),
            error: spread.standard_error(),
            relative: spread.relative(),
            rms: spread.rms(),
            bins: spread.reported_bins(),
            rays,
            pilot_rays,
            batches,
            outcome,
            seconds: started.elapsed().as_secs_f64(),
        })
    }

    /// Traces independent scrambled batches from a continuous
    /// [`StochasticSource`] until the estimated error (map RMS or a
    /// [`UniformityMetric`] jackknife error via [`TargetError::stop_metric`])
    /// clears `target.rms`, or a cap is reached.
    ///
    /// Works in both [`TraceMode::Deterministic`] (where the source scramble
    /// is the sole randomness) and [`TraceMode::RussianRoulette`] (where
    /// roulette decisions stay on a decorrelated per-ray PRNG stream).
    ///
    /// Each batch `b` draws `target.batch_rays` fresh points from scramble `b`
    /// (with no `rays[i % len]` cycling). When `source.sequence` is
    /// [`taffeta_core::sampling::Sequence::Sobol`], `target.batch_rays` must
    /// be a power of two (use [`TargetError::sampled`], which defaults to
    /// `256`) so Sobol's dyadic stratification holds within every batch.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `target` is invalid or `batch_rays` is
    /// not a power of two for Sobol; plus any tracing or eyebox error.
    pub fn trace_to_target_sampled(
        &self,
        source: &StochasticSource,
        eyebox: &Eyebox,
        target: &TargetError,
    ) -> Result<SampledTrace> {
        self.to_target_sampled(source, eyebox, target, None)
    }

    /// Polarized form of [`Tracer::trace_to_target_sampled`], carrying `state`
    /// through every batch and estimating error from `S₀`.
    ///
    /// # Errors
    /// As [`Tracer::trace_to_target_sampled`], plus any polarized trace error.
    pub fn trace_to_target_sampled_polarized(
        &self,
        source: &StochasticSource,
        eyebox: &Eyebox,
        state: &JonesVector,
        target: &TargetError,
    ) -> Result<SampledTrace> {
        self.to_target_sampled(source, eyebox, target, Some(*state))
    }

    fn to_target_sampled(
        &self,
        source: &StochasticSource,
        eyebox: &Eyebox,
        target: &TargetError,
        state: Option<JonesVector>,
    ) -> Result<SampledTrace> {
        target.validate()?;
        if let Some(ww) = self.weight_window {
            ww.validate()?;
        }
        if source.sequence == taffeta_core::sampling::Sequence::Sobol && !target.batch_rays.is_power_of_two() {
            return Err(Error::InvalidParameter(format!(
                "sampled Sobol trace requires power-of-two batch_rays, got {} (use TargetError::sampled)",
                target.batch_rays
            )));
        }
        let started = Instant::now();
        let mut config = self.config.clone();
        if self.guided() {
            config.eyebox = Some(eyebox.detector);
        }
        let pilot_budget = if self.guided() && self.guide.is_none() {
            (target.max_rays / 32)
                .min(target.batch_rays.saturating_mul(2).max(64))
                .min(target.max_rays - target.batch_rays)
        } else {
            0
        };
        let (trained, pilot_rays) = if pilot_budget > 0 {
            let pilot_seed = Rng::stream_seed(self.config.seed, u64::MAX);
            let pilot_batch = source.sample_batch_with_energy(pilot_budget, pilot_seed, source.total_flux)?;
            self.sibling(&config).train_guide(
                &pilot_batch,
                Some(eyebox),
                state,
                pilot_budget,
                target.max_time.map(|limit| (started, limit)),
            )?
        } else {
            (RouletteGuide::new(0), 0)
        };
        let guide = self.guide.unwrap_or(&trained);
        let mut spread = MapSpread::new(eyebox.bins().len());
        let mut u_spread = UniformitySpread::new(eyebox.bins_x, eyebox.bins_y);
        let mut accumulator = if state.is_some() {
            eyebox.clone().with_stokes()
        } else {
            eyebox.clone()
        };
        let mut norm_map = vec![0.0_f64; eyebox.bins().len()];
        #[allow(clippy::cast_precision_loss)]
        let inv_batch = 1.0 / target.batch_rays as f64;
        let effective_min_batches = match target.stop_metric {
            StopMetric::MapRms => target.min_batches,
            StopMetric::UniformityRelative(_) | StopMetric::UniformityAbsolute(_) => {
                target.min_batches.max(MIN_UNIFORMITY_BATCHES)
            }
        };
        let mut rays = pilot_rays;
        let mut batches = 0usize;
        let mut streak = 0usize;

        let outcome = loop {
            if batches > 0
                && let Some(limit) = target.max_time
                && started.elapsed() >= limit
            {
                break TargetOutcome::TimeCap;
            }
            if target.batch_rays > target.max_rays - rays {
                break TargetOutcome::RayCap;
            }
            #[allow(clippy::cast_possible_truncation)]
            let batch_idx = batches as u64;
            let src_seed = Rng::stream_seed(self.config.seed, batch_idx);
            let trace_seed = Rng::stream_seed(self.config.seed ^ 0xA5A5_5A5A_D3C3_B2A1, batch_idx);
            let batch_rays_vec = source.sample_batch_with_energy(target.batch_rays, src_seed, source.total_flux)?;
            if batches == 0 {
                self.probe_gain(batch_rays_vec.len(), state.as_ref(), |i| batch_rays_vec[i])?;
            }
            config.seed = trace_seed;
            let tracer = self
                .sibling(&config)
                .with_guide(guide)
                .with_weight_window_opt(self.weight_window);
            accumulator.clear();
            if let Some(st) = state {
                for result in tracer.trace_polarized(&batch_rays_vec, &st)? {
                    accumulator.accumulate(self.scene, &result.trace, 0, 0)?;
                }
                if let Some(stokes) = accumulator.stokes_bins() {
                    for (dst, s) in norm_map.iter_mut().zip(stokes) {
                        *dst = s.s0 * inv_batch;
                    }
                }
            } else {
                for result in tracer.trace(&batch_rays_vec)? {
                    accumulator.accumulate(self.scene, &result, 0, 0)?;
                }
                for (dst, &val) in norm_map.iter_mut().zip(accumulator.bins()) {
                    *dst = val * inv_batch;
                }
            }
            spread.push(&norm_map)?;
            u_spread.push(&norm_map)?;
            batches += 1;
            rays += target.batch_rays;

            if batches >= effective_min_batches {
                let err_val = match target.stop_metric {
                    StopMetric::MapRms => spread.rms(),
                    StopMetric::UniformityRelative(m) => u_spread.estimate().relative_se(m),
                    StopMetric::UniformityAbsolute(m) => u_spread.estimate().absolute_se(m),
                };
                match target.stop_rule {
                    StopRule::Estimate => {
                        if err_val <= target.rms {
                            break TargetOutcome::Met;
                        }
                    }
                    StopRule::Conservative => {
                        let sequential = batches > effective_min_batches;
                        if stopping_rms(err_val, batches, sequential) <= target.rms {
                            streak += 1;
                            if !sequential || streak >= 3 {
                                break TargetOutcome::Met;
                            }
                        } else {
                            streak = 0;
                        }
                    }
                }
            }
        };

        let uniformity = u_spread.estimate();
        Ok(SampledTrace {
            map: spread.mean().to_vec(),
            error: spread.standard_error(),
            relative: spread.relative(),
            rms: spread.rms(),
            bins: spread.reported_bins(),
            uniformity,
            per_batch_uniformity: u_spread.per_batch().to_vec(),
            rays,
            pilot_rays,
            batches,
            outcome,
            seconds: started.elapsed().as_secs_f64(),
        })
    }

    /// Evaluates one sampled run across a list of eye-pupil [`Eyebox`]
    /// positions using a **single shared ray set** per batch, returning one
    /// [`SampledPosition`] per eyebox.
    ///
    /// Each batch `b in 0..batches` samples `batch_rays` rays from `source`
    /// under scramble `b`, traces them once, and bins the same trace results
    /// into every eyebox in `eyeboxes`. This agrees bit-for-bit with tracing
    /// each eyebox separately under the same seed while tracing the waveguide
    /// only once.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `eyeboxes` is empty, `batch_rays == 0`,
    /// `batches == 0`, or `batch_rays` is not a power of two for Sobol.
    pub fn trace_sampled_positions(
        &self,
        source: &StochasticSource,
        eyeboxes: &[Eyebox],
        batch_rays: usize,
        batches: usize,
    ) -> Result<Vec<SampledPosition>> {
        self.sampled_positions_inner(source, eyeboxes, None, batch_rays, batches)
    }

    /// Polarized form of [`Tracer::trace_sampled_positions`].
    ///
    /// # Errors
    /// As [`Tracer::trace_sampled_positions`], plus any polarized trace error.
    pub fn trace_sampled_positions_polarized(
        &self,
        source: &StochasticSource,
        eyeboxes: &[Eyebox],
        state: &JonesVector,
        batch_rays: usize,
        batches: usize,
    ) -> Result<Vec<SampledPosition>> {
        self.sampled_positions_inner(source, eyeboxes, Some(*state), batch_rays, batches)
    }

    fn sampled_positions_inner(
        &self,
        source: &StochasticSource,
        eyeboxes: &[Eyebox],
        state: Option<JonesVector>,
        batch_rays: usize,
        batches: usize,
    ) -> Result<Vec<SampledPosition>> {
        if eyeboxes.is_empty() {
            return Err(Error::InvalidParameter(
                "trace_sampled_positions requires at least one eyebox".into(),
            ));
        }
        if batch_rays == 0 || batches == 0 {
            return Err(Error::InvalidParameter(
                "batch_rays and batches must both be at least 1".into(),
            ));
        }
        if source.sequence == taffeta_core::sampling::Sequence::Sobol && !batch_rays.is_power_of_two() {
            return Err(Error::InvalidParameter(format!(
                "sampled Sobol trace requires power-of-two batch_rays, got {batch_rays}"
            )));
        }

        let mut accs: Vec<Eyebox> = eyeboxes
            .iter()
            .map(|e| {
                if state.is_some() {
                    e.clone().with_stokes()
                } else {
                    e.clone()
                }
            })
            .collect();
        let mut spreads: Vec<MapSpread> = eyeboxes.iter().map(|e| MapSpread::new(e.bins().len())).collect();
        let mut u_spreads: Vec<UniformitySpread> = eyeboxes
            .iter()
            .map(|e| UniformitySpread::new(e.bins_x, e.bins_y))
            .collect();
        let mut norm_bufs: Vec<Vec<f64>> = eyeboxes.iter().map(|e| vec![0.0_f64; e.bins().len()]).collect();

        #[allow(clippy::cast_precision_loss)]
        let inv_batch = 1.0 / batch_rays as f64;
        let mut config = self.config.clone();

        for b in 0..batches {
            #[allow(clippy::cast_possible_truncation)]
            let batch_idx = b as u64;
            let src_seed = Rng::stream_seed(self.config.seed, batch_idx);
            let trace_seed = Rng::stream_seed(self.config.seed ^ 0xA5A5_5A5A_D3C3_B2A1, batch_idx);
            let rays = source.sample_batch_with_energy(batch_rays, src_seed, source.total_flux)?;
            config.seed = trace_seed;
            let tracer = self.sibling(&config).with_weight_window_opt(self.weight_window);

            for acc in &mut accs {
                acc.clear();
            }

            if let Some(st) = state {
                let results = tracer.trace_polarized(&rays, &st)?;
                for res in &results {
                    for acc in &mut accs {
                        acc.accumulate(self.scene, &res.trace, 0, 0)?;
                    }
                }
                for (i, acc) in accs.iter().enumerate() {
                    if let Some(stokes) = acc.stokes_bins() {
                        for (dst, s) in norm_bufs[i].iter_mut().zip(stokes) {
                            *dst = s.s0 * inv_batch;
                        }
                    }
                    spreads[i].push(&norm_bufs[i])?;
                    u_spreads[i].push(&norm_bufs[i])?;
                }
            } else {
                let results = tracer.trace(&rays)?;
                for res in &results {
                    for acc in &mut accs {
                        acc.accumulate(self.scene, res, 0, 0)?;
                    }
                }
                for (i, acc) in accs.iter().enumerate() {
                    for (dst, &val) in norm_bufs[i].iter_mut().zip(acc.bins()) {
                        *dst = val * inv_batch;
                    }
                    spreads[i].push(&norm_bufs[i])?;
                    u_spreads[i].push(&norm_bufs[i])?;
                }
            }
        }

        let mut out = Vec::with_capacity(eyeboxes.len());
        for i in 0..eyeboxes.len() {
            let mean = spreads[i].mean().to_vec();
            let efficiency = if source.total_flux > 0.0 {
                mean.iter().sum::<f64>() / source.total_flux
            } else {
                0.0
            };
            out.push(SampledPosition {
                map: mean,
                error: spreads[i].standard_error(),
                relative: spreads[i].relative(),
                rms: spreads[i].rms(),
                bins: spreads[i].reported_bins(),
                uniformity: u_spreads[i].estimate(),
                efficiency,
                batches,
            });
        }
        Ok(out)
    }
}

/// Upper stopping bound on the relative RMS error from `batches` independent
/// batches.
///
/// Stopping on the first crossing of the point estimate `s / sqrt(B)` selects a
/// downward fluctuation of `s` and only covers ~68 % of realizations even when
/// `s` is exact. Scaling by a tail quantile factor — and, once the loop peeks
/// sequentially past `min_batches`, by a one-sigma upper bound on `s`'s own
/// sampling uncertainty `1 + 1 / sqrt(2 (B - 1))` — makes the stopped map
/// honour the requested error reliably while keeping [`TargetedTrace::rms`] as
/// the uninflated standard error estimate.
pub(crate) fn stopping_rms(rms: f64, batches: usize, sequential: bool) -> f64 {
    if !rms.is_finite() || batches < 2 {
        return f64::INFINITY;
    }
    #[allow(clippy::cast_precision_loss)]
    if sequential {
        rms * 1.50 * (1.0 + 1.0 / (2.0 * (batches - 1) as f64).sqrt())
    } else {
        rms * 1.40
    }
}

/// The rays of one batch: `target.batch_rays` of `rays`, cycled from the start
/// when the bundle is shorter.
///
/// # Errors
/// [`Error::InvalidParameter`] if the bundle is empty.
pub(crate) fn batch_of(rays: &[Ray], target: &TargetError) -> Result<Vec<Ray>> {
    if rays.is_empty() {
        return Err(Error::InvalidParameter(
            "a trace to a target needs at least one ray".into(),
        ));
    }
    Ok((0..target.batch_rays).map(|index| rays[index % rays.len()]).collect())
}

/// What a roulette hit is worth doing with one of its branches.
///
/// The draw is the only thing that makes a roulette trace differ from run to run,
/// so anything that can be settled without a draw is settled without one: a
/// branch that ends at the eyebox is *followed*, a branch that refracts through
/// the next face onto the eyebox is *followed* too, and a branch that can deliver
/// nothing is *booked*. None is a guess — each is what the deterministic trace
/// does with that branch — so dropping the draw there costs no bias and removes
/// the variance it would have contributed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Worth {
    /// Followed exactly: the next surface is the eyebox detector, or the surface
    /// after it is, so following costs one or two interactions and delivers for
    /// certain.
    Split,
    /// Not followed, and booked as [`TraceResult::edge`]: the next surface is
    /// an absorbing side wall, so the branch delivers nothing and its energy
    /// leaves the plate.
    Edge,
    /// Not followed, and booked as [`TraceResult::escaped`]: nothing is in
    /// front of it.
    Escape,
    /// Drawn with probability proportional to weight.
    Draw,
}

impl Worth {
    /// A branch that would be booked without tracing it is followed when there
    /// is gain or bulk absorption: the run to the wall changes the energy.
    #[inline]
    pub(crate) fn with_gain<const GAIN: bool>(self) -> Self {
        match self {
            Self::Edge | Self::Escape if GAIN => Self::Split,
            plan => plan,
        }
    }
}

/// What a roulette trace should do with `ray`, one of the branches of a hit.
///
/// One nearest-hit query — the query the branch itself would need — says whether
/// the branch is worth following exactly, worth drawing for, or worth neither.
/// Where that query answers with a refracting face, a second one asks where the
/// refracted ray goes: a branch that leaves a face onto the eyebox is a delivery
/// one interaction away, and an embedded partial mirror's out-coupled beam is
/// always such a branch (`oct_...`/`facet` in `plate.rs`: the facet reflects, the
/// face refracts, the eye receives). Sampling for it at its own weight would
/// leave the map built from the few draws that happened to click; following it
/// costs two interactions and removes that variance entirely.
///
/// The query is only a look-ahead: `Draw` is what an unrecognised answer becomes,
/// so the draw stays exactly the weight-proportional one it was.
pub(crate) fn plan_roulette(
    scene: &Scene,
    config: &TraceConfig,
    ray: &Ray,
    from: usize,
    scratch: &mut Vec<usize>,
    cache: Option<&mut Option<(usize, SurfaceHit)>>,
) -> Result<Worth> {
    // The branch stands on `from`, the surface its parent has just hit, so the
    // look-ahead obeys exactly the rule the trace itself applies to this branch.
    let forward = Forward::of(scene, config, Some(from), ray);
    let next = scene.nearest_avoiding(ray, forward.t_min, forward.skip, scratch)?;
    if let Some(cache) = cache {
        *cache = next;
    }
    let Some((id, hit)) = next else {
        return Ok(Worth::Escape);
    };
    if config.eyebox == Some(id) {
        return Ok(Worth::Split);
    }
    let Some(surface) = scene.surface(id) else {
        return Ok(Worth::Draw);
    };
    // An edge wall that only absorbs: the whole branch is booked there, and
    // nothing of it can reach a detector. A polished or coated wall branches,
    // and is left to the draw like any other surface.
    if surface.role == SurfaceRole::Edge && surface.surface.interaction.kind() == InteractionKind::Absorb {
        return Ok(Worth::Edge);
    }
    let Some(eyebox) = config.eyebox else {
        return Ok(Worth::Draw);
    };
    // A branch that lands on the detector through the next face is a delivery
    // two interactions away. Nothing else is followed through a face here: an
    // unrecognised answer stays a draw.
    if surface.surface.interaction.kind() != InteractionKind::Refract {
        return Ok(Worth::Draw);
    }
    let (n1, n2) = surface.media(hit.global.front_face, ray.wavelength_nm);
    let Some(direction) = taffeta_core::snell::refract(&ray.direction, &hit.local.normal, n1.re, n2.re) else {
        return Ok(Worth::Draw);
    };
    let through = Ray::new(hit.global.point, direction, ray.wavelength_nm, ray.energy)?;
    // The refracted ray has just left this same surface, so the look-ahead obeys
    // the same rule the trace will: the surface is left out when it cannot be met
    // again, and the floor is the refracted origin's own resolution otherwise.
    let onward = Forward::of(scene, config, Some(id), &through);
    match scene.nearest_avoiding(&through, onward.t_min, onward.skip, scratch)? {
        Some((next, _)) if next == eyebox => Ok(Worth::Split),
        _ => Ok(Worth::Draw),
    }
}

/// Index of the branch a weight-proportional draw at `u` on `[0, total)` picks,
/// among those `plans` marks [`Worth::Draw`].
fn roulette_pick(branches: &[Outgoing], plans: &[Worth], u: f64, total: f64) -> usize {
    let target = u * total;
    let mut acc = 0.0;
    let mut last = 0;
    for (i, branch) in branches.iter().enumerate() {
        if plans.get(i).copied().unwrap_or(Worth::Draw) != Worth::Draw {
            continue;
        }
        acc += branch.ray.energy;
        if target < acc {
            return i;
        }
        last = i;
    }
    // Only reachable through rounding at the far end of the last branch.
    last
}

/// What one input ray became when its *field* was traced.
///
/// The ledger is the one a scalar trace produces, with the one difference that
/// makes the mode worth having: every energy in it is a field power `|E|²`, not a
/// scalar branch weight. At a coated or bare interface the two differ, because
/// `r_s` and `r_p` are two operators; for an unpolarized input — the incoherent
/// sum of [`JonesVector::orthogonal_pair`] — the two runs add up to the scalar
/// numbers wherever the scene's surfaces carry physical losses of their own.
#[derive(Debug, Clone, PartialEq)]
pub struct PolarizedTraceResult {
    /// The energy ledger, in field powers.
    pub trace: TraceResult,
    /// The field of the last state the tracer resolved, in world coordinates.
    /// Every detector hit carries its own in [`DetectorHit::field`].
    ///
    /// "Last resolved" is the last state of the depth-first walk, which in a trace
    /// that branches the way a scene with ghosts and a detector does is *a* state
    /// and not necessarily a delivered one: a stray ray that ended at the energy
    /// cutoff, at the depth cap or by escaping the scene can be the one reported.
    /// A caller that wants the beam that arrived reads [`DetectorHit::field`] or a
    /// recorded path's [`PathRecord::final_field`](crate::PathRecord::final_field);
    /// this field is for a scene with one state in it, and for answering "where did
    /// the light the tracer last had go".
    ///
    /// What it never is, is a state the tracer does not carry: a total internal
    /// reflection's *other* side, whose wave decays and carries no flux, is not a
    /// branch. A ray whose last face is a TIR therefore reports the reflected
    /// field — transverse to the reflected direction, and `r_s`, `r_p` times the
    /// field that reached the face, with the complex amplitudes of the evanescent
    /// branch folded into those two phases and nothing else
    /// (`tests/polarized.rs::a_total_internal_reflection_reports_the_reflected_field`).
    pub field: ComplexField,
    /// The accumulated 3×3 polarization ray-tracing matrix of that state.
    pub prt: Matrix3<Index>,
    /// The `(ŝ, p̂_in)` pair of the **first** surface the ray met — the pair the
    /// input state was written in, and the one the accumulated matrix is read
    /// back from. `None` for a ray that met nothing.
    pub input_basis: Option<(Vec3, Vec3)>,
    /// The pair the matrix is read back in at the last surface reached: the
    /// first hit's own `(ŝ, p̂_in)`, carried along the beam through every hit
    /// since ([`BeamFrame`]). [`Self::field`] and [`Self::stokes`] are written in
    /// it. `None` for a ray that met nothing.
    ///
    /// Carrying one pair — rather than rebuilding the last hit's own — is what
    /// makes a folded path read out like its unfolded twin: the convention names
    /// `p̂` as `ŝ × k̂` at every hit while carrying it unflipped through a
    /// reflection, so a pair rebuilt hit by hit comes back reversed after an
    /// even number of reflections, which is a π of *basis*, not of light.
    pub basis: Option<(Vec3, Vec3)>,
}

impl PolarizedTraceResult {
    /// `|E|²` of the resolved state.
    #[must_use]
    pub fn power(&self) -> f64 {
        self.field.iter().map(|z| z.norm_sqr()).sum()
    }

    /// The Stokes parameters of the resolved field in the carried pair
    /// [`Self::basis`], or `None` for a state that never met a surface.
    #[must_use]
    pub fn stokes(&self) -> Option<Stokes> {
        self.basis
            .map(|(s_hat, p_hat)| Stokes::from_field(&self.field, &s_hat, &p_hat))
    }

    /// The accumulated matrix read back as a 2×2 between the launch pair and the
    /// carried pair, or `None` for a state that never met a surface.
    ///
    /// This is what [`Self::diattenuation`] and [`Self::retardance`] describe; a
    /// 3×3 in world coordinates cannot be two-dimensioned without naming the two
    /// bases it runs between.
    #[must_use]
    pub fn jones(&self) -> Option<JonesMatrix> {
        Some(JonesMatrix::from_prt(&self.prt, self.input_basis?, self.basis?))
    }

    /// Chipman's diattenuation of the accumulated matrix, in `[0, 1]`.
    #[must_use]
    pub fn diattenuation(&self) -> Option<f64> {
        self.jones().map(|j| j.diattenuation())
    }

    /// Chipman's retardance of the accumulated matrix in radians, in `[0, π]`.
    #[must_use]
    pub fn retardance(&self) -> Option<f64> {
        self.jones().and_then(|j| j.retardance())
    }

    /// `delivered + absorbed + edge + cutoff + escaped`, which is the input plus
    /// what pumped elements added.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.trace.accounted()
    }

    /// Projected 2-D ray-differential footprints parallel to
    /// [`TraceResult::detector_hits`], or empty when differentials were off.
    #[must_use]
    pub fn detector_footprints(&self) -> &[Footprint2D] {
        self.trace.detector_footprints()
    }

    /// Whether the ledger closes within `tolerance` absolute energy.
    #[must_use]
    pub fn closes(&self, tolerance: f64) -> bool {
        self.trace.closes(tolerance)
    }
}

/// One ray waiting to be traced, with its field.
#[derive(Debug, Clone)]
struct PolarizedPending {
    /// The ray, whose energy is `|field|²`.
    ray: Ray,
    /// The field it carries, in world coordinates.
    field: ComplexField,
    /// The operator accumulated behind it, as a chain — see [`PrtNode`].
    prt: PrtLink,
    /// The readout pair carried along the beam so far, or `None` at the launch,
    /// where the first hit's own pair becomes the carried one.
    beam: Option<BeamFrame>,
    /// Interactions behind it.
    depth: u32,
    /// TIR steps behind it.
    tir: u32,
    /// The last step of its path, or [`PathLink::NONE`] unless recording.
    path: PathLink,
    /// Incremental 64-bit path key mixed at every interaction.
    path_key: u64,
    /// The surface it has just left, if any; see [`Forward`].
    from: Option<usize>,
    /// Likelihood and pilot history of this branch.
    sample: Sample,
}

/// The state a trace resolves last: its field, the chain of operators behind it
/// and the pair the operator ends in.
type ResolvedState = (ComplexField, PrtLink, Option<(Vec3, Vec3)>);

/// One outgoing branch of an interaction, with the field it would carry.
#[derive(Debug, Clone)]
pub(crate) struct ChildState {
    /// The field after the branch's operator.
    pub(crate) field: ComplexField,
    /// The operator itself.
    matrix: Matrix3<Index>,
    /// The readout pair the child carries: the parent's, transported by this
    /// hit's change of basis.
    pub(crate) beam: BeamFrame,
    /// The outgoing direction.
    pub(crate) direction: Vec3,
}

impl ChildState {
    /// The power the field carries, `|E|²`.
    pub(crate) fn power(&self) -> f64 {
        self.field.iter().map(|z| z.norm_sqr()).sum()
    }
}

/// The incident side of one interaction, in the form a branch's operator needs.
///
/// Every branch of a hit shares the incident field, the hit's own `(ŝ, p̂_in)`
/// pair, the carried readout frame and the surface frame; only the branch's own
/// amplitudes and direction differ. Bundling the shared half keeps the inner
/// loop to one call per branch.
pub(crate) struct Handed<'a> {
    /// The interaction's context.
    pub(crate) ctx: &'a Context<'a>,
    /// What kind of interaction it is.
    pub(crate) kind: InteractionKind,
    /// The hit's own `(ŝ, p̂_in)`, in world coordinates.
    pub(crate) pair_in: &'a (Vec3, Vec3),
    /// The readout pair carried along the beam so far, or `None` at the first
    /// hit, where the hit's own pair becomes the carried one.
    pub(crate) beam: Option<BeamFrame>,
    /// The surface's frame, for the outgoing directions.
    pub(crate) frame: &'a Frame,
    /// The field arriving at the hit.
    pub(crate) incident: &'a ComplexField,
}

impl Handed<'_> {
    /// What `branch` makes of the incident field.
    pub(crate) fn of(&self, branch: &Branch) -> ChildState {
        let direction = self.frame.to_global_direction(branch.direction);
        let amplitudes = branch_amplitudes(self.ctx, branch, self.kind);
        // A diffraction order that leaves the hit's plane of incidence is written
        // in the plane it turns in, or its field would not be transverse; see
        // `turning_pair`.
        let pair_in = taffeta_core::polarization::turning_pair(self.pair_in, &direction);
        let pair_in = &pair_in;
        // The pair the hit leaves by — the branch's own `p̂_out` — is what both
        // the operator and the carried frame need, so it is computed once.
        let p_leave = taffeta_core::polarization::p_out_of_unit(&pair_in.0, &direction, amplitudes.side);
        // The branch's operator is diagonal, so the two thirds of the 3×3 build
        // that its zero channels would cost are left out.
        let matrix = amplitudes.prt_diagonal_with(pair_in, &p_leave);
        // The readout pair follows the light through this hit rather than being
        // rebuilt from the surface's names: the first hit's pair, transported by
        // each hit's change of basis, is the pair its unfolded twin would carry.
        let mut beam = self
            .beam
            .unwrap_or_else(|| BeamFrame::new(self.pair_in.0, self.pair_in.1));
        beam.carry_through(pair_in, &p_leave);
        ChildState {
            field: matrix * *self.incident,
            matrix,
            beam,
            direction,
        }
    }
}

/// The `(ŝ, p̂)` pair a Jones state is written in at the launch: the
/// deterministic transverse pair of the ray's own direction
/// ([`sp_basis`](taffeta_core::polarization::sp_basis) with a degenerate normal,
/// which falls back to the documented axis).
///
/// Every ray of a parallel bundle starts in the same pair, so one [`JonesVector`]
/// means the same thing for all of them.
#[must_use]
pub fn launch_basis(direction: &Vec3) -> (Vec3, Vec3) {
    taffeta_core::polarization::sp_basis(direction, &-*direction)
}

/// Index of the child a field-power-proportional draw at `u` on `[0, total)`
/// picks, among those `plans` marks [`Worth::Draw`].
///
/// Without a look-ahead every plan is [`Worth::Draw`] and this is the draw the
/// polarized roulette always made: the same arithmetic, over the same children,
/// in the same order, so the plain trace is bit for bit what it was.
pub(crate) fn roulette_pick_child(children: &[ChildState], plans: &[Worth], u: f64, total: f64) -> Option<usize> {
    let target = u * total;
    let mut acc = 0.0;
    let mut last = None;
    for (i, child) in children.iter().enumerate() {
        if plans.get(i).copied().unwrap_or(Worth::Draw) != Worth::Draw {
            continue;
        }
        acc += child.power();
        if target < acc {
            return Some(i);
        }
        last = Some(i);
    }
    last
}

impl Tracer<'_> {
    /// Traces one ray carrying `input`, from an explicit stream seed.
    ///
    /// The state is written in the `(ŝ, p̂_in)` pair of the **first surface the
    /// ray meets**, which is the first place a plane of incidence exists; it
    /// becomes [`PolarizedTraceResult::input_basis`]. Its power is the ray's
    /// energy — the field is scaled so that `|E|² = ray.energy` — and every
    /// branch's energy is its own `|E|²` afterwards. A ray that meets nothing is
    /// read in its [launch basis](launch_basis).
    ///
    /// # Errors
    /// Propagates surface intersection, interaction and ray construction errors
    /// from `taffeta-core`.
    pub fn trace_one_polarized(&self, ray: &Ray, input: &JonesVector, seed: u64) -> Result<PolarizedTraceResult> {
        self.trace_polarized_inner(ray, Some(*input), None, seed)
    }

    /// Traces one ray carrying a field already written in **world** coordinates.
    ///
    /// A component along the launch direction is not carried by any surface,
    /// which projects onto its own transverse pair, so a caller that builds the
    /// field from [`launch_basis`] loses nothing.
    ///
    /// # Errors
    /// As [`Tracer::trace_one_polarized`].
    pub fn trace_one_polarized_field(
        &self,
        ray: &Ray,
        field: &ComplexField,
        seed: u64,
    ) -> Result<PolarizedTraceResult> {
        self.trace_polarized_inner(ray, None, Some(*field), seed)
    }

    /// The shared loop: `state` is written in the first hit's pair, `field` is a
    /// field in world coordinates that needs no conversion.
    fn trace_polarized_inner(
        &self,
        ray: &Ray,
        state: Option<JonesVector>,
        field: Option<ComplexField>,
        seed: u64,
    ) -> Result<PolarizedTraceResult> {
        let empty = RouletteGuide::new(0);
        let sampling = self.main_sampling(self.guide.unwrap_or(&empty));
        with_scratch(|scratch| self.trace_polarized_with(scratch, ray, state, field, seed, sampling, None))
    }

    /// [`Tracer::trace_polarized_inner`], into buffers that outlive the call.
    #[allow(clippy::too_many_arguments)]
    fn trace_polarized_with(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        state: Option<JonesVector>,
        field: Option<ComplexField>,
        seed: u64,
        sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<PolarizedTraceResult> {
        if let Some(area) = self.differential_cell_area {
            let init_diff = RayDifferential::collimated_isotropic(&ray.direction, area);
            return self.trace_polarized_with_diff_cold(scratch, ray, state, field, &init_diff, seed, sampling, eyebox);
        }
        if self.acts_in_bulk() {
            return self.trace_polarized_with_gain_cold(scratch, ray, state, field, None, seed, sampling, eyebox);
        }
        match (self.config.roulette_cutoff(), self.has_weight_window()) {
            (true, false) => self.trace_polarized_loop::<true, false, false, false>(
                scratch, ray, state, field, None, seed, sampling, eyebox,
            ),
            (false, false) => self.trace_polarized_loop::<false, false, false, false>(
                scratch, ray, state, field, None, seed, sampling, eyebox,
            ),
            (true, true) => self.trace_polarized_loop::<true, true, false, false>(
                scratch, ray, state, field, None, seed, sampling, eyebox,
            ),
            (false, true) => self.trace_polarized_loop::<false, true, false, false>(
                scratch, ray, state, field, None, seed, sampling, eyebox,
            ),
        }
    }

    // Drift guard: `cv::Tracer::trace_one_cv_loop` mirrors this loop to carry
    // a scalar control weight on the same path, and
    // `tests/control_variates.rs::cv_loop_matches_polarized_loop_bit_for_bit`
    // pins both loops to bit-for-bit equality. Update both loops together.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn trace_polarized_loop<
        const ROULETTE_CUTOFF: bool,
        const WEIGHT_WINDOW: bool,
        const DIFFERENTIALS: bool,
        const GAIN: bool,
    >(
        &self,
        scratch: &mut LoopScratch,
        ray: &Ray,
        state: Option<JonesVector>,
        field: Option<ComplexField>,
        initial_diff: Option<&RayDifferential>,
        seed: u64,
        mut sampling: Sampling<'_>,
        eyebox: Option<&Eyebox>,
    ) -> Result<PolarizedTraceResult> {
        let cfg = self.config;
        let ww_cfg = if WEIGHT_WINDOW { self.weight_window } else { None };
        let record = cfg.max_paths > 0;
        let mut rng = Rng::new(seed);
        let given = field.unwrap_or_else(ComplexField::zeros);
        let given_power: f64 = given.iter().map(|z| z.norm_sqr()).sum();
        // In polarized mode `energy` is `|E|²` everywhere, from the launch on.
        let mut root = *ray;
        if field.is_some() {
            root.energy = given_power;
        }
        let gain = if GAIN { self.gain } else { None };
        let mut growth = Growth::<1>::new();
        let cutoff = match gain {
            Some(gain) if GAIN => cfg.cutoff_floor(root.energy) / gain.cutoff_headroom(),
            _ => cfg.cutoff_floor(root.energy),
        };
        let LoopScratch {
            candidates,
            branches,
            children,
            plans,
            polarized,
            pending_ww,
            paths,
            prt_nodes,
            prt_walk,
            ..
        } = scratch;
        let mut pending_diff: Vec<RayDifferential> = Vec::new();
        polarized.clear();
        if WEIGHT_WINDOW {
            pending_ww.clear();
            pending_ww.push(WwState {
                sample_id: seed,
                rng: Rng::new(seed),
                path_splits: 0,
            });
        }
        if DIFFERENTIALS && let Some(&d) = initial_diff {
            pending_diff.push(d);
        }
        paths.clear();
        prt_nodes.clear();
        polarized.push(PolarizedPending {
            ray: root,
            field: given,
            prt: PrtLink::NONE,
            beam: None,
            depth: 0,
            tir: 0,
            path: PathLink::NONE,
            path_key: PATH_KEY_SEED,
            from: None,
            sample: Sample::ROOT,
        });
        let mut out = TraceResult {
            input: root.energy,
            ..TraceResult::default()
        };
        if WEIGHT_WINDOW {
            out.split_stats.peak_pending = 1;
        }
        let mut input_basis: Option<(Vec3, Vec3)> = None;
        let mut resolved: Option<ResolvedState> = None;
        // The launched state is the one item that still has to be written in a
        // plane of incidence; every child carries its field instead.
        let mut launched = state;

        while let Some(mut item) = polarized.pop() {
            if GAIN {
                let limits = (item.depth, cfg.max_depth);
                growth.enter(polarized, |p| (p.ray.direction, 0), &item, limits);
            }
            let mut item_ww = if WEIGHT_WINDOW { pending_ww.pop() } else { None };
            let mut item_diff = if DIFFERENTIALS { pending_diff.pop() } else { None };
            let parent_sample_id = item_ww.as_ref().map_or(seed, |st| st.sample_id);
            let parent_path_splits = item_ww.as_ref().map_or(0, |st| st.path_splits);
            let active_rng: &mut Rng = if WEIGHT_WINDOW {
                if let Some(ref mut st) = item_ww {
                    &mut st.rng
                } else {
                    &mut rng
                }
            } else {
                &mut rng
            };
            let mut energy = item.ray.energy;
            let mut field = item.field;
            // The stack is LIFO, so the state popped last is the one the tracer
            // resolved last — which is what the result reports.
            resolved = Some((field, item.prt, item.beam.map(|b| b.pair())));
            if energy < cutoff {
                if ROULETTE_CUTOFF {
                    if item.depth > cfg.max_depth
                        || out.interactions as usize >= cfg.max_interactions
                        || !cutoff_survives(active_rng, energy, cutoff)
                    {
                        out.cutoff += energy;
                        continue;
                    }
                    let scale = (cutoff / energy).sqrt();
                    for z in field.iter_mut() {
                        *z *= scale;
                    }
                    out.roulette_adjustment += energy - cutoff;
                    energy = cutoff;
                    resolved = Some((field, item.prt, item.beam.map(|b| b.pair())));
                } else {
                    out.cutoff += energy;
                    continue;
                }
            }
            #[allow(clippy::cast_possible_truncation)]
            let capped = out.interactions as usize >= cfg.max_interactions;
            if item.depth > cfg.max_depth || capped {
                if GAIN {
                    growth.dropped(energy, capped, cfg.max_depth)?;
                }
                out.cutoff += energy;
                continue;
            }
            let forward = Forward::of(self.scene, cfg, item.from, &item.ray);
            let Some((id, hit)) = self
                .scene
                .nearest_avoiding(&item.ray, forward.t_min, forward.skip, candidates)?
            else {
                if let Some(gain) = gain {
                    gain.check_closed(self.scene, item.from, &item.ray)?;
                }
                out.escaped += energy;
                continue;
            };
            if DIFFERENTIALS && let Some(ref mut diff) = item_diff {
                diff.transfer(hit.global.t, &item.ray.direction, &hit.global.normal);
            }
            let scene_surface = &self.scene.surfaces()[id];
            let (n1, n2) = scene_surface.media(hit.global.front_face, item.ray.wavelength_nm);
            if GAIN
                && let Some((pass, pumped)) = self.medium_pass(
                    id,
                    hit.global.front_face,
                    (&item.ray.origin, &hit.global.point),
                    item.ray.wavelength_nm,
                    n1.im,
                )?
            {
                let booked = pass.apply(energy);
                out.gained += booked.gained;
                out.absorbed += booked.absorbed;
                energy = booked.energy;
                growth.crossed(0, pass.factor(), energy, pumped)?;
                // Gain does not depend on the polarization: the field and the
                // operator behind it scale alike.
                let scale = Index::new(pass.factor().sqrt(), 0.0);
                field *= scale;
                item.prt = push_prt(prt_nodes, item.prt, Matrix3::identity() * scale);
                resolved = Some((field, item.prt, item.beam.map(|b| b.pair())));
            }
            let surface = &scene_surface.surface;
            let coating = surface.interaction.coating().or(surface.coating.as_deref());
            // One coating answer per hit: this trace reads the amplitudes, so
            // the interaction asks the coating for them in the same evaluation
            // that gives the branch weights.
            let ctx = Context::new(
                hit.local_ray.direction,
                &hit.local,
                n1,
                n2,
                item.ray.wavelength_nm,
                coating,
            )
            .with_amplitudes();
            branches.clear();
            // The kind and region of the interaction *at this hit*: a regional
            // face resolves its sub-region once inside `interact_with_region`;
            // non-regional faces use the cached surface-wide kind directly.
            let (kind, region) = if scene_surface.is_regional() {
                surface.interaction.interact_with_region(&ctx, branches)
            } else {
                surface.interaction.interact(&ctx, branches);
                (scene_surface.interaction_kind, 0)
            };
            out.interactions += 1;
            out.max_depth = out.max_depth.max(item.depth + 1);

            // The field every branch would carry, and the pair it is written in.
            let basis_in = taffeta_core::polarization::sp_basis_of_unit(&item.ray.direction, &hit.global.normal);
            if input_basis.is_none() {
                input_basis = Some(basis_in);
            }
            // A launched state becomes a field here, where the plane of incidence
            // first exists.
            let mut incident = field;
            if let Some(started) = launched.take() {
                let scale = energy.max(0.0).sqrt();
                incident = started.to_field(&basis_in.0, &basis_in.1);
                for z in incident.iter_mut() {
                    *z *= scale;
                }
            }

            // The children, in branch order, with their fields.
            let handed = Handed {
                ctx: &ctx,
                kind,
                pair_in: &basis_in,
                beam: item.beam,
                frame: &surface.frame,
                incident: &incident,
            };
            let mut carried = 0.0;
            let (mut split_energy, mut dropped_energy, mut drawable) = (0.0_f64, 0.0_f64, 0.0_f64);
            let (dn_du, dn_dv) = if DIFFERENTIALS && !branches.is_empty() {
                item_diff.map_or((Vec3::zeros(), Vec3::zeros()), |d| {
                    d.normal_differentials(surface, &hit)
                })
            } else {
                (Vec3::zeros(), Vec3::zeros())
            };
            children.clear();
            match cfg.mode {
                TraceMode::Deterministic => {
                    for branch in branches.iter() {
                        let child = handed.of(branch);
                        let power = child.power();
                        if GAIN {
                            growth.branch(child.direction, 0, [power / energy]);
                        }
                        carried += power;
                        let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                        if is_tir {
                            out.tir_count += 1;
                        }
                        let mut next = Ray::new(hit.global.point, child.direction, item.ray.wavelength_nm, power)?;
                        next.energy = power;
                        let path = if record {
                            push_path(
                                paths,
                                item.path,
                                PathStep {
                                    surface: id,
                                    kind: branch.kind,
                                    energy: power,
                                    point: hit.global.point,
                                    direction: child.direction,
                                    segment_mm: (hit.global.point - item.ray.origin).norm(),
                                    n_before: n1.re,
                                    field: Some(child.field),
                                },
                            )
                        } else {
                            PathLink::NONE
                        };
                        polarized.push(PolarizedPending {
                            ray: next,
                            field: child.field,
                            prt: push_prt(prt_nodes, item.prt, child.matrix),
                            beam: Some(child.beam),
                            depth: item.depth + 1,
                            tir: item.tir + u32::from(is_tir),
                            path,
                            path_key: mix_path_key_with_region(item.path_key, id, region, kind, branch.kind),
                            from: Some(id),
                            sample: Sample::ROOT,
                        });
                        if DIFFERENTIALS && let Some(mut d) = item_diff {
                            d.apply_branch(
                                surface,
                                &hit,
                                &item.ray.direction,
                                &child.direction,
                                branch.kind,
                                n1.re,
                                n2.re,
                                item.ray.wavelength_nm,
                                &dn_du,
                                &dn_dv,
                            );
                            pending_diff.push(d);
                        }
                    }
                }
                TraceMode::RussianRoulette => {
                    // The draw needs every child's power, so they are collected
                    // before one of them is followed. The look-ahead — only a
                    // declared eyebox turns it on — is the scalar draw's, asked
                    // of the child's own direction from the hit point: one query
                    // per branch, the query that branch would need anyway.
                    plans.clear();
                    for branch in branches.iter() {
                        let child = handed.of(branch);
                        let power = child.power();
                        if GAIN {
                            growth.branch(child.direction, 0, [power / energy]);
                        }
                        carried += power;
                        let plan = if cfg.look_ahead() {
                            let probe = Ray {
                                origin: hit.global.point,
                                direction: child.direction,
                                ..item.ray
                            };
                            plan_roulette(self.scene, cfg, &probe, id, candidates, None)?.with_gain::<GAIN>()
                        } else {
                            Worth::Draw
                        };
                        plans.push(plan);
                        match plan {
                            Worth::Split => split_energy += power,
                            Worth::Edge | Worth::Escape => dropped_energy += power,
                            Worth::Draw => drawable += power,
                        }
                        children.push(child);
                    }
                }
            }

            // Whatever the branches do not carry was removed at this surface.
            let removed = (energy - carried).max(0.0);
            if sampling.weighted() || WEIGHT_WINDOW {
                out.roulette_adjustment += (energy - carried).min(0.0);
            }
            if removed > 0.0 {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        if cfg.eyebox == Some(id) && eyebox.is_none_or(|eye| eye.contains(&hit.local.point)) {
                            sampling.deliver(item.sample, removed);
                        }
                        let stokes = Some(Stokes::from_field(&incident, &basis_in.0, &basis_in.1));
                        out.delivered += removed;
                        out.detector_hits.push(DetectorHit {
                            surface: id,
                            point: hit.global.point,
                            direction: item.ray.direction,
                            energy: removed,
                            tir_count: item.tir,
                            depth: item.depth,
                            field: Some(incident),
                            stokes,
                            path_key: item.path_key,
                        });
                        if DIFFERENTIALS && let Some(d) = item_diff {
                            out.detector_footprints
                                .get_or_insert_with(|| Box::new(Vec::new()))
                                .push(d.project_to_detector(&surface.frame, &item.ray.direction));
                        }
                        if record && out.paths.len() < cfg.max_paths {
                            out.paths.push(recorded(paths, item.path));
                        }
                    }
                    SurfaceRole::Optical => out.absorbed += removed,
                    SurfaceRole::Edge => out.edge += removed,
                }
            }

            if children.is_empty() {
                continue;
            }
            let full = energy - removed;
            // One draw per hit, over the children the look-ahead left
            // undetermined; without an eyebox that is all of them, so the draw is
            // the weight-proportional one it always was.
            let chosen = if !WEIGHT_WINDOW {
                let u = active_rng.next_f64();
                match &sampling {
                    Sampling::Guided(guide) => guide.pick(
                        || HitKey::of(id, hit.global.front_face, &ctx.direction, &hit.local.normal),
                        u,
                        children
                            .iter()
                            .enumerate()
                            .zip(plans.iter())
                            .filter_map(|((index, child), plan)| {
                                let power = child.power();
                                (*plan == Worth::Draw && power > 0.0).then_some((index, branches[index].kind, power))
                            }),
                    ),
                    Sampling::Training(_) if drawable > 0.0 => roulette_pick_child(children, plans, u, drawable)
                        .map(|index| (index, children[index].power() / drawable)),
                    Sampling::Training(_) => None,
                    Sampling::Legacy => {
                        roulette_pick_child(children, plans, u, carried - split_energy - dropped_energy)
                            .map(|index| (index, 1.0))
                    }
                }
            } else {
                None
            };
            // What the drawn set was collectively worth: the branches it stands
            // for carry the non-absorbed energy the followed and booked ones
            // leave. Without a look-ahead it is the whole non-absorbed energy.
            let drawn_energy = (full - split_energy - dropped_energy).max(0.0);
            for (index, child) in children.iter().enumerate() {
                let plan = plans.get(index).copied().unwrap_or(Worth::Draw);
                let branch = &branches[index];
                let power = child.power();
                if matches!(plan, Worth::Edge | Worth::Escape) {
                    // Booked where the deterministic trace would have booked it,
                    // without tracing the branch to find out; see the scalar loop.
                    if item.depth >= cfg.max_depth || capped {
                        out.cutoff += power;
                    } else if power < cutoff {
                        if ROULETTE_CUTOFF && cutoff_survives(active_rng, power, cutoff) {
                            out.roulette_adjustment += power - cutoff;
                            if plan == Worth::Edge {
                                out.edge += cutoff;
                            } else {
                                out.escaped += cutoff;
                            }
                        } else {
                            out.cutoff += power;
                        }
                    } else if plan == Worth::Edge {
                        out.edge += power;
                    } else {
                        out.escaped += power;
                    }
                    continue;
                }
                if WEIGHT_WINDOW && let Some(ww) = ww_cfg {
                    let mut child_field = child.field;
                    let mut child_power = power;
                    let mut copies = 1_usize;
                    let mut next_path_splits = parent_path_splits;
                    if plan == Worth::Draw && branches.len() > 1 {
                        let query = ImportanceQuery {
                            surface: id,
                            front_face: hit.global.front_face,
                            outgoing_front: branch.direction.z >= 0.0,
                            incident_cos: ctx.direction.dot(&hit.local.normal),
                            direction: child.direction,
                            kind: branch.kind,
                            region,
                        };
                        match ww.decide(child_power, out.input, &query, active_rng) {
                            WindowDecision::Keep => {}
                            WindowDecision::Kill => {
                                out.roulette_adjustment += child_power;
                                continue;
                            }
                            WindowDecision::Survive { inv_p } => {
                                let scale = inv_p.sqrt();
                                for z in child_field.iter_mut() {
                                    *z *= scale;
                                }
                                let weighted = child_power * inv_p;
                                out.roulette_adjustment += child_power - weighted;
                                child_power = weighted;
                            }
                            WindowDecision::Split {
                                copies: n,
                                capped: hit_cap,
                            } => {
                                copies = n;
                                out.split_stats.split_events += 1;
                                #[allow(clippy::cast_possible_truncation)]
                                {
                                    out.split_stats.copies_spawned += (n - 1) as u32;
                                }
                                if hit_cap {
                                    out.split_stats.cap_hits += 1;
                                }
                                next_path_splits = parent_path_splits.saturating_add(1);
                                out.split_stats.max_splits_on_path =
                                    out.split_stats.max_splits_on_path.max(next_path_splits);
                                #[allow(clippy::cast_precision_loss)]
                                let inv_n = 1.0 / n as f64;
                                let amp_scale = inv_n.sqrt();
                                for z in child_field.iter_mut() {
                                    *z *= amp_scale;
                                }
                                child_power *= inv_n;
                            }
                        }
                    }
                    let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                    if is_tir {
                        out.tir_count += 1;
                    }
                    let path = if record {
                        push_path(
                            paths,
                            item.path,
                            PathStep {
                                surface: id,
                                kind: branch.kind,
                                energy: child_power,
                                point: hit.global.point,
                                direction: child.direction,
                                segment_mm: (hit.global.point - item.ray.origin).norm(),
                                n_before: n1.re,
                                field: Some(child_field),
                            },
                        )
                    } else {
                        PathLink::NONE
                    };
                    let prt = push_prt(prt_nodes, item.prt, child.matrix);
                    let path_key = mix_path_key_with_region(item.path_key, id, region, kind, branch.kind);
                    let mut next = Ray::new(hit.global.point, child.direction, item.ray.wavelength_nm, child_power)?;
                    next.energy = child_power;
                    let event_id = u64::from(item.depth);
                    #[allow(clippy::cast_possible_truncation)]
                    let branch_idx = index as u64;
                    let child_diff = if DIFFERENTIALS {
                        item_diff.map(|mut d| {
                            d.apply_branch(
                                surface,
                                &hit,
                                &item.ray.direction,
                                &child.direction,
                                branch.kind,
                                n1.re,
                                n2.re,
                                item.ray.wavelength_nm,
                                &dn_du,
                                &dn_dv,
                            );
                            d
                        })
                    } else {
                        None
                    };
                    for copy_idx in 0..copies {
                        #[allow(clippy::cast_possible_truncation)]
                        let copy_id = Rng::split_seed(parent_sample_id, event_id, branch_idx, copy_idx as u64);
                        polarized.push(PolarizedPending {
                            ray: next,
                            field: child_field,
                            prt,
                            beam: Some(child.beam),
                            depth: item.depth + 1,
                            tir: item.tir + u32::from(is_tir),
                            path,
                            path_key,
                            from: Some(id),
                            sample: item.sample,
                        });
                        pending_ww.push(WwState {
                            sample_id: copy_id,
                            rng: Rng::new(copy_id),
                            path_splits: next_path_splits,
                        });
                        if DIFFERENTIALS && let Some(d) = child_diff {
                            pending_diff.push(d);
                        }
                    }
                    out.split_stats.peak_pending = out.split_stats.peak_pending.max(polarized.len());
                    continue;
                }
                let mut child_field = child.field;
                let mut child_power = power;
                let mut sample = item.sample;
                if plan == Worth::Draw {
                    let Some((pick, probability)) = chosen else { continue };
                    if pick != index {
                        continue;
                    }
                    // The chosen branch carries what the drawn set was worth:
                    // renormalize its field, which keeps its state.
                    if sampling.weighted() {
                        if probability < 1.0 {
                            let scale = (1.0 / probability).sqrt();
                            for z in child_field.iter_mut() {
                                *z *= scale;
                            }
                            child_power = power / probability;
                            out.roulette_adjustment += drawable - child_power;
                            sample = sampling.choose(
                                item.sample,
                                HitKey::of(id, hit.global.front_face, &ctx.direction, &hit.local.normal),
                                branch.kind,
                                child_power,
                            );
                        }
                    } else if child_power > f64::MIN_POSITIVE {
                        let scale = (drawn_energy / child_power).sqrt();
                        for z in child_field.iter_mut() {
                            *z *= scale;
                        }
                        child_power = drawn_energy;
                    }
                }
                let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                if is_tir {
                    out.tir_count += 1;
                }
                let path = if record {
                    push_path(
                        paths,
                        item.path,
                        PathStep {
                            surface: id,
                            kind: branch.kind,
                            energy: child_power,
                            point: hit.global.point,
                            direction: child.direction,
                            segment_mm: (hit.global.point - item.ray.origin).norm(),
                            n_before: n1.re,
                            field: Some(child_field),
                        },
                    )
                } else {
                    PathLink::NONE
                };
                let mut next = Ray::new(hit.global.point, child.direction, item.ray.wavelength_nm, child_power)?;
                next.energy = child_power;
                polarized.push(PolarizedPending {
                    ray: next,
                    field: child_field,
                    prt: push_prt(prt_nodes, item.prt, child.matrix),
                    beam: Some(child.beam),
                    depth: item.depth + 1,
                    tir: item.tir + u32::from(is_tir),
                    path,
                    path_key: mix_path_key_with_region(item.path_key, id, region, kind, branch.kind),
                    from: Some(id),
                    sample,
                });
                if DIFFERENTIALS && let Some(mut d) = item_diff {
                    d.apply_branch(
                        surface,
                        &hit,
                        &item.ray.direction,
                        &child.direction,
                        branch.kind,
                        n1.re,
                        n2.re,
                        item.ray.wavelength_nm,
                        &dn_du,
                        &dn_dv,
                    );
                    pending_diff.push(d);
                }
            }
        }

        if GAIN {
            growth.finish(cfg.mode == TraceMode::Deterministic, cfg.max_depth)?;
        }

        let (exit_field, prt, basis) = match resolved {
            Some((field, link, basis)) => {
                // One walk of the chain: the operator of the state the result
                // reports, and of no other.
                (field, recorded_prt(prt_nodes, link, prt_walk), basis)
            }
            None => {
                // Nothing was reached: the launch pair is the only basis there is.
                let pair = launch_basis(&ray.direction);
                input_basis = Some(pair);
                let incident = state.map_or(given, |s| s.to_field(&pair.0, &pair.1));
                (incident, Matrix3::identity(), None)
            }
        };
        Ok(PolarizedTraceResult {
            trace: out,
            field: exit_field,
            prt,
            input_basis,
            basis,
        })
    }

    /// Traces a batch of rays carrying `input`, in input order.
    ///
    /// # Errors
    /// Fails with the first ray's error; see [`Tracer::trace_one_polarized`].
    pub fn trace_polarized(&self, rays: &[Ray], input: &JonesVector) -> Result<Vec<PolarizedTraceResult>> {
        let guide = self.bundle_guide(rays, Some(*input))?;
        let guide = self.guide.unwrap_or(&guide);
        rays.par_iter()
            .enumerate()
            .map(|(index, ray)| {
                #[allow(clippy::cast_possible_truncation)]
                let index = index as u64;
                with_scratch(|scratch| {
                    self.trace_polarized_with(
                        scratch,
                        ray,
                        Some(*input),
                        None,
                        Rng::stream_seed(self.config.seed, index),
                        self.main_sampling(guide),
                        None,
                    )
                })
            })
            .collect()
    }

    /// Traces one ray for the two orthogonal states an **unpolarized** beam is
    /// decomposed into, from an explicit stream seed.
    ///
    /// `[0]` is the s state and `[1]` the p state of the ray's
    /// [launch basis](launch_basis); the two are incoherent, so their energies
    /// and their Stokes vectors add.
    ///
    /// # Errors
    /// As [`Tracer::trace_one_polarized`].
    pub fn trace_one_polarized_unpolarized(&self, ray: &Ray, seed: u64) -> Result<[PolarizedTraceResult; 2]> {
        let pair = JonesVector::orthogonal_pair();
        Ok([
            self.trace_one_polarized(ray, &pair[0], seed)?,
            self.trace_one_polarized(ray, &pair[1], seed)?,
        ])
    }

    /// Traces a batch of rays for the two orthogonal states an **unpolarized**
    /// beam is decomposed into, in input order.
    ///
    /// The two results are incoherent: their energies add, and their Stokes
    /// vectors add bin by bin. `[0]` is the s state and `[1]` the p state of each
    /// ray's [launch basis](launch_basis).
    ///
    /// # Errors
    /// As [`Tracer::trace_polarized`].
    pub fn trace_polarized_unpolarized(&self, rays: &[Ray]) -> Result<Vec<[PolarizedTraceResult; 2]>> {
        let pair = JonesVector::orthogonal_pair();
        let first = self.trace_polarized(rays, &pair[0])?;
        let second = self.trace_polarized(rays, &pair[1])?;
        Ok(first.into_iter().zip(second).map(|(a, b)| [a, b]).collect())
    }
}

/// Cold survival draw for a below-cutoff branch under [`CutoffPolicy::Roulette`].
#[cold]
#[inline(never)]
pub(crate) fn cutoff_survives(rng: &mut Rng, energy: f64, energy_cutoff: f64) -> bool {
    energy > 0.0 && rng.next_f64() < energy / energy_cutoff
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::{Absorbing, Interaction, Reflective, Refractive};
    use taffeta_core::material::Constant;
    use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};

    use crate::scene::SceneSurface;

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn glass(n: f64) -> Arc<dyn Material> {
        Arc::new(Constant::real("glass", n))
    }

    fn plane(z: f64, interaction: Arc<dyn Interaction>) -> Result<Surface> {
        Ok(Surface::new(Arc::new(Conic::plane()), interaction).with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?))
    }

    #[test]
    fn an_undefined_index_is_an_error_not_nan_geometry() -> Result<()> {
        /// A material with no index at any wavelength.
        #[derive(Debug)]
        struct Undefined;

        impl Material for Undefined {
            fn nk(&self, _wavelength_nm: f64) -> taffeta_core::fresnel::Index {
                taffeta_core::nalgebra::Complex::new(f64::NAN, 0.0)
            }

            fn name(&self) -> &str {
                "undefined"
            }
        }

        let mut scene = Scene::new();
        let face = plane(1.0, Arc::new(Refractive::default()))?;
        scene.push(SceneSurface::new(face, Arc::new(Undefined), air()));
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::default();
        let error = Tracer::new(&scene, &cfg).trace_one(&ray, 1).err();
        assert!(
            matches!(
                error,
                Some(crate::Error::Core(taffeta_core::Error::InvalidParameter(_)))
            ),
            "{error:?}"
        );
        Ok(())
    }

    #[test]
    fn one_mirror_keeps_the_energy() -> Result<()> {
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(
            plane(5.0, Arc::new(Reflective::default()))?,
            air(),
            air(),
        ));
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 0.7)?;
        let cfg = TraceConfig::default();
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!((traced.escaped - 0.7).abs() < 1e-15);
        assert!(traced.closes(1e-15));
        assert_eq!(traced.interactions, 1);
        Ok(())
    }

    #[test]
    fn detector_absorbs_and_counts_as_delivered() -> Result<()> {
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(
            plane(3.0, Arc::new(Reflective::default()))?,
            air(),
            air(),
        ));
        scene.push(SceneSurface::new(plane(1.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 0.4)?;
        let cfg = TraceConfig::default();
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!((traced.delivered - 0.4).abs() < 1e-15);
        assert_eq!(traced.detector_hits.len(), 1);
        assert_eq!(traced.detector_hits[0].surface, 1);
        assert!(traced.closes(1e-15));
        Ok(())
    }

    #[test]
    fn depth_limit_closes_the_ledger() -> Result<()> {
        // Two parallel mirrors facing each other: the ray bounces for ever.
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(
            plane(0.0, Arc::new(Reflective::default()))?,
            air(),
            air(),
        ));
        scene.push(SceneSurface::new(
            plane(1.0, Arc::new(Reflective::default()))?,
            air(),
            air(),
        ));
        let ray = Ray::new(Vec3::new(0.0, 0.0, 0.5), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::default().with_max_depth(6);
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!(traced.closes(1e-12), "ledger: {traced:?}");
        assert!(traced.cutoff > 0.99);
        assert!(traced.escaped.abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn a_fresnel_split_ledger_closes() -> Result<()> {
        let mut scene = Scene::new();
        let mut surface = plane(1.0, Arc::new(Refractive { branching: true }))?;
        surface.coating = Some(Arc::new(taffeta_core::coating::FresnelCoating));
        scene.push(SceneSurface::new(surface, air(), glass(1.5)));
        scene.push(SceneSurface::new(plane(4.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::deterministic();
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        // 4 % reflected back out of the scene, 96 % delivered.
        assert!((traced.delivered - 0.96).abs() < 1e-12);
        assert!((traced.escaped - 0.04).abs() < 1e-12);
        assert!(traced.closes(1e-12));
        assert_eq!(traced.detector_hits.len(), 1);
        Ok(())
    }

    #[test]
    fn the_energy_cutoff_drops_the_weak_branch_and_books_it() -> Result<()> {
        let mut scene = Scene::new();
        let mut surface = plane(1.0, Arc::new(Refractive { branching: true }))?;
        surface.coating = Some(Arc::new(taffeta_core::coating::FresnelCoating));
        scene.push(SceneSurface::new(surface, air(), glass(1.5)));
        scene.push(SceneSurface::new(plane(4.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        // 0.05 sits between the 4 % reflection and the 96 % transmission.
        let cfg = TraceConfig::deterministic().with_energy_cutoff(0.05);
        assert!((cfg.energy_cutoff - 0.05).abs() < f64::EPSILON);
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        assert!((traced.delivered - 0.96).abs() < 1e-12);
        assert!(
            (traced.cutoff - 0.04).abs() < 1e-12,
            "the reflection is cut: {traced:?}"
        );
        assert!(traced.escaped.abs() < 1e-15);
        assert!(traced.closes(1e-12));
        Ok(())
    }

    #[test]
    fn paths_record_the_interactions() -> Result<()> {
        let mut scene = Scene::new();
        let mut surface = plane(1.0, Arc::new(Refractive { branching: true }))?;
        surface.coating = Some(Arc::new(taffeta_core::coating::FresnelCoating));
        scene.push(SceneSurface::new(surface, air(), glass(1.5)));
        scene.push(SceneSurface::new(plane(4.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::zeros(), Vec3::z(), 550.0, 1.0)?;
        let cfg = TraceConfig::deterministic().recording(4);
        let traced = Tracer::new(&scene, &cfg).trace_one(&ray, 1)?;
        let path = traced
            .paths
            .first()
            .ok_or(crate::error::Error::InvalidParameter("no path".into()))?;
        assert_eq!(path.len(), 1);
        assert_eq!(path.surface_ids().next(), Some(0));
        assert_eq!(path.orders(), Vec::<i32>::new());
        Ok(())
    }

    #[test]
    fn roulette_is_reproducible_per_seed_and_closes() -> Result<()> {
        let mut scene = Scene::new();
        scene.push(SceneSurface::new(plane(2.0, Arc::new(Absorbing))?, air(), air()).detector());
        let mut splitter = plane(0.0, Arc::new(Refractive { branching: true }))?;
        splitter.coating = Some(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.3)));
        let mut splitter = splitter;
        splitter.aperture = Some(Aperture::circular(20.0));
        scene.push(SceneSurface::new(splitter, air(), glass(1.5)));
        let rays = (0..16)
            .map(|i| Ray::new(Vec3::new(f64::from(i) * 0.1, 0.0, -1.0), Vec3::z(), 550.0, 1.0))
            .collect::<core::result::Result<Vec<_>, _>>()?;
        let cfg = TraceConfig::roulette(7);
        let tracer = Tracer::new(&scene, &cfg);
        let first = tracer.trace(&rays)?;
        let second = tracer.trace(&rays)?;
        assert_eq!(first, second);
        for result in &first {
            assert!(result.closes(1e-12), "ledger: {result:?}");
        }
        Ok(())
    }

    #[test]
    fn roulette_mean_matches_the_deterministic_split() -> Result<()> {
        // 30 % reflected, 70 % transmitted, both leaving the scene: the
        // reflected share escapes upward, the transmitted one hits a detector.
        let mut scene = Scene::new();
        let mut splitter = plane(0.0, Arc::new(Refractive { branching: true }))?;
        splitter.coating = Some(Arc::new(taffeta_core::coating::IdealCoating::splitter(0.3)));
        splitter.aperture = Some(Aperture::circular(20.0));
        scene.push(SceneSurface::new(splitter, air(), air()));
        scene.push(SceneSurface::new(plane(2.0, Arc::new(Absorbing))?, air(), air()).detector());
        let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), 550.0, 1.0)?;

        let deterministic = Tracer::new(&scene, &TraceConfig::deterministic()).trace_one(&ray, 0)?;
        assert!((deterministic.delivered - 0.7).abs() < 1e-12);

        let trials = 40_000;
        let cfg = TraceConfig::roulette(11);
        let tracer = Tracer::new(&scene, &cfg);
        let rays = vec![ray; trials];
        let results = tracer.trace(&rays)?;
        let n = results.len() as f64;
        let mean = results.iter().map(|r| r.delivered).sum::<f64>() / n;
        let var = results.iter().map(|r| (r.delivered - mean).powi(2)).sum::<f64>() / (n - 1.0);
        let se = (var / n).sqrt();
        assert!(
            (mean - deterministic.delivered).abs() <= 3.0 * se,
            "mean {mean}, se {se}"
        );
        Ok(())
    }
}
