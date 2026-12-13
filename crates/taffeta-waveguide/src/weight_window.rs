//! Adjoint-driven Russian roulette and splitting (ADRRS, M3).
//!
//! Implements weight windows driven by an adjoint importance estimate `I(x)`
//! following Vorba and Křivánek (2016), *"Adjoint-driven Russian roulette and
//! splitting in light transport simulation"*, ACM TOG 35(4),
//! doi `10.1145/2897824.2925912` (ideas and formulas only; no external code).
//!
//! At each undetermined (`Worth::Draw`) outgoing branch with weight `w` and
//! adjoint eyebox importance `I(x)` (expected eyebox power per unit branch
//! power), the branch's expected eyebox contribution `v = w · I(x)` is kept
//! inside a weight window `[d_low, d_high]` around the target contribution `C`:
//!
//! ```text
//! d_low  = 2 / (1 + s) · C
//! d_high = 2 · s / (1 + s) · C = s · d_low
//! ```
//!
//! where `s = window_size >= 1.0` (paper default `5.0`):
//! - **`v < d_low` (Russian roulette):** survive with probability
//!   `p = clamp(v / C, min_survival, 1.0)`; survivors carry weight `w / p`
//!   (and field `E / sqrt(p)` in polarized mode). The defensive floor
//!   `min_survival > 0` guarantees unbiasedness even when `I(x)` is wrong or
//!   falsely zero.
//! - **`d_low <= v <= d_high` (inside window):** continue with 1 copy of
//!   weight `w`.
//! - **`v > d_high` (splitting):** split into
//!   `n = clamp(ceil(v / d_high), 2, max_splits)` copies of weight `w / n`
//!   (and field `E / sqrt(n)`), each given an independent deterministic RNG
//!   stream derived from its parent's sample id and copy index via
//!   [`Rng::split_seed`](crate::Rng::split_seed).
//!
//! # Two importance sources behind [`AdjointImportance`]
//!
//! 1. [`BeamAdjointImportance`]: exact eyebox power per unit input power per
//!    `(surface, side, direction_class, region)` on planar scenes, built by
//!    running M1's forward [`BeamTracer`] and back-propagating
//!    delivered eyebox power through the beam tree in one linear reverse pass.
//! 2. [`GuideAdjointImportance`]: learned eyebox importance from J3's
//!    [`RouletteGuide`] pilot table, for curved/freeform or other scenes that
//!    M1 refuses.

use std::sync::Arc;

use taffeta_core::Vec3;
use taffeta_core::interaction::BranchKind;

use crate::beam::{BeamConfig, BeamLaunch, BeamTracer};
use crate::error::{Error, Result};
use crate::guide::RouletteGuide;
use crate::rng::Rng;
use crate::scene::Scene;

/// Default weight-window width ratio `s = d_high / d_low` (wide enough that
/// the main guided chain stays inside `[d_low, d_high]` without being killed
/// or wastefully root-split, while weak ghosts below `d_low` are culled by RR
/// and over-weighted survivors above `d_high` are split back into the window).
pub const DEFAULT_WINDOW_SIZE: f64 = 50.0;

/// Default maximum copies created at a single splitting event.
pub const DEFAULT_MAX_SPLITS: usize = 8;

/// Default defensive lower bound on Russian-roulette survival probability.
pub const DEFAULT_MIN_SURVIVAL: f64 = 0.1;

/// Default multiplier applied to [`AdjointImportance::launch_importance`] when
/// [`WeightWindowConfig::target_contribution`] is not explicitly set.
///
/// With `DEFAULT_WINDOW_SIZE = 50.0`, `C = 0.50 * launch_importance` places
/// `d_low ≈ 0.0196 * launch_importance` and `d_high ≈ 0.98 * launch_importance`.
pub const DEFAULT_TARGET_FRACTION: f64 = 0.50;

/// Default minimum cosine similarity (`cos(~18°)`) when matching a ray
/// direction against a [`BeamAdjointImportance`] direction class.
pub const DEFAULT_DIRECTION_COS_TOL: f64 = 0.95;

/// State of an outgoing branch leaving an interaction, used to query its
/// adjoint eyebox importance `I(x)`.
#[derive(Debug, Clone, Copy)]
pub struct ImportanceQuery {
    /// Surface id the branch is leaving.
    pub surface: usize,
    /// `true` if the incident ray struck the front face of `surface`.
    pub front_face: bool,
    /// `true` if the outgoing branch leaves into the `+z` (front) half-space
    /// of `surface`'s local frame.
    pub outgoing_front: bool,
    /// Incident cosine `incident_dir.dot(&local_normal)` (for J3 guide lookup).
    pub incident_cos: f64,
    /// Outgoing unit direction in world coordinates (for M1 direction-class
    /// lookup).
    pub direction: Vec3,
    /// Outgoing branch kind (for J3 guide lookup).
    pub kind: BranchKind,
    /// Region index on `surface` (`0` for default or non-regional surfaces,
    /// `idx + 1` for [`Regional`](crate::Regional) region `idx`).
    pub region: usize,
}

/// Adjoint eyebox importance estimate `I(x)` for ADRRS weight windows.
///
/// Returns the estimated expected eyebox power per unit branch power for a
/// branch leaving the queried state, or `None` when the state is unknown.
pub trait AdjointImportance: Send + Sync + std::fmt::Debug {
    /// Estimated eyebox power per unit branch power at `query`, in `[0, ∞)`,
    /// or `None` if unknown.
    fn importance(&self, query: &ImportanceQuery) -> Option<f64>;

    /// Estimated total eyebox power per unit input power for the launch, used
    /// to derive the default target contribution `C` when
    /// [`WeightWindowConfig::target_contribution`] is `None`.
    fn launch_importance(&self) -> Option<f64> {
        None
    }
}

/// One direction-class entry in a [`BeamAdjointImportance`] `(surface, side)`
/// bucket.
#[derive(Debug, Clone, PartialEq)]
pub struct BeamImportanceEntry {
    /// Region index (`0` for default / non-regional, `idx + 1` for region `idx`).
    pub region: usize,
    /// Unit outgoing direction in world coordinates.
    pub direction: Vec3,
    /// Exact eyebox power delivered per unit beam power leaving this class.
    pub importance: f64,
    /// Total beam power observed in this class during the M1 build.
    pub total_power: f64,
}

/// Exact adjoint eyebox importance built from M1 planar beam tracing.
///
/// Stores the power-weighted exact downstream eyebox power per unit beam power
/// for every `(surface, outgoing_side, direction_class, region)` reached by
/// one or more [`BeamLaunch`]es on a planar [`Scene`].
///
/// # Why forward M1 + back-propagation rather than a reverse adjoint trace
///
/// 1. Forward M1 uses the exact same `Interaction::interact`, coatings,
///    `Regional` footprints, diffraction order tables and `WallBehaviour` as
///    the forward ray tracer, without requiring inverse/adjoint kernels for
///    asymmetric grating tables or one-way couplers.
/// 2. Forward M1 discovers the exact finite set of reachable
///    `(surface, side, direction_class, region)` states automatically, without
///    discretizing exit angles at the eyebox.
/// 3. Because optical transport is linear, one $O(N_{\text{beams}})$ reverse
///    pass from detector leaves to parents computes the exact downstream
///    eyebox power per unit power for every reachable class with zero extra
///    visibility queries.
#[derive(Debug, Clone)]
pub struct BeamAdjointImportance {
    /// Indexed by `surface * 2 + usize::from(outgoing_front)`.
    slots: Vec<Vec<BeamImportanceEntry>>,
    /// Total eyebox power divided by total launch power.
    launch_imp: Option<f64>,
    /// Minimum dot product `entry.direction.dot(&query.direction)` for a match.
    cos_tol: f64,
}

impl BeamAdjointImportance {
    /// Builds an exact adjoint importance table from a single [`BeamLaunch`]
    /// on a planar `scene`, targeting `eyebox_detector`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `scene` contains a curved surface (M1
    /// refuses non-planar scenes by name) or if `launch` / `config` fail
    /// beam tracing validation.
    pub fn from_launch(
        scene: &Scene,
        config: &BeamConfig,
        launch: &BeamLaunch,
        eyebox_detector: usize,
    ) -> Result<Self> {
        Self::from_launches(scene, config, std::slice::from_ref(launch), eyebox_detector)
    }

    /// Builds an exact adjoint importance table aggregated over multiple
    /// [`BeamLaunch`]es (e.g. multiple fields or wavelengths) on a planar
    /// `scene`, targeting `eyebox_detector`.
    ///
    /// # Errors
    /// As [`Self::from_launch`].
    pub fn from_launches(
        scene: &Scene,
        config: &BeamConfig,
        launches: &[BeamLaunch],
        eyebox_detector: usize,
    ) -> Result<Self> {
        let tracer = BeamTracer::new(scene, config)?;
        tracer.adjoint_importance(launches, eyebox_detector)
    }

    /// Constructs a table from pre-aggregated slots (used internally by
    /// [`BeamTracer::adjoint_importance`]).
    pub(crate) fn from_slots(slots: Vec<Vec<BeamImportanceEntry>>, launch_imp: Option<f64>) -> Self {
        Self {
            slots,
            launch_imp,
            cos_tol: DEFAULT_DIRECTION_COS_TOL,
        }
    }

    /// Sets the minimum cosine similarity required to match a query direction
    /// against a stored direction class (default [`DEFAULT_DIRECTION_COS_TOL`]).
    #[must_use]
    pub fn with_direction_cos_tol(mut self, cos_tol: f64) -> Self {
        self.cos_tol = cos_tol.clamp(-1.0, 1.0);
        self
    }

    /// Returns all direction-class entries recorded for `(surface, outgoing_front)`.
    #[must_use]
    pub fn entries(&self, surface: usize, outgoing_front: bool) -> &[BeamImportanceEntry] {
        let idx = surface * 2 + usize::from(outgoing_front);
        self.slots.get(idx).map_or(&[], Vec::as_slice)
    }

    /// Total number of `(surface, side, direction_class, region)` entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.slots.iter().map(Vec::len).sum()
    }

    /// Whether the table contains no entries.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl AdjointImportance for BeamAdjointImportance {
    fn importance(&self, query: &ImportanceQuery) -> Option<f64> {
        let idx = query.surface * 2 + usize::from(query.outgoing_front);
        let entries = self.slots.get(idx)?;
        let mut best_dot = self.cos_tol;
        let mut best_imp = None;
        for entry in entries {
            if entry.region != query.region {
                continue;
            }
            let dot = entry.direction.dot(&query.direction);
            if dot >= best_dot {
                best_dot = dot;
                best_imp = Some(entry.importance);
            }
        }
        if best_imp.is_some() {
            return best_imp;
        }
        // Fallback across regions on the same (surface, side) if the exact
        // region had no beam in the launch.
        for entry in entries {
            let dot = entry.direction.dot(&query.direction);
            if dot >= best_dot {
                best_dot = dot;
                best_imp = Some(entry.importance);
            }
        }
        best_imp
    }

    fn launch_importance(&self) -> Option<f64> {
        self.launch_imp
    }
}

/// Learned adjoint eyebox importance backed by J3's [`RouletteGuide`] pilot
/// table, for scenes that M1 refuses (curved/freeform surfaces, finite-distance
/// sources, etc.).
#[derive(Debug, Clone)]
pub struct GuideAdjointImportance {
    guide: RouletteGuide,
}

impl GuideAdjointImportance {
    /// Wraps a frozen [`RouletteGuide`] as an [`AdjointImportance`] source.
    #[must_use]
    pub fn new(guide: RouletteGuide) -> Self {
        Self { guide }
    }

    /// Borrows the underlying [`RouletteGuide`].
    #[must_use]
    pub fn guide(&self) -> &RouletteGuide {
        &self.guide
    }
}

impl AdjointImportance for GuideAdjointImportance {
    fn importance(&self, query: &ImportanceQuery) -> Option<f64> {
        self.guide
            .expected_return(query.surface, query.kind, query.front_face, query.incident_cos)
    }

    fn launch_importance(&self) -> Option<f64> {
        self.guide.launch_return()
    }
}

/// Splitting and weight-window diagnostics collected during one ray trace.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SplitStats {
    /// Number of splitting events that produced `n >= 2` copies.
    pub split_events: u32,
    /// Total extra copies spawned (`sum(n - 1)` across all splitting events).
    pub copies_spawned: u32,
    /// Maximum number of splitting events along any single root-to-leaf path.
    pub max_splits_on_path: u32,
    /// Number of splitting events where [`WeightWindowConfig::max_splits`]
    /// capped the requested copy count.
    pub cap_hits: u32,
    /// Peak depth (number of elements) of the pending ray stack during this
    /// trace (populated when weight windows are active).
    pub peak_pending: usize,
}

/// Action decided by the weight window for one outgoing branch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum WindowDecision {
    /// Branch falls inside `[d_low, d_high]` (or importance is unknown):
    /// continue unchanged with 1 copy.
    Keep,
    /// Branch fell below `d_low` and lost Russian roulette: terminate.
    Kill,
    /// Branch fell below `d_low` and survived Russian roulette with
    /// probability `1 / inv_p`: multiply energy by `inv_p` (and field by
    /// `inv_p.sqrt()`).
    Survive { inv_p: f64 },
    /// Branch exceeded `d_high`: split into `copies >= 2` independent copies,
    /// each carrying `1 / copies` of the branch's energy (and field scaled by
    /// `1 / sqrt(copies)`).
    Split { copies: usize, capped: bool },
}

/// Configuration for Adjoint-Driven Russian Roulette and Splitting (ADRRS).
#[derive(Debug, Clone)]
pub struct WeightWindowConfig {
    /// Adjoint eyebox importance source `I(x)`.
    pub importance: Arc<dyn AdjointImportance>,
    /// Explicit target eyebox contribution `C` per unit launch energy.
    /// When `None`, derived as
    /// `importance.launch_importance().unwrap_or(1.0) * target_fraction`.
    pub target_contribution: Option<f64>,
    /// Multiplier on [`AdjointImportance::launch_importance`] when
    /// [`Self::target_contribution`] is `None`. Defaults to
    /// [`DEFAULT_TARGET_FRACTION`].
    pub target_fraction: f64,
    /// Weight-window width ratio `s = d_high / d_low >= 1.0`. Defaults to
    /// [`DEFAULT_WINDOW_SIZE`] (`5.0`, Vorba & Křivánek 2016).
    pub window_size: f64,
    /// Hard cap on copies spawned at a single splitting event. Defaults to
    /// [`DEFAULT_MAX_SPLITS`] (`8`).
    pub max_splits: usize,
    /// Defensive minimum survival probability for Russian roulette (`> 0.0`).
    /// Defaults to [`DEFAULT_MIN_SURVIVAL`] (`0.01`).
    pub min_survival: f64,
}

impl PartialEq for WeightWindowConfig {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.importance, &other.importance)
            && self.target_contribution == other.target_contribution
            && self.target_fraction == other.target_fraction
            && self.window_size == other.window_size
            && self.max_splits == other.max_splits
            && self.min_survival == other.min_survival
    }
}

impl WeightWindowConfig {
    /// Creates a weight-window configuration with the default ADRRS parameters
    /// (`window_size = 5.0`, `max_splits = 8`, `min_survival = 0.01`,
    /// `target_fraction = 0.25`).
    #[must_use]
    pub fn new(importance: Arc<dyn AdjointImportance>) -> Self {
        Self {
            importance,
            target_contribution: None,
            target_fraction: DEFAULT_TARGET_FRACTION,
            window_size: DEFAULT_WINDOW_SIZE,
            max_splits: DEFAULT_MAX_SPLITS,
            min_survival: DEFAULT_MIN_SURVIVAL,
        }
    }

    /// Sets an explicit target contribution `C` (per unit launch energy).
    #[must_use]
    pub fn with_target_contribution(mut self, target: f64) -> Self {
        self.target_contribution = Some(target);
        self
    }

    /// Sets the multiplier applied to `launch_importance()` when
    /// `target_contribution` is not explicitly specified.
    #[must_use]
    pub fn with_target_fraction(mut self, fraction: f64) -> Self {
        self.target_fraction = fraction;
        self
    }

    /// Sets the window width ratio `s = d_high / d_low >= 1.0`.
    #[must_use]
    pub fn with_window_size(mut self, size: f64) -> Self {
        self.window_size = size;
        self
    }

    /// Sets the per-event split cap (`>= 1`).
    #[must_use]
    pub fn with_max_splits(mut self, max_splits: usize) -> Self {
        self.max_splits = max_splits;
        self
    }

    /// Sets the defensive minimum survival probability in `(0, 1]`.
    #[must_use]
    pub fn with_min_survival(mut self, min_survival: f64) -> Self {
        self.min_survival = min_survival;
        self
    }

    /// Validates the weight-window parameters.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `window_size < 1.0`, `max_splits == 0`,
    /// `min_survival` is not in `(0, 1]`, or `target_contribution` /
    /// `target_fraction` is not positive and finite.
    pub fn validate(&self) -> Result<()> {
        if !(self.window_size.is_finite() && self.window_size >= 1.0) {
            return Err(Error::InvalidParameter(format!(
                "weight window size must be finite and >= 1.0, got {}",
                self.window_size
            )));
        }
        if self.max_splits == 0 {
            return Err(Error::InvalidParameter(
                "weight window max_splits must be at least 1".into(),
            ));
        }
        if !(self.min_survival.is_finite() && self.min_survival > 0.0 && self.min_survival <= 1.0) {
            return Err(Error::InvalidParameter(format!(
                "weight window min_survival must be in (0, 1], got {}",
                self.min_survival
            )));
        }
        if let Some(c) = self.target_contribution {
            crate::error::positive(c, "weight window target_contribution")?;
        } else {
            crate::error::positive(self.target_fraction, "weight window target_fraction")?;
        }
        Ok(())
    }

    /// Resolves the target contribution `C` for a ray launched with
    /// `ray_input_energy`.
    #[inline]
    pub(crate) fn resolved_target(&self, ray_input_energy: f64) -> f64 {
        let base = self
            .target_contribution
            .unwrap_or_else(|| self.importance.launch_importance().unwrap_or(1.0) * self.target_fraction);
        base * ray_input_energy
    }

    /// Applies the ADRRS weight-window decision rule to a branch of weight
    /// `weight` leaving `query`.
    #[inline]
    pub(crate) fn decide(
        &self,
        weight: f64,
        ray_input_energy: f64,
        query: &ImportanceQuery,
        rng: &mut Rng,
    ) -> WindowDecision {
        let c = self.resolved_target(ray_input_energy);
        if !(c > 0.0 && c.is_finite()) {
            return WindowDecision::Keep;
        }
        let Some(raw_imp) = self.importance.importance(query) else {
            return WindowDecision::Keep;
        };
        if !(raw_imp >= 0.0 && raw_imp.is_finite()) {
            return WindowDecision::Keep;
        }
        // Defensive importance floor (5 % of launch importance): prevents
        // false zeros from coarse M1 cutoffs or under-sampled pilot cells
        // from triggering cascading `min_survival^k` extinction across bounces
        // while keeping dead ghosts well below `d_low`.
        let imp_floor = self
            .importance
            .launch_importance()
            .filter(|v| *v > 0.0 && v.is_finite())
            .map_or(0.0, |l| 0.05 * l);
        let imp = raw_imp.max(imp_floor);
        let v = weight * imp;
        let s = self.window_size.max(1.0);
        let d_low = (2.0 / (1.0 + s)) * c;
        let d_high = d_low * s;

        if v < d_low {
            // Smooth survival probability `v / d_low` -> 1 as `v -> d_low`,
            // bringing survivors onto the lower edge of the window without a
            // discontinuous jump when `window_size` is wide.
            let p = (v / d_low).clamp(self.min_survival, 1.0);
            if p >= 1.0 {
                WindowDecision::Keep
            } else if rng.next_f64() < p {
                WindowDecision::Survive { inv_p: 1.0 / p }
            } else {
                WindowDecision::Kill
            }
        } else if v > d_high {
            let max_s = self.max_splits.max(1);
            if max_s <= 1 {
                return WindowDecision::Keep;
            }
            let raw = (v / d_high).ceil();
            if !raw.is_finite() || raw <= 1.0 {
                return WindowDecision::Keep;
            }
            #[allow(clippy::cast_precision_loss)]
            let max_f = max_s as f64;
            let capped = raw > max_f;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let copies = if capped { max_s } else { (raw as usize).clamp(2, max_s) };
            WindowDecision::Split { copies, capped }
        } else {
            WindowDecision::Keep
        }
    }
}
