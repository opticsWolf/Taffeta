//! A precomputed lookup table of a multilayer coating's amplitudes.
//!
//! Traced rays meet a coating millions of times at continuously varying angles
//! and wavelengths. Solving navette per hit costs microseconds; a table plus a
//! bilinear interpolation costs nanoseconds, at an error the builder measures
//! and reports ([`CoatingLut::max_error`]).
//!
//! # What is tabulated
//!
//! - **Angles**, on **cos θ in the incidence medium**, from grazing (0) to
//!   normal (1), uniformly or from an explicit list.
//! - **The critical angle** of each side (a back-side ray into a lower index)
//!   is an exact node, with a `√`-graded band on either side of it: see
//!   [`CoatingLutBuilder::critical_nodes`] and [`with_critical_nodes`]. The
//!   reflected phase varies as `√|cos_c − cos θ|` there — the physics of a
//!   wave at the critical angle — so it turns over inside one cell of a grid
//!   that is uniform in cos θ.
//! - **Wavelengths**, a range plus step or an explicit list, uniform.
//! - **Both sides**: `front` (a ray arriving from the front, into the back
//!   medium) and `back` (the films reversed, from the back medium into the
//!   front one).
//!
//! Each node holds the four complex amplitudes `r_s, r_p, t_s, t_p` exactly as
//! the solve returns them — navette's convention, which is that of
//! [`taffeta_core::polarization`]: `r_p = +r_s` at normal incidence, and `t_p`
//! a tangential-field ratio that [`CoatingLut::jones`] converts on the way into
//! a matrix — plus four real power ratios from which
//! [`taffeta_core::fresnel::Power`] is read: `R_s, R_p` and the two
//! absorptances `A_s, A_p`. Transmittance is derived,
//! `T = max(0, 1 − R − A)`, so `R + T + A = 1` holds by construction at every
//! point of the table and `A ≥ 0` is preserved by the interpolation (a
//! bilinear combination of non-negative node values is non-negative).
//!
//! # Layout
//!
//! Two flat allocations, node-major so that the four channels of a node share
//! one 64-byte block:
//!
//! ```text
//! node    = cos_index · n_wavelengths + wavelength_index
//! complex = amplitudes[(side · n_nodes + node) · 4 + channel]
//! real    = powers    [(side · n_nodes + node) · 4 + channel]
//! ```
//!
//! with `side` 0 = front, 1 = back; complex `channel` 0..4 = `rs, rp, ts, tp`;
//! real `channel` 0..4 = `R_s, R_p, A_s, A_p`.
//!
//! # The blend is phase-aware
//!
//! A cell is not blended in cos θ. What turns over at the critical angle is the
//! *exit* wave: `cosθ₂ = √(1 − (n₁sinθ₁/n₂)²)` is real and small in the
//! propagating segment and purely imaginary (`iκ`) past the critical angle, and
//! both `q = Re cosθ₂` and `κ = Im cosθ₂` behave like `√|cosθ − cos_c|` there.
//! A straight line in cos θ therefore cuts across the square-root kink, which is
//! where the `8e-3 … 1.4e-2` errors in the cells next to the critical angle came
//! from. This table blends in the **signed exit cosine**
//!
//! ```text
//! v(cos θ) = q   (the propagating segment)      −κ   (the total-reflection segment)
//! ```
//!
//! which is one monotone coordinate through both segments and through the
//! critical angle itself, where it is 0. The angle axis is thus split at the
//! critical angle of *every* wavelength — the coordinate is evaluated with the
//! query's own media, so a dispersive medium moves the split with it — while the
//! nodes stay a single list of cosines. See [`blend_coordinate`].
//!
//! In the total-internal-reflection segment `|r| = 1` to the solver's rounding
//! and only the *phase* moves, so the two reflection channels are blended
//! log-polar there (`ln|r|` and the phase, lifted into one branch before the
//! blend) instead of as real and imaginary parts: a straight line between two
//! points of the unit circle cuts inside it, which biases `R` low and drags the
//! phase with it. Where `|r|` is not close to one — a lossy stack above an
//! evanescent exit, or any point of the propagating segment — the real and
//! imaginary parts are blended instead; the threshold is
//! [`LOG_POLAR_MIN_MODULUS`].
//!
//! # Lookup
//!
//! [`CoatingLut::lookup`] and [`CoatingLut::lookup_amplitudes`] are
//! allocation-free: two axis searches, one square root for the blend coordinate
//! and a bilinear blend. They answer `None` for a query outside the tabulated
//! grid, or for one whose ambient media differ from the tabulated ones by more
//! than 1e-9 (complex magnitude, with a per-wavelength allowance for a
//! dispersive medium).
//!
//! [`CoatingLut::response`] and [`CoatingLut::amplitudes`] — the doors the
//! tracer uses — never clamp silently: an unserved query is answered by the
//! exact [`NavetteCoating`] path and counted in [`CoatingLut::fallbacks`]. The
//! fallible door, [`taffeta_core::Coating::try_response`], is the one that
//! refuses instead: its `Err` says the query is outside the table.
//!
//! # Accuracy, and where it ends
//!
//! The builder measures its own error at the midpoint of **every** cell of both
//! sides and reports three numbers:
//!
//! - [`CoatingLut::max_error`] — the error of the *modulus*,
//!   `||a| − |a|̂|| / max(|a|̂, 1)`, i.e. absolute for an amplitude a propagating
//!   wave can carry and relative above it. The scaling is not cosmetic:
//!   navette's tangential `t_p` is
//!   `cosθ₂/cosθ₁` times the field ratio, so on a total-reflection side it
//!   carries a `1/cosθ₁` and reaches `1.3e2` at the grazing node of a 12-layer
//!   mirror. An absolute norm over that divergence is not a measure of anything
//!   a ray sees — it is what once made a coarse Bragg mirror report an error of
//!   `1.2e2` while its powers were exact to `1e-6`.
//! - [`CoatingLut::max_phase_error`] — radians, over the reflection channels and
//!   only where `|r| ≥` [`PHASE_MIN_MODULUS`], because the phase of a vanishing
//!   amplitude has no content.
//! - [`CoatingLut::max_power_error`] — the largest `|ΔR|` or `|ΔT|` of either
//!   polarization, which is what an energy-budgeting tracer consumes.
//!
//! [`CoatingLutBuilder::target_error`] and
//! [`CoatingLutBuilder::target_phase_error`] turn these into gates, and the
//! builder refines **only the cells that fail**: see
//! [`CoatingLutBuilder::build`]. [`CoatingLut::target_met`] says whether both
//! were reached before the node budget ended the search.
//!
//! Two regions cannot be held to a tight target, and the numbers say so instead
//! of pretending otherwise; in both the error is the interpolation's, not the
//! solver's:
//!
//! - **The cell that holds a zero of `r_p`**, which is what "the first cell
//!   from grazing" really is: a multilayer's p-reflectance minimum sits below
//!   `cos θ ≈ 0.05`, and the phase turns over by π across it, so the cell
//!   containing that zero cannot pass a tight phase gate at any width the
//!   table can afford.
//!   [`CoatingLutBuilder::grazing_nodes`] grades the band — nodes at
//!   `(k/n)²` towards grazing, the mirror image of the critical band's grading
//!   — and that is what takes the *amplitude* and *power* there from `2e-2` to
//!   `2e-3`; the phase is then bounded by the zero, not by the grid:
//!
//!   ```text
//!   r(cos θ) = c·(cos θ − cos θ_z) + O((cos θ − cos θ_z)²),   c ≠ 0,
//!   |Δ phase| ≈ h²·|r''| / (8·|r(mid)|)   at a cell midpoint `mid`, width `h`,
//!   ```
//!
//!   so with the gate's own floor `|r| ≥ PHASE_MIN_MODULUS` the cell must be
//!   narrower than `√(8·ε·PHASE_MIN_MODULUS / |r''|)` to meet a tolerance `ε`.
//!   Measured on the 12-layer mirror's `r_p` (`|dr/dcos θ| ≈ 2.6e2`,
//!   `|r''| ≈ 3e4`): a `1e-3 rad` gate needs `h ≈ 1e-5`, five orders of
//!   magnitude more angle nodes than a table is for, and the builder reports
//!   the achieved `2.5e-3 rad` with `target_met() == false` rather than
//!   pretending. The powers stay exact at grazing too (`R = 1`, `T = 0`), and
//!   the vanishing modulus is why the phase gate only applies where `|r|` is
//!   not tiny.
//! - **The transmission channels above an evanescent exit.** No power is
//!   transmitted there (`T = 0` to the solver's rounding), the Jones door
//!   returns its zero limit, and navette's tangential `t_p` is unbounded: the
//!   measure therefore reports those channels only where a wave propagates, and
//!   counts the cells it did not measure
//!   ([`CoatingLut::evanescent_transmissions_skipped`]) rather than hiding them.
//!
//! The one hard limit is the solver's input: navette takes **sin θ**, so an
//! incidence cosine below about `1.5e-8` (the resolution of `1 − sin²θ` in
//! double precision) cannot be represented at all. That is filed upstream as
//! <https://github.com/opticsWolf/Navette/issues/4>. At `sin θ = 1` exactly,
//! i.e. `cos θ = 0`, navette answers the physical limit (`r_s = −1`,
//! `r_p = +1`, nothing transmitted), which is what the table's first node
//! stores.

use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use taffeta_core::Material;
use taffeta_core::coating::{Coating, CoatingError as CoreCoatingError};
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::polarization::{JonesMatrix, field_amplitudes};
use taffeta_core::snell::Side;

use crate::coating::{NavetteCoating, solve_grid};
use crate::error::CoatingError;
use crate::registry::MaterialRegistry;
use crate::stack::LayerStack;

/// Intervals of the default cos θ grid (so 65 nodes).
pub const DEFAULT_ANGLE_INTERVALS: usize = 64;
/// Start of the default wavelength range, in nm.
pub const DEFAULT_WAVELENGTH_FIRST_NM: f64 = 400.0;
/// End of the default wavelength range, in nm.
pub const DEFAULT_WAVELENGTH_LAST_NM: f64 = 700.0;
/// Default wavelength step, in nm.
pub const DEFAULT_WAVELENGTH_STEP_NM: f64 = 1.0;
/// Default ceiling on the number of nodes per side: cos nodes × wavelengths.
///
/// A node costs 96 bytes in the table (64 of amplitudes, 32 of powers), per
/// side, so this cap is a 50 MB table.
pub const DEFAULT_MAX_NODES: usize = 1 << 18;

/// Graded nodes the builder adds on each side of a critical angle.
///
/// They cost `2 × this` nodes per side with a critical angle, and they are what
/// buys the total-internal-reflection region its accuracy; see
/// [`CoatingLutBuilder::critical_nodes`].
pub const DEFAULT_CRITICAL_NODES: usize = 96;

/// Nodes graded toward grazing by default, on top of whatever angle grid the
/// caller gives.
///
/// They cost `n − 1` angle nodes and they are what buys the first cell from
/// grazing its accuracy, the way [`DEFAULT_CRITICAL_NODES`] buys the critical
/// band its own. 32 takes the measured amplitude and power error of the test
/// stacks between `1.3e-2` and `5.0e-2` down to `3.4e-4`–`4.8e-3`, for `+7 %`
/// of the angles on the default grid. Turn them off with
/// [`CoatingLutBuilder::grazing_nodes`]`(0)`.
pub const DEFAULT_GRAZING_NODES: usize = 32;

/// Smallest modulus at which a reflection channel is blended log-polar.
///
/// `ln|r|` is the right coordinate where `|r| ≈ 1` — the whole
/// total-internal-reflection segment — and the wrong one where `|r|` spans
/// decades inside a cell, because the geometric mean of `1e-3` and `1` is
/// `3e-2` where the linear mean is `0.5`. This threshold keeps both regimes
/// honest: at and above it the modulus runs at most a factor of two across the
/// cell, so `ln|r|` is nearly linear, and below it the real and imaginary parts
/// are blended instead. Every corner of the cell has to clear the threshold
/// before the cell is blended log-polar.
pub const LOG_POLAR_MIN_MODULUS: f64 = 0.5;

/// Smallest modulus at which a phase error is measured.
///
/// The phase of a coefficient that is vanishing has no content — `arg(0)` is
/// any angle — so a cell's phase is only judged against a reflection amplitude
/// of at least this size, and only the reflection channels are judged at all.
pub const PHASE_MIN_MODULUS: f64 = 1e-3;

/// Rounds of per-cell refinement the builder will run while chasing a target.
const MAX_REFINEMENT_ROUNDS: usize = 8;
/// Grid points one navette solve may carry; a bigger grid is split along the
/// wavelength axis into chunks of at most this many points.
const CHUNK_POINTS: usize = 1 << 16;
/// Tolerance, in index units, on "the tracer's medium is the tabulated one".
const MEDIA_TOLERANCE: f64 = 1e-9;
/// A critical angle closer than this to an existing node is not inserted again.
const NODE_EPSILON: f64 = 1e-12;
/// Side index of a ray arriving on the stack's front.
const FRONT: usize = 0;
/// Side index of a ray arriving on the stack's back.
const BACK: usize = 1;
/// Channels stored per node: `rs, rp, ts, tp` (complex) or `R_s, R_p, A_s, A_p` (real).
const CHANNELS: usize = 4;
/// The leading channels that are reflection amplitudes, `rs` and `rp`.
const REFLECTION_CHANNELS: usize = 2;

/// The cos θ band a table's critical angle spans, as `(low, high)` in cos θ:
/// the lowest and the highest the critical cos θ takes over the tabulated
/// wavelengths. Both ends are exact nodes of the cos θ grid; they differ only
/// for a dispersive medium, and a cell between them then straddles the critical
/// angle at some wavelength.
///
/// `None` where a side has no total internal reflection at any tabulated
/// wavelength.
pub type CriticalBand = Option<(f64, f64)>;

/// One tabulated axis: ascending nodes, optionally uniform.
#[derive(Debug, Clone, PartialEq)]
struct Axis {
    values: Vec<f64>,
    /// `Some(step)` when `values[i] == values[0] + i·step` for every `i`, which
    /// turns the cell search into arithmetic instead of a binary search.
    uniform_step: Option<f64>,
    /// Where a search over a non-uniform axis starts: `buckets[b]` is the cell
    /// holding the left edge of bucket `b`, so a query needs a handful of node
    /// comparisons instead of a nine-step binary search down a 448-node axis.
    /// Empty for a uniform axis, which has no search at all.
    buckets: Vec<u32>,
}

/// Buckets per node of the axis: the bucket count is `nodes × this`, rounded up
/// to a power of two and capped at 4096, so an axis whose nodes are graded at
/// `1e-4` spacing still puts only a few of them in one bucket. See
/// [`Axis::buckets`].
const BUCKET_DENSITY: usize = 4;

impl Axis {
    /// An axis over already-sorted `values`.
    fn new(values: Vec<f64>) -> Self {
        let uniform_step = if values.len() >= 2 {
            let step = values[1] - values[0];
            let uniform = step > 0.0 && values.windows(2).all(|w| (w[1] - w[0] - step).abs() <= 1e-12 * step);
            uniform.then_some(step)
        } else {
            None
        };
        let buckets = if uniform_step.is_none() {
            Self::buckets_of(&values)
        } else {
            Vec::new()
        };
        Self {
            values,
            uniform_step,
            buckets,
        }
    }

    /// The inverse-lookup index of [`Axis::cell`] over a non-uniform axis: one
    /// entry per bucket, holding the cell of the bucket's **left** edge. A query
    /// never starts past its own cell, and lands within a few nodes of it.
    fn buckets_of(values: &[f64]) -> Vec<u32> {
        if values.len() < 2 {
            return Vec::new();
        }
        let n = (values.len() * BUCKET_DENSITY).next_power_of_two().clamp(64, 4096);
        let (first, span) = (values[0], values[values.len() - 1] - values[0]);
        let cells = values.len() - 1;
        (0..n)
            .map(|b| {
                let edge = first + span * b as f64 / n as f64;
                let lower = values.partition_point(|v| *v <= edge).saturating_sub(1).min(cells - 1);
                lower as u32
            })
            .collect()
    }

    /// Number of nodes.
    fn len(&self) -> usize {
        self.values.len()
    }

    /// The first node.
    fn first(&self) -> f64 {
        self.values.first().copied().unwrap_or_default()
    }

    /// The last node.
    fn last(&self) -> f64 {
        self.values.last().copied().unwrap_or_default()
    }

    /// The cell of a non-uniform axis: the bucket the query falls in, then a
    /// short walk — backwards if the bucket's left edge overshot (the scaled
    /// bucket index is a floating-point estimate), forwards over the graded
    /// nodes a bucket can hold.
    #[inline]
    fn walk_to_cell(&self, x: f64, cells: usize) -> usize {
        let n = self.buckets.len();
        if n == 0 {
            return self
                .values
                .partition_point(|v| *v <= x)
                .saturating_sub(1)
                .min(cells - 1);
        }
        let scale = n as f64 / (self.last() - self.first());
        let mut at = (x - self.first()) * scale;
        at = if at < 0.0 { 0.0 } else { at.min(n as f64 - 1.0) };
        let mut lower = self.buckets[at as usize] as usize;
        while lower > 0 && self.values[lower] > x {
            lower -= 1;
        }
        while lower + 1 < cells && self.values[lower + 1] <= x {
            lower += 1;
        }
        lower
    }

    /// The cell holding `x`: its lower node index and the position inside the
    /// cell in `[0, 1]`. `None` outside the axis, for a non-finite query, or
    /// for an axis with fewer than two nodes.
    #[inline]
    fn cell(&self, x: f64) -> Option<(usize, f64)> {
        if !x.is_finite() || self.values.len() < 2 {
            return None;
        }
        let (first, last) = (self.first(), self.last());
        if x < first || x > last {
            return None;
        }
        let cells = self.values.len() - 1;
        let lower = if let Some(step) = self.uniform_step {
            (((x - first) / step).floor() as usize).min(cells - 1)
        } else {
            self.walk_to_cell(x, cells)
        };
        let (lo, hi) = (self.values[lower], self.values[lower + 1]);
        let fraction = if hi > lo {
            ((x - lo) / (hi - lo)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        Some((lower, fraction))
    }
}

/// The blend coordinate of an incidence cosine: the **signed exit cosine**,
/// `q = Re cosθ₂` in the propagating segment and `−κ = −Im cosθ₂` in the
/// total-internal-reflection segment.
///
/// This is what makes the angle axis phase-aware. The reflected amplitude and
/// phase are smooth functions of the exit wave, not of the incidence angle:
/// `cosθ₂ = √(1 − (n₁sinθ₁/n₂)²)` is real, and falls to zero at the critical
/// angle, and past it the same square root is purely imaginary and grows.
/// Written as one signed square root,
///
/// ```text
/// v = sign(1 − s²)·√|1 − s²|,     s = n₁ sinθ₁ / n₂,
/// ```
///
/// it is monotone and continuous in cos θ through the critical angle, equal to
/// `q` above it and to `−κ` below it, and it is *linear in the square root* on
/// both sides — so a straight line in `v` follows the curve the amplitudes and
/// phases actually take, and the `√|cos θ − cos_c|` kink of a cos θ blend is
/// gone. Evaluated with the query's own media it puts the split at the critical
/// angle of *that* wavelength, which is what a dispersive medium needs.
///
/// Two cases fall back to the plain cosine, where there is nothing to smooth:
/// an **absorbing** medium, which has no critical angle at all (`cosθ₂` never
/// reaches zero and stays complex), and a non-positive index, which is not a
/// medium. `cos_i` is taken as its magnitude, clamped to `[0, 1]`; a non-finite
/// query is answered with 0 rather than propagated.
fn blend_coordinate(cos_i: f64, n1: Index, n2: Index) -> f64 {
    let cos_i = if cos_i.is_finite() {
        cos_i.abs().min(1.0)
    } else {
        return 0.0;
    };
    if !lossless(n1, n2) {
        return cos_i;
    }
    let sin_i = (1.0 - cos_i * cos_i).max(0.0).sqrt();
    exit_cosine(sin_i, n1, n2)
}

/// Whether a medium pair has a real critical angle at all: both lossless and
/// both a medium. An absorbing side keeps the complex cosine, which never
/// reaches zero, and a non-positive index is not a medium.
#[inline]
fn lossless(n1: Index, n2: Index) -> bool {
    n1.im == 0.0 && n2.im == 0.0 && n1.re > 0.0 && n2.re > 0.0
}

/// [`blend_coordinate`] from an incidence **sine** that is already known, which
/// is what a table node can cache: `sin θ` depends on the angle alone, so the
/// square root that a node would recompute on every lookup is a build-time
/// constant. Byte-for-byte the arithmetic of `blend_coordinate`, so a lookup
/// and a midpoint measurement agree to the last bit.
#[inline]
fn exit_cosine(sin_i: f64, n1: Index, n2: Index) -> f64 {
    let sin_t = n1.re * sin_i / n2.re;
    let cos_t_sq = 1.0 - sin_t * sin_t;
    if cos_t_sq >= 0.0 {
        cos_t_sq.sqrt()
    } else {
        -(-cos_t_sq).sqrt()
    }
}

/// The position of `x` inside the span `lo..hi`, in `[0, 1]`, or `None` when
/// the span is too narrow to divide by.
fn fraction(x: f64, lo: f64, hi: f64) -> Option<f64> {
    let span = hi - lo;
    (span.abs() > NODE_EPSILON && span.is_finite()).then(|| ((x - lo) / span).clamp(0.0, 1.0))
}

/// `angle` moved by whole turns into `reference ± π`, so that a blend of phases
/// never crosses a branch cut: two corners of a cell whose phases differ by `2π`
/// are the same direction, and averaging them as they stand would produce the
/// opposite one.
fn lift_phase(angle: f64, reference: f64) -> f64 {
    let turns = ((reference - angle) / core::f64::consts::TAU).round();
    angle + core::f64::consts::TAU * turns
}

/// The four node indices of the cell `(i, j)`, in the order
/// `(i,j), (i,j+1), (i+1,j), (i+1,j+1)`.
#[inline]
fn corner_nodes(i: usize, j: usize, n_wav: usize) -> [usize; 4] {
    let base = i * n_wav + j;
    [base, base + 1, base + n_wav, base + n_wav + 1]
}

/// The bilinear weights of the corners [`corner_nodes`] returns.
#[inline]
fn corner_weights(fx: f64, fy: f64) -> [f64; 4] {
    [(1.0 - fx) * (1.0 - fy), (1.0 - fx) * fy, fx * (1.0 - fy), fx * fy]
}

/// Whether four corners are far enough from zero for a log-polar blend, which
/// only makes sense while `|a| ≈ 1`.
#[inline]
fn log_polar_blend(corners: &[[Index; CHANNELS]; 4]) -> bool {
    // `|a| ≥ m` and `|a|² ≥ m²` pick the same cells: squaring is monotone on
    // non-negative reals and `LOG_POLAR_MIN_MODULUS` is exact in both. It is
    // also the difference between eight `hypot` calls and eight multiplies,
    // and this is the door every polarized hit goes through.
    let floor = LOG_POLAR_MIN_MODULUS * LOG_POLAR_MIN_MODULUS;
    (0..REFLECTION_CHANNELS).all(|channel| corners.iter().all(|corner| corner[channel].norm_sqr() >= floor))
}

/// The bilinear blend of four corners of amplitudes: log-polar for the
/// reflection channels when `polar`, straight real-and-imaginary otherwise.
#[inline]
fn blend_complex(corners: &[[Index; CHANNELS]; 4], weights: [f64; 4], polar: bool) -> [Index; CHANNELS] {
    let mut out = [Index::new(0.0, 0.0); CHANNELS];
    for (channel, value) in out.iter_mut().enumerate() {
        // The channel decides the blend, not the channel *and* the cell: hoisted
        // out of the bilinear loop, where it used to be tested four times.
        if polar && channel < REFLECTION_CHANNELS {
            // `ln|r|` and a phase lifted into one branch: the blend follows the
            // unit circle instead of cutting a chord across it.
            let reference = corners[0][channel].arg();
            let (mut ln_magnitude, mut phase) = (0.0, 0.0);
            for (corner, weight) in corners.iter().zip(weights) {
                let amplitude = corner[channel];
                ln_magnitude += weight * amplitude.norm().ln();
                phase += weight * lift_phase(amplitude.arg(), reference);
            }
            let magnitude = ln_magnitude.exp();
            *value = Index::new(magnitude * phase.cos(), magnitude * phase.sin());
        } else {
            for (corner, weight) in corners.iter().zip(weights) {
                value.re += corner[channel].re * weight;
                value.im += corner[channel].im * weight;
            }
        }
    }
    out
}

/// The bilinear blend of four corners of real channels.
#[inline]
fn blend_real(corners: &[[f64; CHANNELS]; 4], weights: [f64; 4]) -> [f64; CHANNELS] {
    let mut out = [0.0; CHANNELS];
    for (channel, value) in out.iter_mut().enumerate() {
        for (corner, weight) in corners.iter().zip(weights) {
            *value += corner[channel] * weight;
        }
    }
    out
}

/// The amplitude error of one channel: `||a| − |a|̂| / max(|a|̂, 1)` — the
/// error of the *modulus*, absolute for an amplitude a propagating wave can
/// carry (`|a| ≤ 1`) and relative above that, not the distance of the complex
/// numbers.
///
/// Splitting modulus from phase is what makes the two gates say different
/// things. The modulus error is bounded by construction: navette's `t_p` is a
/// *tangential* ratio — `cosθ₂/cosθ₁` times the field one — so on a
/// total-reflection side it carries a `1/cosθ₁` and runs to `1e2` near grazing,
/// which a complex distance would report as an error of the whole table (that is
/// where the old `1.2e2` came from). A phase that turns over inside a cell does
/// not move the modulus at all, and belongs in [`phase_error`].
#[inline]
fn amplitude_error(got: Index, want: Index) -> f64 {
    (got.norm() - want.norm()).abs() / want.norm().max(1.0)
}

/// The phase error of one channel in radians, in `[0, π]`.
#[inline]
fn phase_error(got: Index, want: Index) -> f64 {
    if got.norm() <= f64::MIN_POSITIVE || want.norm() <= f64::MIN_POSITIVE {
        return 0.0;
    }
    (lift_phase(got.arg(), want.arg()) - want.arg()).abs()
}

/// The wavelength grid a builder was given.
#[derive(Debug, Clone, PartialEq)]
enum WavelengthSpec {
    /// First, last and step in nm.
    Range { first: f64, last: f64, step: f64 },
    /// An explicit list in nm.
    List(Vec<f64>),
}

/// The angle grid a builder was given.
#[derive(Debug, Clone, PartialEq)]
enum AngleSpec {
    /// A uniform cos θ grid with this many intervals (nodes = intervals + 1).
    UniformIntervals(usize),
    /// An explicit list of cos θ.
    List(Vec<f64>),
}

/// What one round of midpoint measurement found.
#[derive(Debug, Clone, Default)]
struct Measured {
    /// Largest [`amplitude_error`] over the measured channels.
    max_amplitude_error: f64,
    /// Largest [`phase_error`] over the reflection channels.
    max_phase_error: f64,
    /// Largest `|ΔR|` or `|ΔT|` of either polarization.
    max_power_error: f64,
    /// Transmission channels left unmeasured because the exit wave is
    /// evanescent at the midpoint.
    evanescent_transmissions: u64,
    /// The cells that missed a gate, worst first.
    failing: Vec<Failing>,
}

/// One cell that missed a gate, and the nodes that would refine it.
#[derive(Debug, Clone, Copy)]
struct Failing {
    /// The larger of its amplitude and phase miss, in the units of the gates.
    error: f64,
    /// Its cos θ midpoint, to insert, or NaN when the failure is spectral.
    cos_mid: f64,
    /// Its wavelength midpoint, to insert, or NaN when it is angular.
    wavelength_mid: f64,
}

/// Builds a [`CoatingLut`]: `CoatingLut::builder(stack, registry, front, back)`
/// then the grid setters, then [`CoatingLutBuilder::build`].
///
/// The defaults describe a visible-band table: 400–700 nm in 1 nm steps,
/// cos θ on 64 uniform intervals, no error target.
#[derive(Debug)]
pub struct CoatingLutBuilder<'a> {
    stack: Arc<LayerStack>,
    registry: Arc<MaterialRegistry>,
    n_front: &'a dyn Material,
    n_back: &'a dyn Material,
    wavelengths: WavelengthSpec,
    angles: AngleSpec,
    critical_nodes: usize,
    grazing_nodes: usize,
    target_error: Option<f64>,
    target_phase_error: Option<f64>,
    max_nodes: usize,
    front_only: bool,
}

impl<'a> CoatingLutBuilder<'a> {
    /// The wavelengths, from `first_nm` to `last_nm` inclusive in steps of
    /// `step_nm`.
    ///
    /// Every wavelength is kept; the step must be positive and no larger than
    /// the range.
    #[must_use]
    pub fn wavelength_range_nm(mut self, first_nm: f64, last_nm: f64, step_nm: f64) -> Self {
        self.wavelengths = WavelengthSpec::Range {
            first: first_nm,
            last: last_nm,
            step: step_nm,
        };
        self
    }

    /// The wavelengths, from an explicit list in nm (sorted and deduplicated
    /// on build).
    #[must_use]
    pub fn wavelengths_nm(mut self, values: impl IntoIterator<Item = f64>) -> Self {
        self.wavelengths = WavelengthSpec::List(values.into_iter().collect());
        self
    }

    /// A **uniform cos θ** grid with `intervals` cells, so `intervals + 1`
    /// nodes from grazing (cos θ = 0, sampled as `sin θ = 1`) to normal
    /// incidence (1).
    #[must_use]
    pub fn angle_intervals(mut self, intervals: usize) -> Self {
        self.angles = AngleSpec::UniformIntervals(intervals);
        self
    }

    /// An explicit list of cos θ values (each in `[0, 1]`, sorted and
    /// deduplicated on build); the critical angle of either side is still
    /// inserted as an exact node.
    #[must_use]
    pub fn angles_cos(mut self, values: impl IntoIterator<Item = f64>) -> Self {
        self.angles = AngleSpec::List(values.into_iter().collect());
        self
    }

    /// The number of sqrt-graded nodes the builder adds on **each side** of a
    /// critical angle (0 disables the grading and leaves only the exact
    /// critical node).
    ///
    /// The blend coordinate already removes the square-root kink in the
    /// amplitude and phase, so the grading is no longer what carries the
    /// accuracy next to the critical angle — it is what puts nodes where the
    /// *curvature* still is, because the amplitudes turn over fastest within a
    /// few times `cos_c·(k/n)²` of the anchor. Grading as
    /// `cos_c − cos_c·(k/n)²` (and mirrored above) also makes the nodes uniform
    /// in the blend coordinate, which is what a linear interpolation wants.
    #[must_use]
    pub fn critical_nodes(mut self, nodes: usize) -> Self {
        self.critical_nodes = nodes;
        self
    }

    /// The number of nodes the builder grades **towards grazing** — nodes at
    /// `cos₀ + (1 − cos₀)·(k/n)²`, `cos₀` being the first node of the angle
    /// axis — the way [`Self::critical_nodes`] grades toward the critical
    /// angle. 0 disables it and leaves the grid as given.
    ///
    /// The first cell from grazing is where every stack is worst, and grading
    /// is what fixes it. `r_p` of a multilayer passes through zero somewhere
    /// below `cos θ ≈ 0.05` — the p-reflectance minimum — and past that zero
    /// its phase turns over by π inside one cell, which no blend in `cos θ`
    /// can follow. A quadratic grading costs `n − 1` nodes and puts them
    /// exactly in that band. Measured on the 64-interval test grid at
    /// 540–560 nm, `n = 32` takes the 12-layer mirror's amplitude error from
    /// `2.0e-2` to `2.4e-3` and its power error from `3.9e-2` to `4.8e-3`, the
    /// AR stack's from `1.6e-2` to `1.9e-3` (`1.6e-2` to `2.0e-3` rad in
    /// phase) and the partial mirror's from `1.1e-2` to `1.4e-3`, for `+7 %` of
    /// the angle nodes and no extra wavelength node.
    ///
    /// What is left is the cell that still contains the zero of `r_p`: the
    /// phase there is the phase of an amplitude passing through zero, and
    /// [`Self::target_phase_error`] cannot be met inside it until the cell is
    /// narrow enough that the midpoint sits within
    /// `PHASE_MIN_MODULUS / |dr/dcos θ|` of the zero. See the module docs.
    #[must_use]
    pub fn grazing_nodes(mut self, nodes: usize) -> Self {
        self.grazing_nodes = nodes;
        self
    }

    /// Refine until the measured maximum amplitude error, `|Δa| / max(|a|, 1)`,
    /// is at most `max_amplitude_error` — or until [`Self::max_nodes`] or the
    /// refinement budget is reached. The achieved error is on
    /// [`CoatingLut::max_error`] either way, and [`CoatingLut::target_met`] says
    /// whether the target was reached.
    #[must_use]
    pub fn target_error(mut self, max_amplitude_error: f64) -> Self {
        self.target_error = Some(max_amplitude_error.abs());
        self
    }

    /// Refine until the measured maximum phase error is at most `radians` — a
    /// gate of its own, because a table can hold the modulus of a
    /// total-internal reflection to `1e-3` while its phase is off by a
    /// hundredth of a radian, and a Jones trace cares about the second. See
    /// [`CoatingLut::max_phase_error`].
    #[must_use]
    pub fn target_phase_error(mut self, radians: f64) -> Self {
        self.target_phase_error = Some(radians.abs());
        self
    }

    /// The ceiling on the number of nodes per side (cos nodes × wavelengths)
    /// that refinement may grow the table to.
    #[must_use]
    pub fn max_nodes(mut self, nodes: usize) -> Self {
        self.max_nodes = nodes.max(4);
        self
    }

    /// Tabulates the front side alone: light from the front medium into the back
    /// one.
    ///
    /// The back medium may then absorb. A two-sided table cannot be built on an
    /// absorbing medium, because its back side is light that starts there. A
    /// query from the back is outside this table.
    #[must_use]
    pub fn front_only(mut self) -> Self {
        self.front_only = true;
        self
    }

    /// The sides this table solves.
    fn sides(&self) -> &'static [usize] {
        if self.front_only { &[FRONT] } else { &[FRONT, BACK] }
    }

    /// Solves the grid, measures the interpolation error and returns the table.
    ///
    /// Two solves per side per round: one over the nodes, one over the cell
    /// midpoints that measures the error. With a target set, the cells that
    /// missed it are refined — a node is inserted at the midpoint of the failing
    /// cell, along the axis the failure runs in (a failure that repeats across
    /// the wavelength nodes of one cos θ cell is angular and gets an angle node;
    /// one that repeats across the angle nodes of one wavelength is spectral and
    /// gets a wavelength node) — and both solves are repeated, until both gates
    /// are met or the node cap ends the search. Only failing cells are refined,
    /// so a table pays for the accuracy it needs instead of halving both steps
    /// everywhere.
    ///
    /// # Errors
    /// [`CoatingError::InvalidGrid`] for an unusable grid, and every refusal a
    /// solve of this stack can produce ([`CoatingError::UnknownMaterial`], an
    /// absorbing incident medium, a gain medium, a navette refusal).
    pub fn build(self) -> Result<CoatingLut, CoatingError> {
        let mut wav_nm = self.wavelength_grid()?;
        let mut cos_values = self.cos_grid()?;
        let mut rounds = 0;
        loop {
            // The media are a function of the wavelength grid, which refinement
            // changes, so they are re-evaluated (and the critical band with
            // them) per round.
            let media = self.media_arrays(&wav_nm)?;
            let media_tol = media_tolerances(&media, wav_nm.len());
            // The incidence side of a front ray is the front medium, so side 0
            // solves `n_front → n_back` and side 1 the other way round.
            let critical = [
                critical_band(&media[FRONT], &media[BACK]),
                if self.front_only {
                    None
                } else {
                    critical_band(&media[BACK], &media[FRONT])
                },
            ];
            // Idempotent: the critical nodes of an earlier round are kept, and
            // a round that widens the band adds the new ones.
            cos_values = with_critical_nodes(&cos_values, &critical, self.critical_nodes);
            // The graded grazing band is idempotent in the same way, and it is
            // independent of the media: every stack's `r_p` zero lives below
            // `cos θ = 0.05`, whatever the ambient indices.
            cos_values = with_grazing_nodes(&cos_values, self.grazing_nodes);
            let (amplitudes, powers) = self.solve_nodes(&cos_values, &wav_nm, &media)?;
            let measured = self.measure(&cos_values, &wav_nm, &amplitudes, &powers)?;
            let met = !self.wants_more(&measured);
            // The nodes the failing cells ask for, if there is room for them.
            let grown = (!met && rounds < MAX_REFINEMENT_ROUNDS)
                .then(|| grow(&cos_values, &wav_nm, &measured.failing))
                .filter(|(cos, wav)| cos.len() > cos_values.len() || wav.len() > wav_nm.len())
                .filter(|(cos, wav)| cos.len().saturating_mul(wav.len()) <= self.max_nodes);
            match grown {
                Some((grown_cos, grown_wav)) => {
                    cos_values = grown_cos;
                    wav_nm = grown_wav;
                    rounds += 1;
                }
                None => {
                    let cos = Axis::new(cos_values);
                    // `sin θ` of every node: the blend coordinate's only
                    // angle-only part, taken once here instead of a square root
                    // per endpoint per lookup.
                    let cos_sin: Vec<f64> = cos.values.iter().map(|c| (1.0 - c * c).max(0.0).sqrt()).collect();
                    let table = LutTable {
                        wav_nm: Axis::new(wav_nm),
                        cos_sin,
                        cos,
                        media,
                        media_tol,
                        critical_cos: critical,
                        amplitudes,
                        powers,
                        max_error: measured.max_amplitude_error,
                        max_phase_error: measured.max_phase_error,
                        max_power_error: measured.max_power_error,
                        evanescent_transmissions: measured.evanescent_transmissions,
                        target_error: self.target_error,
                        target_phase_error: self.target_phase_error,
                        target_met: met,
                        refinements: rounds,
                        sides: self.sides().len(),
                        fallbacks: AtomicU64::new(0),
                        exact: NavetteCoating::new(self.stack.clone(), self.registry.clone()),
                    };
                    return Ok(CoatingLut { inner: Arc::new(table) });
                }
            }
        }
    }

    /// Whether either gate is still missed.
    fn wants_more(&self, measured: &Measured) -> bool {
        self.target_error
            .is_some_and(|target| measured.max_amplitude_error > target)
            || self
                .target_phase_error
                .is_some_and(|target| measured.max_phase_error > target)
    }

    /// The validated, sorted wavelength list.
    fn wavelength_grid(&self) -> Result<Vec<f64>, CoatingError> {
        let mut values = match &self.wavelengths {
            WavelengthSpec::Range { first, last, step } => {
                if !(first.is_finite() && last.is_finite() && step.is_finite()) || *step <= 0.0 || last <= first {
                    return Err(CoatingError::InvalidGrid {
                        what: format!(
                            "a wavelength range needs finite ends with last > first and step > 0, got {first}..{last} by {step} nm"
                        ),
                    });
                }
                let cells = ((last - first) / step).floor().max(0.0) as usize;
                (0..=cells).map(|i| first + step * i as f64).collect::<Vec<f64>>()
            }
            WavelengthSpec::List(values) => values.clone(),
        };
        if values.len() < 2 {
            return Err(CoatingError::InvalidGrid {
                what: "a table needs at least two wavelengths".to_string(),
            });
        }
        if !values.iter().all(|v| v.is_finite() && *v > 0.0) {
            return Err(CoatingError::InvalidGrid {
                what: "every wavelength must be finite and positive".to_string(),
            });
        }
        values.sort_by(f64::total_cmp);
        values.dedup_by(|a, b| (*a - *b).abs() <= NODE_EPSILON * b.abs().max(1.0));
        if values.len() < 2 {
            return Err(CoatingError::InvalidGrid {
                what: "the wavelength list collapses to one distinct value".to_string(),
            });
        }
        Ok(values)
    }

    /// The validated, sorted cos θ list, without the critical nodes.
    fn cos_grid(&self) -> Result<Vec<f64>, CoatingError> {
        let mut values = match &self.angles {
            AngleSpec::UniformIntervals(intervals) => {
                if *intervals < 1 {
                    return Err(CoatingError::InvalidGrid {
                        what: "the cos θ grid needs at least one interval".to_string(),
                    });
                }
                (0..=*intervals)
                    .map(|i| i as f64 / *intervals as f64)
                    .collect::<Vec<f64>>()
            }
            AngleSpec::List(values) => values.clone(),
        };
        if values.len() < 2 {
            return Err(CoatingError::InvalidGrid {
                what: "the cos θ grid needs at least two nodes".to_string(),
            });
        }
        values.sort_by(f64::total_cmp);
        values.dedup_by(|a, b| (*a - *b).abs() <= NODE_EPSILON);
        if values.len() < 2 {
            return Err(CoatingError::InvalidGrid {
                what: "the cos θ list collapses to one distinct value".to_string(),
            });
        }
        if !values.iter().all(|v| v.is_finite())
            || values[0] < 0.0
            || values.last().copied().unwrap_or(0.0) > 1.000_000_1
        {
            return Err(CoatingError::InvalidGrid {
                what: "cos θ must lie in [0, 1]".to_string(),
            });
        }
        Ok(values)
    }

    /// The two ambient media, evaluated on the wavelength grid.
    fn media_arrays(&self, wavelengths: &[f64]) -> Result<[Vec<Index>; 2], CoatingError> {
        let front: Vec<Index> = wavelengths.iter().map(|&l| self.n_front.nk(l)).collect();
        let back: Vec<Index> = wavelengths.iter().map(|&l| self.n_back.nk(l)).collect();
        if !front
            .iter()
            .chain(back.iter())
            .all(|z| z.re.is_finite() && z.im.is_finite())
        {
            return Err(CoatingError::InvalidGrid {
                what: "an ambient medium has no finite index on the wavelength grid".to_string(),
            });
        }
        Ok([front, back])
    }

    /// One navette solve per side (chunked along the wavelength axis) and the
    /// node-major, channel-interleaved table it fills.
    fn solve_nodes(
        &self,
        cos_values: &[f64],
        wavelengths: &[f64],
        media: &[Vec<Index>; 2],
    ) -> Result<(Vec<Index>, Vec<f64>), CoatingError> {
        let n_cos = cos_values.len();
        let n_wav = wavelengths.len();
        let n_nodes = n_cos * n_wav;
        let mut amplitudes = vec![Index::new(0.0, 0.0); n_nodes * CHANNELS * self.sides().len()];
        let mut powers = vec![0.0_f64; n_nodes * CHANNELS * self.sides().len()];
        // cos θ = 0 is the endpoint the solver takes as sin θ = 1, and it
        // answers the limit there (`r_s = −1`, `r_p = +1`); no offset is needed.
        let sin_theta: Vec<f64> = cos_values.iter().map(|c| (1.0 - c * c).max(0.0).sqrt()).collect();
        let chunk_wavs = (CHUNK_POINTS / n_cos.max(1)).max(1);

        for &side in self.sides() {
            let (incident, exit) = if side == FRONT {
                (&media[FRONT], &media[BACK])
            } else {
                (&media[BACK], &media[FRONT])
            };
            let mut start = 0;
            while start < n_wav {
                let end = (start + chunk_wavs).min(n_wav);
                let solved = solve_grid(
                    &self.stack,
                    &self.registry,
                    &wavelengths[start..end],
                    &sin_theta,
                    &incident[start..end],
                    &exit[start..end],
                    side == FRONT,
                )?;
                for angle in 0..n_cos {
                    for k in 0..(end - start) {
                        let node = angle * n_wav + start + k;
                        let at = angle * (end - start) + k;
                        let base = (side * n_nodes + node) * CHANNELS;
                        // The solve's own coefficients, untouched: the p axis
                        // of `taffeta_core::polarization` is navette's, and the
                        // tangential `t_p` is converted where a field vector is
                        // made, in `CoatingLut::jones`.
                        amplitudes[base] = solved.rs_c[at];
                        amplitudes[base + 1] = solved.rp_c[at];
                        amplitudes[base + 2] = solved.ts_c[at];
                        amplitudes[base + 3] = solved.tp_c[at];
                        powers[base] = solved.rs[at];
                        powers[base + 1] = solved.rp[at];
                        // Absorptance, from the same solve: A = 1 − R − T.
                        // Zero for a lossless stack up to the solver's rounding,
                        // and non-negative by definition, which is what the
                        // interpolation preserves.
                        powers[base + 2] = (1.0 - solved.rs[at] - solved.ts[at]).max(0.0);
                        powers[base + 3] = (1.0 - solved.rp[at] - solved.tp[at]).max(0.0);
                    }
                }
                start = end;
            }
        }
        Ok((amplitudes, powers))
    }

    /// The error of the table at the midpoint of **every** cell of both sides:
    /// one extra solve per side, and the only place the table is judged.
    ///
    /// The blend at a midpoint is computed exactly as a lookup computes it — the
    /// same blend coordinate from the same media, the same weights, the same
    /// log-polar choice — so a number here is what a query there would see.
    ///
    /// What is measured, per channel:
    ///
    /// - **amplitude**, [`amplitude_error`]: `|Δa| / max(|a|, 1)`, so an
    ///   amplitude a wave can carry is measured absolutely and a coefficient
    ///   that cannot be one (navette's tangential `t_p` on a total-reflection
    ///   side) is measured relative to itself;
    /// - **phase**, [`phase_error`], over the reflection channels only and only
    ///   where the reference modulus is at least [`PHASE_MIN_MODULUS`];
    /// - **power**, `|ΔR|` and `|ΔT|` of both polarizations, from the table's own
    ///   interpolation of `R` and `A`.
    ///
    /// The transmission channels are skipped where the exit wave is evanescent at
    /// the midpoint: nothing is transmitted there, so the two coefficients belong
    /// to a wave that does not propagate — navette's `t_p` is `cosθ₂/cosθ₁` times
    /// the field ratio and diverges like `1/cosθ₁` towards grazing (`1.3e2` at
    /// the grazing node of the 12-layer test mirror). Those skips are counted,
    /// not hidden ([`CoatingLut::evanescent_transmissions_skipped`]).
    #[allow(clippy::too_many_lines)]
    fn measure(
        &self,
        cos_values: &[f64],
        wavelengths: &[f64],
        amplitudes: &[Index],
        powers: &[f64],
    ) -> Result<Measured, CoatingError> {
        let mut measured = Measured::default();
        if cos_values.len() < 2 || wavelengths.len() < 2 {
            measured.max_amplitude_error = f64::INFINITY;
            measured.max_phase_error = f64::INFINITY;
            measured.max_power_error = f64::INFINITY;
            return Ok(measured);
        }
        let n_cos = cos_values.len();
        let n_wav = wavelengths.len();
        let n_nodes = n_cos * n_wav;
        let mid_cos: Vec<f64> = cos_values.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        let mid_wav: Vec<f64> = wavelengths.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        let n_mid_cos = mid_cos.len();
        let n_mid_wav = mid_wav.len();
        let sin_theta: Vec<f64> = mid_cos.iter().map(|c| (1.0 - c * c).max(0.0).sqrt()).collect();
        // The midpoints are not on the wavelength grid, so the media are
        // evaluated there rather than interpolated: the measurement must not
        // inherit the table's own wavelength error.
        let mid_media = self.media_arrays(&mid_wav)?;
        // Per-cell failure flags, to tell an angular failure from a spectral one
        // before anything is refined.
        let mut missed = vec![false; n_mid_cos * n_mid_wav];
        let mut cell_error = vec![0.0_f64; n_mid_cos * n_mid_wav];

        for &side in self.sides() {
            let (incident, exit) = if side == FRONT {
                (&mid_media[FRONT], &mid_media[BACK])
            } else {
                (&mid_media[BACK], &mid_media[FRONT])
            };
            let solved = solve_grid(
                &self.stack,
                &self.registry,
                &mid_wav,
                &sin_theta,
                incident,
                exit,
                side == FRONT,
            )?;
            let offset = side * n_nodes * CHANNELS;
            for i in 0..n_mid_cos {
                for j in 0..n_mid_wav {
                    let at = i * n_mid_wav + j;
                    // Exactly what a lookup with these media answers here.
                    let coordinate = blend_coordinate(mid_cos[i], incident[j], exit[j]);
                    let fraction_x = fraction(
                        coordinate,
                        blend_coordinate(cos_values[i], incident[j], exit[j]),
                        blend_coordinate(cos_values[i + 1], incident[j], exit[j]),
                    )
                    .or_else(|| fraction(mid_cos[i], cos_values[i], cos_values[i + 1]))
                    .unwrap_or(0.5);
                    let weights = corner_weights(fraction_x, 0.5);
                    let nodes = corner_nodes(i, j, n_wav);
                    let mut corners = [[Index::new(0.0, 0.0); CHANNELS]; 4];
                    for (corner, node) in corners.iter_mut().zip(nodes) {
                        for (channel, value) in corner.iter_mut().enumerate() {
                            *value = amplitudes[offset + node * CHANNELS + channel];
                        }
                    }
                    let evanescent = coordinate < 0.0;
                    let blended = blend_complex(&corners, weights, evanescent && log_polar_blend(&corners));
                    let exact = [solved.rs_c[at], solved.rp_c[at], solved.ts_c[at], solved.tp_c[at]];
                    let mut amplitude = 0.0_f64;
                    let mut phase = 0.0_f64;
                    for channel in 0..CHANNELS {
                        if channel >= REFLECTION_CHANNELS && evanescent {
                            // No propagating wave, nothing to measure; see above.
                            measured.evanescent_transmissions += 1;
                            continue;
                        }
                        amplitude = amplitude.max(amplitude_error(blended[channel], exact[channel]));
                        if channel < REFLECTION_CHANNELS && exact[channel].norm() >= PHASE_MIN_MODULUS {
                            phase = phase.max(phase_error(blended[channel], exact[channel]));
                        }
                    }
                    measured.max_amplitude_error = measured.max_amplitude_error.max(amplitude);
                    measured.max_phase_error = measured.max_phase_error.max(phase);
                    // Power: the same blend of `R` and `A`, and `T` read back out
                    // of the closure the table guarantees.
                    let mut corner_powers = [[0.0_f64; CHANNELS]; 4];
                    for (corner, node) in corner_powers.iter_mut().zip(nodes) {
                        for (channel, value) in corner.iter_mut().enumerate() {
                            *value = powers[offset + node * CHANNELS + channel];
                        }
                    }
                    let blended_power = blend_real(&corner_powers, weights);
                    for (channel, want) in [solved.rs[at], solved.rp[at], solved.ts[at], solved.tp[at]]
                        .iter()
                        .enumerate()
                    {
                        let got = if channel < REFLECTION_CHANNELS {
                            blended_power[channel]
                        } else {
                            let absorptance = blended_power[channel];
                            (1.0 - blended_power[channel - REFLECTION_CHANNELS] - absorptance).max(0.0)
                        };
                        measured.max_power_error = measured.max_power_error.max((got - want).abs());
                    }
                    if self.misses_gate(amplitude, phase) {
                        missed[at] = true;
                        cell_error[at] = cell_error[at].max(amplitude.max(phase));
                    }
                }
            }
        }

        // Collect the cells that missed a gate, worst first, so that a
        // budget-limited round refines the cells that cost the most.
        let failures = missed.iter().filter(|m| **m).count();
        if failures > 0 {
            // More than half the table failing is a grid that is too coarse in
            // both directions, not a feature in one of them.
            let global = 2 * failures > n_mid_cos * n_mid_wav;
            let rows = |i: usize| (0..n_mid_wav).filter(|j| missed[i * n_mid_wav + j]).count();
            let columns = |j: usize| (0..n_mid_cos).filter(|i| missed[i * n_mid_wav + j]).count();
            let mut failing: Vec<Failing> = Vec::new();
            for i in 0..n_mid_cos {
                for j in 0..n_mid_wav {
                    if !missed[i * n_mid_wav + j] {
                        continue;
                    }
                    // Which way does the failure run? One that repeats across
                    // the wavelengths of a single cos θ cell changes with the
                    // angle and gets an angle node; one that repeats across the
                    // angles of a single wavelength changes spectrally and gets a
                    // wavelength node. A table that fails almost everywhere is
                    // neither: it is simply too coarse, and both steps are
                    // halved.
                    let (row, column) = (rows(i), columns(j));
                    let (angle, spectral) = if global {
                        (true, true)
                    } else {
                        (row >= column, column >= row)
                    };
                    failing.push(Failing {
                        error: cell_error[i * n_mid_wav + j],
                        cos_mid: if angle { mid_cos[i] } else { f64::NAN },
                        wavelength_mid: if spectral { mid_wav[j] } else { f64::NAN },
                    });
                }
            }
            failing.sort_by(|a, b| b.error.total_cmp(&a.error));
            measured.failing = failing;
        }
        Ok(measured)
    }

    /// Whether a cell that missed at least one channel misses a gate.
    fn misses_gate(&self, amplitude: f64, phase: f64) -> bool {
        self.target_error.is_some_and(|target| amplitude > target)
            || self.target_phase_error.is_some_and(|target| phase > target)
    }
}

/// `values` with the midpoints of the failing cells inserted, per axis.
fn grow(cos_values: &[f64], wavelengths: &[f64], failing: &[Failing]) -> (Vec<f64>, Vec<f64>) {
    let mut cos_extra: Vec<f64> = failing.iter().map(|f| f.cos_mid).filter(|v| v.is_finite()).collect();
    let mut wav_extra: Vec<f64> = failing
        .iter()
        .map(|f| f.wavelength_mid)
        .filter(|v| v.is_finite())
        .collect();
    cos_extra.sort_by(f64::total_cmp);
    wav_extra.sort_by(f64::total_cmp);
    (merged(cos_values, &cos_extra), merged(wavelengths, &wav_extra))
}

/// `values` with `extra` inserted, sorted and deduplicated.
fn merged(values: &[f64], extra: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = values.iter().copied().chain(extra.iter().copied()).collect();
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() <= NODE_EPSILON * b.abs().max(1.0));
    out
}

/// `values` with the nodes the critical angles need, sorted and deduplicated.
///
/// At every critical cos θ this adds
///
/// - the **critical cosine itself, as an exact node** (two of them where a
///   dispersive medium moves it across the band), and
/// - `nodes` **sqrt-graded** nodes on each side, `cos_c − cos_c·(k/n)²` down to
///   grazing and `cos_c + (1 − cos_c)·(k/n)²` up to normal incidence.
///
/// The exact node is what makes a lookup at the critical angle the solve rather
/// than an interpolation of its two neighbours. The grading is what makes the
/// cell next to it usable: the reflected phase behaves like
/// `√|cos_c − cos θ|` there, so a grid uniform in cos (or any power of it above
/// one) needs a prohibitive number of nodes to reach a `1e-4` amplitude, while
/// a grid uniform in `√` spreads the same phase over equal steps. Both are
/// measured with every other cell, see `CoatingLutBuilder::measure_error`.
fn with_critical_nodes(values: &[f64], critical: &[Option<(f64, f64)>; 2], nodes: usize) -> Vec<f64> {
    let anchors: Vec<f64> = critical
        .iter()
        .flatten()
        .flat_map(|(low, high)| {
            if (high - low).abs() > NODE_EPSILON {
                vec![*low, *high]
            } else {
                vec![*low]
            }
        })
        .filter(|c| *c > 0.0 && *c < 1.0)
        .collect();
    // A node that earlier rounds (or the caller) left on an anchor is replaced
    // by the exact anchor below, so that the critical angle is a node to the
    // last bit.
    let mut out: Vec<f64> = values
        .iter()
        .copied()
        .filter(|v| anchors.iter().all(|c| (v - c).abs() > NODE_EPSILON))
        .collect();
    for &anchor in &anchors {
        out.push(anchor);
        for k in 1..=nodes {
            let t = (k as f64 / nodes as f64).powi(2);
            let below = anchor - anchor * t;
            let above = anchor + (1.0 - anchor) * t;
            if below > 0.0 {
                out.push(below);
            }
            if above < 1.0 {
                out.push(above);
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() <= NODE_EPSILON);
    out
}

/// `values` with `nodes` more nodes graded towards the first one:
/// `cos₀ + (1 − cos₀)·(k/n)²`, the mirror image of the grading
/// [`with_critical_nodes`] does above an anchor.
///
/// Idempotent — a node already in the list is not added twice — so a
/// refinement round that re-runs it keeps the band it graded.
fn with_grazing_nodes(values: &[f64], nodes: usize) -> Vec<f64> {
    let Some(&first) = values.first() else {
        return values.to_vec();
    };
    if nodes == 0 || values.len() < 2 {
        return values.to_vec();
    }
    let mut out = values.to_vec();
    for k in 1..=nodes {
        let t = (k as f64 / nodes as f64).powi(2);
        let node = first + (1.0 - first) * t;
        if node > first && node < 1.0 {
            out.push(node);
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() <= NODE_EPSILON);
    out
}

/// The critical cos θ of light from `incident` into `exit`, as the lowest and
/// the highest over the wavelength grid (they differ only for a dispersive
/// medium, where the critical cos moves with the wavelength).
///
/// `None` when there is no total internal reflection at any wavelength — which
/// includes any absorbing medium, where a real critical angle does not exist.
fn critical_band(incident: &[Index], exit: &[Index]) -> Option<(f64, f64)> {
    if incident.iter().chain(exit.iter()).any(|z| z.im != 0.0) {
        return None;
    }
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for (n1, n2) in incident.iter().zip(exit) {
        if !(n1.re > 0.0 && n2.re > 0.0) {
            return None;
        }
        let ratio = n2.re / n1.re;
        if ratio < 1.0 {
            let cos_critical = (1.0 - ratio * ratio).max(0.0).sqrt();
            low = low.min(cos_critical);
            high = high.max(cos_critical);
        }
    }
    (low.is_finite() && high.is_finite() && high > 0.0).then_some((low, high))
}

/// "Same medium" tolerances, one per wavelength node: [`MEDIA_TOLERANCE`] plus
/// the medium's own variation across the neighbouring cells, so a dispersive
/// medium is still recognised on a coarse grid.
fn media_tolerances(media: &[Vec<Index>; 2], n_wav: usize) -> Vec<f64> {
    let mut tolerance = vec![MEDIA_TOLERANCE; n_wav];
    for values in media {
        for (j, value) in values.iter().take(n_wav).enumerate() {
            let left = if j > 0 { (value - values[j - 1]).norm() } else { 0.0 };
            let right = if j + 1 < n_wav {
                (values[j + 1] - value).norm()
            } else {
                0.0
            };
            tolerance[j] = tolerance[j].max(MEDIA_TOLERANCE + left.max(right));
        }
    }
    tolerance
}

/// Where a served query lands in the table.
#[derive(Debug, Clone, Copy)]
struct Cell {
    /// 0 for a front-side ray, 1 for a back-side one.
    side: usize,
    /// Lower cos θ node index.
    i: usize,
    /// Position inside the cos θ cell in `[0, 1]`, in the blend coordinate.
    fx: f64,
    /// Lower wavelength node index.
    j: usize,
    /// Position inside the wavelength cell in `[0, 1]`.
    fy: f64,
    /// Whether the query's exit wave is evanescent, i.e. the blend coordinate
    /// is negative and `|r| ≈ 1`: the reflection channels are then blended
    /// log-polar *where every corner clears* [`LOG_POLAR_MIN_MODULUS`]. Decided
    /// from the coordinate alone, so that a power lookup never touches the
    /// amplitude table; the modulus gate is checked where the amplitudes are
    /// read, in [`LutTable::complex_at`].
    evanescent: bool,
}

/// The immutable part of a [`CoatingLut`]; `Arc`-shared so a clone is a
/// refcount bump.
#[derive(Debug)]
struct LutTable {
    /// Wavelength nodes in nm, ascending.
    wav_nm: Axis,
    /// cos θ nodes in the incidence medium, ascending.
    cos: Axis,
    /// `sin θ` of every cos θ node, `√max(0, 1 − cos²)`: the part of the blend
    /// coordinate that depends on the angle alone, so the nodes carry it.
    cos_sin: Vec<f64>,
    /// Ambient index per wavelength node: `[front, back]`.
    media: [Vec<Index>; 2],
    /// Per-wavelength "same medium" tolerance, see [`media_tolerances`].
    media_tol: Vec<f64>,
    /// Critical cos θ band per side, see [`critical_band`].
    critical_cos: [CriticalBand; 2],
    /// `[side][node][channel]` amplitudes, navette's own: `rs, rp, ts, tp` with
    /// `rp` in the p axis of [`taffeta_core::polarization`] and `tp` the
    /// tangential-field ratio.
    amplitudes: Vec<Index>,
    /// `[side][node][channel]` powers: `R_s, R_p, A_s, A_p`.
    powers: Vec<f64>,
    /// The measured maximum amplitude error over the cell midpoints.
    max_error: f64,
    /// The measured maximum phase error of the reflection amplitudes, in rad.
    max_phase_error: f64,
    /// The measured maximum `|ΔR|` or `|ΔT|`.
    max_power_error: f64,
    /// Transmission channels the measurement skipped, over both sides.
    evanescent_transmissions: u64,
    /// The amplitude target the builder was given, if any.
    target_error: Option<f64>,
    /// The phase target the builder was given, if any.
    target_phase_error: Option<f64>,
    /// Whether every target the builder was given was met.
    target_met: bool,
    /// Refinement rounds the builder ran.
    refinements: usize,
    /// Tabulated sides: both, or the front alone.
    sides: usize,
    /// Queries the table could not serve, shared by every clone.
    fallbacks: AtomicU64,
    /// The exact path, for the queries the table does not cover.
    exact: NavetteCoating,
}

impl LutTable {
    /// Nodes per side.
    fn n_nodes(&self) -> usize {
        self.cos.len() * self.wav_nm.len()
    }

    /// Where `(cos_i, λ)` lands, ignoring the ambient media: the cell and the
    /// position along the wavelength axis, with the angle fraction left to
    /// [`Self::place`], which needs the media to compute it.
    #[inline]
    fn locate(&self, cos_i: f64, wavelength_nm: f64, front: bool) -> Option<Cell> {
        let side = if front { FRONT } else { BACK };
        if side >= self.sides {
            return None;
        }
        let cos_i = cos_i.abs().clamp(0.0, 1.0);
        let (i, _) = self.cos.cell(cos_i)?;
        let (j, fy) = self.wav_nm.cell(wavelength_nm)?;
        Some(Cell {
            side,
            i,
            j,
            fx: 0.0,
            fy,
            evanescent: false,
        })
    }

    /// Fills in the blend fraction and the evanescence flag of `cell` from the
    /// media of the query — which is what makes the blend coordinate follow the
    /// critical angle of its own wavelength.
    ///
    /// The three coordinates a cell needs — the query's and its two nodes' —
    /// share one media guard, and a node's `sin θ` is a build-time constant: the
    /// three square roots of [`blend_coordinate`]'s first line are gone from the
    /// lookup, and so is the second copy of them.
    #[inline]
    fn place(&self, cell: &mut Cell, cos_i: f64, n1: Index, n2: Index) {
        let (lo_value, hi_value) = (self.cos.values[cell.i], self.cos.values[cell.i + 1]);
        let cos_i = if cos_i.is_finite() { cos_i.abs().min(1.0) } else { 0.0 };
        let (coordinate, lo, hi) = if lossless(n1, n2) {
            let sin_i = (1.0 - cos_i * cos_i).max(0.0).sqrt();
            (
                exit_cosine(sin_i, n1, n2),
                exit_cosine(self.cos_sin[cell.i], n1, n2),
                exit_cosine(self.cos_sin[cell.i + 1], n1, n2),
            )
        } else {
            (cos_i, lo_value, hi_value)
        };
        // The blend coordinate is what the fraction is taken in; the plain
        // cosine is the fallback for a cell too narrow in the coordinate to
        // divide by (a table whose critical angle sits on a node).
        let span = hi - lo;
        cell.fx = if span.abs() > NODE_EPSILON && span.is_finite() {
            ((coordinate - lo) / span).clamp(0.0, 1.0)
        } else {
            fraction(cos_i, lo_value, hi_value).unwrap_or(0.5)
        };
        // Evanescent exit: `|r| ≈ 1` and only the phase moves, so a chord
        // between two corners is the wrong thing to average — as far as the
        // amplitudes say so, which is [`Self::complex_at`]'s business, not a
        // power lookup's.
        cell.evanescent = coordinate < 0.0;
    }

    /// Where `(cos_i, λ, n1, n2, front)` lands, or `None` when the query is
    /// outside the grid or its media are not the tabulated ones.
    #[inline]
    fn cell(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Cell> {
        let mut cell = self.locate(cos_i, wavelength_nm, front)?;
        // The media are part of the answer, so a ray from another medium must
        // not be served this table's numbers.
        let nearest = if cell.fy < 0.5 { cell.j } else { cell.j + 1 };
        let tolerance = self.media_tol.get(nearest).copied().unwrap_or(MEDIA_TOLERANCE);
        let (incident, exit) = if front {
            (&self.media[FRONT], &self.media[BACK])
        } else {
            (&self.media[BACK], &self.media[FRONT])
        };
        let same = (n1 - incident[nearest]).norm_sqr() <= tolerance * tolerance
            && (n2 - exit[nearest]).norm_sqr() <= tolerance * tolerance;
        if !same {
            return None;
        }
        self.place(&mut cell, cos_i, n1, n2);
        Some(cell)
    }

    /// Where `(cos_i, λ, front)` lands against the tabulated media of the
    /// nearest wavelength node. This is the door of [`CoatingLut::jones`], which
    /// is about the tabulated coating on its own.
    fn cell_any(&self, cos_i: f64, wavelength_nm: f64, front: bool) -> Option<Cell> {
        let mut cell = self.locate(cos_i, wavelength_nm, front)?;
        let (incident, exit) = if front {
            (
                self.medium_at(&self.media[FRONT], wavelength_nm),
                self.medium_at(&self.media[BACK], wavelength_nm),
            )
        } else {
            (
                self.medium_at(&self.media[BACK], wavelength_nm),
                self.medium_at(&self.media[FRONT], wavelength_nm),
            )
        };
        self.place(&mut cell, cos_i, incident, exit);
        Some(cell)
    }

    /// The four corner node indices and their bilinear weights, in the order
    /// `(i,j), (i,j+1), (i+1,j), (i+1,j+1)`.
    #[inline]
    fn corners(&self, cell: &Cell) -> ([usize; 4], [f64; 4]) {
        (
            corner_nodes(cell.i, cell.j, self.wav_nm.len()),
            corner_weights(cell.fx, cell.fy),
        )
    }

    /// The corner amplitudes of a cell, `[corner][channel]`.
    #[inline]
    fn amplitude_corners(&self, cell: &Cell, nodes: [usize; 4]) -> [[Index; CHANNELS]; 4] {
        let offset = cell.side * self.n_nodes() * CHANNELS;
        let mut corners = [[Index::new(0.0, 0.0); CHANNELS]; 4];
        for (corner, node) in corners.iter_mut().zip(nodes) {
            for (channel, value) in corner.iter_mut().enumerate() {
                *value = self.amplitudes[offset + node * CHANNELS + channel];
            }
        }
        corners
    }

    /// The bilinear blend of the four amplitudes at the cell, in the order
    /// `rs, rp, ts, tp`.
    #[inline]
    fn complex_at(&self, cell: &Cell) -> [Index; CHANNELS] {
        let (nodes, weights) = self.corners(cell);
        let corners = self.amplitude_corners(cell, nodes);
        // The evanescence flag says the exit wave is evanescent; the modulus
        // gate is the corners' own business, and this is the one place that
        // reads them.
        let polar = cell.evanescent && log_polar_blend(&corners);
        blend_complex(&corners, weights, polar)
    }

    /// The bilinear blend of the four powers at the cell, in the order
    /// `R_s, R_p, A_s, A_p`.
    ///
    /// Four per-channel accumulations straight out of the powers, in the
    /// bilinear order [`blend_real`] sums in — no corner staging array, which is
    /// what a power lookup can afford and an amplitude one cannot.
    #[inline]
    fn real_at(&self, cell: &Cell) -> [f64; CHANNELS] {
        let nodes = corner_nodes(cell.i, cell.j, self.wav_nm.len());
        let [w0, w1, w2, w3] = corner_weights(cell.fx, cell.fy);
        let base = cell.side * self.n_nodes() * CHANNELS;
        let powers = &self.powers[base..base + self.n_nodes() * CHANNELS];
        let mut out = [0.0; CHANNELS];
        for (channel, value) in out.iter_mut().enumerate() {
            let mut sum = powers[nodes[0] * CHANNELS + channel] * w0;
            sum += powers[nodes[1] * CHANNELS + channel] * w1;
            sum += powers[nodes[2] * CHANNELS + channel] * w2;
            sum += powers[nodes[3] * CHANNELS + channel] * w3;
            *value = sum;
        }
        out
    }

    /// The power split of a cell: `R` and `A` as tabulated, `T = 1 − R − A`.
    #[inline]
    fn power_at(&self, cell: &Cell) -> Power {
        let [rs, rp, absorptance_s, absorptance_p] = self.real_at(cell);
        Power {
            rs,
            rp,
            ts: (1.0 - rs - absorptance_s).max(0.0),
            tp: (1.0 - rp - absorptance_p).max(0.0),
        }
    }

    /// The tabulated ambient index at `wavelength_nm`, linearly interpolated
    /// and clamped to the ends of the grid.
    ///
    /// Only [`Self::cell_any`] and the exact fallback of [`CoatingLut::jones`]
    /// use this: a query outside the grid has no tabulated medium of its own.
    fn medium_at(&self, values: &[Index], wavelength_nm: f64) -> Index {
        if values.is_empty() {
            return Index::new(1.0, 0.0);
        }
        match self.wav_nm.cell(wavelength_nm) {
            Some((j, fraction)) => {
                let low = values[j];
                let high = *values.get(j + 1).unwrap_or(&low);
                Index::new(
                    low.re + (high.re - low.re) * fraction,
                    low.im + (high.im - low.im) * fraction,
                )
            }
            None => {
                // Outside the grid: the nearest tabulated medium.
                if wavelength_nm < self.wav_nm.first() {
                    values[0]
                } else {
                    values[values.len() - 1]
                }
            }
        }
    }
}

/// A precomputed lookup table of one coating's amplitudes and powers.
///
/// Build it with [`CoatingLut::builder`] once a surface is placed — the ambient
/// media are fixed then — and trace against it: it implements
/// [`taffeta_core::coating::Coating`], so a tracer that already takes a
/// `Coating` needs no change, and [`CoatingLut::amplitudes`] and
/// [`CoatingLut::jones`] give the polarization work its matrices.
///
/// Cheap to clone (one `Arc`) and `Send + Sync`, so one table serves every
/// thread of a trace.
///
/// ```no_run
/// use std::sync::Arc;
/// use taffeta_coatings::{CoatingLut, LayerStack, MaterialRegistry};
/// use taffeta_core::material::Constant;
///
/// let mgf2 = Arc::new(Constant::real("MgF2", 1.38));
/// let registry = MaterialRegistry::new().with(mgf2.clone());
/// let stack = LayerStack::quarter_wave_ar(550.0, mgf2.as_ref());
/// let air = Constant::real("air", 1.0);
/// let glass = Constant::real("glass", 1.52);
/// let lut = CoatingLut::builder(stack, registry, &air, &glass)
///     .wavelength_range_nm(450.0, 650.0, 2.0)
///     .angle_intervals(64)
///     .build()?;
/// # Ok::<(), taffeta_coatings::CoatingError>(())
/// ```
#[derive(Debug, Clone)]
pub struct CoatingLut {
    inner: Arc<LutTable>,
}

impl CoatingLut {
    /// A builder for a table of `stack` (its materials resolved by `registry`)
    /// between the ambient media `n_front` and `n_back`.
    ///
    /// The media are evaluated on the wavelength grid at build time and stored
    /// with it: they are the table's idea of "the same medium" for the guard
    /// in [`Self::lookup`].
    #[must_use]
    pub fn builder<'b>(
        stack: impl Into<Arc<LayerStack>>,
        registry: impl Into<Arc<MaterialRegistry>>,
        n_front: &'b dyn Material,
        n_back: &'b dyn Material,
    ) -> CoatingLutBuilder<'b> {
        CoatingLutBuilder {
            stack: stack.into(),
            registry: registry.into(),
            n_front,
            n_back,
            wavelengths: WavelengthSpec::Range {
                first: DEFAULT_WAVELENGTH_FIRST_NM,
                last: DEFAULT_WAVELENGTH_LAST_NM,
                step: DEFAULT_WAVELENGTH_STEP_NM,
            },
            angles: AngleSpec::UniformIntervals(DEFAULT_ANGLE_INTERVALS),
            critical_nodes: DEFAULT_CRITICAL_NODES,
            grazing_nodes: DEFAULT_GRAZING_NODES,
            target_error: None,
            target_phase_error: None,
            max_nodes: DEFAULT_MAX_NODES,
            front_only: false,
        }
    }

    /// The films the table was built from.
    #[must_use]
    pub fn stack(&self) -> &LayerStack {
        self.inner.exact.stack()
    }

    /// The materials the films were resolved against.
    #[must_use]
    pub fn registry(&self) -> &MaterialRegistry {
        self.inner.exact.registry()
    }

    /// The tabulated wavelength range in nm.
    #[must_use]
    pub fn wavelength_range_nm(&self) -> (f64, f64) {
        (self.inner.wav_nm.first(), self.inner.wav_nm.last())
    }

    /// The tabulated cos θ range, `(grazing, normal)` in the incidence medium.
    #[must_use]
    pub fn cos_range(&self) -> (f64, f64) {
        (self.inner.cos.first(), self.inner.cos.last())
    }

    /// The number of nodes per side: cos θ nodes and wavelength nodes.
    #[must_use]
    pub fn nodes(&self) -> (usize, usize) {
        (self.inner.cos.len(), self.inner.wav_nm.len())
    }

    /// The tabulated cos θ nodes, ascending.
    #[must_use]
    pub fn cos_nodes(&self) -> &[f64] {
        &self.inner.cos.values
    }

    /// The tabulated wavelength nodes in nm, ascending.
    #[must_use]
    pub fn wavelength_nodes_nm(&self) -> &[f64] {
        &self.inner.wav_nm.values
    }

    /// The maximum amplitude error of the table, measured at build time against
    /// an exact solve at every cell midpoint of both sides.
    ///
    /// The error of one channel is the error of its modulus,
    /// `||a| − |a|̂|| / max(|a|̂, 1)`: absolute for an amplitude a propagating
    /// wave can carry, relative above that, and blind to the phase, which
    /// [`Self::max_phase_error`] reports separately. The scaling is not
    /// cosmetic — navette's `t_p` is a tangential ratio that carries a
    /// `1/cosθ₁` on a total-reflection side, so an absolute norm over it would
    /// report the divergence of a coefficient no tracer reads as the error of the
    /// whole table. It is what once made a coarse 12-layer Bragg mirror report
    /// `1.2e2`; see the module docs. The transmission channels are measured only
    /// where a wave propagates, and the cells that skip them are counted in
    /// [`Self::evanescent_transmissions_skipped`].
    ///
    /// `f64::INFINITY` when the grid has a single cell in either axis, where
    /// there is no midpoint to measure.
    #[must_use]
    pub fn max_error(&self) -> f64 {
        self.inner.max_error
    }

    /// The maximum phase error of the reflection amplitudes, in radians,
    /// measured at build time over the same cell midpoints.
    ///
    /// Only cells whose exact `|r|` is at least [`PHASE_MIN_MODULUS`] are judged:
    /// the phase of a vanishing amplitude carries no information, which is also
    /// why the transmission channels are not gated on their phase.
    #[must_use]
    pub fn max_phase_error(&self) -> f64 {
        self.inner.max_phase_error
    }

    /// The maximum `|ΔR|` or `|ΔT|` of either polarization over the cell
    /// midpoints — the error that reaches an energy-budgeting tracer, and small
    /// even where the amplitudes are not.
    #[must_use]
    pub fn max_power_error(&self) -> f64 {
        self.inner.max_power_error
    }

    /// How many transmission channels the build-time measurement left
    /// unmeasured because the exit wave is evanescent there, over both sides.
    ///
    /// Nothing is transmitted above a total-reflection exit and navette's
    /// tangential `t_p` is unbounded towards grazing, so those channels are
    /// counted rather than folded into [`Self::max_error`]: the number is the
    /// honest statement that the table does not claim accuracy for them.
    #[must_use]
    pub fn evanescent_transmissions_skipped(&self) -> u64 {
        self.inner.evanescent_transmissions
    }

    /// The amplitude target the builder was given, if any.
    #[must_use]
    pub fn target_error(&self) -> Option<f64> {
        self.inner.target_error
    }

    /// The phase target the builder was given, if any.
    #[must_use]
    pub fn target_phase_error(&self) -> Option<f64> {
        self.inner.target_phase_error
    }

    /// Whether every target given to the builder was met (always true when no
    /// target was given).
    #[must_use]
    pub fn target_met(&self) -> bool {
        self.inner.target_met
    }

    /// How many refinement rounds the builder ran.
    #[must_use]
    pub fn refinements(&self) -> usize {
        self.inner.refinements
    }

    /// The critical cos θ per side, as `(front, back)`: the band the critical
    /// angle spans over the tabulated wavelengths, both ends of which are nodes
    /// of the table; `None` where the side has no total internal reflection at
    /// any tabulated wavelength.
    #[must_use]
    pub fn critical_cos(&self) -> (CriticalBand, CriticalBand) {
        (self.inner.critical_cos[FRONT], self.inner.critical_cos[BACK])
    }

    /// How many queries have fallen back to the exact solve since
    /// construction: an out-of-range angle or wavelength, a non-finite
    /// argument, or ambient media that differ from the tabulated ones.
    ///
    /// Shared by every clone of the table.
    #[must_use]
    pub fn fallbacks(&self) -> u64 {
        self.inner.fallbacks.load(Ordering::Relaxed)
    }

    /// The most recent failure of the exact path, if any.
    #[must_use]
    pub fn last_error(&self) -> Option<CoatingError> {
        self.inner.exact.last_error()
    }

    /// The power split from the table alone, or `None` when the query is
    /// outside the grid or its media are not the tabulated ones.
    ///
    /// Allocation-free and branch-light: two axis searches and a bilinear
    /// blend. This is the door for a caller that wants to know whether the
    /// table covers its ray; [`taffeta_core::coating::Coating::response`] is
    /// the door that always answers.
    #[must_use]
    pub fn lookup(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Power> {
        let cell = self.inner.cell(cos_i, wavelength_nm, n1, n2, front)?;
        Some(self.inner.power_at(&cell))
    }

    /// The four amplitudes `(rs, rp, ts, tp)` from the table alone, as
    /// [`NavetteCoating::amplitudes`] returns them — navette's convention, with
    /// `t_p` the tangential-field ratio; `None` under the same conditions as
    /// [`Self::lookup`].
    #[must_use]
    pub fn lookup_amplitudes(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Option<(Index, Index, Index, Index)> {
        let cell = self.inner.cell(cos_i, wavelength_nm, n1, n2, front)?;
        let [rs, rp, ts, tp] = self.inner.complex_at(&cell);
        Some((rs, rp, ts, tp))
    }

    /// The amplitudes `(rs, rp, ts, tp)` of one ray, with the same contract as
    /// [`NavetteCoating::amplitudes`]: the table answers when it covers the
    /// query, the exact solve answers and is counted otherwise. See
    /// [`Self::lookup_amplitudes`] for the convention, and [`Self::jones`] for
    /// the door that turns them into an operator on fields.
    #[must_use]
    pub fn amplitudes(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> (Index, Index, Index, Index) {
        match self.lookup_amplitudes(cos_i, wavelength_nm, n1, n2, front) {
            Some(amplitudes) => amplitudes,
            None => {
                self.inner.fallbacks.fetch_add(1, Ordering::Relaxed);
                self.inner.exact.amplitudes(cos_i, wavelength_nm, n1, n2, front)
            }
        }
    }

    /// The Jones matrix of a hit, in the convention of
    /// [`taffeta_core::polarization`]: `diag(rs, rp)` for `Side::Reflect` and
    /// `diag(ts, tp·cosθ₁/cosθ₂)` for `Side::Transmit`.
    ///
    /// This is where the tabulated amplitudes become an operator on *fields*:
    /// the reflection pair is used as it stands (`r_p = +r_s` at normal
    /// incidence), and the p transmission is carried from navette's
    /// tangential-field ratio to the field one by
    /// [`taffeta_core::polarization::JonesMatrix::from_coating_amplitudes`],
    /// which uses the tabulated ambient media for the exit angle. At and beyond
    /// the critical angle of a lossless exit medium there is no exit cosine to
    /// divide by and nothing is transmitted, and that door answers the limit
    /// `diag(0, 0)` — so a back-side hit past the critical angle never yields a
    /// NaN or an infinity. For power, call
    /// [`taffeta_core::coating::Coating::response`] instead — that is a
    /// separate interpolation of `R` and `T`, not a magnitude of these.
    ///
    /// The tabulated media are the ones the table was built for, so no media
    /// are passed here; a query outside the grid falls back to an exact solve
    /// against the nearest tabulated medium and is counted in
    /// [`Self::fallbacks`]. Use [`Self::lookup_amplitudes`] where a query
    /// outside the grid must be visible to the caller instead.
    #[must_use]
    pub fn jones(&self, cos_i: f64, wavelength_nm: f64, front: bool, side: Side) -> JonesMatrix {
        let (n1, n2) = if front {
            (
                self.inner.medium_at(&self.inner.media[FRONT], wavelength_nm),
                self.inner.medium_at(&self.inner.media[BACK], wavelength_nm),
            )
        } else {
            (
                self.inner.medium_at(&self.inner.media[BACK], wavelength_nm),
                self.inner.medium_at(&self.inner.media[FRONT], wavelength_nm),
            )
        };
        let amplitudes = match self.inner.cell_any(cos_i, wavelength_nm, front) {
            Some(cell) => {
                let [rs, rp, ts, tp] = self.inner.complex_at(&cell);
                (rs, rp, ts, tp)
            }
            None => {
                self.inner.fallbacks.fetch_add(1, Ordering::Relaxed);
                self.inner.exact.amplitudes(cos_i, wavelength_nm, n1, n2, front)
            }
        };
        JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, side)
    }
}

impl Coating for CoatingLut {
    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Power {
        match self.lookup(cos_i, wavelength_nm, n1, n2, front) {
            Some(power) => power,
            None => {
                self.inner.fallbacks.fetch_add(1, Ordering::Relaxed);
                self.inner.exact.response(cos_i, wavelength_nm, n1, n2, front)
            }
        }
    }

    /// The same answers as [`Self::lookup_amplitudes`], in the field
    /// normalization of [`Amplitudes`], with the same contract as
    /// [`Self::response`]: the table when it covers the ray, the exact solve
    /// (counted in [`Self::fallbacks`]) when it does not.
    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Amplitudes> {
        Some(field_amplitudes(
            CoatingLut::amplitudes(self, cos_i, wavelength_nm, n1, n2, front),
            cos_i,
            n1,
            n2,
        ))
    }

    /// The table's own answer, or an error — no exact solve, no counter.
    ///
    /// This is the door for a caller that has to know whether the table covered
    /// its ray: an angle or wavelength outside the grid, ambient media other
    /// than the tabulated ones, or a non-finite argument is
    /// [`CoreCoatingError::OutOfRange`] rather than a silent fallback. Use
    /// [`Self::response`] where a fallback is what is wanted.
    fn try_response(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<Power, CoreCoatingError> {
        self.lookup(cos_i, wavelength_nm, n1, n2, front).ok_or_else(|| {
            CoreCoatingError::out_of_range(format!(
                "cos θ = {cos_i}, λ = {wavelength_nm} nm, n1 = {n1}, n2 = {n2}, front = {front} is outside the tabulated grid"
            ))
        })
    }

    /// One cell search for both readings, and the exact solve once when the
    /// cell misses.
    ///
    /// The powers are [`Self::response`]'s to the bit: the table stores `R` and
    /// the absorptance per node and blends *those*, while the amplitudes are a
    /// separate blend of the complex nodes, whose moduli are not the same
    /// interpolation. So the fused door keeps both — `power_at` for the powers
    /// and `complex_at` for the field — and saves the cell search that the
    /// second door used to pay for, not the arithmetic.
    ///
    /// A scalar trace does not come here at all: it asks [`Self::response`],
    /// whose single blend is what the second grid read is measured against.
    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
        amplitudes: &mut Option<Amplitudes>,
    ) -> Power {
        match self.inner.cell(cos_i, wavelength_nm, n1, n2, front) {
            Some(cell) => {
                let [rs, rp, ts, tp] = self.inner.complex_at(&cell);
                *amplitudes = Some(field_amplitudes((rs, rp, ts, tp), cos_i, n1, n2));
                self.inner.power_at(&cell)
            }
            None => {
                self.inner.fallbacks.fetch_add(1, Ordering::Relaxed);
                // A query outside the grid: the exact solve answers, once.
                self.inner.exact.answer(cos_i, wavelength_nm, n1, n2, front, amplitudes)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A deterministic xorshift generator for the brute-force comparison.
    struct Rng(u64);

    impl Rng {
        fn uniform(&mut self, low: f64, high: f64) -> f64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            let unit = (x >> 11) as f64 / (1u64 << 53) as f64;
            low + (high - low) * unit
        }
    }

    #[test]
    fn cell_matches_a_brute_force_search_on_both_axis_kinds() {
        let uniform = Axis::new((0..=64).map(|i| i as f64 / 64.0).collect());
        assert!(
            uniform.uniform_step.is_some(),
            "a uniform grid must take the arithmetic path"
        );
        let split = with_critical_nodes(&uniform.values, &[Some((0.3, 0.3)), None], 8);
        // The critical cosine is a node of its own, to the last bit, and the
        // graded nodes stand on either side of it, far closer than the grid.
        assert!(split.contains(&0.3), "the exact critical angle must be a node");
        let below = split
            .iter()
            .copied()
            .filter(|v| *v < 0.3)
            .fold(f64::NEG_INFINITY, f64::max);
        let above = split.iter().copied().filter(|v| *v > 0.3).fold(f64::INFINITY, f64::min);
        assert!(
            (0.3 - below) < 2e-2 && (above - 0.3) < 2e-2,
            "the graded nodes hug the anchor: {below} {above}"
        );
        assert!(
            split.windows(2).all(|w| w[1] - w[0] > NODE_EPSILON),
            "sorted, distinct and with no cell narrower than a node tolerance"
        );
        let split = Axis::new(split);
        assert!(
            split.uniform_step.is_none(),
            "an inserted node makes the axis non-uniform"
        );
        let mut rng = Rng(7);
        for axis in [&uniform, &split] {
            for _ in 0..2000 {
                let x = rng.uniform(-0.1, 1.1);
                let got = axis.cell(x);
                let want = if x < axis.first() || x > axis.last() {
                    None
                } else {
                    axis.values.windows(2).position(|w| x >= w[0] && x <= w[1]).map(|i| {
                        let (lo, hi) = (axis.values[i], axis.values[i + 1]);
                        (i, ((x - lo) / (hi - lo)).clamp(0.0, 1.0))
                    })
                };
                match (got, want) {
                    (None, None) => {}
                    (Some((i, f)), Some((j, g))) => {
                        assert_eq!(i, j, "x = {x} on {axis:?}");
                        assert!((f - g).abs() < 1e-12, "x = {x}: {f} vs {g}");
                    }
                    _ => panic!("x = {x}: {got:?} vs {want:?}"),
                }
            }
        }
        // The extremes sit in the end cells, not outside the axis.
        assert_eq!(split.cell(0.0), Some((0, 0.0)));
        assert_eq!(split.cell(1.0), Some((split.len() - 2, 1.0)));
    }

    #[test]
    fn the_blend_coordinate_is_the_signed_exit_cosine() {
        let (n1, n2) = (Index::new(1.52, 0.0), Index::new(1.0, 0.0));
        let critical = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
        // The critical angle itself, where both segments meet.
        assert!(blend_coordinate(critical, n1, n2).abs() < 1e-12);
        // Above it the coordinate is the propagating exit cosine, `q = cosθ₂`.
        for cos_i in [critical + 0.01, critical + 0.1, 0.9, 1.0] {
            let cos_t = (1.0 - (1.52 * (1.0 - cos_i * cos_i).sqrt()).powi(2)).sqrt();
            assert!((blend_coordinate(cos_i, n1, n2) - cos_t).abs() < 1e-13, "cos = {cos_i}");
        }
        // Below it, minus the decay constant `κ = Im cosθ₂`.
        for cos_i in [0.0, 0.1, critical - 1e-6, critical - 0.01] {
            let kappa = ((1.52 * (1.0 - cos_i * cos_i).sqrt()).powi(2) - 1.0).sqrt();
            assert!((blend_coordinate(cos_i, n1, n2) + kappa).abs() < 1e-12, "cos = {cos_i}");
        }
        // Grazing itself: `κ = √(n₁²/n₂² − 1)`, the largest decay there is.
        assert!((blend_coordinate(0.0, n1, n2) + (1.52_f64.powi(2) - 1.0).sqrt()).abs() < 1e-15);
        // Monotone all the way through the split, which is what lets one
        // coordinate serve both segments.
        let mut previous = f64::NEG_INFINITY;
        for k in 0..=1000 {
            let cos_i = k as f64 / 1000.0;
            let v = blend_coordinate(cos_i, n1, n2);
            assert!(v > previous - 1e-12, "not monotone at {cos_i}");
            previous = v;
        }
        // Equal indices have no critical angle and the plain cosine is used.
        let glass = Index::new(1.52, 0.0);
        assert!((blend_coordinate(0.6, glass, glass) - 0.6).abs() < 1e-15);
        // An absorbing exit has none either: there is nothing to smooth.
        assert!((blend_coordinate(0.6, glass, Index::new(0.96, 6.69)) - 0.6).abs() < 1e-15);
        // A non-finite query is answered, not propagated.
        assert!(blend_coordinate(f64::NAN, n1, n2).is_finite());
    }

    #[test]
    fn phases_are_lifted_into_one_branch_before_they_are_blended() {
        let tau = core::f64::consts::TAU;
        assert!((lift_phase(0.1 + tau, 0.0) - 0.1).abs() < 1e-12);
        assert!((lift_phase(0.1 - tau, 0.0) - 0.1).abs() < 1e-12);
        assert!((lift_phase(0.1, 4.0) - (0.1 + tau)).abs() < 1e-12);
        // Within a half turn nothing moves.
        assert!((lift_phase(0.1, 3.0) - 0.1).abs() < 1e-12);
        // Two corners on either side of the branch cut are the same direction.
        let a = Index::new(-1.0, -1e-16);
        let b = Index::new(-1.0, 1e-16);
        assert!((a.arg() - b.arg()).abs() > 3.0, "the raw arguments do straddle the cut");
        assert!(
            phase_error(a, b) < 1e-6,
            "but the lifted ones agree: {}",
            phase_error(a, b)
        );
    }

    #[test]
    fn the_error_measures_are_scaled_where_an_amplitude_stops_meaning_anything() {
        let one = Index::new(1.0, 0.0);
        // Below unity the amplitude error is the plain distance.
        assert!((amplitude_error(Index::new(0.5, 0.0), one) - 0.5).abs() < 1e-15);
        // Above it, the same difference is measured against the coefficient
        // itself: a `t_p` of 126 that is off by 40 is not a table that is off by
        // 40.
        let huge = Index::new(126.0, 0.0);
        assert!((amplitude_error(Index::new(86.0, 0.0), huge) - 40.0 / 126.0).abs() < 1e-15);
        // The phase error is the lifted angular distance.
        let quarter = Index::new(0.0, 1.0);
        assert!((phase_error(one, quarter) - core::f64::consts::FRAC_PI_2).abs() < 1e-15);
        assert_eq!(phase_error(Index::new(0.0, 0.0), one), 0.0);
    }

    #[test]
    fn growth_inserts_only_the_midpoints_it_is_given() {
        let cos = vec![0.0, 0.5, 1.0];
        let wav = vec![500.0, 510.0, 520.0];
        let failing = [Failing {
            error: 1.0,
            cos_mid: 0.25,
            wavelength_mid: f64::NAN,
        }];
        let (grown_cos, grown_wav) = grow(&cos, &wav, &failing);
        assert_eq!(grown_cos, vec![0.0, 0.25, 0.5, 1.0]);
        assert_eq!(grown_wav, wav, "no wavelength node was asked for");
        // A midpoint that is already a node is not inserted twice.
        let failing = [Failing {
            error: 1.0,
            cos_mid: 0.5,
            wavelength_mid: 505.0,
        }];
        let (grown_cos, grown_wav) = grow(&cos, &wav, &failing);
        assert_eq!(grown_cos, cos);
        assert_eq!(grown_wav, vec![500.0, 505.0, 510.0, 520.0]);
    }

    /// The lookup as it stood before the performance pass, written out in full
    /// so that the fast path is checked against an **oracle** rather than
    /// against itself: the same blend coordinate, a cell search by binary
    /// search, the four corners staged in an array, the same bilinear sum.
    ///
    /// Kept verbatim from `0963484` except for what the fast path keeps: the
    /// media gate, the fallback fraction and the `T = 1 − R − A` closure.
    mod pre_pass {
        use super::*;

        /// `blend_coordinate` as it was: every call re-derives `sin θ` and
        /// re-checks the media.
        fn coordinate(cos_i: f64, n1: Index, n2: Index) -> f64 {
            let cos_i = if cos_i.is_finite() {
                cos_i.abs().min(1.0)
            } else {
                return 0.0;
            };
            if n1.im != 0.0 || n2.im != 0.0 || n1.re <= 0.0 || n2.re <= 0.0 {
                return cos_i;
            }
            let sin_t = n1.re * (1.0 - cos_i * cos_i).max(0.0).sqrt() / n2.re;
            let cos_t_sq = 1.0 - sin_t * sin_t;
            if cos_t_sq >= 0.0 {
                cos_t_sq.sqrt()
            } else {
                -(-cos_t_sq).sqrt()
            }
        }

        fn fraction(x: f64, lo: f64, hi: f64) -> Option<f64> {
            let span = hi - lo;
            (span.abs() > NODE_EPSILON && span.is_finite()).then(|| ((x - lo) / span).clamp(0.0, 1.0))
        }

        /// The binary search the pre-pass axis used, over the same nodes.
        fn cell_of(values: &[f64], x: f64) -> Option<(usize, f64)> {
            if !x.is_finite() || values.len() < 2 {
                return None;
            }
            let (first, last) = (values[0], values[values.len() - 1]);
            if x < first || x > last {
                return None;
            }
            let cells = values.len() - 1;
            let lower = values.partition_point(|v| *v <= x).saturating_sub(1).min(cells - 1);
            let (lo, hi) = (values[lower], values[lower + 1]);
            let fraction = if hi > lo {
                ((x - lo) / (hi - lo)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            Some((lower, fraction))
        }

        /// The power split of one query, the way `CoatingLut::lookup` computed it.
        pub fn power(
            table: &LutTable,
            cos_i: f64,
            wavelength_nm: f64,
            n1: Index,
            n2: Index,
            front: bool,
        ) -> Option<Power> {
            let cos = &table.cos.values;
            let wav = &table.wav_nm.values;
            let (i, _) = cell_of(cos, cos_i.abs().clamp(0.0, 1.0))?;
            let (j, fy) = table.wav_nm.cell(wavelength_nm)?;
            let nearest = if fy < 0.5 { j } else { j + 1 };
            let tolerance = table.media_tol.get(nearest).copied().unwrap_or(MEDIA_TOLERANCE);
            let (incident, exit) = if front {
                (&table.media[FRONT], &table.media[BACK])
            } else {
                (&table.media[BACK], &table.media[FRONT])
            };
            if (n1 - incident[nearest]).norm_sqr() > tolerance * tolerance
                || (n2 - exit[nearest]).norm_sqr() > tolerance * tolerance
            {
                return None;
            }
            let lo_coordinate = coordinate(cos[i], n1, n2);
            let hi_coordinate = coordinate(cos[i + 1], n1, n2);
            let cos_i_clamped = cos_i.abs().clamp(0.0, 1.0);
            let fx = fraction(coordinate(cos_i, n1, n2), lo_coordinate, hi_coordinate)
                .or_else(|| fraction(cos_i_clamped, cos[i], cos[i + 1]))
                .unwrap_or(0.5);
            let weights = corner_weights(fx, fy);
            let nodes = corner_nodes(i, j, wav.len());
            let side = if front { FRONT } else { BACK };
            let offset = side * table.n_nodes() * CHANNELS;
            let mut powers = [[0.0_f64; CHANNELS]; 4];
            for (corner, node) in powers.iter_mut().zip(nodes) {
                for (channel, value) in corner.iter_mut().enumerate() {
                    *value = table.powers[offset + node * CHANNELS + channel];
                }
            }
            let [rs, rp, absorptance_s, absorptance_p] = blend_real(&powers, weights);
            Some(Power {
                rs,
                rp,
                ts: (1.0 - rs - absorptance_s).max(0.0),
                tp: (1.0 - rp - absorptance_p).max(0.0),
            })
        }

        /// The four amplitudes of one query, the way `lookup_amplitudes` did.
        pub fn amplitudes(
            table: &LutTable,
            cos_i: f64,
            wavelength_nm: f64,
            n1: Index,
            n2: Index,
            front: bool,
        ) -> Option<(Index, Index, Index, Index)> {
            let cos = &table.cos.values;
            let (i, _) = cell_of(cos, cos_i.abs().clamp(0.0, 1.0))?;
            let (j, fy) = table.wav_nm.cell(wavelength_nm)?;
            let nearest = if fy < 0.5 { j } else { j + 1 };
            let tolerance = table.media_tol.get(nearest).copied().unwrap_or(MEDIA_TOLERANCE);
            let (incident, exit) = if front {
                (&table.media[FRONT], &table.media[BACK])
            } else {
                (&table.media[BACK], &table.media[FRONT])
            };
            if (n1 - incident[nearest]).norm_sqr() > tolerance * tolerance
                || (n2 - exit[nearest]).norm_sqr() > tolerance * tolerance
            {
                return None;
            }
            let lo_coordinate = coordinate(cos[i], n1, n2);
            let hi_coordinate = coordinate(cos[i + 1], n1, n2);
            let cos_i_clamped = cos_i.abs().clamp(0.0, 1.0);
            let fx = fraction(coordinate(cos_i, n1, n2), lo_coordinate, hi_coordinate)
                .or_else(|| fraction(cos_i_clamped, cos[i], cos[i + 1]))
                .unwrap_or(0.5);
            let weights = corner_weights(fx, fy);
            let nodes = corner_nodes(i, j, table.wav_nm.len());
            let side = if front { FRONT } else { BACK };
            let offset = side * table.n_nodes() * CHANNELS;
            let mut corners = [[Index::new(0.0, 0.0); CHANNELS]; 4];
            for (corner, node) in corners.iter_mut().zip(nodes) {
                for (channel, value) in corner.iter_mut().enumerate() {
                    *value = table.amplitudes[offset + node * CHANNELS + channel];
                }
            }
            // The gate as it was written: `hypot` per corner, not the squared
            // comparison the fast path now uses.
            let polar = coordinate(cos_i, n1, n2) < 0.0
                && (0..REFLECTION_CHANNELS).all(|channel| {
                    corners
                        .iter()
                        .all(|corner| corner[channel].norm() >= LOG_POLAR_MIN_MODULUS)
                });
            let [rs, rp, ts, tp] = blend_complex(&corners, weights, polar);
            Some((rs, rp, ts, tp))
        }
    }

    /// A table of the 12-layer Bragg mirror the throughput test measures, for
    /// the equivalence tests: air on the front, glass on the back, so one side
    /// has a critical angle and the other does not.
    fn bragg_table() -> Result<CoatingLut, crate::CoatingError> {
        use taffeta_core::material::Constant;
        let tio2 = Arc::new(Constant::real("TiO2", 2.35));
        let sio2 = Arc::new(Constant::real("SiO2", 1.46));
        let registry = MaterialRegistry::new().with(tio2.clone()).with(sio2.clone());
        CoatingLut::builder(
            LayerStack::bragg_mirror(550.0, tio2.as_ref(), sio2.as_ref(), 6),
            registry,
            &Constant::real("air", 1.0),
            &Constant::real("glass", 1.52),
        )
        .wavelength_range_nm(400.0, 700.0, 4.0)
        .angle_intervals(64)
        .build()
    }

    #[test]
    fn the_fast_lookup_is_the_pre_pass_lookup_bit_for_bit() -> Result<(), Box<dyn std::error::Error>> {
        // The performance pass rewrote the cell search, the blend coordinate and
        // the power blend. None of it may move a *number*: every query below is
        // answered by the pre-pass algorithm — binary search, `sin θ` recomputed
        // per endpoint, corners staged in an array — and by the table, and the
        // two are compared bit for bit, over both sides and over the
        // total-internal-reflection segment where the blend changes shape.
        let lut = bragg_table()?;
        let table = &*lut.inner;
        let (n_front, n_back) = (Index::new(1.0, 0.0), Index::new(1.52, 0.0));
        let (cos_lo, cos_hi) = lut.cos_range();
        let (wav_lo, wav_hi) = lut.wavelength_range_nm();
        let mut rng = Rng(0xB0A7);
        let mut queries = Vec::new();
        for _ in 0..4000 {
            let front = rng.uniform(0.0, 1.0) < 0.5;
            queries.push((rng.uniform(cos_lo, cos_hi), rng.uniform(wav_lo, wav_hi), front));
        }
        // Plus every node and every cell midpoint, where a search is at its most
        // delicate, and the critical angle itself.
        let nodes = lut.cos_nodes().to_vec();
        for pair in nodes.windows(2) {
            for cos_i in [pair[0], 0.5 * (pair[0] + pair[1]), pair[1]] {
                queries.push((cos_i, wav_lo, true));
                queries.push((cos_i, 0.5 * (wav_lo + wav_hi), false));
            }
        }
        for &cos_i in &nodes {
            queries.push((cos_i, wav_hi, true));
            queries.push((cos_i, wav_hi, false));
        }
        let mut checked = 0_u64;
        for &(cos_i, wavelength, front) in &queries {
            let (n1, n2) = if front { (n_front, n_back) } else { (n_back, n_front) };
            let want = pre_pass::power(table, cos_i, wavelength, n1, n2, front).map(|p| [p.rs, p.rp, p.ts, p.tp]);
            let got = lut
                .lookup(cos_i, wavelength, n1, n2, front)
                .map(|p| [p.rs, p.rp, p.ts, p.tp]);
            match (got, want) {
                (Some(got), Some(want)) => {
                    for (got, want) in got.iter().zip(&want) {
                        assert_eq!(
                            got.to_bits(),
                            want.to_bits(),
                            "power at cos = {cos_i}, λ = {wavelength} nm, front = {front}: {got} vs {want}"
                        );
                    }
                }
                (None, None) => {}
                _ => panic!("cos = {cos_i}, λ = {wavelength} nm, front = {front}: coverage disagrees"),
            }
            let want = pre_pass::amplitudes(table, cos_i, wavelength, n1, n2, front);
            let got = lut.lookup_amplitudes(cos_i, wavelength, n1, n2, front);
            match (got, want) {
                (Some(got), Some(want)) => {
                    for (got, want) in [got.0, got.1, got.2, got.3]
                        .iter()
                        .zip([want.0, want.1, want.2, want.3].iter())
                    {
                        assert_eq!(
                            got.re.to_bits(),
                            want.re.to_bits(),
                            "amplitude at cos = {cos_i}, λ = {wavelength} nm, front = {front}"
                        );
                        assert_eq!(
                            got.im.to_bits(),
                            want.im.to_bits(),
                            "amplitude at cos = {cos_i}, λ = {wavelength} nm, front = {front}"
                        );
                    }
                }
                (None, None) => {}
                _ => panic!("cos = {cos_i}, λ = {wavelength} nm, front = {front}: amplitude coverage disagrees"),
            }
            checked += 1;
        }
        // Out-of-grid and foreign-media queries refuse in both, so a query the
        // table cannot serve is still counted rather than answered.
        for &(cos_i, wavelength, front) in &[
            (cos_lo - 1e-9, wav_lo, true),
            (cos_hi + 1e-9, wav_lo, true),
            (0.5, wav_lo - 1e-9, true),
            (0.5, 0.5 * (wav_lo + wav_hi), true),
        ] {
            let (n1, n2) = if front { (n_front, n_back) } else { (n_back, n_front) };
            let n1 = if cos_i > 0.4 && cos_i < 0.6 && wavelength != wav_lo {
                Index::new(n1.re + 1e-6, 0.0)
            } else {
                n1
            };
            assert_eq!(
                lut.lookup(cos_i, wavelength, n1, n2, front).is_some(),
                pre_pass::power(table, cos_i, wavelength, n1, n2, front).is_some(),
                "cos = {cos_i}, λ = {wavelength}: coverage"
            );
        }
        println!(
            "bit-for-bit equivalence with the pre-pass lookup: {checked} queries, both sides, powers and amplitudes"
        );
        Ok(())
    }

    #[test]
    fn the_bucket_walk_finds_the_cell_a_binary_search_finds() {
        // The search is the one thing a wrong index would break silently, so it
        // is pinned against a binary search at every node, both sides of every
        // node, every midpoint, and outside the axis — the graded bands around
        // the critical angle included, which are what the bucket index exists
        // for.
        let uniform = Axis::new((0..=64).map(|i| i as f64 / 64.0).collect());
        assert!(uniform.buckets.is_empty(), "a uniform axis needs no index");
        let critical = (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt();
        let graded = Axis::new(with_critical_nodes(
            &uniform.values,
            &[Some((critical, critical)), None],
            DEFAULT_CRITICAL_NODES,
        ));
        assert!(
            graded.uniform_step.is_none() && !graded.buckets.is_empty(),
            "a graded axis carries an index"
        );
        let mut rng = Rng(0x5EED);
        for axis in [&graded] {
            let cells = axis.len() - 1;
            let mut probes = Vec::new();
            for pair in axis.values.windows(2) {
                probes.push(pair[0]);
                probes.push(pair[1]);
                probes.push(0.5 * (pair[0] + pair[1]));
                probes.push(f64::from_bits(pair[0].to_bits().wrapping_sub(1)));
                probes.push(f64::from_bits(pair[1].to_bits().wrapping_add(1)));
            }
            for _ in 0..4000 {
                probes.push(rng.uniform(-0.05, 1.05));
                // Squared spacing: the graded band's own distribution.
                let u = rng.uniform(-1.0, 1.0);
                probes.push(critical + (1.0 - critical) * u * u.abs());
            }
            let mut checked = 0_u64;
            for x in probes {
                // `Axis::cell` refuses a non-finite query before the search, so
                // the search itself is only asked about finite ones.
                if !x.is_finite() {
                    assert_eq!(axis.cell(x), None, "a non-finite query is refused");
                    continue;
                }
                let got = if x < axis.first() || x > axis.last() {
                    None
                } else {
                    Some(axis.walk_to_cell(x, cells))
                };
                let want = if x < axis.first() || x > axis.last() {
                    None
                } else {
                    Some(
                        axis.values
                            .partition_point(|v| *v <= x)
                            .saturating_sub(1)
                            .min(cells - 1),
                    )
                };
                assert_eq!(
                    got,
                    want,
                    "x = {x} ({:e} from {critical}): bucket walk vs binary search",
                    x - critical
                );
                checked += 1;
            }
            println!(
                "bucket walk = binary search on {} probes over {} nodes",
                checked,
                axis.len()
            );
        }
    }

    /// Where a lookup's nanoseconds go, stage by stage.
    ///
    /// Release only, and diagnostic: the headline number is the median of three
    /// runs of `throughput_against_exact_navette` in `lut_tests`, per the bench
    /// protocol. This one splits that number: each stage runs `REPEATS` times
    /// over the same query set and the **best** pass is reported, because a
    /// build machine shared with other workers adds scheduling noise to every
    /// pass and none to the minimum.
    ///
    /// ```text
    /// cargo test -p taffeta-coatings --release -- --ignored --nocapture --test-threads=1 lookup_stage_costs
    /// ```
    #[test]
    #[ignore = "timing: run with --release --ignored --nocapture"]
    fn lookup_stage_costs() -> Result<(), crate::CoatingError> {
        use core::hint::black_box;
        use std::time::Instant;
        use taffeta_core::material::Constant;

        /// Queries per stage pass.
        const QUERIES: usize = 200_000;
        /// Passes per stage; the best is reported.
        const REPEATS: usize = 3;
        /// The best of `REPEATS` passes over `n` calls of `body`, in ns each.
        fn bench(n: usize, mut body: impl FnMut(usize) -> u64) -> f64 {
            let mut best = f64::INFINITY;
            for _ in 0..REPEATS {
                let started = Instant::now();
                let mut sink = 0_u64;
                for i in 0..n {
                    sink = sink.wrapping_add(body(i));
                }
                let ns = started.elapsed().as_secs_f64() / n as f64 * 1e9;
                best = best.min(ns);
                black_box(sink);
            }
            best
        }

        let tio2 = Arc::new(Constant::real("TiO2", 2.35));
        let sio2 = Arc::new(Constant::real("SiO2", 1.46));
        let registry = MaterialRegistry::new().with(tio2.clone()).with(sio2.clone());
        let stack = LayerStack::bragg_mirror(550.0, tio2.as_ref(), sio2.as_ref(), 6);
        let air = Constant::real("air", 1.0);
        let glass = Constant::real("glass", 1.52);
        let lut = CoatingLut::builder(stack, registry, &air, &glass)
            .wavelength_range_nm(400.0, 700.0, 1.0)
            .angle_intervals(256)
            .build()?;
        let table = &*lut.inner;
        let (n_front, n_back) = (air.index, glass.index);

        let mut x = 0x9E37_79B9_7F4A_7C15_u64;
        let mut uniform = move |low: f64, high: f64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let unit = (x >> 11) as f64 / (1u64 << 53) as f64;
            low + (high - low) * unit
        };
        let (cos_lo, cos_hi) = lut.cos_range();
        let (wav_lo, wav_hi) = lut.wavelength_range_nm();
        let queries: Vec<(f64, f64, bool)> = (0..QUERIES)
            .map(|_| {
                let front = uniform(0.0, 1.0) < 0.5;
                (uniform(cos_lo, cos_hi), uniform(wav_lo, wav_hi), front)
            })
            .collect();
        let media = |front: bool| if front { (n_front, n_back) } else { (n_back, n_front) };

        let axis = bench(QUERIES, |i| {
            let (c, w, _) = queries[i];
            let Some((i, _)) = black_box(table.cos.cell(c.abs().clamp(0.0, 1.0))) else {
                return 0;
            };
            let Some((j, _)) = black_box(table.wav_nm.cell(w)) else {
                return 0;
            };
            (i + j) as u64
        });
        let coordinate = bench(QUERIES, |i| {
            let (c, _, front) = queries[i];
            let (n1, n2) = media(front);
            black_box(blend_coordinate(c, n1, n2)).to_bits()
        });
        let cos_axis = bench(QUERIES, |i| {
            let (c, _, _) = queries[i];
            table
                .cos
                .cell(c.abs().clamp(0.0, 1.0))
                .map_or(0, |(i, f)| (i as u64) ^ f.to_bits())
        });
        let wav_axis = bench(QUERIES, |i| {
            let (_, w, _) = queries[i];
            table.wav_nm.cell(w).map_or(0, |(j, f)| (j as u64) ^ f.to_bits())
        });
        let placed = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            let Some(mut cell) = table.locate(c, w, front) else {
                return 0;
            };
            table.place(&mut cell, c, n1, n2);
            black_box(cell.fx).to_bits().wrapping_add(cell.i as u64)
        });
        let cell = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            table
                .cell(c, w, n1, n2, front)
                .map_or(0, |cell| (cell.i + cell.j) as u64)
        });
        let powers = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            let Some(cell) = table.cell(c, w, n1, n2, front) else {
                return 0;
            };
            black_box(table.real_at(&cell))[0].to_bits()
        });
        let power = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            let Some(cell) = table.cell(c, w, n1, n2, front) else {
                return 0;
            };
            black_box(table.power_at(&cell)).rs.to_bits()
        });
        let amplitudes = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            let Some(cell) = table.cell(c, w, n1, n2, front) else {
                return 0;
            };
            black_box(table.complex_at(&cell))[0].norm().to_bits()
        });
        let lookup = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            black_box(lut.lookup(c, w, n1, n2, front))
                .map_or(0.0, |p| p.rs)
                .to_bits()
        });
        let response = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            black_box(lut.response(c, w, n1, n2, front)).rs.to_bits()
        });
        let lookup_amplitudes = bench(QUERIES, |i| {
            let (c, w, front) = queries[i];
            let (n1, n2) = media(front);
            black_box(lut.lookup_amplitudes(c, w, n1, n2, front))
                .map_or(0.0, |a| a.0.norm())
                .to_bits()
        });

        println!(
            "stage costs (ns/call, best of {REPEATS} x {QUERIES}): axis {axis:.1}, cos_axis {cos_axis:.1}, \
wav_axis {wav_axis:.1}, coordinate {coordinate:.1}, \
place {placed:.1}, cell {cell:.1}, powers {powers:.1}, power_at {power:.1}, complex_at {amplitudes:.1}, \
lookup {lookup:.1}, response {response:.1}, lookup_amplitudes {lookup_amplitudes:.1}"
        );
        Ok(())
    }

    #[test]
    fn critical_band_needs_a_real_lower_index_on_the_exit_side() {
        let glass = Index::new(1.52, 0.0);
        let air = Index::new(1.0, 0.0);
        let band = critical_band(&[glass, glass], &[air, air]);
        let Some((low, high)) = band else {
            panic!("glass to air must have a critical angle");
        };
        assert!((low - high).abs() < 1e-15);
        assert!((low - (1.0 - (1.0_f64 / 1.52).powi(2)).sqrt()).abs() < 1e-12);
        // The other way round there is none, and a lossy medium has none either.
        assert!(critical_band(&[air, air], &[glass, glass]).is_none());
        assert!(critical_band(&[glass, glass], &[Index::new(1.0, 0.1), air]).is_none());
    }
}
