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
//! # Lookup
//!
//! [`CoatingLut::lookup`] and [`CoatingLut::lookup_amplitudes`] are
//! allocation-free: two axis searches and a bilinear blend of the real and the
//! imaginary parts (never magnitude and phase, which would need unwrapping).
//! They answer `None` for a query outside the tabulated grid, or for one whose
//! ambient media differ from the tabulated ones by more than 1e-9 (complex
//! magnitude, with a per-wavelength allowance for a dispersive medium).
//!
//! [`CoatingLut::response`] and [`CoatingLut::amplitudes`] — the doors the
//! tracer uses — never clamp silently: an unserved query is answered by the
//! exact [`NavetteCoating`] path and counted in [`CoatingLut::fallbacks`].
//!
//! # Accuracy, and where it ends
//!
//! The builder measures its own error at the midpoint of every cell and reports
//! it in [`CoatingLut::max_error`]; [`CoatingLutBuilder::target_error`] refines
//! the grid until the measurement meets a target or the node budget ends the
//! search. No cell is skipped: a cell that straddles a critical angle — which
//! happens when a dispersive medium moves the critical cos θ across the
//! wavelength band — is measured like any other and its error is reported as it
//! stands. Measured over 0°–81° at 2 nm steps, the four test stacks of the
//! suite reach `1e-4` (quarter-wave AR `9.2e-5`, a 12-layer Bragg mirror
//! `2.5e-5`, a partial mirror `6.7e-5`, an absorbing metal layer `6.9e-5`).
//!
//! Two regions cannot be held to that, and the estimate says so instead of
//! pretending otherwise; in both the error is the interpolation's, not the
//! solver's:
//!
//! - **Just above and below a critical angle.** The reflected phase varies as
//!   `√|cos_c − cos θ|`, the square root a wave carries through the critical
//!   angle, so it turns over inside one cell. Grading the nodes in `√` buys
//!   about a decade on a `MgF2` film (`2.3e-1` → `1.4e-2` on a 32-interval
//!   table), not the five a smooth phase would need. The **power** is exact
//!   throughout the TIR region (`R = 1`, `T = 0`), so a tracer's energy
//!   bookkeeping does not depend on it; only the Jones phase of a totally
//!   internally reflected ray carries the error.
//! - **The last degrees to grazing**, where a multilayer's `r_p` can cross zero
//!   inside a cell and its phase turns over with it, exactly as at a critical
//!   angle and for the same reason. Tabulate from `cos θ = 0.1` or `0.15` for a
//!   tight target; the powers stay exact at grazing too (`R = 1`, `T = 0`).
//!
//! The one hard limit is the solver's input: navette takes **sin θ**, so an
//! incidence cosine below about `1.5e-8` (the resolution of `1 − sin²θ` in
//! double precision) cannot be represented at all. That is filed upstream as
//! <https://github.com/opticsWolf/Navette/issues/4>. At `sin θ = 1` exactly,
//! i.e. `cos θ = 0`, navette answers the physical limit (`r_s = −1`,
//! `r_p = +1`, nothing transmitted), which is what the table's first node
//! stores.

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

use taffeta_core::coating::Coating;
use taffeta_core::fresnel::{Index, Power};
use taffeta_core::polarization::JonesMatrix;
use taffeta_core::snell::Side;
use taffeta_core::Material;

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

/// Times the builder halves both steps while chasing [`CoatingLutBuilder::target_error`].
const MAX_REFINEMENTS: usize = 6;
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
}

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
        Self { values, uniform_step }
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

    /// The cell holding `x`: its lower node index and the position inside the
    /// cell in `[0, 1]`. `None` outside the axis, for a non-finite query, or
    /// for an axis with fewer than two nodes.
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
            self.values.partition_point(|v| *v <= x).saturating_sub(1).min(cells - 1)
        };
        let (lo, hi) = (self.values[lower], self.values[lower + 1]);
        let fraction = if hi > lo { ((x - lo) / (hi - lo)).clamp(0.0, 1.0) } else { 0.0 };
        Some((lower, fraction))
    }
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
    target_error: Option<f64>,
    max_nodes: usize,
}

impl<'a> CoatingLutBuilder<'a> {
    /// The wavelengths, from `first_nm` to `last_nm` inclusive in steps of
    /// `step_nm`.
    ///
    /// Every wavelength is kept; the step must be positive and no larger than
    /// the range.
    #[must_use]
    pub fn wavelength_range_nm(mut self, first_nm: f64, last_nm: f64, step_nm: f64) -> Self {
        self.wavelengths = WavelengthSpec::Range { first: first_nm, last: last_nm, step: step_nm };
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
    /// The reflected phase near the critical angle behaves like
    /// `√|cos_c − cos θ|`, so a grid even in cos θ cannot resolve it: with a
    /// plain 32-interval table the interpolation error of a `MgF2` film on
    /// glass is `2.3e-1` in amplitude in the cells that touch the critical
    /// angle, and halving the step only divides it by `√2`. Grading the nodes
    /// as `cos_c − cos_c·(k/n)²` (and mirrored above) makes the phase nearly
    /// linear in the node index, which brings the same table to `1.4e-2` — one
    /// decade per 32 graded nodes, and what is left is not a solver error to be
    /// removed but the phase-aware axis this one is not.
    #[must_use]
    pub fn critical_nodes(mut self, nodes: usize) -> Self {
        self.critical_nodes = nodes;
        self
    }

    /// Refine both steps (halving them) until the measured maximum amplitude
    /// error is at most `max_amplitude_error`, or until [`Self::max_nodes`] or
    /// the refinement budget is reached. The achieved error is on
    /// [`CoatingLut::max_error`] either way, and
    /// [`CoatingLut::target_met`] says whether the target was reached.
    #[must_use]
    pub fn target_error(mut self, max_amplitude_error: f64) -> Self {
        self.target_error = Some(max_amplitude_error.abs());
        self
    }

    /// The ceiling on the number of nodes per side (cos nodes × wavelengths)
    /// that refinement may grow the table to.
    #[must_use]
    pub fn max_nodes(mut self, nodes: usize) -> Self {
        self.max_nodes = nodes.max(4);
        self
    }

    /// Solves the grid, measures the interpolation error and returns the table.
    ///
    /// Two solves per side: one over the nodes, one over the cell midpoints
    /// that measures the error. With [`Self::target_error`] the grid is halved
    /// and both solves repeated until the target is met or the node cap ends
    /// the search.
    ///
    /// # Errors
    /// [`CoatingError::InvalidGrid`] for an unusable grid, and every refusal a
    /// solve of this stack can produce ([`CoatingError::UnknownMaterial`], an
    /// absorbing incident medium, a gain medium, a navette refusal).
    pub fn build(self) -> Result<CoatingLut, CoatingError> {
        let mut wav_nm = self.wavelength_grid()?;
        let mut cos_values = self.cos_grid()?;
        let mut refinements = 0;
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
                critical_band(&media[BACK], &media[FRONT]),
            ];
            // Idempotent: the critical nodes of an earlier round are kept, and
            // a round that widens the band adds the new ones.
            cos_values = with_critical_nodes(&cos_values, &critical, self.critical_nodes);
            let (amplitudes, powers) = self.solve_nodes(&cos_values, &wav_nm, &media)?;
            let max_error = self.measure_error(&cos_values, &wav_nm, &amplitudes)?;
            let next_nodes = (2 * cos_values.len() - 1).saturating_mul(2 * wav_nm.len() - 1);
            let refine = self.target_error.is_some_and(|target| max_error > target)
                && refinements < MAX_REFINEMENTS
                && next_nodes <= self.max_nodes;
            if !refine {
                let table = LutTable {
                    wav_nm: Axis::new(wav_nm),
                    cos: Axis::new(cos_values),
                    media,
                    media_tol,
                    critical_cos: critical,
                    amplitudes,
                    powers,
                    max_error,
                    target_error: self.target_error,
                    target_met: self.target_error.is_none_or(|target| max_error <= target),
                    refinements,
                    fallbacks: AtomicU64::new(0),
                    exact: NavetteCoating::new(self.stack.clone(), self.registry.clone()),
                };
                return Ok(CoatingLut { inner: Arc::new(table) });
            }
            cos_values = subdivide(&cos_values);
            wav_nm = subdivide(&wav_nm);
            refinements += 1;
        }
    }

    /// The validated, sorted wavelength list.
    fn wavelength_grid(&self) -> Result<Vec<f64>, CoatingError> {
        let mut values = match &self.wavelengths {
            WavelengthSpec::Range { first, last, step } => {
                if !(first.is_finite() && last.is_finite() && step.is_finite()) || *step <= 0.0 || last <= first {
                    return Err(CoatingError::InvalidGrid {
                        what: format!("a wavelength range needs finite ends with last > first and step > 0, got {first}..{last} by {step} nm"),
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
                (0..=*intervals).map(|i| i as f64 / *intervals as f64).collect::<Vec<f64>>()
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
        if !values.iter().all(|v| v.is_finite()) || values[0] < 0.0 || values.last().copied().unwrap_or(0.0) > 1.000_000_1 {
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
        if !front.iter().chain(back.iter()).all(|z| z.re.is_finite() && z.im.is_finite()) {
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
        let mut amplitudes = vec![Index::new(0.0, 0.0); n_nodes * CHANNELS * 2];
        let mut powers = vec![0.0_f64; n_nodes * CHANNELS * 2];
        // cos θ = 0 is the endpoint the solver takes as sin θ = 1, and it
        // answers the limit there (`r_s = −1`, `r_p = +1`); no offset is needed.
        let sin_theta: Vec<f64> = cos_values.iter().map(|c| (1.0 - c * c).max(0.0).sqrt()).collect();
        let chunk_wavs = (CHUNK_POINTS / n_cos.max(1)).max(1);

        for side in [FRONT, BACK] {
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

    /// The maximum amplitude error of the bilinear table, measured against an
    /// exact solve at the midpoint of **every** cell of both sides (one extra
    /// solve per side).
    ///
    /// No cell is excluded. A cell that straddles a critical angle — the
    /// critical cos θ moves with the wavelength when a medium is dispersive, so
    /// one can — is measured like any other, and its error, which the `√` kink
    /// makes large, is reported as it stands.
    fn measure_error(
        &self,
        cos_values: &[f64],
        wavelengths: &[f64],
        amplitudes: &[Index],
    ) -> Result<f64, CoatingError> {
        if cos_values.len() < 2 || wavelengths.len() < 2 {
            return Ok(f64::INFINITY);
        }
        let mid_cos: Vec<f64> = cos_values.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        let mid_wav: Vec<f64> = wavelengths.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        let sin_theta: Vec<f64> = mid_cos.iter().map(|c| (1.0 - c * c).max(0.0).sqrt()).collect();
        let n_cos = cos_values.len();
        let n_wav = wavelengths.len();
        let n_mid_cos = mid_cos.len();
        let n_nodes = n_cos * n_wav;
        let mut worst: f64 = 0.0;
        // The midpoints are not on the wavelength grid, so the media are
        // evaluated there rather than interpolated: the measurement must not
        // inherit the table's own wavelength error.
        let mid_front: Vec<Index> = mid_wav.iter().map(|&l| self.n_front.nk(l)).collect();
        let mid_back: Vec<Index> = mid_wav.iter().map(|&l| self.n_back.nk(l)).collect();

        for side in [FRONT, BACK] {
            let (incident, exit) = if side == FRONT {
                (&mid_front, &mid_back)
            } else {
                (&mid_back, &mid_front)
            };
            let solved = solve_grid(&self.stack, &self.registry, &mid_wav, &sin_theta, incident, exit, side == FRONT)?;
            for i in 0..n_mid_cos {
                for j in 0..mid_wav.len() {
                    let at = i * mid_wav.len() + j;
                    // The reference is the solve itself, in the convention the
                    // table stores: no conversion stands between them.
                    let exact = (
                        solved.rs_c[at],
                        solved.rp_c[at],
                        solved.ts_c[at],
                        solved.tp_c[at],
                    );
                    // The cell centre is the quarter-average of the four
                    // corners; that is exactly what the lookup would answer,
                    // so this compares the table with the solver.
                    let mut blended = [Index::new(0.0, 0.0); CHANNELS];
                    for (node, weight) in [
                        (i * n_wav + j, 0.25),
                        (i * n_wav + j + 1, 0.25),
                        ((i + 1) * n_wav + j, 0.25),
                        ((i + 1) * n_wav + j + 1, 0.25),
                    ] {
                        let base = (side * n_nodes + node) * CHANNELS;
                        for (channel, acc) in blended.iter_mut().enumerate() {
                            acc.re += amplitudes[base + channel].re * weight;
                            acc.im += amplitudes[base + channel].im * weight;
                        }
                    }
                    for (channel, want) in [exact.0, exact.1, exact.2, exact.3].iter().enumerate() {
                        worst = worst.max((blended[channel] - want).norm());
                    }
                }
            }
        }
        Ok(worst)
    }
}

/// `values` with the midpoints of every cell inserted.
fn subdivide(values: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(2 * values.len());
    for pair in values.windows(2) {
        out.push(pair[0]);
        out.push(0.5 * (pair[0] + pair[1]));
    }
    out.extend(values.last());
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
        .flat_map(|(low, high)| if (high - low).abs() > NODE_EPSILON { vec![*low, *high] } else { vec![*low] })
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
            let right = if j + 1 < n_wav { (values[j + 1] - value).norm() } else { 0.0 };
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
    /// Position inside the cos θ cell in `[0, 1]`.
    fx: f64,
    /// Lower wavelength node index.
    j: usize,
    /// Position inside the wavelength cell in `[0, 1]`.
    fy: f64,
}

/// The immutable part of a [`CoatingLut`]; `Arc`-shared so a clone is a
/// refcount bump.
#[derive(Debug)]
struct LutTable {
    /// Wavelength nodes in nm, ascending.
    wav_nm: Axis,
    /// cos θ nodes in the incidence medium, ascending.
    cos: Axis,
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
    /// The error target the builder was given, if any.
    target_error: Option<f64>,
    /// Whether [`Self::target_error`] was met.
    target_met: bool,
    /// Refinement rounds the builder ran.
    refinements: usize,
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

    /// Where `(cos_i, λ)` lands, ignoring the ambient media.
    fn cell_any(&self, cos_i: f64, wavelength_nm: f64, front: bool) -> Option<Cell> {
        if !cos_i.is_finite() {
            return None;
        }
        let (i, fx) = self.cos.cell(cos_i.abs().clamp(0.0, 1.0))?;
        let (j, fy) = self.wav_nm.cell(wavelength_nm)?;
        Some(Cell { side: if front { FRONT } else { BACK }, i, fx, j, fy })
    }

    /// Where `(cos_i, λ, n1, n2, front)` lands, or `None` when the query is
    /// outside the grid or its media are not the tabulated ones.
    fn cell(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Cell> {
        let cell = self.cell_any(cos_i, wavelength_nm, front)?;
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
        same.then_some(cell)
    }

    /// The four corner node indices and their bilinear weights, in the order
    /// `(i,j), (i,j+1), (i+1,j), (i+1,j+1)`.
    #[inline]
    fn corners(&self, cell: &Cell) -> ([usize; 4], [f64; 4]) {
        let n_wav = self.wav_nm.len();
        let base = cell.i * n_wav + cell.j;
        let (fx, fy) = (cell.fx, cell.fy);
        let weights = [(1.0 - fx) * (1.0 - fy), (1.0 - fx) * fy, fx * (1.0 - fy), fx * fy];
        ([base, base + 1, base + n_wav, base + n_wav + 1], weights)
    }

    /// The bilinear blend of the four amplitudes at the cell, in the order
    /// `rs, rp, ts, tp`.
    #[inline]
    fn complex_at(&self, cell: &Cell) -> [Index; CHANNELS] {
        let (nodes, weights) = self.corners(cell);
        let offset = cell.side * self.n_nodes() * CHANNELS;
        let mut out = [Index::new(0.0, 0.0); CHANNELS];
        for (node, weight) in nodes.iter().zip(weights) {
            let base = offset + node * CHANNELS;
            for (channel, acc) in out.iter_mut().enumerate() {
                let value = self.amplitudes[base + channel];
                acc.re += value.re * weight;
                acc.im += value.im * weight;
            }
        }
        out
    }

    /// The bilinear blend of the four powers at the cell, in the order
    /// `R_s, R_p, A_s, A_p`.
    #[inline]
    fn real_at(&self, cell: &Cell) -> [f64; CHANNELS] {
        let (nodes, weights) = self.corners(cell);
        let offset = cell.side * self.n_nodes() * CHANNELS;
        let mut out = [0.0_f64; CHANNELS];
        for (node, weight) in nodes.iter().zip(weights) {
            let base = offset + node * CHANNELS;
            for (channel, acc) in out.iter_mut().enumerate() {
                *acc += self.powers[base + channel] * weight;
            }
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
    /// Only the exact fallback of [`CoatingLut::jones`] uses this: a query
    /// outside the grid has no tabulated medium of its own.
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
                if wavelength_nm < self.wav_nm.first() { values[0] } else { values[values.len() - 1] }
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
            target_error: None,
            max_nodes: DEFAULT_MAX_NODES,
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

    /// The maximum amplitude error of the bilinear table, measured at build
    /// time against an exact solve at every cell midpoint.
    ///
    /// Every cell of both sides is measured, the cells next to a critical angle
    /// included: the `√` phase there is not something a bilinear blend
    /// reproduces, and the number says so. `f64::INFINITY` when the grid has a
    /// single cell in either axis, where there is no midpoint to measure.
    #[must_use]
    pub fn max_error(&self) -> f64 {
        self.inner.max_error
    }

    /// The error target the builder was given, if any.
    #[must_use]
    pub fn target_error(&self) -> Option<f64> {
        self.inner.target_error
    }

    /// Whether [`Self::max_error`] met [`Self::target_error`] (always true
    /// when no target was given).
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
    pub fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> (Index, Index, Index, Index) {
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
        assert!(uniform.uniform_step.is_some(), "a uniform grid must take the arithmetic path");
        let split = with_critical_nodes(&uniform.values, &[Some((0.3, 0.3)), None], 8);
        // The critical cosine is a node of its own, to the last bit, and the
        // graded nodes stand on either side of it, far closer than the grid.
        assert!(split.contains(&0.3), "the exact critical angle must be a node");
        let below = split.iter().copied().filter(|v| *v < 0.3).fold(f64::NEG_INFINITY, f64::max);
        let above = split.iter().copied().filter(|v| *v > 0.3).fold(f64::INFINITY, f64::min);
        assert!((0.3 - below) < 2e-2 && (above - 0.3) < 2e-2, "the graded nodes hug the anchor: {below} {above}");
        assert!(
            split.windows(2).all(|w| w[1] - w[0] > NODE_EPSILON),
            "sorted, distinct and with no cell narrower than a node tolerance"
        );
        let split = Axis::new(split);
        assert!(split.uniform_step.is_none(), "an inserted node makes the axis non-uniform");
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
    fn subdivide_keeps_every_node_and_halves_the_step() {
        let values = vec![0.0, 0.5, 1.0];
        assert_eq!(subdivide(&values), vec![0.0, 0.25, 0.5, 0.75, 1.0]);
        assert_eq!(subdivide(&[2.0]), vec![2.0]);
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
