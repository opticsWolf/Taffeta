//! The `taffeta_core::Coating` implementation over navette.

// navette is LGPL-3.0-or-later and is used here as a dependency only: nothing
// from it is copied into Taffeta (see NOTICE.md).
use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, MutexGuard};

use navette::smatrix::core_engine::MODE_B;
use navette::smatrix::solver::{Solution, Solver, amplitudes_request, rt_request};
use navette::structure::providers::MaterialProvider;
use taffeta_core::coating::{Coating, CoatingError as CoreCoatingError, FresnelCoating};
use taffeta_core::fresnel::{self, Amplitudes, Index, Power};
use taffeta_core::polarization::field_amplitudes;

use crate::error::CoatingError;
use crate::registry::MaterialRegistry;
use crate::stack::LayerStack;

/// Material name that stands for the incident medium of one solve.
const INCIDENT: &str = "<incident>";
/// Material name that stands for the exit medium of one solve.
const EXIT: &str = "<exit>";

/// Cache entries a fresh [`NavetteCoating`] starts with.
pub const DEFAULT_CACHE_CAPACITY: usize = 4096;

/// Everything one solve of one stack at one (wavelength, angle, side) gives.
///
/// The powers are what the tracer uses; the complex amplitudes are the
/// coefficients the later Jones work is built from. They come from the same
/// solve, so a request for amplitudes costs no extra call.
///
/// The amplitudes are navette's, left exactly as the solve returns them: its p
/// channel is the tilted-admittance one, which is the `p̂` convention of
/// [`taffeta_core::polarization`] (`r_p = +r_s` at normal incidence), and its
/// `t_p` is the **tangential**-field ratio rather than the field one — see
/// [`NavetteCoating::amplitudes`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NavetteSample {
    /// s (TE) reflectance.
    pub rs: f64,
    /// p (TM) reflectance.
    pub rp: f64,
    /// s transmittance, as power flux into the exit medium.
    pub ts: f64,
    /// p transmittance.
    pub tp: f64,
    /// s reflection amplitude, `|rs_c|² = rs`.
    pub rs_c: Index,
    /// p reflection amplitude, `|rp_c|² = rp`.
    pub rp_c: Index,
    /// s transmission amplitude; `|ts_c|² · Re(n₂cosθ₂)/(n₁cosθ₁)` is `ts`.
    pub ts_c: Index,
    /// p transmission amplitude, as a tangential-field ratio.
    pub tp_c: Index,
}

impl NavetteSample {
    /// The unpolarized power split this sample carries.
    #[must_use]
    pub fn power(&self) -> Power {
        Power {
            rs: self.rs,
            rp: self.rp,
            ts: self.ts,
            tp: self.tp,
        }
    }

    /// The complex amplitudes, `(rs, rp, ts, tp)`, as the solve returns them.
    #[must_use]
    pub fn amplitudes(&self) -> (Index, Index, Index, Index) {
        (self.rs_c, self.rp_c, self.ts_c, self.tp_c)
    }

    /// Power that neither left by the front nor by the back: the stack's
    /// absorption, `1 − R − T`. Zero for a lossless stack.
    #[must_use]
    pub fn absorptance(&self) -> f64 {
        1.0 - 0.5 * (self.rs + self.rp) - 0.5 * (self.ts + self.tp)
    }
}

/// A material provider over a [`MaterialRegistry`] plus the two half-spaces of
/// one call.
///
/// The incident and exit indices are not registry material names — they come
/// from the tracing call, one per side — so they are served under the
/// reserved names `INCIDENT` and `EXIT` and shadow any registry entry. One
/// index per wavelength, because a [`crate::CoatingLut`] solves a whole
/// wavelength grid against dispersive media.
struct CallProvider<'a> {
    registry: &'a MaterialRegistry,
    incident: &'a [Index],
    exit: &'a [Index],
}

impl MaterialProvider for CallProvider<'_> {
    fn nk(&self, name: &str, wavelengths: &[f64]) -> Result<Vec<Index>, String> {
        let media = match name {
            INCIDENT => self.incident,
            EXIT => self.exit,
            _ => return self.registry.nk(name, wavelengths),
        };
        if media.len() != wavelengths.len() {
            return Err(format!(
                "the call carries {} medium indices but navette asked for {} wavelengths",
                media.len(),
                wavelengths.len()
            ));
        }
        Ok(media.to_vec())
    }

    fn contains(&self, name: &str) -> bool {
        matches!(name, INCIDENT | EXIT) || self.registry.contains(name)
    }

    fn grid(&self) -> Option<&[f64]> {
        None
    }

    fn names(&self) -> Vec<String> {
        let mut names = vec![INCIDENT.to_string(), EXIT.to_string()];
        names.extend(self.registry.names());
        names
    }
}

/// One cached answer; the key that produced it is in the map.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct Key {
    wavelength: u64,
    sin_theta: u64,
    front: bool,
    incidence: [u64; 2],
    exit: [u64; 2],
}

/// Buckets `x` onto a grid of spacing `quantum`, or to its exact bits when
/// `quantum` is zero.
fn bucket(x: f64, quantum: f64) -> u64 {
    if quantum > 0.0 && x.is_finite() {
        (x / quantum).round() as i64 as u64
    } else {
        x.to_bits()
    }
}

/// The amplitudes of the bare interface `n1 | n2` in navette's convention,
/// which is what a solve of an empty stack returns.
///
/// Core's [`fresnel::amplitudes`] already agrees with navette on `rs`, `rp` and
/// `ts`; only `tp` differs, being the field ratio there and the
/// tangential-field one here. The two are related by `cos θ₂ / cos θ₁`, and the
/// product has a closed form with nothing to divide by,
///
/// ```text
/// t_p^tangential = 2·n₁cos θ₂ / (n₂cos θ₁ + n₁cos θ₂),
/// ```
///
/// which is what is evaluated: at grazing (`cos θ₁ = 0`) it is `2`, the limit
/// of the field ratio's vanishing over the vanishing cosine — a solve of the
/// empty stack agrees — and at the critical angle (`cos θ₂ = 0`) it is `0`.
pub(crate) fn bare_amplitudes(cos_i: f64, n1: Index, n2: Index) -> (Index, Index, Index, Index) {
    let a = fresnel::amplitudes(n1, n2, cos_i);
    let (cos_i, cos_t) = (Index::new(cos_i.abs().clamp(0.0, 1.0), 0.0), a.cos_t);
    let denominator = n2 * cos_i + n1 * cos_t;
    let tp = if denominator.norm() > f64::MIN_POSITIVE {
        n1 * cos_t * 2.0 / denominator
    } else {
        Index::new(0.0, 0.0)
    };
    (a.rs, a.rp, a.ts, tp)
}

/// One navette solve over a whole (angle × wavelength) grid.
///
/// Flat and **angle-major**, like navette's own `Solution`: element
/// `a * n_wavs + w` is angle `a` at wavelength `w`. This is what lets a
/// [`crate::CoatingLut`] fill a table with one solve instead of one per node.
pub(crate) struct GridSolve {
    /// Number of wavelengths in the solve.
    pub(crate) n_wavs: usize,
    /// s reflection amplitude, raw navette convention.
    pub(crate) rs_c: Vec<Index>,
    /// p reflection amplitude, raw navette convention.
    pub(crate) rp_c: Vec<Index>,
    /// s transmission amplitude, raw navette convention.
    pub(crate) ts_c: Vec<Index>,
    /// p transmission amplitude, raw navette convention.
    pub(crate) tp_c: Vec<Index>,
    /// s reflectance.
    pub(crate) rs: Vec<f64>,
    /// p reflectance.
    pub(crate) rp: Vec<f64>,
    /// s transmittance.
    pub(crate) ts: Vec<f64>,
    /// p transmittance.
    pub(crate) tp: Vec<f64>,
}

impl GridSolve {
    /// The sample at one grid point, as the single-point door returns it.
    fn sample_at(&self, angle: usize, wavelength: usize) -> NavetteSample {
        let k = angle * self.n_wavs + wavelength;
        NavetteSample {
            rs: self.rs[k],
            rp: self.rp[k],
            ts: self.ts[k],
            tp: self.tp[k],
            rs_c: self.rs_c[k],
            rp_c: self.rp_c[k],
            ts_c: self.ts_c[k],
            tp_c: self.tp_c[k],
        }
    }
}

/// Solves one stack over a whole (angle × wavelength) grid.
///
/// `sin_theta` is the incidence sine per angle and `incident`/`exit` carry one
/// index per wavelength. Every refusal of [`NavetteCoating::sample`] comes back
/// here too, checked once over the grid instead of once per point.
pub(crate) fn solve_grid(
    stack: &LayerStack,
    registry: &MaterialRegistry,
    wavelengths: &[f64],
    sin_theta: &[f64],
    incident: &[Index],
    exit: &[Index],
    front: bool,
) -> Result<GridSolve, CoatingError> {
    if wavelengths.is_empty() || sin_theta.is_empty() {
        return Err(CoatingError::InvalidGrid {
            what: "an empty wavelength or angle grid".to_string(),
        });
    }
    if incident.len() != wavelengths.len() || exit.len() != wavelengths.len() {
        return Err(CoatingError::InvalidGrid {
            what: "the ambient media must carry one index per wavelength".to_string(),
        });
    }
    if !wavelengths.iter().chain(sin_theta.iter()).all(|v| v.is_finite())
        || !incident
            .iter()
            .chain(exit.iter())
            .all(|z| z.re.is_finite() && z.im.is_finite())
    {
        return Err(CoatingError::NonFinite {
            what: "wavelength, angle or index",
        });
    }
    // navette's solver rejects gain and silently flattens an absorbing
    // ambient; refuse both here, where the values that caused it are still in
    // hand.
    if let Some(z) = incident
        .iter()
        .find(|z| z.im < 0.0)
        .or_else(|| exit.iter().find(|z| z.im < 0.0))
    {
        return Err(CoatingError::GainMedium { k: z.im });
    }
    if let Some(z) = incident.iter().find(|z| z.im != 0.0) {
        return Err(CoatingError::AbsorbingIncidentMedium { k: z.im });
    }

    let structure = stack.to_navette(front, INCIDENT, EXIT);
    let provider = CallProvider {
        registry,
        incident,
        exit,
    };
    // Resolve the films before navette does, so a missing material comes back
    // as the name it is rather than inside navette's validation text.
    for layer in stack.layers() {
        if !provider.contains(&layer.material) {
            return Err(CoatingError::UnknownMaterial {
                name: layer.material.clone(),
            });
        }
    }
    let (_warnings, arrays, _spans) = structure
        .solver_inputs(&provider, wavelengths)
        .map_err(CoatingError::from_navette)?;
    if let Some(gain) = arrays.indices.iter().find(|z| z.im < 0.0) {
        return Err(CoatingError::GainMedium { k: gain.im });
    }
    let incoherent: Vec<i32> = arrays.incoherent.iter().map(|&flag| i32::from(flag)).collect();
    let solver = Solver::new(
        wavelengths,
        sin_theta,
        &arrays.indices,
        arrays.n_rows(),
        &arrays.thicknesses,
        &incoherent,
        &arrays.rough_types,
        &arrays.rough_vals,
        MODE_B,
    )
    .map_err(CoatingError::from_navette)?;
    let mask = rt_request("u").map_err(CoatingError::from_navette)? | amplitudes_request();
    let solution = solver.solve(mask).map_err(CoatingError::from_navette)?;
    extract(&solution, sin_theta.len(), wavelengths.len())
}

/// Pulls the four powers and the four amplitudes out of a solved solution.
fn extract(solution: &Solution, n_angles: usize, n_wavs: usize) -> Result<GridSolve, CoatingError> {
    let power = |key: &str| -> Result<Vec<f64>, CoatingError> {
        solution
            .f64maps
            .iter()
            .find(|(name, _)| name == key)
            .map(|(_, values)| values.clone())
            .ok_or_else(|| CoatingError::SolverRefused("the solution is missing a requested channel".to_string()))
    };
    let amplitude = |key: &str| -> Vec<Index> {
        let zero = Index::new(0.0, 0.0);
        solution
            .c64maps
            .iter()
            .find(|(name, _)| name == key)
            .map(|(_, values)| values.iter().map(|z| Index::new(z.re, z.im)).collect())
            .unwrap_or_else(|| vec![zero; n_angles * n_wavs])
    };
    Ok(GridSolve {
        n_wavs,
        rs_c: amplitude("rs_c"),
        rp_c: amplitude("rp_c"),
        ts_c: amplitude("ts_c"),
        tp_c: amplitude("tp_c"),
        rs: power("Rs")?,
        rp: power("Rp")?,
        ts: power("Ts")?,
        tp: power("Tp")?,
    })
}

/// A multilayer coating solved by navette.
///
/// `n1` and `n2` come from the tracing call, so one value of this type serves
/// both faces of a plate: a ray from the back sees the films reversed, which
/// is what `front == false` means.
///
/// # Use in a trace
///
/// Every call solves the stack; the cache below only helps a repeated *exact*
/// query. A trace — millions of hits at continuously varying angles and
/// wavelengths — should build a [`crate::CoatingLut`] once and trace against
/// that instead: the same answers from a precomputed table, ~80× faster, with
/// the interpolation error measured at build time. This type stays the exact
/// path: what the table falls back to, and what the reference tests compare
/// against.
///
/// # Fallback
///
/// `Coating::response` cannot return an error, so a solve that navette refuses
/// (an absorbing incident medium, a gain medium, a material the registry does
/// not hold) is answered with the bare-interface Fresnel split of the two
/// media, counted, kept in [`Self::last_error`] and reported once on stderr.
/// [`Self::sample`] returns the error instead, for callers that can act on it.
///
/// # Caching
///
/// The expensive part of a hit is the solve, not the `Solver` configuration,
/// so the cache holds the solved sample rather than the solver; a cached
/// solver would still be re-solved on every ray. The key is
/// (wavelength, incidence sine, side, n1, n2): the media are part of the
/// answer, so leaving them out would serve one medium's response to another.
/// Both scalars are bucketed at an opt-in resolution ([`Self::with_angle_quantum`],
/// [`Self::with_wavelength_quantum`]); the default zero keeps them exact, which
/// makes a cache hit bit-identical to a fresh solve.
///
/// Capacity is bounded: when the map is full it is dropped wholesale, which
/// costs one refill and never grows without bound.
#[derive(Debug)]
pub struct NavetteCoating {
    stack: Arc<LayerStack>,
    registry: Arc<MaterialRegistry>,
    cache: Mutex<HashMap<Key, NavetteSample>>,
    cache_capacity: usize,
    angle_quantum: f64,
    wavelength_quantum: f64,
    fallback: FresnelCoating,
    warned: AtomicBool,
    errors: AtomicU64,
    last_error: Mutex<Option<CoatingError>>,
}

impl NavetteCoating {
    /// A coating of `stack` with the materials `registry` knows.
    #[must_use]
    pub fn new(stack: impl Into<Arc<LayerStack>>, registry: impl Into<Arc<MaterialRegistry>>) -> Self {
        Self {
            stack: stack.into(),
            registry: registry.into(),
            cache: Mutex::new(HashMap::new()),
            cache_capacity: DEFAULT_CACHE_CAPACITY,
            angle_quantum: 0.0,
            wavelength_quantum: 0.0,
            fallback: FresnelCoating,
            warned: AtomicBool::new(false),
            errors: AtomicU64::new(0),
            last_error: Mutex::new(None),
        }
    }

    /// Sets the number of cached samples (0 disables the cache).
    #[must_use]
    pub fn with_cache_capacity(mut self, capacity: usize) -> Self {
        self.cache_capacity = capacity;
        self
    }

    /// Sets the resolution, in sine of the incidence angle, at which samples
    /// are shared between rays. Zero (the default) shares only identical
    /// angles.
    ///
    /// Coating responses are smooth in angle, so for a large trace a quantum
    /// around `1e-6` reuses one sample across a small cone of rays; the error
    /// it introduces is that of the coating's own angular derivative times
    /// the quantum (of order `1e-9` in R for a smooth AR coating, `1e-5` for
    /// the steep edge of a filter).
    #[must_use]
    pub fn with_angle_quantum(mut self, quantum: f64) -> Self {
        self.angle_quantum = quantum.abs();
        self
    }

    /// Sets the resolution, in nm, at which samples are shared between
    /// wavelengths. Zero (the default) shares only identical wavelengths.
    #[must_use]
    pub fn with_wavelength_quantum(mut self, quantum_nm: f64) -> Self {
        self.wavelength_quantum = quantum_nm.abs();
        self
    }

    /// The films being solved.
    #[must_use]
    pub fn stack(&self) -> &LayerStack {
        &self.stack
    }

    /// The materials the films are resolved against.
    #[must_use]
    pub fn registry(&self) -> &MaterialRegistry {
        &self.registry
    }

    /// How many samples the cache holds.
    #[must_use]
    pub fn cache_len(&self) -> usize {
        self.lock_cache().len()
    }

    /// Drops every cached sample.
    pub fn clear_cache(&self) {
        self.lock_cache().clear();
    }

    /// How many solves have failed and fallen back since construction.
    #[must_use]
    pub fn errors(&self) -> u64 {
        self.errors.load(Ordering::Relaxed)
    }

    /// The most recent failure, if any.
    #[must_use]
    pub fn last_error(&self) -> Option<CoatingError> {
        self.lock_last().clone()
    }

    /// Solves the stack for one ray direction and returns everything the solve
    /// produced.
    ///
    /// `cos_i` is the cosine of the incidence angle in the incident medium
    /// (taken as its absolute value); `front` says whether the ray arrives on
    /// the stack's front side.
    ///
    /// # Errors
    /// An absorbing incident medium, a gain medium, an unregistered material,
    /// a non-finite argument, or any refusal from navette. See
    /// [`CoatingError`].
    pub fn sample(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<NavetteSample, CoatingError> {
        let cos_i = cos_i.abs().clamp(0.0, 1.0);
        let sin_theta = (1.0 - cos_i * cos_i).max(0.0).sqrt();
        let key = Key {
            wavelength: bucket(wavelength_nm, self.wavelength_quantum),
            sin_theta: bucket(sin_theta, self.angle_quantum),
            front,
            incidence: [n1.re.to_bits(), n1.im.to_bits()],
            exit: [n2.re.to_bits(), n2.im.to_bits()],
        };
        if let Some(hit) = self.lock_cache().get(&key).copied() {
            return Ok(hit);
        }
        // Solved outside the lock: a miss must not stall the other threads.
        let solved = self.solve(sin_theta, wavelength_nm, n1, n2, front)?;
        let mut cache = self.lock_cache();
        if cache.len() >= self.cache_capacity {
            cache.clear();
        }
        if self.cache_capacity > 0 {
            cache.insert(key, solved);
        }
        Ok(solved)
    }

    /// The amplitudes `(rs, rp, ts, tp)` of one ray direction, exactly as the
    /// solve returns them.
    ///
    /// These are navette's (Macleod's) coefficients, which are the convention of
    /// [`taffeta_core::polarization`] for `rs`, `rp` and `ts`: the p axis is
    /// not flipped by a reflection, so `rp` carries `r_p = +r_s` at normal
    /// incidence, and a Jones calculus written against a bare interface applies
    /// unchanged to a coated one. The powers follow:
    /// `|rs|² = Rs`, `|rp|² = Rp`.
    ///
    /// `tp` is the one coefficient with a meaning of its own: it is the
    /// **tangential**-field ratio — the quantity the tilted-admittance matrix
    /// method works in, `cos θ₂ / cos θ₁` times the field ratio — while
    /// [`fresnel::amplitudes`] returns the field ratio. A Jones or PRT matrix
    /// acts on field vectors, so it needs the field one:
    /// [`taffeta_core::polarization::JonesMatrix::from_coating_amplitudes`]
    /// applies `tp · cos θ₁ / cos θ₂` on the way in, and
    /// `Ts = |ts|²·Re(n₂cos θ₂)/(n₁cos θ₁)`,
    /// `Tp = |tp·cos θ₁/cos θ₂|²·Re(n₂cos θ₂)/(n₁cos θ₁)`.
    ///
    /// On a failed solve these fall back to the bare-interface amplitudes of the
    /// two media, in the same convention and in step with
    /// [`NavetteCoating::response`].
    ///
    /// For a trace, build a [`crate::CoatingLut`] instead and call its
    /// `amplitudes`/`jones`: this door solves navette per call.
    #[must_use]
    pub fn amplitudes(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> (Index, Index, Index, Index) {
        match self.sample(cos_i, wavelength_nm, n1, n2, front) {
            Ok(sample) => sample.amplitudes(),
            Err(error) => {
                self.record(&error);
                bare_amplitudes(cos_i, n1, n2)
            }
        }
    }

    /// Solves without consulting the cache.
    fn solve(
        &self,
        sin_theta: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<NavetteSample, CoatingError> {
        solve_grid(
            &self.stack,
            &self.registry,
            &[wavelength_nm],
            &[sin_theta],
            &[n1],
            &[n2],
            front,
        )
        .map(|grid| grid.sample_at(0, 0))
    }

    /// Records a failure and warns about the first one.
    fn record(&self, error: &CoatingError) {
        self.errors.fetch_add(1, Ordering::Relaxed);
        *self.lock_last() = Some(error.clone());
        if !self.warned.swap(true, Ordering::Relaxed) {
            eprintln!(
                "taffeta-coatings: {error} — the bare-interface Fresnel split is used instead; this warning is printed once per coating"
            );
        }
    }

    fn lock_cache(&self) -> MutexGuard<'_, HashMap<Key, NavetteSample>> {
        match self.cache.lock() {
            Ok(guard) => guard,
            Err(poisoned) => poisoned.into_inner(),
        }
    }

    fn lock_last(&self) -> MutexGuard<'_, Option<CoatingError>> {
        match self.last_error.lock() {
            Ok(guard) => guard,
            Err(poisoned) => poisoned.into_inner(),
        }
    }
}

impl Coating for NavetteCoating {
    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Power {
        match self.sample(cos_i, wavelength_nm, n1, n2, front) {
            Ok(sample) => sample.power(),
            Err(error) => {
                self.record(&error);
                self.fallback.response(cos_i, wavelength_nm, n1, n2, front)
            }
        }
    }

    /// [`NavetteCoating::amplitudes`] in the field normalization of
    /// [`Amplitudes`] — navette's tangential `t_p` carried to the field one, as
    /// [`field_amplitudes`] does — with the same fallback as [`Self::response`]:
    /// a refused solve answers with the bare-interface pair and is counted.
    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Amplitudes> {
        Some(field_amplitudes(
            NavetteCoating::amplitudes(self, cos_i, wavelength_nm, n1, n2, front),
            cos_i,
            n1,
            n2,
        ))
    }

    /// The solve's own answer, or the refusal — no Fresnel stand-in, no counter
    /// and no warning. This is the door for a caller that must not trace
    /// against a stand-in; see [`CoatingError`] for what a solve can report.
    fn try_response(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<Power, CoreCoatingError> {
        self.sample(cos_i, wavelength_nm, n1, n2, front)
            .map(|sample| sample.power())
            .map_err(CoreCoatingError::from)
    }

    /// One solve for both doors: the sample is the answer, and the powers and
    /// the amplitudes are two readings of it.
    ///
    /// A cached sample is a hash lookup, so the second reading is cheaper than
    /// the second solve it saves; a *cold* one is the whole navette solve, which
    /// is what a polarization trace used to pay twice per hit.
    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
        amplitudes: &mut Option<Amplitudes>,
    ) -> Power {
        match self.sample(cos_i, wavelength_nm, n1, n2, front) {
            Ok(sample) => {
                *amplitudes = Some(field_amplitudes(sample.amplitudes(), cos_i, n1, n2));
                sample.power()
            }
            Err(error) => {
                // The bare-interface stand-in, by the same fused door: it costs
                // one Fresnel evaluation, as the two doors above cost two.
                self.record(&error);
                self.fallback.answer(cos_i, wavelength_nm, n1, n2, front, amplitudes)
            }
        }
    }
}
