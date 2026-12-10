//! The `taffeta_core::Coating` implementation over navette.

// navette is LGPL-3.0-or-later and is used here as a dependency only: nothing
// from it is copied into Taffeta (see NOTICE.md).
use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, MutexGuard};

use navette::smatrix::core_engine::MODE_B;
use navette::smatrix::solver::{Solution, Solver, amplitudes_request, rt_request};
use navette::structure::providers::MaterialProvider;
use taffeta_core::coating::{Coating, FresnelCoating};
use taffeta_core::fresnel::{self, Index, Power};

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
/// field (not flux) coefficients the later Jones work needs. They come from
/// the same solve, so a request for amplitudes costs no extra call.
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
    /// p reflection amplitude.
    pub rp_c: Index,
    /// s transmission amplitude; `|ts_c|² · Re(n₂cosθ₂)/(n₁cosθ₁)` is `ts`.
    pub ts_c: Index,
    /// p transmission amplitude.
    pub tp_c: Index,
}

impl NavetteSample {
    /// The unpolarized power split this sample carries.
    #[must_use]
    pub fn power(&self) -> Power {
        Power { rs: self.rs, rp: self.rp, ts: self.ts, tp: self.tp }
    }

    /// The complex amplitudes, `(rs, rp, ts, tp)`.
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
/// reserved names `INCIDENT` and `EXIT` and shadow any registry entry.
struct CallProvider<'a> {
    registry: &'a MaterialRegistry,
    incident: Index,
    exit: Index,
}

impl MaterialProvider for CallProvider<'_> {
    fn nk(&self, name: &str, wavelengths: &[f64]) -> Result<Vec<Index>, String> {
        let constant = match name {
            INCIDENT => self.incident,
            EXIT => self.exit,
            _ => return self.registry.nk(name, wavelengths),
        };
        Ok(vec![constant; wavelengths.len()])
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

/// A multilayer coating solved by navette.
///
/// `n1` and `n2` come from the tracing call, so one value of this type serves
/// both faces of a plate: a ray from the back sees the films reversed, which
/// is what `front == false` means.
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

    /// The Jones-ready amplitudes `(rs, rp, ts, tp)` for one ray direction.
    ///
    /// These are converted to the convention of
    /// [`taffeta_core::fresnel::amplitudes`], so a Jones calculus written
    /// against an uncoated surface applies unchanged to a coated one: `rp`
    /// carries that module's sign, and `tp` is scaled from navette's
    /// tangential-field amplitude by `cos θ₁ / cos θ₂`. The raw navette
    /// values are on [`NavetteSample`]. Both conventions agree in magnitude,
    /// and the powers are the raw ones either way:
    /// `|rs|² = Rs`, `|rp|² = Rp`,
    /// `Ts = |ts|²·Re(n₂cos θ₂)/(n₁cos θ₁)` and
    /// `Tp = |tp|²·Re(n₂cos θ₂)/(n₁cos θ₁)`.
    ///
    /// On a failed solve these fall back to the bare-interface Fresnel
    /// amplitudes, in step with [`NavetteCoating::response`].
    #[must_use]
    pub fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> (Index, Index, Index, Index) {
        match self.sample(cos_i, wavelength_nm, n1, n2, front) {
            Ok(sample) => {
                let (rs, rp, ts, tp) = sample.amplitudes();
                // navette's p channel is the tangential-field amplitude: the
                // reflection changes sign against the Fresnel basis and the
                // transmission carries the cosine ratio.
                let cos_i = cos_i.abs().clamp(0.0, 1.0);
                let sin_t = ((1.0 - cos_i * cos_i).max(0.0).sqrt() * n1.re) / n2;
                let cos_t = (Index::new(1.0, 0.0) - sin_t * sin_t).sqrt();
                if cos_t.norm() <= f64::MIN_POSITIVE || !cos_t.norm().is_finite() {
                    return (rs, rp, ts, tp);
                }
                let scale = Index::new(cos_i, 0.0) / cos_t;
                (rs, -rp, ts, tp * scale)
            }
            Err(error) => {
                self.record(&error);
                let a = fresnel::amplitudes(n1, n2, cos_i);
                (a.rs, a.rp, a.ts, a.tp)
            }
        }
    }

    /// Solves without consulting the cache.
    fn solve(&self, sin_theta: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Result<NavetteSample, CoatingError> {
        if !wavelength_nm.is_finite()
            || !sin_theta.is_finite()
            || ![n1.re, n1.im, n2.re, n2.im].iter().all(|v| v.is_finite())
        {
            return Err(CoatingError::NonFinite { what: "wavelength, angle or index" });
        }
        // navette's solver rejects gain and silently flattens an absorbing
        // ambient; refuse both here, where the values that caused it are still
        // in hand.
        if n1.im < 0.0 {
            return Err(CoatingError::GainMedium { k: n1.im });
        }
        if n1.im != 0.0 {
            return Err(CoatingError::AbsorbingIncidentMedium { k: n1.im });
        }
        if n2.im < 0.0 {
            return Err(CoatingError::GainMedium { k: n2.im });
        }

        let structure = self.stack.to_navette(front, INCIDENT, EXIT);
        let provider = CallProvider { registry: &self.registry, incident: n1, exit: n2 };
        // Resolve the films before navette does, so a missing material comes
        // back as the name it is rather than inside navette's validation text.
        for layer in self.stack.layers() {
            if !provider.contains(&layer.material) {
                return Err(CoatingError::UnknownMaterial { name: layer.material.clone() });
            }
        }
        let (_warnings, arrays, _spans) =
            structure.solver_inputs(&provider, &[wavelength_nm]).map_err(CoatingError::from_navette)?;
        if let Some(gain) = arrays.indices.iter().find(|z| z.im < 0.0) {
            return Err(CoatingError::GainMedium { k: gain.im });
        }
        let incoherent: Vec<i32> = arrays.incoherent.iter().map(|&flag| i32::from(flag)).collect();
        let solver = Solver::new(
            &[wavelength_nm],
            &[sin_theta],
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
        extract(&solution)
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

/// Pulls the four powers and the four amplitudes out of a solved solution.
fn extract(solution: &Solution) -> Result<NavetteSample, CoatingError> {
    let power = |key: &str| {
        solution.f64maps.iter().find(|(name, _)| name == key).and_then(|(_, values)| values.first().copied())
    };
    let amplitude = |key: &str| {
        solution
            .c64maps
            .iter()
            .find(|(name, _)| name == key)
            .and_then(|(_, values)| values.first().copied())
            .map(|z| Index::new(z.re, z.im))
    };
    let zero = Index::new(0.0, 0.0);
    let missing = || CoatingError::SolverRefused("the solution is missing a requested channel".to_string());
    Ok(NavetteSample {
        rs: power("Rs").ok_or_else(missing)?,
        rp: power("Rp").ok_or_else(missing)?,
        ts: power("Ts").ok_or_else(missing)?,
        tp: power("Tp").ok_or_else(missing)?,
        rs_c: amplitude("rs_c").unwrap_or(zero),
        rp_c: amplitude("rp_c").unwrap_or(zero),
        ts_c: amplitude("ts_c").unwrap_or(zero),
        tp_c: amplitude("tp_c").unwrap_or(zero),
    })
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
}
