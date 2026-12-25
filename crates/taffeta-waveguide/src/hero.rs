//! Hero-wavelength spectral tracing for waveguides (Wilkie et al. 2014).
//!
//! Kept in its own module and compilation unit so `trace.rs`'s default
//! monochromatic scalar and polarized loops keep their exact `main` layout,
//! inlining, and throughput with zero off-path cost.
//!
//! # Key design choices
//!
//! - **Structure of arrays (`[f64; N]`, default `N = 4`):** each [`HeroRay`]
//!   carries `N` wavelengths and `N` weights (`weights[k] = ray_flux · S(λ_k) ·
//!   inv_pdf[k] / N`) plus `inv_pdf = 1 / p(λ_k)` (Mitsuba 3 convention), so
//!   accumulation at the detector multiplies and never divides.
//! - **Branch-aware separation:** companions survive every interaction whose
//!   geometry does not depend on wavelength (specular reflection, TIR,
//!   partial-mirror reflection/transmission, absorption; Fresnel and coating
//!   weights are evaluated per `λ`). Only a refraction through a dispersive
//!   index ratio (`|n1(λ_k)/n2(λ_k) − n1(λ_0)/n2(λ_0)| > dispersion_tol`,
//!   default `1e-9`) or a non-zero grating diffraction order separates them.
//! - **Separation policy:** [`DispersionPolicy::Terminate`] keeps the hero
//!   with weight `× N` (pbrt-v4 rule; default for flux-only runs) and
//!   [`DispersionPolicy::Split`] continues each active companion as its own
//!   single-wavelength ray with cloned RNG state (common random numbers;
//!   default for colour metrics).
//! - **Roulette & M3 weight windows:** applied to the infinity norm
//!   `max_k(weights[k])` of the `N`-vector (matching pbrt-v4 `MaxComponentValue`
//!   and Mitsuba 3 `dr::max`), preventing variance blowup on dichroic or
//!   narrowband coatings while keeping every wavelength component strictly
//!   unbiased.
//!
//! # The energy cutoff and the bundle width
//!
//! [`TraceConfig::energy_cutoff`](crate::TraceConfig::energy_cutoff) is an
//! absolute weight by default. Each slot carries `1 / N` of a ray's weight, and
//! a split companion carries its slot alone, so a wider bundle reaches the
//! cutoff sooner and drops more light. In the N-BK7 cascade with 8192 bundles,
//! a cutoff of `1e-6` dropped 0.8 % of the input at `N = 4` and 13 % at
//! `N = 8`, where Y came out 38 % low. The ledger shows the loss in `cutoff`.
//!
//! [`TraceConfig::with_relative_cutoff`](crate::TraceConfig::with_relative_cutoff)
//! measures the cutoff against each wavelength's launch weight, so every width
//! applies the rule a single-wavelength trace applies. A bundle is cut (or
//! enters roulette) only when all its wavelengths are below their own level.

use rayon::prelude::*;
use taffeta_color::{Observer, XyzMap, cmf, photopic_v};
use taffeta_core::differential::{Footprint2D, RayDifferential};
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{Branch, BranchKind, Context};
use taffeta_core::irradiance::{DifferentialEstimator, DifferentialHit, IrradianceMap};
use taffeta_core::polarization::{BeamFrame, ComplexField, JonesVector, Stokes};
use taffeta_core::sampling::{
    DEFAULT_HERO_WAVELENGTHS, HeroWavelengths, Spectrum, VISIBLE_LAMBDA_MAX_NM, VISIBLE_LAMBDA_MIN_NM,
};
use taffeta_core::{Ray, Surface, SurfaceHit, Vec2, Vec3};

use crate::beam::{BeamLaunch, BeamResult, BeamTracer, eyebox as beam_eyebox};
use crate::error::{Error, Result};
use crate::eyebox::{Eyebox, SubBin};
use crate::gain::Growth;
use crate::path::{PATH_KEY_SEED, mix_path_key, mix_path_key_with_region};
use crate::rng::Rng;
use crate::scene::{Scene, SurfaceRole};
use crate::source::WavelengthDomain;
use crate::trace::{CutoffReference, Forward, Handed, TraceMode, TraceResult, Tracer, check_indices, cutoff_survives};
use crate::weight_window::{ImportanceQuery, SplitStats, WindowDecision};

/// Default tolerance on the refractive-index ratio difference
/// `|n1(λ_k)/n2(λ_k) − n1(λ_0)/n2(λ_0)|` (and direction difference
/// `||d_k − d_0||`) above which hero companions separate.
pub const DEFAULT_DISPERSION_TOL: f64 = 1e-9;

/// Grid spacing in nm for building product importance-density CDFs.
const IMPORTANCE_GRID_STEP_NM: f64 = 0.1;

/// Importance sampling density for hero-wavelength selection.
#[derive(Debug, Clone, PartialEq)]
pub enum HeroDensity {
    /// Product density `p(λ) ∝ S(λ) · (x̄ + ȳ + z̄)(λ)` for CIE colour metrics.
    Color {
        /// Standard CIE observer (default [`Observer::Cie1931_2deg`]).
        observer: Observer,
    },
    /// Product density `p(λ) ∝ S(λ) · V(λ)` for photometry (luminance and
    /// photometric uniformity).
    Photometry,
    /// Source density `p(λ) = S(λ)` for radiometry.
    Radiometry,
    /// Product density `p(λ) ∝ S(λ) · R(λ)` for a user-supplied detector or
    /// filter response `R(λ)`.
    Response(Spectrum),
    /// Closed-form visible density (Radziszewski et al. 2009) on 360–830 nm,
    /// used as a fallback for unspecified white sources.
    VisibleFallback,
}

impl Default for HeroDensity {
    fn default() -> Self {
        Self::Color {
            observer: Observer::Cie1931_2deg,
        }
    }
}

/// Precomputed importance sampler mapping `u ∈ [0, 1)` to `N` hero wavelengths
/// and their per-companion spectral weight factors `S(λ_k) / (N · p(λ_k))`.
#[derive(Debug, Clone, PartialEq)]
pub struct HeroImportance {
    source: WavelengthDomain,
    kind: ImportanceKind,
}

#[derive(Debug, Clone, PartialEq)]
enum ImportanceKind {
    /// Monochromatic delta at a fixed wavelength.
    Fixed(f64),
    /// Piecewise-linear CDF built on a 0.1 nm grid (or reused from source).
    Tabulated {
        importance: Spectrum,
        /// True when `p(λ) == S(λ)` identically (`S/p == 1`).
        is_source_pdf: bool,
    },
    /// Closed-form Radziszewski visible density on 360–830 nm.
    VisibleFallback {
        /// True when no explicit source density was given (flat white on
        /// 360–830 nm, `S(λ) = 1 / 470`).
        flat_white: bool,
    },
}

impl HeroImportance {
    /// Continuous sampling density in inverse nanometres.
    ///
    /// A fixed wavelength is a delta distribution and returns `None`.
    #[must_use]
    pub fn pdf(&self, wavelength_nm: f64) -> Option<f64> {
        match &self.kind {
            ImportanceKind::Fixed(_) => None,
            ImportanceKind::Tabulated { importance, .. } => Some(importance.pdf(wavelength_nm)),
            ImportanceKind::VisibleFallback { .. } => {
                Some(taffeta_core::sampling::visible_wavelengths_pdf(wavelength_nm))
            }
        }
    }

    /// Builds a compiled importance sampler from `source` and `density`.
    ///
    /// For product densities ([`HeroDensity::Color`], [`HeroDensity::Photometry`],
    /// [`HeroDensity::Response`]), builds the CDF once on a `0.1 nm` grid with
    /// piecewise-linear inversion.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if the product of the source
    /// spectrum and detector response has zero integral (no spectral overlap).
    pub fn new(source: &WavelengthDomain, density: &HeroDensity) -> Result<Self> {
        if let WavelengthDomain::Fixed(wl) = *source {
            return Ok(Self {
                source: source.clone(),
                kind: ImportanceKind::Fixed(wl),
            });
        }

        match density {
            HeroDensity::VisibleFallback => Ok(Self {
                source: source.clone(),
                kind: ImportanceKind::VisibleFallback { flat_white: false },
            }),
            HeroDensity::Radiometry => {
                let importance = match source {
                    WavelengthDomain::Spectrum(spec) => spec.clone(),
                    WavelengthDomain::Spectral(src) => src.spectrum().clone(),
                    WavelengthDomain::Band { min_nm, max_nm } => Spectrum::new(&[(*min_nm, 1.0), (*max_nm, 1.0)])?,
                    WavelengthDomain::Fixed(_) => unreachable!(),
                };
                Ok(Self {
                    source: source.clone(),
                    kind: ImportanceKind::Tabulated {
                        importance,
                        is_source_pdf: true,
                    },
                })
            }
            HeroDensity::Color { observer } => {
                let (s_lo, s_hi) = source.bounds();
                let lo = s_lo.max(VISIBLE_LAMBDA_MIN_NM);
                let hi = s_hi.min(VISIBLE_LAMBDA_MAX_NM);
                let extra_knots = source_knots(source);
                let importance = build_product_spectrum(lo, hi, extra_knots, |wl| {
                    let s = source.pdf(wl);
                    if s <= 0.0 {
                        return 0.0;
                    }
                    let c = cmf(*observer, wl);
                    s * (c[0] + c[1] + c[2]).max(0.0)
                })?;
                Ok(Self {
                    source: source.clone(),
                    kind: ImportanceKind::Tabulated {
                        importance,
                        is_source_pdf: false,
                    },
                })
            }
            HeroDensity::Photometry => {
                let (s_lo, s_hi) = source.bounds();
                let lo = s_lo.max(VISIBLE_LAMBDA_MIN_NM);
                let hi = s_hi.min(VISIBLE_LAMBDA_MAX_NM);
                let extra_knots = source_knots(source);
                let importance = build_product_spectrum(lo, hi, extra_knots, |wl| {
                    let s = source.pdf(wl);
                    if s <= 0.0 {
                        return 0.0;
                    }
                    s * photopic_v(wl).max(0.0)
                })?;
                Ok(Self {
                    source: source.clone(),
                    kind: ImportanceKind::Tabulated {
                        importance,
                        is_source_pdf: false,
                    },
                })
            }
            HeroDensity::Response(resp) => {
                let (s_lo, s_hi) = source.bounds();
                let (r_lo, r_hi) = resp.bounds();
                let lo = s_lo.max(r_lo);
                let hi = s_hi.min(r_hi);
                let mut extra_knots = source_knots(source).to_vec();
                extra_knots.extend_from_slice(resp.wavelengths());
                let importance = build_product_spectrum(lo, hi, &extra_knots, |wl| {
                    let s = source.pdf(wl);
                    if s <= 0.0 {
                        return 0.0;
                    }
                    s * resp.pdf(wl).max(0.0)
                })?;
                Ok(Self {
                    source: source.clone(),
                    kind: ImportanceKind::Tabulated {
                        importance,
                        is_source_pdf: false,
                    },
                })
            }
        }
    }

    /// Fallback importance sampler for an unspecified flat white source on
    /// `360–830 nm`, using the closed-form visible density (Radziszewski et al.
    /// 2009).
    #[must_use]
    pub fn visible_white() -> Self {
        Self {
            source: WavelengthDomain::Band {
                min_nm: VISIBLE_LAMBDA_MIN_NM,
                max_nm: VISIBLE_LAMBDA_MAX_NM,
            },
            kind: ImportanceKind::VisibleFallback { flat_white: true },
        }
    }

    /// Samples `N` hero + companion wavelengths from `u ∈ [0, 1)` and returns
    /// `(wavelengths, weight_factors)` where
    /// `weight_factors[k] = S(λ_k) · inv_pdf[k] / N`.
    #[must_use]
    pub fn sample<const N: usize>(&self, u: f64) -> (HeroWavelengths<N>, [f64; N]) {
        #[allow(clippy::cast_precision_loss)]
        let inv_n = 1.0 / N as f64;
        match &self.kind {
            ImportanceKind::Fixed(wl) => {
                let hw = HeroWavelengths::<N>::monochromatic(*wl);
                let mut factors = [0.0; N];
                if N > 0 {
                    factors[0] = 1.0;
                }
                (hw, factors)
            }
            ImportanceKind::Tabulated {
                importance,
                is_source_pdf,
            } => {
                let hw = HeroWavelengths::<N>::sample_spectrum(u, importance);
                let mut factors = [0.0; N];
                if *is_source_pdf {
                    for k in 0..N {
                        factors[k] = if hw.inv_pdf[k] > 0.0 { inv_n } else { 0.0 };
                    }
                } else {
                    for k in 0..N {
                        let s = self.source.pdf(hw.wavelengths_nm[k]);
                        factors[k] = s * hw.inv_pdf[k] * inv_n;
                    }
                }
                (hw, factors)
            }
            ImportanceKind::VisibleFallback { flat_white } => {
                let hw = HeroWavelengths::<N>::sample_visible(u);
                let mut factors = [0.0; N];
                let flat_s = 1.0 / (VISIBLE_LAMBDA_MAX_NM - VISIBLE_LAMBDA_MIN_NM);
                for k in 0..N {
                    let s = if *flat_white {
                        flat_s
                    } else {
                        self.source.pdf(hw.wavelengths_nm[k])
                    };
                    factors[k] = s * hw.inv_pdf[k] * inv_n;
                }
                (hw, factors)
            }
        }
    }
}

fn source_knots(source: &WavelengthDomain) -> &[f64] {
    match source {
        WavelengthDomain::Spectrum(spec) => spec.wavelengths(),
        WavelengthDomain::Spectral(src) => src.spectrum().wavelengths(),
        WavelengthDomain::Fixed(_) | WavelengthDomain::Band { .. } => &[],
    }
}

/// Builds a product importance-density [`Spectrum`] on `[lo, hi]` by merging
/// the `0.1 nm` uniform grid with `extra_knots` (such as a narrow laser
/// line's own fine knots from [`SpectralSource`]), so lines narrower than
/// `0.5 nm` FWHM are resolved with their full native knot density.
fn build_product_spectrum(lo: f64, hi: f64, extra_knots: &[f64], eval: impl Fn(f64) -> f64) -> Result<Spectrum> {
    if !(lo.is_finite() && hi.is_finite() && hi > lo) {
        return Err(Error::InvalidParameter(format!(
            "importance density has empty spectral overlap: [{lo}, {hi}]"
        )));
    }
    let span = hi - lo;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n_intervals = ((span / IMPORTANCE_GRID_STEP_NM).ceil() as usize).clamp(64, 16_384);
    #[allow(clippy::cast_precision_loss)]
    let step = span / n_intervals as f64;
    let mut raw_knots = Vec::with_capacity(n_intervals + 1 + extra_knots.len());
    for i in 0..=n_intervals {
        #[allow(clippy::cast_precision_loss)]
        let wl = if i == n_intervals { hi } else { lo + i as f64 * step };
        raw_knots.push(wl);
    }
    for &wl in extra_knots {
        if wl >= lo && wl <= hi {
            raw_knots.push(wl);
        }
    }
    raw_knots.sort_by(|a, b| a.total_cmp(b));
    let mut knots: Vec<f64> = Vec::with_capacity(raw_knots.len());
    for wl in raw_knots {
        if knots.last().is_none_or(|&prev| (wl - prev).abs() > 1e-11) {
            knots.push(wl);
        }
    }
    let samples: Vec<(f64, f64)> = knots.into_iter().map(|wl| (wl, eval(wl))).collect();
    Ok(Spectrum::new(&samples)?)
}

/// Policy when a dispersive refraction or grating order separates hero
/// companions onto distinct ray paths.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DispersionPolicy {
    /// Terminate companion wavelengths `1..N`, keeping only the hero `λ_0`
    /// with weight `× N` (pbrt-v4 rule). Cheapest; default for flux-only runs.
    Terminate,
    /// Continue each active companion `k` as its own single-wavelength ray
    /// along its refracted/diffracted direction, cloning the RNG state (common
    /// random numbers). Default for colour metrics.
    #[default]
    Split,
}

/// Configuration for hero-wavelength tracing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeroConfig {
    /// Policy at dispersive separation ([`DispersionPolicy::Split`] default).
    pub policy: DispersionPolicy,
    /// Tolerance on refractive-index ratio difference and direction difference
    /// for detecting dispersive separation (default [`DEFAULT_DISPERSION_TOL`]).
    pub dispersion_tol: f64,
}

impl Default for HeroConfig {
    fn default() -> Self {
        Self::for_colour()
    }
}

impl HeroConfig {
    /// Default configuration for colour metrics ([`DispersionPolicy::Split`]).
    #[must_use]
    pub fn for_colour() -> Self {
        Self {
            policy: DispersionPolicy::Split,
            dispersion_tol: DEFAULT_DISPERSION_TOL,
        }
    }

    /// Default configuration for flux-only runs ([`DispersionPolicy::Terminate`]).
    #[must_use]
    pub fn for_flux() -> Self {
        Self {
            policy: DispersionPolicy::Terminate,
            dispersion_tol: DEFAULT_DISPERSION_TOL,
        }
    }

    /// Sets the dispersive separation policy.
    #[must_use]
    pub fn with_policy(mut self, policy: DispersionPolicy) -> Self {
        self.policy = policy;
        self
    }

    /// Sets the dispersion tolerance.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `tol` is negative or non-finite.
    pub fn with_dispersion_tol(mut self, tol: f64) -> Result<Self> {
        if !(tol.is_finite() && tol >= 0.0) {
            return Err(Error::InvalidParameter(format!(
                "dispersion tolerance must be non-negative and finite, got {tol}"
            )));
        }
        self.dispersion_tol = tol;
        Ok(self)
    }
}

/// A hero-wavelength ray bundle carrying `N` co-propagating wavelengths and
/// their per-wavelength flux weights.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeroRay<const N: usize = DEFAULT_HERO_WAVELENGTHS> {
    /// Origin in global mm.
    pub origin: Vec3,
    /// Unit propagation direction.
    pub direction: Vec3,
    /// Hero + companion wavelengths and inverse PDFs.
    pub wavelengths: HeroWavelengths<N>,
    /// Per-wavelength carried flux weights (`>= 0`).
    pub weights: [f64; N],
}

impl<const N: usize> HeroRay<N> {
    /// Constructs a validated hero ray bundle, normalizing `direction`.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if any coordinate, wavelength, or
    /// weight is invalid.
    pub fn new(origin: Vec3, direction: Vec3, wavelengths: HeroWavelengths<N>, weights: [f64; N]) -> Result<Self> {
        if !origin.iter().all(|v| v.is_finite()) || !direction.iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidParameter(
                "hero ray origin or direction is non-finite".into(),
            ));
        }
        let norm = direction.norm();
        if norm < 1e-15 {
            return Err(Error::InvalidParameter("hero ray direction has zero length".into()));
        }
        for k in 0..N {
            if !(wavelengths.wavelengths_nm[k].is_finite() && wavelengths.wavelengths_nm[k] > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "hero ray wavelength[{k}] must be positive and finite, got {}",
                    wavelengths.wavelengths_nm[k]
                )));
            }
            if !(weights[k].is_finite() && weights[k] >= 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "hero ray weight[{k}] must be non-negative and finite, got {}",
                    weights[k]
                )));
            }
        }
        Ok(Self {
            origin,
            direction: direction / norm,
            wavelengths,
            weights,
        })
    }

    /// Sum of weights across all `N` wavelengths.
    #[inline]
    #[must_use]
    pub fn total_weight(&self) -> f64 {
        self.weights.iter().sum()
    }

    /// Maximum weight across all `N` wavelengths (infinity norm, used for
    /// Russian roulette and weight-window decisions).
    #[inline]
    #[must_use]
    pub fn max_weight(&self) -> f64 {
        max_arr(&self.weights)
    }
}

/// Detector hit carrying per-wavelength weights and inverse PDFs so downstream
/// colour metrics (`XyzMap`, `Δu′v′`, `ΔE00`) can accumulate directly without
/// re-tracing.
#[derive(Debug, Clone, PartialEq)]
pub struct HeroDetectorHit<const N: usize = DEFAULT_HERO_WAVELENGTHS> {
    /// Surface index in the scene.
    pub surface: usize,
    /// Global hit point in mm.
    pub point: Vec3,
    /// Vacuum wavelengths in nm (`[0]` is hero).
    pub wavelengths_nm: [f64; N],
    /// Per-wavelength energy removed at the detector (`0.0` for terminated
    /// companions).
    ///
    /// Already includes the source-to-importance ratio `S(λ_k) / (N · p(λ_k))`
    /// and (when separated under [`DispersionPolicy::Terminate`]) the `× N`
    /// hero factor, so callers accumulating CIE XYZ or flux should multiply
    /// `weights[k]` directly by the detector response and must **not**
    /// multiply by [`Self::inv_pdf`] again.
    pub weights: [f64; N],
    /// Diagnostic reciprocal sampling PDF `1 / p(λ_k)` carried from launch
    /// (already folded into [`Self::weights`]; do **not** multiply `weights`
    /// by `inv_pdf` during accumulation).
    ///
    /// Consistent across separation policies: under
    /// [`DispersionPolicy::Terminate`] slot `0` holds `N / p(λ_0)` and
    /// `1..N` are `0.0`; under [`DispersionPolicy::Split`] each split child
    /// holds `1 / p(λ_k)` in slot `0` and `0.0` in `1..N`.
    pub inv_pdf: [f64; N],
    /// Whether companions had been terminated when this hit arrived.
    pub terminated: bool,
    /// Total-internal-reflection steps before arrival.
    pub tir_count: u32,
    /// Interaction depth before arrival.
    pub depth: u32,
    /// Incremental 64-bit path key.
    pub path_key: u64,
    /// Per-wavelength Stokes parameters in the carried `(ŝ, p̂)` pair when
    /// traced polarized; `None` in scalar mode.
    pub stokes: Option<[Stokes; N]>,
}

impl<const N: usize> HeroDetectorHit<N> {
    /// Total scalar energy removed across all `N` wavelengths.
    #[inline]
    #[must_use]
    pub fn total_energy(&self) -> f64 {
        self.weights.iter().sum()
    }

    /// CIE XYZ tristimulus contribution of this hit under `observer`.
    ///
    /// Multiplies `weights[k] * cmf(observer, wavelengths_nm[k])` directly
    /// without dividing.
    #[inline]
    #[must_use]
    pub fn xyz(&self, observer: Observer) -> [f64; 3] {
        let mut out = [0.0; 3];
        for k in 0..N {
            let w = self.weights[k];
            if w > 0.0 {
                let c = cmf(observer, self.wavelengths_nm[k]);
                out[0] += w * c[0];
                out[1] += w * c[1];
                out[2] += w * c[2];
            }
        }
        out
    }
}

/// Result of tracing one hero-wavelength ray bundle.
#[derive(Debug, Clone, PartialEq)]
pub struct HeroTraceResult<const N: usize = DEFAULT_HERO_WAVELENGTHS> {
    /// Input weight per wavelength. Every entry of this ledger is indexed by the
    /// launch slot of the wavelength, also for companions that were split off.
    pub input: [f64; N],
    /// Energy delivered to detector surfaces per wavelength.
    pub delivered: [f64; N],
    /// Energy absorbed on optical surfaces per wavelength.
    pub absorbed: [f64; N],
    /// Energy lost on side walls per wavelength.
    pub edge: [f64; N],
    /// Energy dropped by cutoff / depth / interaction cap per wavelength.
    pub cutoff: [f64; N],
    /// Energy that escaped the scene per wavelength.
    pub escaped: [f64; N],
    /// Energy the light took from pumped elements per wavelength
    /// ([`Tracer::with_gain`]). The ledger closes as `input + gained`.
    pub gained: [f64; N],
    /// Signed roulette / termination weight-conservation adjustment per
    /// wavelength.
    pub roulette_adjustment: [f64; N],
    /// Every detector hit produced by this bundle.
    pub detector_hits: Vec<HeroDetectorHit<N>>,
    /// Per-companion projected 2-D ray-differential footprints parallel to
    /// [`Self::detector_hits`] when traced with ray differentials enabled on
    /// [`Tracer`]; `None` (zero allocation) when differentials are off.
    ///
    /// Each entry holds one [`Footprint2D`] per wavelength slot. Under
    /// [`DispersionPolicy::Split`] each split child carries the footprint of
    /// its own companion in the slot matching the child's active component;
    /// terminated slots have zero weights and are ignored by estimators.
    pub detector_footprints: Option<Box<Vec<[Footprint2D; N]>>>,
    /// Total-internal-reflection branches followed.
    pub tir_count: u32,
    /// Surface interactions evaluated.
    pub interactions: u32,
    /// Maximum depth reached.
    pub max_depth: u32,
    /// Number of dispersive separation events (refraction through a dispersive
    /// index or non-zero diffraction order) encountered by un-terminated
    /// bundles.
    pub terminations: u32,
    /// Number of dispersive `Split` events (`0` under
    /// [`DispersionPolicy::Terminate`]).
    pub splits: u32,
    /// M3 weight-window diagnostics (zeros when weight windows are off).
    pub split_stats: SplitStats,
}

impl<const N: usize> HeroTraceResult<N> {
    fn new(input: [f64; N]) -> Self {
        Self {
            input,
            delivered: [0.0; N],
            absorbed: [0.0; N],
            edge: [0.0; N],
            cutoff: [0.0; N],
            escaped: [0.0; N],
            gained: [0.0; N],
            roulette_adjustment: [0.0; N],
            detector_hits: Vec::new(),
            detector_footprints: None,
            tir_count: 0,
            interactions: 0,
            max_depth: 0,
            terminations: 0,
            splits: 0,
            split_stats: SplitStats::default(),
        }
    }

    /// Total CIE XYZ delivered across all detector hits of this ray bundle.
    #[must_use]
    pub fn total_xyz(&self, observer: Observer) -> [f64; 3] {
        let mut out = [0.0; 3];
        for hit in &self.detector_hits {
            let c = hit.xyz(observer);
            out[0] += c[0];
            out[1] += c[1];
            out[2] += c[2];
        }
        out
    }

    /// Total scalar energy delivered across all wavelengths.
    #[must_use]
    pub fn total_delivered(&self) -> f64 {
        self.delivered.iter().sum()
    }

    /// Per-companion projected 2-D footprints parallel to
    /// [`Self::detector_hits`], or empty when differentials were off.
    #[must_use]
    pub fn detector_footprints(&self) -> &[[Footprint2D; N]] {
        self.detector_footprints.as_deref().map_or(&[], Vec::as_slice)
    }
}

#[inline]
fn max_arr<const N: usize>(a: &[f64; N]) -> f64 {
    let mut m = 0.0_f64;
    for &v in a {
        if v > m {
            m = v;
        }
    }
    m
}

/// The level a hero branch is compared with
/// [`TraceConfig::energy_cutoff`](crate::TraceConfig::energy_cutoff): the
/// largest weight, or under [`CutoffReference::Launch`] the largest weight as a
/// fraction of its own wavelength's reference.
///
/// A slot without a reference carries no light of the launch. A branch with no
/// reference at all has level zero.
#[inline]
fn cutoff_level<const N: usize>(mode: CutoffReference, weights: &[f64; N], reference: &[f64; N]) -> f64 {
    match mode {
        CutoffReference::Absolute => max_arr(weights),
        CutoffReference::Launch => {
            let mut level = 0.0_f64;
            for k in 0..N {
                if reference[k] > 0.0 {
                    level = level.max(weights[k] / reference[k]);
                }
            }
            level
        }
    }
}

/// The reference of a split child: the launch weight of its one wavelength `k`,
/// moved to slot 0 with it.
#[inline]
fn split_reference<const N: usize>(parent: &[f64; N], k: usize) -> [f64; N] {
    let mut out = [0.0; N];
    out[0] = parent[k];
    out
}

/// Adds a branch's per-slot amounts to a ledger entry, each to the slot of its
/// wavelength.
///
/// A split companion carries its light in slot 0, and `home` is the slot its
/// wavelength was launched in. Every other branch has `home == 0` and books
/// slot by slot; a split companion's other slots are zero.
#[inline]
fn book<const N: usize>(ledger: &mut [f64; N], amounts: &[f64; N], home: usize) {
    if home == 0 {
        for k in 0..N {
            ledger[k] += amounts[k];
        }
    } else {
        ledger[home] += amounts[0];
    }
}

/// The ledger slot of the light in slot `k` of a branch: its own wavelength's
/// slot, as [`book`] has it.
#[inline]
fn home_slot(k: usize, home: usize) -> usize {
    if home == 0 { k } else { home }
}

/// The share of each launched wavelength that a child keeps, measured against
/// the launch weights so that a [`DispersionPolicy::Terminate`] survivor's
/// scaling drops out.
fn kept_share<const N: usize>(
    (weights, reference, home): (&[f64; N], &[f64; N], usize),
    (child_weights, child_reference, child_home): (&[f64; N], &[f64; N], usize),
) -> [f64; N] {
    let relative = |weight: f64, reference: f64| if reference > 0.0 { weight / reference } else { weight };
    let mut share = [0.0; N];
    for k in 0..N {
        let slot = home_slot(k, child_home);
        let parent = if home == 0 { slot } else { 0 };
        let before = relative(weights[parent], reference[parent]);
        if child_weights[k] > 0.0 && before > 0.0 {
            share[slot] = relative(child_weights[k], child_reference[k]) / before;
        }
    }
    share
}

/// Seed of copy `copy` of a weight-window split, from one draw of the parent's
/// stream.
///
/// The copies of one split differ by a fixed step before mixing. That is safe
/// here because `draw` is itself random, unlike a caller's base seed. Ray
/// seeds use [`Rng::stream_seed`].
#[inline]
fn split_copy_seed(draw: u64, copy: usize) -> u64 {
    let mut z = draw.wrapping_add((copy as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[derive(Clone)]
struct HeroPending<const N: usize> {
    origin: Vec3,
    direction: Vec3,
    wavelengths: HeroWavelengths<N>,
    weights: [f64; N],
    /// Launch weight of each slot's wavelength ([`CutoffReference::Launch`]).
    reference: [f64; N],
    /// Launch slot of the wavelength in slot 0 (non-zero for a split companion).
    home: usize,
    depth: u32,
    tir: u32,
    path_key: u64,
    from: Option<usize>,
    rng: Rng,
    path_splits: usize,
    diffs: Option<Box<[RayDifferential; N]>>,
}

#[derive(Clone)]
struct HeroPolPending<const N: usize> {
    origin: Vec3,
    direction: Vec3,
    wavelengths: HeroWavelengths<N>,
    weights: [f64; N],
    /// Launch weight of each slot's wavelength ([`CutoffReference::Launch`]).
    reference: [f64; N],
    /// Launch slot of the wavelength in slot 0 (non-zero for a split companion).
    home: usize,
    fields: [ComplexField; N],
    frame: Option<BeamFrame>,
    /// Unresolved launch Jones state before the first hit (resolved in the
    /// first hit's `(ŝ, p̂_in)` plane of incidence, matching `trace.rs`).
    launched: Option<JonesVector>,
    depth: u32,
    tir: u32,
    path_key: u64,
    from: Option<usize>,
    rng: Rng,
    path_splits: usize,
    diffs: Option<Box<[RayDifferential; N]>>,
}

/// Outgoing child branch produced at a surface hit for a hero bundle.
struct HeroOutgoing<const N: usize> {
    direction: Vec3,
    kind: BranchKind,
    wavelengths: HeroWavelengths<N>,
    weights: [f64; N],
    reference: [f64; N],
    home: usize,
    /// For `DispersionPolicy::Split`, cloned RNG state is kept per child.
    rng_override: Option<Rng>,
    diffs: Option<Box<[RayDifferential; N]>>,
}

struct HeroPolOutgoing<const N: usize> {
    direction: Vec3,
    kind: BranchKind,
    wavelengths: HeroWavelengths<N>,
    weights: [f64; N],
    reference: [f64; N],
    home: usize,
    fields: [ComplexField; N],
    frame: BeamFrame,
    rng_override: Option<Rng>,
    diffs: Option<Box<[RayDifferential; N]>>,
}

/// Finds a companion branch matching the hero's branch kind (treating
/// `Reflected` and `TotalInternalReflection` as the same geometric reflection
/// direction).
fn find_matching_branch(branches: &[Branch], kind: BranchKind) -> Option<&Branch> {
    match kind {
        BranchKind::Reflected | BranchKind::TotalInternalReflection => branches
            .iter()
            .find(|b| matches!(b.kind, BranchKind::Reflected | BranchKind::TotalInternalReflection)),
        BranchKind::Refracted => branches.iter().find(|b| b.kind == BranchKind::Refracted),
        BranchKind::Transmitted => branches.iter().find(|b| b.kind == BranchKind::Transmitted),
        BranchKind::Diffracted { order, side } => branches.iter().find(|b| {
            matches!(
                b.kind,
                BranchKind::Diffracted { order: o, side: s } if o == order && s == side
            )
        }),
    }
}

/// Checks whether a branch separates active companions onto distinct paths.
fn is_branch_dispersive<const N: usize>(
    hero_branch: &Branch,
    n1: &[f64; N],
    n2: &[f64; N],
    weights: &[f64; N],
    comp_branches: &[Vec<Branch>; N],
    tol: f64,
) -> bool {
    match hero_branch.kind {
        BranchKind::Reflected | BranchKind::TotalInternalReflection => false,
        BranchKind::Refracted => {
            let ratio0 = n1[0] / n2[0];
            for k in 1..N {
                if weights[k] <= 0.0 {
                    continue;
                }
                let ratiok = n1[k] / n2[k];
                if (ratiok - ratio0).abs() > tol {
                    return true;
                }
                match find_matching_branch(&comp_branches[k], BranchKind::Refracted) {
                    Some(bk) => {
                        if (bk.direction - hero_branch.direction).norm() > tol {
                            return true;
                        }
                    }
                    None => return true,
                }
            }
            false
        }
        BranchKind::Diffracted { order, .. } => {
            if order != 0 {
                // Any non-zero diffraction order deflects by m·λ/d.
                if weights.iter().skip(1).any(|&w| w > 0.0) {
                    return true;
                }
            }
            for k in 1..N {
                if weights[k] <= 0.0 {
                    continue;
                }
                match find_matching_branch(&comp_branches[k], hero_branch.kind) {
                    Some(bk) => {
                        if (bk.direction - hero_branch.direction).norm() > tol {
                            return true;
                        }
                    }
                    None => return true,
                }
            }
            false
        }
        BranchKind::Transmitted => {
            for k in 1..N {
                if weights[k] <= 0.0 {
                    continue;
                }
                match find_matching_branch(&comp_branches[k], BranchKind::Transmitted) {
                    Some(bk) => {
                        if (bk.direction - hero_branch.direction).norm() > tol {
                            return true;
                        }
                    }
                    None => return true,
                }
            }
            false
        }
    }
}

/// Checks whether a companion has a `Refracted` branch while the hero underwent
/// TIR (critical-angle dispersion).
fn has_companion_only_refraction<const N: usize>(
    hero_branches: &[Branch],
    weights: &[f64; N],
    comp_branches: &[Vec<Branch>; N],
) -> bool {
    let hero_has_refract = hero_branches.iter().any(|b| b.kind == BranchKind::Refracted);
    if hero_has_refract {
        return false;
    }
    for k in 1..N {
        if weights[k] > 0.0 && comp_branches[k].iter().any(|b| b.kind == BranchKind::Refracted) {
            return true;
        }
    }
    false
}

/// Creates a terminated single-wavelength [`HeroWavelengths`] for companion `k`
/// during a [`DispersionPolicy::Split`].
fn single_companion_wavelengths<const N: usize>(src: &HeroWavelengths<N>, k: usize) -> HeroWavelengths<N> {
    let mut wavelengths_nm = [src.wavelengths_nm[k]; N];
    let mut inv_pdf = [0.0; N];
    wavelengths_nm[0] = src.wavelengths_nm[k];
    inv_pdf[0] = src.inv_pdf[k];
    HeroWavelengths {
        wavelengths_nm,
        inv_pdf,
        terminated: true,
    }
}

/// Copies a split child's active companion `k` into slot 0.
fn split_companion_diffs<const N: usize>(
    parent: &Option<Box<[RayDifferential; N]>>,
    k: usize,
) -> Option<Box<[RayDifferential; N]>> {
    parent.as_ref().map(|diffs| {
        let mut out = **diffs;
        out[0] = out[k];
        Box::new(out)
    })
}

/// Applies one branch transport to `child[target_slot]` using the supplied
/// normal differentials for the parent companion being transported.
#[allow(clippy::too_many_arguments)]
fn apply_hero_diff<const N: usize>(
    child: &mut [RayDifferential; N],
    target_slot: usize,
    dn_du: &Vec3,
    dn_dv: &Vec3,
    surface: &Surface,
    hit: &SurfaceHit,
    d_in: &Vec3,
    d_out: &Vec3,
    kind: BranchKind,
    n1: f64,
    n2: f64,
    wavelength_nm: f64,
) {
    child[target_slot].apply_branch(surface, hit, d_in, d_out, kind, n1, n2, wavelength_nm, dn_du, dn_dv);
}

impl Tracer<'_> {
    /// Traces a single scalar hero-wavelength ray bundle under `hero_cfg` and
    /// stream `seed`.
    ///
    /// Supports both deterministic and Russian-roulette modes as well as M3
    /// weight windows (applied to `max_k(weights[k])`). When L4 ray
    /// differentials are enabled on this tracer, each companion carries its own
    /// differential and projected footprint.
    ///
    /// # Errors
    /// Propagates surface intersection / interaction errors.
    pub fn trace_one_hero<const N: usize>(
        &self,
        ray: &HeroRay<N>,
        hero_cfg: &HeroConfig,
        seed: u64,
    ) -> Result<HeroTraceResult<N>> {
        if self.gain.is_some() {
            self.check_gain()?;
            return self.trace_one_hero_loop::<N, true>(ray, hero_cfg, seed);
        }
        self.trace_one_hero_loop::<N, false>(ray, hero_cfg, seed)
    }

    fn trace_one_hero_loop<const N: usize, const GAIN: bool>(
        &self,
        ray: &HeroRay<N>,
        hero_cfg: &HeroConfig,
        seed: u64,
    ) -> Result<HeroTraceResult<N>> {
        let cfg = self.config;
        let gain = if GAIN { self.gain } else { None };
        let mut growth = Growth::<N>::new();
        let energy_cutoff = match gain {
            Some(gain) if GAIN => cfg.energy_cutoff / gain.cutoff_headroom(),
            _ => cfg.energy_cutoff,
        };
        let roulette_cutoff = cfg.roulette_cutoff();
        let ww_cfg = if self.has_weight_window() {
            self.weight_window
        } else {
            None
        };

        let mut candidates = Vec::new();
        let mut comp_branches: [Vec<Branch>; N] = core::array::from_fn(|_| Vec::with_capacity(4));
        let mut outgoing: Vec<HeroOutgoing<N>> = Vec::with_capacity(N * 2 + 2);
        let mut pending: Vec<HeroPending<N>> = Vec::with_capacity(64);

        let init_diffs: Option<Box<[RayDifferential; N]>> = self.differential_cell_area.map(|area| {
            Box::new(core::array::from_fn(|_| {
                RayDifferential::collimated_isotropic(&ray.direction, area)
            }))
        });
        pending.push(HeroPending {
            origin: ray.origin,
            direction: ray.direction,
            wavelengths: ray.wavelengths,
            weights: ray.weights,
            reference: ray.weights,
            home: 0,
            depth: 0,
            tir: 0,
            path_key: PATH_KEY_SEED,
            from: None,
            rng: Rng::new(seed),
            path_splits: 0,
            diffs: init_diffs,
        });

        let mut out = HeroTraceResult::new(ray.weights);
        if ww_cfg.is_some() {
            out.split_stats.peak_pending = 1;
        }

        while let Some(mut item) = pending.pop() {
            if GAIN {
                let limits = (item.depth, cfg.max_depth);
                growth.enter(&pending, |p| (p.direction, p.home), &item, limits);
            }
            let level = cutoff_level(cfg.cutoff_reference, &item.weights, &item.reference);
            if level < energy_cutoff {
                if roulette_cutoff {
                    if item.depth > cfg.max_depth
                        || out.interactions as usize >= cfg.max_interactions
                        || level <= 0.0
                        || !cutoff_survives(&mut item.rng, level, energy_cutoff)
                    {
                        book(&mut out.cutoff, &item.weights, item.home);
                        continue;
                    }
                    let inv_q = energy_cutoff / level;
                    let mut adjustment = [0.0; N];
                    for k in 0..N {
                        let old = item.weights[k];
                        let new = old * inv_q;
                        adjustment[k] = old - new;
                        item.weights[k] = new;
                    }
                    book(&mut out.roulette_adjustment, &adjustment, item.home);
                } else {
                    book(&mut out.cutoff, &item.weights, item.home);
                    continue;
                }
            }
            if item.depth > cfg.max_depth || out.interactions as usize >= cfg.max_interactions {
                if GAIN {
                    let capped = out.interactions as usize >= cfg.max_interactions;
                    growth.dropped(item.weights.iter().sum(), capped, cfg.max_depth)?;
                }
                book(&mut out.cutoff, &item.weights, item.home);
                continue;
            }

            let probe_ray = Ray {
                origin: item.origin,
                direction: item.direction,
                wavelength_nm: item.wavelengths.wavelengths_nm[0],
                energy: max_arr(&item.weights),
            };
            let forward = Forward::of(self.scene, cfg, item.from, &probe_ray);
            let Some((id, hit)) =
                self.scene
                    .nearest_avoiding(&probe_ray, forward.t_min, forward.skip, &mut candidates)?
            else {
                if let Some(gain) = gain {
                    gain.check_closed(self.scene, item.from, &probe_ray)?;
                }
                book(&mut out.escaped, &item.weights, item.home);
                continue;
            };
            if let Some(diffs) = item.diffs.as_mut() {
                for d in diffs.iter_mut() {
                    d.transfer(hit.global.t, &item.direction, &hit.global.normal);
                }
            }

            let scene_surface = &self.scene.surfaces()[id];
            let surface = &scene_surface.surface;
            let coating = surface.interaction.coating().or(surface.coating.as_deref());

            // Evaluate hero (k = 0) and any active companions (k = 1..N).
            let mut n1_re = [1.0_f64; N];
            let mut n2_re = [1.0_f64; N];
            let active_count = if item.wavelengths.terminated { 1 } else { N };
            let mut interaction_kind = scene_surface.interaction_kind;
            let mut region = 0usize;

            for k in 0..active_count {
                comp_branches[k].clear();
                if k > 0 && item.weights[k] <= 0.0 {
                    continue;
                }
                let wl = item.wavelengths.wavelengths_nm[k];
                let (n1, n2) = scene_surface.media(hit.global.front_face, wl);
                check_indices(n1, n2)?;
                if GAIN
                    && let Some(gain) = gain
                    && let Some(pass) =
                        gain.pass(id, hit.global.front_face, &item.origin, &hit.global.point, wl, n1.im)?
                {
                    let booked = pass.apply(item.weights[k]);
                    let slot = home_slot(k, item.home);
                    out.gained[slot] += booked.gained;
                    out.absorbed[slot] += booked.absorbed;
                    item.weights[k] = booked.energy;
                    growth.pumped(slot, pass.factor(), booked.energy)?;
                }
                n1_re[k] = n1.re;
                n2_re[k] = n2.re;
                let ctx = Context::new(hit.local_ray.direction, &hit.local, n1, n2, wl, coating);
                if k == 0 && scene_surface.is_regional() {
                    let (ik, reg) = surface.interaction.interact_with_region(&ctx, &mut comp_branches[0]);
                    interaction_kind = ik;
                    region = reg;
                } else {
                    surface.interaction.interact(&ctx, &mut comp_branches[k]);
                }
            }

            out.interactions += 1;
            out.max_depth = out.max_depth.max(item.depth + 1);

            outgoing.clear();
            let mut carried = [0.0_f64; N];
            let crit_mismatch = !item.wavelengths.terminated
                && has_companion_only_refraction(&comp_branches[0], &item.weights, &comp_branches);
            let normal_diffs: Option<[(Vec3, Vec3); N]> = item
                .diffs
                .as_ref()
                .map(|diffs| core::array::from_fn(|k| diffs[k].normal_differentials(surface, &hit)));

            if item.wavelengths.terminated {
                // Fast path: single active wavelength at slot 0.
                for b in &comp_branches[0] {
                    let w0 = item.weights[0] * b.weight;
                    carried[0] += w0;
                    let mut child_w = [0.0; N];
                    child_w[0] = w0;
                    let direction = surface.frame.to_global_direction(b.direction);
                    let mut diffs = item.diffs.clone();
                    if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                        apply_hero_diff(
                            arr,
                            0,
                            &normals[0].0,
                            &normals[0].1,
                            surface,
                            &hit,
                            &item.direction,
                            &direction,
                            b.kind,
                            n1_re[0],
                            n2_re[0],
                            item.wavelengths.wavelengths_nm[0],
                        );
                    }
                    outgoing.push(HeroOutgoing {
                        reference: item.reference,
                        home: item.home,
                        direction,
                        kind: b.kind,
                        wavelengths: item.wavelengths,
                        weights: child_w,
                        rng_override: None,
                        diffs,
                    });
                }
            } else {
                // Multi-wavelength path with branch-aware separation.
                for hb in &comp_branches[0] {
                    let dispersive = is_branch_dispersive(
                        hb,
                        &n1_re,
                        &n2_re,
                        &item.weights,
                        &comp_branches,
                        hero_cfg.dispersion_tol,
                    ) || (crit_mismatch && hero_cfg.policy == DispersionPolicy::Terminate);

                    if !dispersive {
                        // Companions survive together on this branch!
                        let mut child_w = [0.0; N];
                        child_w[0] = item.weights[0] * hb.weight;
                        carried[0] += child_w[0];
                        for k in 1..N {
                            if item.weights[k] > 0.0
                                && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                            {
                                child_w[k] = item.weights[k] * cb.weight;
                                carried[k] += child_w[k];
                            }
                        }
                        let direction = surface.frame.to_global_direction(hb.direction);
                        let mut diffs = item.diffs.clone();
                        if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                            apply_hero_diff(
                                arr,
                                0,
                                &normals[0].0,
                                &normals[0].1,
                                surface,
                                &hit,
                                &item.direction,
                                &direction,
                                hb.kind,
                                n1_re[0],
                                n2_re[0],
                                item.wavelengths.wavelengths_nm[0],
                            );
                            for k in 1..N {
                                if item.weights[k] > 0.0
                                    && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                                {
                                    let dk = surface.frame.to_global_direction(cb.direction);
                                    apply_hero_diff(
                                        arr,
                                        k,
                                        &normals[k].0,
                                        &normals[k].1,
                                        surface,
                                        &hit,
                                        &item.direction,
                                        &dk,
                                        cb.kind,
                                        n1_re[k],
                                        n2_re[k],
                                        item.wavelengths.wavelengths_nm[k],
                                    );
                                }
                            }
                        }
                        outgoing.push(HeroOutgoing {
                            reference: item.reference,
                            home: item.home,
                            direction,
                            kind: hb.kind,
                            wavelengths: item.wavelengths,
                            weights: child_w,
                            rng_override: None,
                            diffs,
                        });
                    } else {
                        // Dispersive separation on this branch!
                        out.terminations += 1;
                        match hero_cfg.policy {
                            DispersionPolicy::Terminate => {
                                let mut term_wl = item.wavelengths;
                                term_wl.terminate_secondary();
                                #[allow(clippy::cast_precision_loss)]
                                let n_f = N as f64;
                                let raw_w0 = item.weights[0] * hb.weight;
                                let scaled_w0 = raw_w0 * n_f;
                                carried[0] += raw_w0;
                                out.roulette_adjustment[0] += raw_w0 - scaled_w0;
                                // Account for dropped companion weights in roulette_adjustment.
                                for k in 1..N {
                                    if item.weights[k] > 0.0
                                        && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                                    {
                                        let wk = item.weights[k] * cb.weight;
                                        carried[k] += wk;
                                        out.roulette_adjustment[k] += wk;
                                    }
                                }
                                let mut child_w = [0.0; N];
                                child_w[0] = scaled_w0;
                                let direction = surface.frame.to_global_direction(hb.direction);
                                let mut diffs = item.diffs.clone();
                                if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                                    apply_hero_diff(
                                        arr,
                                        0,
                                        &normals[0].0,
                                        &normals[0].1,
                                        surface,
                                        &hit,
                                        &item.direction,
                                        &direction,
                                        hb.kind,
                                        n1_re[0],
                                        n2_re[0],
                                        item.wavelengths.wavelengths_nm[0],
                                    );
                                }
                                let mut term_reference = [0.0; N];
                                term_reference[0] = item.reference[0] * n_f;
                                outgoing.push(HeroOutgoing {
                                    direction,
                                    kind: hb.kind,
                                    reference: term_reference,
                                    home: item.home,
                                    wavelengths: term_wl,
                                    weights: child_w,
                                    rng_override: None,
                                    diffs,
                                });
                            }
                            DispersionPolicy::Split => {
                                out.splits += 1;
                                // Common random numbers: every split companion inherits a clone of `item.rng`.
                                let crn = item.rng.clone();
                                // Hero (k = 0)
                                let w0 = item.weights[0] * hb.weight;
                                carried[0] += w0;
                                if w0 > 0.0 {
                                    let mut cw = [0.0; N];
                                    cw[0] = w0;
                                    let direction = surface.frame.to_global_direction(hb.direction);
                                    let mut diffs = split_companion_diffs(&item.diffs, 0);
                                    if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                                        apply_hero_diff(
                                            arr,
                                            0,
                                            &normals[0].0,
                                            &normals[0].1,
                                            surface,
                                            &hit,
                                            &item.direction,
                                            &direction,
                                            hb.kind,
                                            n1_re[0],
                                            n2_re[0],
                                            item.wavelengths.wavelengths_nm[0],
                                        );
                                    }
                                    outgoing.push(HeroOutgoing {
                                        reference: split_reference(&item.reference, 0),
                                        home: item.home,
                                        direction,
                                        kind: hb.kind,
                                        wavelengths: single_companion_wavelengths(&item.wavelengths, 0),
                                        weights: cw,
                                        rng_override: Some(crn.clone()),
                                        diffs,
                                    });
                                }
                                // Companions (k = 1..N)
                                for k in 1..N {
                                    if item.weights[k] > 0.0
                                        && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                                    {
                                        let wk = item.weights[k] * cb.weight;
                                        carried[k] += wk;
                                        if wk > 0.0 {
                                            let mut cw = [0.0; N];
                                            cw[0] = wk;
                                            let direction = surface.frame.to_global_direction(cb.direction);
                                            let mut diffs = split_companion_diffs(&item.diffs, k);
                                            if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref())
                                            {
                                                apply_hero_diff(
                                                    arr,
                                                    0,
                                                    &normals[k].0,
                                                    &normals[k].1,
                                                    surface,
                                                    &hit,
                                                    &item.direction,
                                                    &direction,
                                                    cb.kind,
                                                    n1_re[k],
                                                    n2_re[k],
                                                    item.wavelengths.wavelengths_nm[k],
                                                );
                                            }
                                            outgoing.push(HeroOutgoing {
                                                reference: split_reference(&item.reference, k),
                                                home: k,
                                                direction,
                                                kind: cb.kind,
                                                wavelengths: single_companion_wavelengths(&item.wavelengths, k),
                                                weights: cw,
                                                rng_override: Some(crn.clone()),
                                                diffs,
                                            });
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                // Under Split, if companions refracted while hero TIRed, spawn those refracted companions too.
                if crit_mismatch && hero_cfg.policy == DispersionPolicy::Split {
                    out.terminations += 1;
                    out.splits += 1;
                    let crn = item.rng.clone();
                    for k in 1..N {
                        if item.weights[k] > 0.0
                            && let Some(cb) = find_matching_branch(&comp_branches[k], BranchKind::Refracted)
                        {
                            let wk = item.weights[k] * cb.weight;
                            carried[k] += wk;
                            if wk > 0.0 {
                                let mut cw = [0.0; N];
                                cw[0] = wk;
                                let direction = surface.frame.to_global_direction(cb.direction);
                                let mut diffs = split_companion_diffs(&item.diffs, k);
                                if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                                    apply_hero_diff(
                                        arr,
                                        0,
                                        &normals[k].0,
                                        &normals[k].1,
                                        surface,
                                        &hit,
                                        &item.direction,
                                        &direction,
                                        cb.kind,
                                        n1_re[k],
                                        n2_re[k],
                                        item.wavelengths.wavelengths_nm[k],
                                    );
                                }
                                outgoing.push(HeroOutgoing {
                                    reference: split_reference(&item.reference, k),
                                    home: k,
                                    direction,
                                    kind: cb.kind,
                                    wavelengths: single_companion_wavelengths(&item.wavelengths, k),
                                    weights: cw,
                                    rng_override: Some(crn.clone()),
                                    diffs,
                                });
                            }
                        }
                    }
                }
            }

            // Energy removed at this surface (detector, absorption, or edge wall).
            let mut removed = [0.0_f64; N];
            let mut any_removed = false;
            for k in 0..N {
                let r = (item.weights[k] - carried[k]).max(0.0);
                removed[k] = r;
                if r > 0.0 {
                    any_removed = true;
                }
            }
            if any_removed {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        book(&mut out.delivered, &removed, item.home);
                        out.detector_hits.push(HeroDetectorHit {
                            surface: id,
                            point: hit.global.point,
                            wavelengths_nm: item.wavelengths.wavelengths_nm,
                            weights: removed,
                            inv_pdf: item.wavelengths.inv_pdf,
                            terminated: item.wavelengths.terminated,
                            tir_count: item.tir,
                            depth: item.depth,
                            path_key: item.path_key,
                            stokes: None,
                        });
                        if let Some(ref diffs) = item.diffs {
                            let fps =
                                core::array::from_fn(|k| diffs[k].project_to_detector(&surface.frame, &item.direction));
                            out.detector_footprints
                                .get_or_insert_with(|| Box::new(Vec::new()))
                                .push(fps);
                        }
                    }
                    SurfaceRole::Optical => {
                        book(&mut out.absorbed, &removed, item.home);
                    }
                    SurfaceRole::Edge => {
                        book(&mut out.edge, &removed, item.home);
                    }
                }
            }

            if outgoing.is_empty() {
                continue;
            }

            if GAIN {
                let parent = (&item.weights, &item.reference, item.home);
                for child in &outgoing {
                    let share = kept_share(parent, (&child.weights, &child.reference, child.home));
                    growth.branch(child.direction, child.home, share);
                }
            }
            let next_depth = item.depth + 1;
            let is_regional = scene_surface.is_regional();

            // Dispatch outgoing children according to TraceMode (Deterministic vs RussianRoulette) + M3 WeightWindow.
            match cfg.mode {
                TraceMode::Deterministic => {
                    for child in outgoing.drain(..) {
                        let is_tir = matches!(child.kind, BranchKind::TotalInternalReflection);
                        if is_tir {
                            out.tir_count += 1;
                        }
                        let child_key = if is_regional {
                            mix_path_key_with_region(item.path_key, id, region, interaction_kind, child.kind)
                        } else {
                            mix_path_key(item.path_key, id, interaction_kind, child.kind)
                        };
                        pending.push(HeroPending {
                            reference: child.reference,
                            home: child.home,
                            origin: hit.global.point,
                            direction: child.direction,
                            wavelengths: child.wavelengths,
                            weights: child.weights,
                            depth: next_depth,
                            tir: item.tir + u32::from(is_tir),
                            path_key: child_key,
                            from: Some(id),
                            rng: child.rng_override.unwrap_or_else(|| item.rng.clone()),
                            path_splits: item.path_splits,
                            diffs: child.diffs,
                        });
                    }
                }
                TraceMode::RussianRoulette => {
                    if let Some(ww) = ww_cfg {
                        let ray_input_max = max_arr(&ray.weights);
                        let incident_cos = hit.local_ray.direction.dot(&hit.local.normal);
                        // M3 weight windows applied to `max_k(child.weights[k])`.
                        for child in outgoing.drain(..) {
                            let is_tir = matches!(child.kind, BranchKind::TotalInternalReflection);
                            let child_key = if is_regional {
                                mix_path_key_with_region(item.path_key, id, region, interaction_kind, child.kind)
                            } else {
                                mix_path_key(item.path_key, id, interaction_kind, child.kind)
                            };
                            let mut child_rng = child.rng_override.unwrap_or_else(|| item.rng.clone());
                            let max_cw = max_arr(&child.weights);
                            let query = ImportanceQuery {
                                surface: id,
                                front_face: hit.global.front_face,
                                outgoing_front: hit.global.front_face ^ child.kind.crosses(),
                                incident_cos,
                                direction: child.direction,
                                kind: child.kind,
                                region,
                            };
                            match ww.decide(max_cw, ray_input_max, &query, &mut child_rng) {
                                WindowDecision::Split { copies, capped } => {
                                    #[allow(clippy::cast_precision_loss)]
                                    let inv_k = 1.0 / copies as f64;
                                    let mut split_w = [0.0; N];
                                    for j in 0..N {
                                        split_w[j] = child.weights[j] * inv_k;
                                    }
                                    let next_splits = item.path_splits + 1;
                                    out.split_stats.split_events += 1;
                                    #[allow(clippy::cast_possible_truncation)]
                                    {
                                        out.split_stats.copies_spawned += copies as u32;
                                        out.split_stats.max_splits_on_path =
                                            out.split_stats.max_splits_on_path.max(next_splits as u32);
                                    }
                                    if capped {
                                        out.split_stats.cap_hits += 1;
                                    }
                                    if is_tir {
                                        out.tir_count += 1;
                                    }
                                    for s_idx in 0..copies {
                                        let sub_rng = Rng::new(split_copy_seed(child_rng.next_u64(), s_idx));
                                        pending.push(HeroPending {
                                            reference: child.reference,
                                            home: child.home,
                                            origin: hit.global.point,
                                            direction: child.direction,
                                            wavelengths: child.wavelengths,
                                            weights: split_w,
                                            depth: next_depth,
                                            tir: item.tir + u32::from(is_tir),
                                            path_key: child_key,
                                            from: Some(id),
                                            rng: sub_rng,
                                            path_splits: next_splits,
                                            diffs: child.diffs.clone(),
                                        });
                                    }
                                }
                                WindowDecision::Survive { inv_p } => {
                                    let mut surv_w = [0.0; N];
                                    let mut adjustment = [0.0; N];
                                    for j in 0..N {
                                        let old = child.weights[j];
                                        let new = old * inv_p;
                                        adjustment[j] = old - new;
                                        surv_w[j] = new;
                                    }
                                    book(&mut out.roulette_adjustment, &adjustment, child.home);
                                    if is_tir {
                                        out.tir_count += 1;
                                    }
                                    pending.push(HeroPending {
                                        reference: child.reference,
                                        home: child.home,
                                        origin: hit.global.point,
                                        direction: child.direction,
                                        wavelengths: child.wavelengths,
                                        weights: surv_w,
                                        depth: next_depth,
                                        tir: item.tir + u32::from(is_tir),
                                        path_key: child_key,
                                        from: Some(id),
                                        rng: child_rng,
                                        path_splits: item.path_splits,
                                        diffs: child.diffs,
                                    });
                                }
                                WindowDecision::Kill => {
                                    book(&mut out.roulette_adjustment, &child.weights, child.home);
                                }
                                WindowDecision::Keep => {
                                    if is_tir {
                                        out.tir_count += 1;
                                    }
                                    pending.push(HeroPending {
                                        reference: child.reference,
                                        home: child.home,
                                        origin: hit.global.point,
                                        direction: child.direction,
                                        wavelengths: child.wavelengths,
                                        weights: child.weights,
                                        depth: next_depth,
                                        tir: item.tir + u32::from(is_tir),
                                        path_key: child_key,
                                        from: Some(id),
                                        rng: child_rng,
                                        path_splits: item.path_splits,
                                        diffs: child.diffs,
                                    });
                                }
                            }
                        }
                        out.split_stats.peak_pending = out.split_stats.peak_pending.max(pending.len());
                    } else if outgoing.len() == 1 || outgoing.iter().any(|c| c.rng_override.is_some()) {
                        // Single child OR dispersive Split children: follow all split companions with CRN.
                        for child in outgoing.drain(..) {
                            let is_tir = matches!(child.kind, BranchKind::TotalInternalReflection);
                            if is_tir {
                                out.tir_count += 1;
                            }
                            let child_key = if is_regional {
                                mix_path_key_with_region(item.path_key, id, region, interaction_kind, child.kind)
                            } else {
                                mix_path_key(item.path_key, id, interaction_kind, child.kind)
                            };
                            pending.push(HeroPending {
                                reference: child.reference,
                                home: child.home,
                                origin: hit.global.point,
                                direction: child.direction,
                                wavelengths: child.wavelengths,
                                weights: child.weights,
                                depth: next_depth,
                                tir: item.tir + u32::from(is_tir),
                                path_key: child_key,
                                from: Some(id),
                                rng: child.rng_override.unwrap_or_else(|| item.rng.clone()),
                                path_splits: item.path_splits,
                                diffs: child.diffs,
                            });
                        }
                    } else {
                        // Standard unbiased branch roulette weighted by `max_k(child.weights[k])`.
                        let total_max: f64 = outgoing.iter().map(|c| max_arr(&c.weights)).sum();
                        if total_max <= 0.0 {
                            continue;
                        }
                        let draw = item.rng.next_f64() * total_max;
                        let mut acc = 0.0;
                        let mut chosen_idx = outgoing.len() - 1;
                        for (idx, child) in outgoing.iter().enumerate() {
                            acc += max_arr(&child.weights);
                            if draw < acc {
                                chosen_idx = idx;
                                break;
                            }
                        }
                        let chosen = outgoing.swap_remove(chosen_idx);
                        let p = max_arr(&chosen.weights) / total_max;
                        let inv_p = 1.0 / p;
                        // Book dropped branches in roulette_adjustment.
                        for dropped in outgoing.drain(..) {
                            book(&mut out.roulette_adjustment, &dropped.weights, dropped.home);
                        }
                        let mut surv_w = [0.0; N];
                        let mut adjustment = [0.0; N];
                        for j in 0..N {
                            let old = chosen.weights[j];
                            let new = old * inv_p;
                            adjustment[j] = old - new;
                            surv_w[j] = new;
                        }
                        book(&mut out.roulette_adjustment, &adjustment, chosen.home);
                        let is_tir = matches!(chosen.kind, BranchKind::TotalInternalReflection);
                        if is_tir {
                            out.tir_count += 1;
                        }
                        let child_key = if is_regional {
                            mix_path_key_with_region(item.path_key, id, region, interaction_kind, chosen.kind)
                        } else {
                            mix_path_key(item.path_key, id, interaction_kind, chosen.kind)
                        };
                        pending.push(HeroPending {
                            reference: chosen.reference,
                            home: chosen.home,
                            origin: hit.global.point,
                            direction: chosen.direction,
                            wavelengths: chosen.wavelengths,
                            weights: surv_w,
                            depth: next_depth,
                            tir: item.tir + u32::from(is_tir),
                            path_key: child_key,
                            from: Some(id),
                            rng: item.rng,
                            path_splits: item.path_splits,
                            diffs: chosen.diffs,
                        });
                    }
                }
            }
        }

        if GAIN {
            growth.finish(cfg.mode == TraceMode::Deterministic, cfg.max_depth)?;
        }
        Ok(out)
    }

    /// Traces a batch of scalar hero-wavelength ray bundles in parallel,
    /// returning results in input order (bit-identical across thread counts).
    ///
    /// # Errors
    /// Propagates the first ray's tracing error.
    pub fn trace_hero<const N: usize>(
        &self,
        rays: &[HeroRay<N>],
        hero_cfg: &HeroConfig,
    ) -> Result<Vec<HeroTraceResult<N>>> {
        self.probe_hero_gain(rays, None)?;
        let base_seed = self.config.seed;
        rays.par_iter()
            .enumerate()
            .map(|(i, ray)| self.trace_one_hero(ray, hero_cfg, Rng::stream_seed(base_seed, i as u64)))
            .collect()
    }

    /// [`Self::probe_gain`] for every wavelength of a bundle.
    fn probe_hero_gain<const N: usize>(&self, rays: &[HeroRay<N>], state: Option<&JonesVector>) -> Result<()> {
        for k in 0..N {
            self.probe_gain(rays.len(), state, |i| Ray {
                origin: rays[i].origin,
                direction: rays[i].direction,
                wavelength_nm: rays[i].wavelengths.wavelengths_nm[k],
                energy: rays[i].weights[k],
            })?;
        }
        Ok(())
    }

    /// Traces a single polarized hero-wavelength ray bundle carrying `N`
    /// complex 3-D electric fields, under `hero_cfg` and stream `seed`.
    ///
    /// Supports deterministic, Russian-roulette, and M3 weight-window modes
    /// (applied to `max_k(|E_k|²)`). When L4 ray differentials are enabled on
    /// this tracer, each companion carries its own differential and projected
    /// footprint.
    ///
    /// # Errors
    /// Propagates surface intersection / interaction errors.
    pub fn trace_one_hero_polarized<const N: usize>(
        &self,
        ray: &HeroRay<N>,
        input: &JonesVector,
        hero_cfg: &HeroConfig,
        seed: u64,
    ) -> Result<HeroTraceResult<N>> {
        if self.gain.is_some() {
            self.check_gain()?;
            return self.trace_one_hero_polarized_loop::<N, true>(ray, input, hero_cfg, seed);
        }
        self.trace_one_hero_polarized_loop::<N, false>(ray, input, hero_cfg, seed)
    }

    fn trace_one_hero_polarized_loop<const N: usize, const GAIN: bool>(
        &self,
        ray: &HeroRay<N>,
        input: &JonesVector,
        hero_cfg: &HeroConfig,
        seed: u64,
    ) -> Result<HeroTraceResult<N>> {
        let cfg = self.config;
        let gain = if GAIN { self.gain } else { None };
        let mut growth = Growth::<N>::new();
        let energy_cutoff = match gain {
            Some(gain) if GAIN => cfg.energy_cutoff / gain.cutoff_headroom(),
            _ => cfg.energy_cutoff,
        };
        let roulette_cutoff = cfg.roulette_cutoff();
        let ww_cfg = if self.has_weight_window() {
            self.weight_window
        } else {
            None
        };

        let mut candidates = Vec::new();
        let mut comp_branches: [Vec<Branch>; N] = core::array::from_fn(|_| Vec::with_capacity(4));
        let mut outgoing: Vec<HeroPolOutgoing<N>> = Vec::with_capacity(N * 2 + 2);
        let mut pending: Vec<HeroPolPending<N>> = Vec::with_capacity(64);

        let init_diffs: Option<Box<[RayDifferential; N]>> = self.differential_cell_area.map(|area| {
            Box::new(core::array::from_fn(|_| {
                RayDifferential::collimated_isotropic(&ray.direction, area)
            }))
        });
        pending.push(HeroPolPending {
            origin: ray.origin,
            direction: ray.direction,
            wavelengths: ray.wavelengths,
            weights: ray.weights,
            reference: ray.weights,
            home: 0,
            fields: [ComplexField::zeros(); N],
            frame: None,
            launched: Some(*input),
            depth: 0,
            tir: 0,
            path_key: PATH_KEY_SEED,
            from: None,
            rng: Rng::new(seed),
            path_splits: 0,
            diffs: init_diffs,
        });

        let mut out = HeroTraceResult::new(ray.weights);
        if ww_cfg.is_some() {
            out.split_stats.peak_pending = 1;
        }

        while let Some(mut item) = pending.pop() {
            if GAIN {
                let limits = (item.depth, cfg.max_depth);
                growth.enter(&pending, |p| (p.direction, p.home), &item, limits);
            }
            let level = cutoff_level(cfg.cutoff_reference, &item.weights, &item.reference);
            if level < energy_cutoff {
                if roulette_cutoff {
                    if item.depth > cfg.max_depth
                        || out.interactions as usize >= cfg.max_interactions
                        || level <= 0.0
                        || !cutoff_survives(&mut item.rng, level, energy_cutoff)
                    {
                        book(&mut out.cutoff, &item.weights, item.home);
                        continue;
                    }
                    let inv_q = energy_cutoff / level;
                    let amp_scale = Index::new(inv_q.sqrt(), 0.0);
                    let mut adjustment = [0.0; N];
                    for k in 0..N {
                        let old = item.weights[k];
                        let new = old * inv_q;
                        adjustment[k] = old - new;
                        item.weights[k] = new;
                        item.fields[k] *= amp_scale;
                    }
                    book(&mut out.roulette_adjustment, &adjustment, item.home);
                } else {
                    book(&mut out.cutoff, &item.weights, item.home);
                    continue;
                }
            }
            if item.depth > cfg.max_depth || out.interactions as usize >= cfg.max_interactions {
                if GAIN {
                    let capped = out.interactions as usize >= cfg.max_interactions;
                    growth.dropped(item.weights.iter().sum(), capped, cfg.max_depth)?;
                }
                book(&mut out.cutoff, &item.weights, item.home);
                continue;
            }

            let probe_ray = Ray {
                origin: item.origin,
                direction: item.direction,
                wavelength_nm: item.wavelengths.wavelengths_nm[0],
                energy: max_arr(&item.weights),
            };
            let forward = Forward::of(self.scene, cfg, item.from, &probe_ray);
            let Some((id, hit)) =
                self.scene
                    .nearest_avoiding(&probe_ray, forward.t_min, forward.skip, &mut candidates)?
            else {
                if let Some(gain) = gain {
                    gain.check_closed(self.scene, item.from, &probe_ray)?;
                }
                book(&mut out.escaped, &item.weights, item.home);
                continue;
            };
            if let Some(diffs) = item.diffs.as_mut() {
                for d in diffs.iter_mut() {
                    d.transfer(hit.global.t, &item.direction, &hit.global.normal);
                }
            }

            let scene_surface = &self.scene.surfaces()[id];
            let surface = &scene_surface.surface;
            let coating = surface.interaction.coating().or(surface.coating.as_deref());

            let mut n1_arr = [Index::new(1.0, 0.0); N];
            let mut n2_arr = [Index::new(1.0, 0.0); N];
            let mut n1_re = [1.0_f64; N];
            let mut n2_re = [1.0_f64; N];
            let active_count = if item.wavelengths.terminated { 1 } else { N };
            let mut interaction_kind = scene_surface.interaction_kind;
            let mut region = 0usize;

            for k in 0..active_count {
                comp_branches[k].clear();
                if k > 0 && item.weights[k] <= 0.0 {
                    continue;
                }
                let wl = item.wavelengths.wavelengths_nm[k];
                let (n1, n2) = scene_surface.media(hit.global.front_face, wl);
                check_indices(n1, n2)?;
                if GAIN
                    && let Some(gain) = gain
                    && let Some(pass) =
                        gain.pass(id, hit.global.front_face, &item.origin, &hit.global.point, wl, n1.im)?
                {
                    let booked = pass.apply(item.weights[k]);
                    let slot = home_slot(k, item.home);
                    out.gained[slot] += booked.gained;
                    out.absorbed[slot] += booked.absorbed;
                    item.weights[k] = booked.energy;
                    // A launched state is written with the new weight below; the
                    // fields are still zero then.
                    item.fields[k] *= Index::new(pass.factor().sqrt(), 0.0);
                    growth.pumped(slot, pass.factor(), booked.energy)?;
                }
                n1_arr[k] = n1;
                n2_arr[k] = n2;
                n1_re[k] = n1.re;
                n2_re[k] = n2.re;
                let ctx = Context::new(hit.local_ray.direction, &hit.local, n1, n2, wl, coating).with_amplitudes();
                if k == 0 && scene_surface.is_regional() {
                    let (ik, reg) = surface.interaction.interact_with_region(&ctx, &mut comp_branches[0]);
                    interaction_kind = ik;
                    region = reg;
                } else {
                    surface.interaction.interact(&ctx, &mut comp_branches[k]);
                }
            }

            out.interactions += 1;
            out.max_depth = out.max_depth.max(item.depth + 1);

            let basis_in = taffeta_core::polarization::sp_basis_of_unit(&item.direction, &hit.global.normal);

            // Resolve the launch Jones state in the first hit surface's own
            // `(ŝ, p̂_in)` plane of incidence, matching `trace.rs`.
            if let Some(started) = item.launched.take() {
                let e_unit = started.to_field(&basis_in.0, &basis_in.1);
                for k in 0..N {
                    let amp = item.weights[k].max(0.0).sqrt();
                    item.fields[k] = e_unit * Index::new(amp, 0.0);
                }
            }

            let eval_child = |k: usize, branch: &Branch| -> (Vec3, ComplexField, f64, BeamFrame) {
                let ctx = Context::new(
                    hit.local_ray.direction,
                    &hit.local,
                    n1_arr[k],
                    n2_arr[k],
                    item.wavelengths.wavelengths_nm[k],
                    coating,
                )
                .with_amplitudes();
                let handed = Handed {
                    ctx: &ctx,
                    kind: interaction_kind,
                    pair_in: &basis_in,
                    beam: item.frame,
                    frame: &surface.frame,
                    incident: &item.fields[k],
                };
                let child = handed.of(branch);
                let w = child.power();
                (child.direction, child.field, w, child.beam)
            };

            outgoing.clear();
            let mut carried = [0.0_f64; N];
            let crit_mismatch = !item.wavelengths.terminated
                && has_companion_only_refraction(&comp_branches[0], &item.weights, &comp_branches);
            let normal_diffs: Option<[(Vec3, Vec3); N]> = item
                .diffs
                .as_ref()
                .map(|diffs| core::array::from_fn(|k| diffs[k].normal_differentials(surface, &hit)));

            if item.wavelengths.terminated {
                for b in &comp_branches[0] {
                    let (dir_out, f0, w0, child_frame) = eval_child(0, b);
                    carried[0] += w0;
                    let mut cf = [ComplexField::zeros(); N];
                    let mut cw = [0.0; N];
                    cf[0] = f0;
                    cw[0] = w0;
                    let mut diffs = item.diffs.clone();
                    if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                        apply_hero_diff(
                            arr,
                            0,
                            &normals[0].0,
                            &normals[0].1,
                            surface,
                            &hit,
                            &item.direction,
                            &dir_out,
                            b.kind,
                            n1_re[0],
                            n2_re[0],
                            item.wavelengths.wavelengths_nm[0],
                        );
                    }
                    outgoing.push(HeroPolOutgoing {
                        reference: item.reference,
                        home: item.home,
                        direction: dir_out,
                        kind: b.kind,
                        wavelengths: item.wavelengths,
                        weights: cw,
                        fields: cf,
                        frame: child_frame,
                        rng_override: None,
                        diffs,
                    });
                }
            } else {
                for hb in &comp_branches[0] {
                    let dispersive = is_branch_dispersive(
                        hb,
                        &n1_re,
                        &n2_re,
                        &item.weights,
                        &comp_branches,
                        hero_cfg.dispersion_tol,
                    ) || (crit_mismatch && hero_cfg.policy == DispersionPolicy::Terminate);

                    if !dispersive {
                        let (dir_out, f0, w0, child_frame) = eval_child(0, hb);
                        let mut cf = [ComplexField::zeros(); N];
                        let mut cw = [0.0; N];
                        cf[0] = f0;
                        cw[0] = w0;
                        carried[0] += w0;
                        let mut diffs = item.diffs.clone();
                        if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                            apply_hero_diff(
                                arr,
                                0,
                                &normals[0].0,
                                &normals[0].1,
                                surface,
                                &hit,
                                &item.direction,
                                &dir_out,
                                hb.kind,
                                n1_re[0],
                                n2_re[0],
                                item.wavelengths.wavelengths_nm[0],
                            );
                            for k in 1..N {
                                if item.weights[k] > 0.0
                                    && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                                {
                                    let (dirk, fk, wk, _) = eval_child(k, cb);
                                    cf[k] = fk;
                                    cw[k] = wk;
                                    carried[k] += wk;
                                    apply_hero_diff(
                                        arr,
                                        k,
                                        &normals[k].0,
                                        &normals[k].1,
                                        surface,
                                        &hit,
                                        &item.direction,
                                        &dirk,
                                        cb.kind,
                                        n1_re[k],
                                        n2_re[k],
                                        item.wavelengths.wavelengths_nm[k],
                                    );
                                }
                            }
                        } else {
                            for k in 1..N {
                                if item.weights[k] > 0.0
                                    && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                                {
                                    let (_, fk, wk, _) = eval_child(k, cb);
                                    cf[k] = fk;
                                    cw[k] = wk;
                                    carried[k] += wk;
                                }
                            }
                        }
                        outgoing.push(HeroPolOutgoing {
                            reference: item.reference,
                            home: item.home,
                            direction: dir_out,
                            kind: hb.kind,
                            wavelengths: item.wavelengths,
                            weights: cw,
                            fields: cf,
                            frame: child_frame,
                            rng_override: None,
                            diffs,
                        });
                    } else {
                        out.terminations += 1;
                        match hero_cfg.policy {
                            DispersionPolicy::Terminate => {
                                let (dir_out, f0, raw_w0, child_frame) = eval_child(0, hb);
                                let mut term_wl = item.wavelengths;
                                term_wl.terminate_secondary();
                                #[allow(clippy::cast_precision_loss)]
                                let n_f = N as f64;
                                let scaled_w0 = raw_w0 * n_f;
                                carried[0] += raw_w0;
                                out.roulette_adjustment[0] += raw_w0 - scaled_w0;
                                for k in 1..N {
                                    if item.weights[k] > 0.0
                                        && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                                    {
                                        let (_, _, wk, _) = eval_child(k, cb);
                                        carried[k] += wk;
                                        out.roulette_adjustment[k] += wk;
                                    }
                                }
                                let mut cf = [ComplexField::zeros(); N];
                                let mut cw = [0.0; N];
                                cf[0] = f0 * Index::new(n_f.sqrt(), 0.0);
                                cw[0] = scaled_w0;
                                let mut diffs = item.diffs.clone();
                                if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                                    apply_hero_diff(
                                        arr,
                                        0,
                                        &normals[0].0,
                                        &normals[0].1,
                                        surface,
                                        &hit,
                                        &item.direction,
                                        &dir_out,
                                        hb.kind,
                                        n1_re[0],
                                        n2_re[0],
                                        item.wavelengths.wavelengths_nm[0],
                                    );
                                }
                                let mut term_reference = [0.0; N];
                                term_reference[0] = item.reference[0] * n_f;
                                outgoing.push(HeroPolOutgoing {
                                    direction: dir_out,
                                    kind: hb.kind,
                                    reference: term_reference,
                                    home: item.home,
                                    wavelengths: term_wl,
                                    weights: cw,
                                    fields: cf,
                                    frame: child_frame,
                                    rng_override: None,
                                    diffs,
                                });
                            }
                            DispersionPolicy::Split => {
                                out.splits += 1;
                                let crn = item.rng.clone();
                                let (dir0, f0, w0, frame0) = eval_child(0, hb);
                                carried[0] += w0;
                                if w0 > 0.0 {
                                    let mut cf = [ComplexField::zeros(); N];
                                    let mut cw = [0.0; N];
                                    cf[0] = f0;
                                    cw[0] = w0;
                                    let mut diffs = split_companion_diffs(&item.diffs, 0);
                                    if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                                        apply_hero_diff(
                                            arr,
                                            0,
                                            &normals[0].0,
                                            &normals[0].1,
                                            surface,
                                            &hit,
                                            &item.direction,
                                            &dir0,
                                            hb.kind,
                                            n1_re[0],
                                            n2_re[0],
                                            item.wavelengths.wavelengths_nm[0],
                                        );
                                    }
                                    outgoing.push(HeroPolOutgoing {
                                        reference: split_reference(&item.reference, 0),
                                        home: item.home,
                                        direction: dir0,
                                        kind: hb.kind,
                                        wavelengths: single_companion_wavelengths(&item.wavelengths, 0),
                                        weights: cw,
                                        fields: cf,
                                        frame: frame0,
                                        rng_override: Some(crn.clone()),
                                        diffs,
                                    });
                                }
                                for k in 1..N {
                                    if item.weights[k] > 0.0
                                        && let Some(cb) = find_matching_branch(&comp_branches[k], hb.kind)
                                    {
                                        let (dirk, fk, wk, framek) = eval_child(k, cb);
                                        carried[k] += wk;
                                        if wk > 0.0 {
                                            let mut cf = [ComplexField::zeros(); N];
                                            let mut cw = [0.0; N];
                                            cf[0] = fk;
                                            cw[0] = wk;
                                            let mut diffs = split_companion_diffs(&item.diffs, k);
                                            if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref())
                                            {
                                                apply_hero_diff(
                                                    arr,
                                                    0,
                                                    &normals[k].0,
                                                    &normals[k].1,
                                                    surface,
                                                    &hit,
                                                    &item.direction,
                                                    &dirk,
                                                    cb.kind,
                                                    n1_re[k],
                                                    n2_re[k],
                                                    item.wavelengths.wavelengths_nm[k],
                                                );
                                            }
                                            outgoing.push(HeroPolOutgoing {
                                                reference: split_reference(&item.reference, k),
                                                home: k,
                                                direction: dirk,
                                                kind: cb.kind,
                                                wavelengths: single_companion_wavelengths(&item.wavelengths, k),
                                                weights: cw,
                                                fields: cf,
                                                frame: framek,
                                                rng_override: Some(crn.clone()),
                                                diffs,
                                            });
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                if crit_mismatch && hero_cfg.policy == DispersionPolicy::Split {
                    out.terminations += 1;
                    out.splits += 1;
                    let crn = item.rng.clone();
                    for k in 1..N {
                        if item.weights[k] > 0.0
                            && let Some(cb) = find_matching_branch(&comp_branches[k], BranchKind::Refracted)
                        {
                            let (dirk, fk, wk, framek) = eval_child(k, cb);
                            carried[k] += wk;
                            if wk > 0.0 {
                                let mut cf = [ComplexField::zeros(); N];
                                let mut cw = [0.0; N];
                                cf[0] = fk;
                                cw[0] = wk;
                                let mut diffs = split_companion_diffs(&item.diffs, k);
                                if let (Some(arr), Some(normals)) = (diffs.as_mut(), normal_diffs.as_ref()) {
                                    apply_hero_diff(
                                        arr,
                                        0,
                                        &normals[k].0,
                                        &normals[k].1,
                                        surface,
                                        &hit,
                                        &item.direction,
                                        &dirk,
                                        cb.kind,
                                        n1_re[k],
                                        n2_re[k],
                                        item.wavelengths.wavelengths_nm[k],
                                    );
                                }
                                outgoing.push(HeroPolOutgoing {
                                    reference: split_reference(&item.reference, k),
                                    home: k,
                                    direction: dirk,
                                    kind: cb.kind,
                                    wavelengths: single_companion_wavelengths(&item.wavelengths, k),
                                    weights: cw,
                                    fields: cf,
                                    frame: framek,
                                    rng_override: Some(crn.clone()),
                                    diffs,
                                });
                            }
                        }
                    }
                }
            }

            // Removed power (detector, optical absorption, edge).
            let mut removed = [0.0_f64; N];
            let mut any_removed = false;
            for k in 0..N {
                let r = (item.weights[k] - carried[k]).max(0.0);
                removed[k] = r;
                if r > 0.0 {
                    any_removed = true;
                }
            }
            if any_removed {
                match scene_surface.role {
                    SurfaceRole::Detector => {
                        let (s_out, p_out) = item.frame.map_or(basis_in, |bf| bf.pair());
                        let mut stokes_arr = [Stokes {
                            s0: 0.0,
                            s1: 0.0,
                            s2: 0.0,
                            s3: 0.0,
                        }; N];
                        book(&mut out.delivered, &removed, item.home);
                        for k in 0..N {
                            if removed[k] > 0.0 && item.weights[k] > 0.0 {
                                let frac = (removed[k] / item.weights[k]).sqrt();
                                let rem_f = item.fields[k] * Index::new(frac, 0.0);
                                stokes_arr[k] = Stokes::from_field(&rem_f, &s_out, &p_out);
                            }
                        }
                        out.detector_hits.push(HeroDetectorHit {
                            surface: id,
                            point: hit.global.point,
                            wavelengths_nm: item.wavelengths.wavelengths_nm,
                            weights: removed,
                            inv_pdf: item.wavelengths.inv_pdf,
                            terminated: item.wavelengths.terminated,
                            tir_count: item.tir,
                            depth: item.depth,
                            path_key: item.path_key,
                            stokes: Some(stokes_arr),
                        });
                        if let Some(ref diffs) = item.diffs {
                            let fps =
                                core::array::from_fn(|k| diffs[k].project_to_detector(&surface.frame, &item.direction));
                            out.detector_footprints
                                .get_or_insert_with(|| Box::new(Vec::new()))
                                .push(fps);
                        }
                    }
                    SurfaceRole::Optical => {
                        book(&mut out.absorbed, &removed, item.home);
                    }
                    SurfaceRole::Edge => {
                        book(&mut out.edge, &removed, item.home);
                    }
                }
            }

            if outgoing.is_empty() {
                continue;
            }

            if GAIN {
                let parent = (&item.weights, &item.reference, item.home);
                for child in &outgoing {
                    let share = kept_share(parent, (&child.weights, &child.reference, child.home));
                    growth.branch(child.direction, child.home, share);
                }
            }
            let next_depth = item.depth + 1;
            let is_regional = scene_surface.is_regional();

            match cfg.mode {
                TraceMode::Deterministic => {
                    for child in outgoing.drain(..) {
                        let is_tir = matches!(child.kind, BranchKind::TotalInternalReflection);
                        if is_tir {
                            out.tir_count += 1;
                        }
                        let child_key = if is_regional {
                            mix_path_key_with_region(item.path_key, id, region, interaction_kind, child.kind)
                        } else {
                            mix_path_key(item.path_key, id, interaction_kind, child.kind)
                        };
                        pending.push(HeroPolPending {
                            reference: child.reference,
                            home: child.home,
                            origin: hit.global.point,
                            direction: child.direction,
                            wavelengths: child.wavelengths,
                            weights: child.weights,
                            fields: child.fields,
                            frame: Some(child.frame),
                            launched: None,
                            depth: next_depth,
                            tir: item.tir + u32::from(is_tir),
                            path_key: child_key,
                            from: Some(id),
                            rng: child.rng_override.unwrap_or_else(|| item.rng.clone()),
                            path_splits: item.path_splits,
                            diffs: child.diffs,
                        });
                    }
                }
                TraceMode::RussianRoulette => {
                    if let Some(ww) = ww_cfg {
                        let ray_input_max = max_arr(&ray.weights);
                        let incident_cos = hit.local_ray.direction.dot(&hit.local.normal);
                        for child in outgoing.drain(..) {
                            let is_tir = matches!(child.kind, BranchKind::TotalInternalReflection);
                            let child_key = if is_regional {
                                mix_path_key_with_region(item.path_key, id, region, interaction_kind, child.kind)
                            } else {
                                mix_path_key(item.path_key, id, interaction_kind, child.kind)
                            };
                            let mut child_rng = child.rng_override.unwrap_or_else(|| item.rng.clone());
                            let max_cw = max_arr(&child.weights);
                            let query = ImportanceQuery {
                                surface: id,
                                front_face: hit.global.front_face,
                                outgoing_front: hit.global.front_face ^ child.kind.crosses(),
                                incident_cos,
                                direction: child.direction,
                                kind: child.kind,
                                region,
                            };
                            match ww.decide(max_cw, ray_input_max, &query, &mut child_rng) {
                                WindowDecision::Split { copies, capped } => {
                                    #[allow(clippy::cast_precision_loss)]
                                    let inv_k = 1.0 / copies as f64;
                                    let amp = Index::new(inv_k.sqrt(), 0.0);
                                    let mut split_w = [0.0; N];
                                    let mut split_f = [ComplexField::zeros(); N];
                                    for j in 0..N {
                                        split_w[j] = child.weights[j] * inv_k;
                                        split_f[j] = child.fields[j] * amp;
                                    }
                                    let next_splits = item.path_splits + 1;
                                    out.split_stats.split_events += 1;
                                    #[allow(clippy::cast_possible_truncation)]
                                    {
                                        out.split_stats.copies_spawned += copies as u32;
                                        out.split_stats.max_splits_on_path =
                                            out.split_stats.max_splits_on_path.max(next_splits as u32);
                                    }
                                    if capped {
                                        out.split_stats.cap_hits += 1;
                                    }
                                    if is_tir {
                                        out.tir_count += 1;
                                    }
                                    for s_idx in 0..copies {
                                        let sub_rng = Rng::new(split_copy_seed(child_rng.next_u64(), s_idx));
                                        pending.push(HeroPolPending {
                                            reference: child.reference,
                                            home: child.home,
                                            origin: hit.global.point,
                                            direction: child.direction,
                                            wavelengths: child.wavelengths,
                                            weights: split_w,
                                            fields: split_f,
                                            frame: Some(child.frame),
                                            launched: None,
                                            depth: next_depth,
                                            tir: item.tir + u32::from(is_tir),
                                            path_key: child_key,
                                            from: Some(id),
                                            rng: sub_rng,
                                            path_splits: next_splits,
                                            diffs: child.diffs.clone(),
                                        });
                                    }
                                }
                                WindowDecision::Survive { inv_p } => {
                                    let amp = Index::new(inv_p.sqrt(), 0.0);
                                    let mut surv_w = [0.0; N];
                                    let mut surv_f = [ComplexField::zeros(); N];
                                    let mut adjustment = [0.0; N];
                                    for j in 0..N {
                                        let old = child.weights[j];
                                        let new = old * inv_p;
                                        adjustment[j] = old - new;
                                        surv_w[j] = new;
                                        surv_f[j] = child.fields[j] * amp;
                                    }
                                    book(&mut out.roulette_adjustment, &adjustment, child.home);
                                    if is_tir {
                                        out.tir_count += 1;
                                    }
                                    pending.push(HeroPolPending {
                                        reference: child.reference,
                                        home: child.home,
                                        origin: hit.global.point,
                                        direction: child.direction,
                                        wavelengths: child.wavelengths,
                                        weights: surv_w,
                                        fields: surv_f,
                                        frame: Some(child.frame),
                                        launched: None,
                                        depth: next_depth,
                                        tir: item.tir + u32::from(is_tir),
                                        path_key: child_key,
                                        from: Some(id),
                                        rng: child_rng,
                                        path_splits: item.path_splits,
                                        diffs: child.diffs,
                                    });
                                }
                                WindowDecision::Kill => {
                                    book(&mut out.roulette_adjustment, &child.weights, child.home);
                                }
                                WindowDecision::Keep => {
                                    if is_tir {
                                        out.tir_count += 1;
                                    }
                                    pending.push(HeroPolPending {
                                        reference: child.reference,
                                        home: child.home,
                                        origin: hit.global.point,
                                        direction: child.direction,
                                        wavelengths: child.wavelengths,
                                        weights: child.weights,
                                        fields: child.fields,
                                        frame: Some(child.frame),
                                        launched: None,
                                        depth: next_depth,
                                        tir: item.tir + u32::from(is_tir),
                                        path_key: child_key,
                                        from: Some(id),
                                        rng: child_rng,
                                        path_splits: item.path_splits,
                                        diffs: child.diffs,
                                    });
                                }
                            }
                        }
                        out.split_stats.peak_pending = out.split_stats.peak_pending.max(pending.len());
                    } else if outgoing.len() == 1 || outgoing.iter().any(|c| c.rng_override.is_some()) {
                        for child in outgoing.drain(..) {
                            let is_tir = matches!(child.kind, BranchKind::TotalInternalReflection);
                            if is_tir {
                                out.tir_count += 1;
                            }
                            let child_key = if is_regional {
                                mix_path_key_with_region(item.path_key, id, region, interaction_kind, child.kind)
                            } else {
                                mix_path_key(item.path_key, id, interaction_kind, child.kind)
                            };
                            pending.push(HeroPolPending {
                                reference: child.reference,
                                home: child.home,
                                origin: hit.global.point,
                                direction: child.direction,
                                wavelengths: child.wavelengths,
                                weights: child.weights,
                                fields: child.fields,
                                frame: Some(child.frame),
                                launched: None,
                                depth: next_depth,
                                tir: item.tir + u32::from(is_tir),
                                path_key: child_key,
                                from: Some(id),
                                rng: child.rng_override.unwrap_or_else(|| item.rng.clone()),
                                path_splits: item.path_splits,
                                diffs: child.diffs,
                            });
                        }
                    } else {
                        let total_max: f64 = outgoing.iter().map(|c| max_arr(&c.weights)).sum();
                        if total_max <= 0.0 {
                            continue;
                        }
                        let draw = item.rng.next_f64() * total_max;
                        let mut acc = 0.0;
                        let mut chosen_idx = outgoing.len() - 1;
                        for (idx, child) in outgoing.iter().enumerate() {
                            acc += max_arr(&child.weights);
                            if draw < acc {
                                chosen_idx = idx;
                                break;
                            }
                        }
                        let chosen = outgoing.swap_remove(chosen_idx);
                        let p = max_arr(&chosen.weights) / total_max;
                        let inv_p = 1.0 / p;
                        let amp = Index::new(inv_p.sqrt(), 0.0);
                        for dropped in outgoing.drain(..) {
                            book(&mut out.roulette_adjustment, &dropped.weights, dropped.home);
                        }
                        let mut surv_w = [0.0; N];
                        let mut surv_f = [ComplexField::zeros(); N];
                        let mut adjustment = [0.0; N];
                        for j in 0..N {
                            let old = chosen.weights[j];
                            let new = old * inv_p;
                            adjustment[j] = old - new;
                            surv_w[j] = new;
                            surv_f[j] = chosen.fields[j] * amp;
                        }
                        book(&mut out.roulette_adjustment, &adjustment, chosen.home);
                        let is_tir = matches!(chosen.kind, BranchKind::TotalInternalReflection);
                        if is_tir {
                            out.tir_count += 1;
                        }
                        let child_key = if is_regional {
                            mix_path_key_with_region(item.path_key, id, region, interaction_kind, chosen.kind)
                        } else {
                            mix_path_key(item.path_key, id, interaction_kind, chosen.kind)
                        };
                        pending.push(HeroPolPending {
                            reference: chosen.reference,
                            home: chosen.home,
                            origin: hit.global.point,
                            direction: chosen.direction,
                            wavelengths: chosen.wavelengths,
                            weights: surv_w,
                            fields: surv_f,
                            frame: Some(chosen.frame),
                            launched: None,
                            depth: next_depth,
                            tir: item.tir + u32::from(is_tir),
                            path_key: child_key,
                            from: Some(id),
                            rng: item.rng,
                            path_splits: item.path_splits,
                            diffs: chosen.diffs,
                        });
                    }
                }
            }
        }

        if GAIN {
            growth.finish(cfg.mode == TraceMode::Deterministic, cfg.max_depth)?;
        }
        Ok(out)
    }

    /// Traces a batch of polarized hero-wavelength ray bundles in parallel,
    /// returning results in input order (bit-identical across thread counts).
    ///
    /// # Errors
    /// Propagates the first ray's tracing error.
    pub fn trace_hero_polarized<const N: usize>(
        &self,
        rays: &[HeroRay<N>],
        input: &JonesVector,
        hero_cfg: &HeroConfig,
    ) -> Result<Vec<HeroTraceResult<N>>> {
        self.probe_hero_gain(rays, Some(input))?;
        let base_seed = self.config.seed;
        rays.par_iter()
            .enumerate()
            .map(|(i, ray)| self.trace_one_hero_polarized(ray, input, hero_cfg, Rng::stream_seed(base_seed, i as u64)))
            .collect()
    }

    /// Traces an unpolarized batch as the incoherent sum of the two orthogonal
    /// linear states (`JonesVector::orthogonal_pair`).
    ///
    /// # Errors
    /// Propagates the first ray's tracing error.
    pub fn trace_hero_polarized_unpolarized<const N: usize>(
        &self,
        rays: &[HeroRay<N>],
        hero_cfg: &HeroConfig,
    ) -> Result<Vec<[HeroTraceResult<N>; 2]>> {
        let [h, v] = JonesVector::orthogonal_pair();
        for state in [&h, &v] {
            self.probe_hero_gain(rays, Some(state))?;
        }
        let base_seed = self.config.seed;
        rays.par_iter()
            .enumerate()
            .map(|(i, ray)| {
                let s = Rng::stream_seed(base_seed, i as u64);
                let mut half_ray = *ray;
                for w in &mut half_ray.weights {
                    *w *= 0.5;
                }
                let r_h = self.trace_one_hero_polarized(&half_ray, &h, hero_cfg, s)?;
                let r_v = self.trace_one_hero_polarized(&half_ray, &v, hero_cfg, s)?;
                Ok([r_h, r_v])
            })
            .collect()
    }
}

impl Eyebox {
    /// Accumulates hero-wavelength detector hits into a row-major [`XyzMap`]
    /// on this eyebox's detector grid, using the same `SubBin` deposition rule
    /// (`Nearest` or `CloudInCell`) as [`Eyebox::accumulate`].
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if the detector surface is not in
    /// `scene`.
    pub fn xyz_map_from_hero<const N: usize>(
        &self,
        scene: &Scene,
        results: &[HeroTraceResult<N>],
        observer: Observer,
    ) -> Result<XyzMap> {
        let Some(det) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let mut xyz = vec![[0.0_f64; 3]; self.bins_x * self.bins_y];
        for res in results {
            for hit in &res.detector_hits {
                if hit.surface != self.detector {
                    continue;
                }
                let local = det.surface.frame.to_local_point(hit.point);
                let c = hit.xyz(observer);
                deposit_xyz(
                    &mut xyz,
                    self.bins_x,
                    self.bins_y,
                    self.extent_x_mm,
                    self.extent_y_mm,
                    self.sub_bin,
                    &local,
                    c,
                );
            }
        }
        XyzMap::from_xyz(self.bins_x, self.bins_y, xyz).map_err(|e| Error::InvalidParameter(e.to_string()))
    }

    /// Reconstructs an [`IrradianceMap`] from hero-wavelength detector hits
    /// carrying per-companion ray-differential footprints. Enable them before
    /// tracing with [`Tracer::with_differentials`] or
    /// [`Tracer::with_differential_cell_area`].
    ///
    /// Each companion slot with positive weight is splatted as its own
    /// [`DifferentialHit`] using the footprint stored for that companion, so
    /// split companions follow their own differentials. Slots with zero weight
    /// (terminated companions) are skipped.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector surface is not in `scene`,
    /// or a trace with hits on the detector has missing or misaligned
    /// footprints. Propagates errors from the estimator.
    pub fn irradiance_map_hero_differentials<const N: usize>(
        &self,
        estimator: &DifferentialEstimator,
        scene: &Scene,
        results: &[HeroTraceResult<N>],
    ) -> Result<IrradianceMap> {
        let Some(det) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let grid = self.grid();
        let mut hits = Vec::new();
        for res in results {
            let fps = res.detector_footprints();
            if fps.len() != res.detector_hits.len() {
                if res.detector_hits.iter().all(|hit| hit.surface != self.detector) {
                    continue;
                }
                return Err(Error::InvalidParameter(
                    "hero detector hit has no ray differential footprint; enable Tracer::with_differentials".into(),
                ));
            }
            for (hit, fps_k) in res.detector_hits.iter().zip(fps) {
                if hit.surface != self.detector {
                    continue;
                }
                let local = det.surface.frame.to_local_point(hit.point);
                let hit_uv = Vec2::new(local.x, local.y);
                for k in 0..N {
                    if hit.weights[k] > 0.0 {
                        hits.push(DifferentialHit {
                            hit: hit_uv,
                            energy: hit.weights[k],
                            footprint: fps_k[k],
                        });
                    }
                }
            }
        }
        Ok(estimator.estimate_hits(&grid, &hits)?)
    }

    /// Accumulates independent per-ray monochromatic [`TraceResult`]s (with
    /// matching launch `wavelengths_nm`) into a row-major [`XyzMap`] on this
    /// eyebox's detector grid.
    ///
    /// # Errors
    /// Returns [`Error::ShapeMismatch`] if `results.len() != wavelengths_nm.len()`,
    /// or [`Error::InvalidParameter`] if the detector surface is not in `scene`.
    pub fn xyz_map_from_hits(
        &self,
        scene: &Scene,
        results: &[TraceResult],
        wavelengths_nm: &[f64],
        observer: Observer,
    ) -> Result<XyzMap> {
        if results.len() != wavelengths_nm.len() {
            return Err(Error::ShapeMismatch(format!(
                "results length {} does not match wavelengths length {}",
                results.len(),
                wavelengths_nm.len()
            )));
        }
        let Some(det) = scene.surface(self.detector) else {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        };
        let mut xyz = vec![[0.0_f64; 3]; self.bins_x * self.bins_y];
        for (res, &wl) in results.iter().zip(wavelengths_nm.iter()) {
            let c_wl = cmf(observer, wl);
            for hit in &res.detector_hits {
                if hit.surface != self.detector {
                    continue;
                }
                let local = det.surface.frame.to_local_point(hit.point);
                let c = [hit.energy * c_wl[0], hit.energy * c_wl[1], hit.energy * c_wl[2]];
                deposit_xyz(
                    &mut xyz,
                    self.bins_x,
                    self.bins_y,
                    self.extent_x_mm,
                    self.extent_y_mm,
                    self.sub_bin,
                    &local,
                    c,
                );
            }
        }
        XyzMap::from_xyz(self.bins_x, self.bins_y, xyz).map_err(|e| Error::InvalidParameter(e.to_string()))
    }
}

#[allow(clippy::too_many_arguments)]
fn deposit_xyz(
    bins: &mut [[f64; 3]],
    bins_x: usize,
    bins_y: usize,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    sub_bin: SubBin,
    local: &Vec3,
    xyz: [f64; 3],
) {
    if xyz[0] == 0.0 && xyz[1] == 0.0 && xyz[2] == 0.0 {
        return;
    }
    let (x0, x1) = extent_x;
    let (y0, y1) = extent_y;
    if local.x < x0 || local.x > x1 || local.y < y0 || local.y > y1 {
        return;
    }
    #[allow(clippy::cast_precision_loss)]
    let u = (local.x - x0) / (x1 - x0) * bins_x as f64;
    #[allow(clippy::cast_precision_loss)]
    let v = (local.y - y0) / (y1 - y0) * bins_y as f64;
    match sub_bin {
        SubBin::Nearest => {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let ix = (u.floor() as usize).min(bins_x - 1);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let iy = (v.floor() as usize).min(bins_y - 1);
            let slot = iy * bins_x + ix;
            bins[slot][0] += xyz[0];
            bins[slot][1] += xyz[1];
            bins[slot][2] += xyz[2];
        }
        SubBin::CloudInCell => {
            let cx = u - 0.5;
            let cy = v - 0.5;
            #[allow(clippy::cast_possible_truncation)]
            let ix0 = cx.floor() as isize;
            #[allow(clippy::cast_possible_truncation)]
            let iy0 = cy.floor() as isize;
            #[allow(clippy::cast_precision_loss)]
            let fx = cx - ix0 as f64;
            #[allow(clippy::cast_precision_loss)]
            let fy = cy - iy0 as f64;
            let weights_xy = [
                (ix0, iy0, (1.0 - fx) * (1.0 - fy)),
                (ix0 + 1, iy0, fx * (1.0 - fy)),
                (ix0, iy0 + 1, (1.0 - fx) * fy),
                (ix0 + 1, iy0 + 1, fx * fy),
            ];
            let mut in_sum = 0.0;
            for &(ix, iy, w) in &weights_xy {
                if ix >= 0 && iy >= 0 && (ix as usize) < bins_x && (iy as usize) < bins_y {
                    in_sum += w;
                }
            }
            if in_sum <= 0.0 {
                return;
            }
            let inv = 1.0 / in_sum;
            for &(ix, iy, w) in &weights_xy {
                if ix >= 0 && iy >= 0 && (ix as usize) < bins_x && (iy as usize) < bins_y {
                    let s = w * inv;
                    let slot = (iy as usize) * bins_x + (ix as usize);
                    bins[slot][0] += xyz[0] * s;
                    bins[slot][1] += xyz[1] * s;
                    bins[slot][2] += xyz[2] * s;
                }
            }
        }
    }
}

/// Spectral quadrature result from [`BeamTracer::trace_spectral_xyz`].
#[derive(Debug, Clone)]
pub struct BeamSpectralXyz {
    /// Total CIE XYZ delivered across all detector beams.
    pub total_xyz: [f64; 3],
    /// Per-quadrature-point `(wavelength_nm, weight, BeamResult)`.
    pub per_wavelength: Vec<(f64, f64, BeamResult)>,
}

impl BeamSpectralXyz {
    /// Evaluates the exact polygon-integrated [`XyzMap`] over the eyebox grid.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if grid dimensions are invalid.
    pub fn xyz_map(
        &self,
        extent_x: (f64, f64),
        extent_y: (f64, f64),
        nx: usize,
        ny: usize,
        observer: Observer,
    ) -> Result<XyzMap> {
        let mut xyz = vec![[0.0_f64; 3]; nx * ny];
        for (wl, w, res) in &self.per_wavelength {
            let map = beam_eyebox::cell_map(&res.detector_beams, extent_x, extent_y, nx, ny);
            let c = cmf(observer, *wl);
            for (acc, &e) in xyz.iter_mut().zip(map.iter()) {
                let ew = e * (*w);
                acc[0] += ew * c[0];
                acc[1] += ew * c[1];
                acc[2] += ew * c[2];
            }
        }
        XyzMap::from_xyz(nx, ny, xyz).map_err(|e| Error::InvalidParameter(e.to_string()))
    }
}

impl BeamTracer<'_> {
    /// Deterministic spectral quadrature over a discrete `(wavelength_nm, weight)`
    /// set (for example from [`taffeta_core::sampling::SpectralSource::discrete_samples`]
    /// with [`taffeta_core::sampling::DiscreteSpacing::EqualPower`]).
    ///
    /// Traces each quadrature wavelength in parallel with rayon and integrates
    /// `Σ_q w_q · delivered(λ_q) · cmf(observer, λ_q)`.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `samples` is empty, or propagates
    /// [`BeamTracer::trace_field`] errors.
    pub fn trace_spectral_xyz(
        &self,
        launch: &BeamLaunch,
        samples: &[(f64, f64)],
        observer: Observer,
    ) -> Result<BeamSpectralXyz> {
        if samples.is_empty() {
            return Err(Error::InvalidParameter(
                "spectral quadrature requires at least one (wavelength_nm, weight) sample".into(),
            ));
        }
        let per_wavelength: Vec<(f64, f64, BeamResult)> = samples
            .par_iter()
            .map(|&(wl, w)| {
                let mut l = launch.clone();
                l.wavelength_nm = wl;
                let res = self.trace_field(&l)?;
                Ok((wl, w, res))
            })
            .collect::<Result<Vec<_>>>()?;

        let mut total_xyz = [0.0_f64; 3];
        for (wl, w, res) in &per_wavelength {
            let c = cmf(observer, *wl);
            let ew = res.delivered * (*w);
            total_xyz[0] += ew * c[0];
            total_xyz[1] += ew * c[1];
            total_xyz[2] += ew * c[2];
        }

        Ok(BeamSpectralXyz {
            total_xyz,
            per_wavelength,
        })
    }
}
