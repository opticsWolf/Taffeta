// Adapted from:
// - pbrt-v4 @ 20e41fd83789f12550e2c31b2047898c9e20e46c,
//   src/pbrt/util/sampling.h (VisibleWavelengthsPDF, SampleVisibleWavelengths) and
//   src/pbrt/util/spectrum.h (SampledWavelengths, TerminateSecondary) (Apache-2.0).
// - Mitsuba 3 @ c174d23dd15e6761da0c4575788c1b90041301d0,
//   include/mitsuba/core/math.h (sample_shifted) and
//   include/mitsuba/core/spectrum.h (sample_rgb_spectrum, pdf_rgb_spectrum) (BSD-3-Clause).
//! Hero-wavelength spectral sampling primitives (Wilkie et al. 2014;
//! Radziszewski et al. 2009).
//!
//! A hero-wavelength sample carries `N` wavelengths (default `N = 4`) drawn by
//! rotating a single uniform variate `u ∈ [0, 1)` to `(u + k / N) mod 1` and
//! inverting the chosen importance density's CDF, together with the inverse
//! PDF `1 / p(λ_k)` (Mitsuba 3 convention) so accumulation multiplies and never
//! divides.

use crate::sampling::Spectrum;

/// Default number of hero + companion wavelengths per ray bundle.
pub const DEFAULT_HERO_WAVELENGTHS: usize = 4;

/// Lower wavelength bound (nm) of the closed-form visible density
/// (Radziszewski et al. 2009).
pub const VISIBLE_LAMBDA_MIN_NM: f64 = 360.0;

/// Upper wavelength bound (nm) of the closed-form visible density
/// (Radziszewski et al. 2009).
pub const VISIBLE_LAMBDA_MAX_NM: f64 = 830.0;

/// Scale factor `k = 0.0072 nm⁻¹` in `sech²(k (λ − 538))`.
const VISIBLE_K: f64 = 0.0072;

/// Reciprocal `1 / k = 138.88888888888889 nm`.
const VISIBLE_INV_K: f64 = 1.0 / VISIBLE_K;

/// Peak wavelength `λ₀ = 538 nm`.
const VISIBLE_CENTRE_NM: f64 = 538.0;

/// `−tanh(0.0072 * (360 − 538)) = tanh(1.2816)`.
const VISIBLE_TANH_LO_NEG: f64 = 0.856_910_625_469_828;

/// `tanh(0.0072 * (830 − 538)) = tanh(2.1024)`.
const VISIBLE_TANH_HI: f64 = 0.970_591_346_940_269_8;

/// `tanh(0.0072 * (830 − 538)) − tanh(0.0072 * (360 − 538))`.
const VISIBLE_TANH_SPAN: f64 = VISIBLE_TANH_HI + VISIBLE_TANH_LO_NEG;

/// Exact normalization constant `c = k / (tanh(k(830−538)) − tanh(k(360−538)))`
/// so `∫_{360}^{830} visible_wavelengths_pdf(λ) dλ = 1` to `f64` machine
/// precision.
const VISIBLE_PDF_NORM: f64 = VISIBLE_K / VISIBLE_TANH_SPAN;

/// Exact reciprocal `1 / c = VISIBLE_TANH_SPAN / VISIBLE_K`.
const VISIBLE_INV_PDF_NORM: f64 = VISIBLE_TANH_SPAN / VISIBLE_K;

/// Closed-form visible-spectrum importance density (Radziszewski et al. 2009;
/// pbrt-v4 `VisibleWavelengthsPDF`; Mitsuba 3 `pdf_rgb_spectrum`), in `nm⁻¹`.
///
/// ```text
/// p(λ) = c / cosh²(0.0072 · (λ − 538))   for λ ∈ [360, 830] nm,   0 otherwise.
/// ```
#[inline]
#[must_use]
pub fn visible_wavelengths_pdf(lambda_nm: f64) -> f64 {
    if !(VISIBLE_LAMBDA_MIN_NM..=VISIBLE_LAMBDA_MAX_NM).contains(&lambda_nm) {
        return 0.0;
    }
    let c = (VISIBLE_K * (lambda_nm - VISIBLE_CENTRE_NM)).cosh();
    VISIBLE_PDF_NORM / (c * c)
}

/// Exact cumulative distribution function corresponding to
/// [`visible_wavelengths_pdf`], mapping `λ ∈ [360, 830]` nm onto `[0, 1]`.
#[inline]
#[must_use]
pub fn visible_wavelengths_cdf(lambda_nm: f64) -> f64 {
    if lambda_nm <= VISIBLE_LAMBDA_MIN_NM {
        return 0.0;
    }
    if lambda_nm >= VISIBLE_LAMBDA_MAX_NM {
        return 1.0;
    }
    let t = (VISIBLE_K * (lambda_nm - VISIBLE_CENTRE_NM)).tanh();
    ((t + VISIBLE_TANH_LO_NEG) / VISIBLE_TANH_SPAN).clamp(0.0, 1.0)
}

/// Exact inverse CDF of [`visible_wavelengths_pdf`], returning
/// `(wavelength_nm, inv_pdf)` where `inv_pdf = 1 / visible_wavelengths_pdf(λ)`
/// (Mitsuba 3 `sample_rgb_spectrum` convention).
///
/// Inputs `u` outside `[0, 1]` are clamped to `[0, 1]`.
#[inline]
#[must_use]
pub fn sample_visible_wavelengths(u: f64) -> (f64, f64) {
    let u = u.clamp(0.0, 1.0);
    // Cancellation-free convex combination of the two tanh endpoints.
    let arg = (1.0 - u) * VISIBLE_TANH_LO_NEG - u * VISIBLE_TANH_HI;
    let lambda = (VISIBLE_CENTRE_NM - VISIBLE_INV_K * arg.atanh()).clamp(VISIBLE_LAMBDA_MIN_NM, VISIBLE_LAMBDA_MAX_NM);
    let c = (VISIBLE_K * (lambda - VISIBLE_CENTRE_NM)).cosh();
    let inv_pdf = VISIBLE_INV_PDF_NORM * c * c;
    (lambda, inv_pdf)
}

/// Stratified rotation of a single uniform variate `u ∈ [0, 1)` into `N`
/// correlated variates `(u + k / N) mod 1` for `k = 0..N` (Mitsuba 3
/// `math::sample_shifted`; pbrt-v4 `SampledWavelengths::SampleVisible`).
#[inline]
#[must_use]
pub fn sample_shifted<const N: usize>(u: f64) -> [f64; N] {
    let base = u.rem_euclid(1.0);
    let mut out = [0.0; N];
    #[allow(clippy::cast_precision_loss)]
    let inv_n = 1.0 / N as f64;
    for (k, slot) in out.iter_mut().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let mut up = base + k as f64 * inv_n;
        if up >= 1.0 {
            up -= 1.0;
        }
        *slot = up;
    }
    out
}

/// A hero wavelength `wavelengths_nm[0]` bundled with `N - 1` companion
/// wavelengths and their inverse sampling PDFs `1 / p(λ_k)` (in nm).
///
/// Stored as structure-of-arrays (`[f64; N]`) so per-wavelength Fresnel,
/// coating, and accumulation maths vectorize cleanly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeroWavelengths<const N: usize = DEFAULT_HERO_WAVELENGTHS> {
    /// Sampled vacuum wavelengths in nm; index `0` is the hero wavelength.
    pub wavelengths_nm: [f64; N],
    /// Reciprocal sampling PDF `1 / p(λ_k)` in nm for each wavelength, or `0.0`
    /// for terminated companion wavelengths.
    pub inv_pdf: [f64; N],
    /// Whether the companion wavelengths (`1..N`) have been terminated.
    pub terminated: bool,
}

impl<const N: usize> HeroWavelengths<N> {
    /// Samples `N` wavelengths from the closed-form visible density
    /// ([`sample_visible_wavelengths`]) using stratified rotation of `u`.
    #[must_use]
    pub fn sample_visible(u: f64) -> Self {
        let us = sample_shifted::<N>(u);
        let mut wavelengths_nm = [0.0; N];
        let mut inv_pdf = [0.0; N];
        for k in 0..N {
            let (wl, ip) = sample_visible_wavelengths(us[k]);
            wavelengths_nm[k] = wl;
            inv_pdf[k] = ip;
        }
        Self {
            wavelengths_nm,
            inv_pdf,
            terminated: N <= 1,
        }
    }

    /// Samples `N` wavelengths uniformly on `[min_nm, max_nm]` using
    /// stratified rotation of `u`.
    #[must_use]
    pub fn sample_uniform(u: f64, min_nm: f64, max_nm: f64) -> Self {
        let us = sample_shifted::<N>(u);
        let span = max_nm - min_nm;
        let mut wavelengths_nm = [0.0; N];
        for k in 0..N {
            wavelengths_nm[k] = min_nm + us[k] * span;
        }
        Self {
            wavelengths_nm,
            inv_pdf: [span; N],
            terminated: N <= 1,
        }
    }

    /// Samples `N` wavelengths from an arbitrary piecewise-linear importance
    /// density [`Spectrum`] using stratified rotation of `u`.
    #[must_use]
    pub fn sample_spectrum(u: f64, importance: &Spectrum) -> Self {
        let us = sample_shifted::<N>(u);
        let mut wavelengths_nm = [0.0; N];
        let mut inv_pdf = [0.0; N];
        for k in 0..N {
            let wl = importance.sample(us[k]);
            let p = importance.pdf(wl);
            wavelengths_nm[k] = wl;
            inv_pdf[k] = if p > 0.0 { 1.0 / p } else { 0.0 };
        }
        Self {
            wavelengths_nm,
            inv_pdf,
            terminated: N <= 1,
        }
    }

    /// Creates a monochromatic hero bundle where all slots carry `wavelength_nm`
    /// with unit inverse PDF (already terminated to a single wavelength).
    #[must_use]
    pub fn monochromatic(wavelength_nm: f64) -> Self {
        let mut inv_pdf = [0.0; N];
        if N > 0 {
            inv_pdf[0] = 1.0;
        }
        Self {
            wavelengths_nm: [wavelength_nm; N],
            inv_pdf,
            terminated: true,
        }
    }

    /// Terminates companion wavelengths (`1..N`) using pbrt-v4's unbiased rule:
    /// zeroes `inv_pdf[1..N]` and multiplies `inv_pdf[0]` by `N`.
    ///
    /// Idempotent: calling this on an already-terminated sample is a no-op.
    #[inline]
    pub fn terminate_secondary(&mut self) {
        if self.terminated || N <= 1 {
            self.terminated = true;
            return;
        }
        #[allow(clippy::cast_precision_loss)]
        {
            self.inv_pdf[0] *= N as f64;
        }
        for slot in &mut self.inv_pdf[1..] {
            *slot = 0.0;
        }
        self.terminated = true;
    }

    /// Hero wavelength (`wavelengths_nm[0]`).
    #[inline]
    #[must_use]
    pub fn hero(&self) -> f64 {
        self.wavelengths_nm[0]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visible_pdf_integrates_to_one_on_360_to_830() {
        // Composite Simpson's rule with 4700 intervals (0.1 nm step).
        const M: usize = 4700;
        let a = VISIBLE_LAMBDA_MIN_NM;
        let b = VISIBLE_LAMBDA_MAX_NM;
        let h = (b - a) / M as f64;
        let mut sum = visible_wavelengths_pdf(a) + visible_wavelengths_pdf(b);
        for i in 1..M {
            let x = a + i as f64 * h;
            let coeff = if i % 2 == 0 { 2.0 } else { 4.0 };
            sum += coeff * visible_wavelengths_pdf(x);
        }
        let integral = sum * h / 3.0;
        assert!(
            (integral - 1.0).abs() < 1e-10,
            "visible PDF integral = {integral:.15} (target 1.0 ± 1e-6)"
        );
        assert_eq!(visible_wavelengths_pdf(359.999), 0.0);
        assert_eq!(visible_wavelengths_pdf(830.001), 0.0);
    }

    #[test]
    fn visible_inverse_cdf_round_trips_to_1e_9() {
        for i in 0..=100 {
            let u = f64::from(i) / 100.0;
            let (wl, inv_pdf) = sample_visible_wavelengths(u);
            let u_back = visible_wavelengths_cdf(wl);
            assert!(
                (u_back - u).abs() < 1e-12,
                "u={u}: wl={wl}, cdf(wl)={u_back}, err={}",
                (u_back - u).abs()
            );
            let p = visible_wavelengths_pdf(wl);
            assert!(
                (p * inv_pdf - 1.0).abs() < 1e-14,
                "wl={wl}: pdf*inv_pdf = {}",
                p * inv_pdf
            );
        }
        for i in 0..=47 {
            let wl = 360.0 + f64::from(i) * 10.0;
            let u = visible_wavelengths_cdf(wl);
            let (wl_back, _) = sample_visible_wavelengths(u);
            assert!(
                (wl_back - wl).abs() < 1e-9,
                "wl={wl}: u={u}, inv(u)={wl_back}, err={}",
                (wl_back - wl).abs()
            );
        }
    }

    #[test]
    fn visible_pdf_matches_pbrt_at_10_points() {
        // Exact pbrt-v4 VisibleWavelengthsPDF formula (f32 constants):
        // 0.0039398042f / Sqr(std::cosh(0.0072f * (lambda - 538)))
        let points = [360.0, 400.0, 450.0, 500.0, 538.0, 580.0, 620.0, 680.0, 750.0, 830.0];
        for &wl in &points {
            let p_taffeta = visible_wavelengths_pdf(wl);
            let c_f32 = (0.0072_f32 * (wl as f32 - 538.0_f32)).cosh();
            #[allow(clippy::excessive_precision)]
            let p_pbrt = f64::from(0.003_939_804_2_f32 / (c_f32 * c_f32));
            let rel = (p_taffeta - p_pbrt).abs() / p_pbrt;
            assert!(
                rel < 1e-6,
                "wl={wl}: taffeta={p_taffeta:.10e}, pbrt={p_pbrt:.10e}, rel={rel:.3e}"
            );
        }
    }

    #[test]
    fn terminate_secondary_applies_pbrt_weight_rule_once() {
        let mut hw = HeroWavelengths::<4>::sample_visible(0.37);
        assert!(!hw.terminated);
        let orig_hero_inv_pdf = hw.inv_pdf[0];
        hw.terminate_secondary();
        assert!(hw.terminated);
        assert!((hw.inv_pdf[0] - 4.0 * orig_hero_inv_pdf).abs() < 1e-12);
        assert_eq!(hw.inv_pdf[1..], [0.0, 0.0, 0.0]);
        // Calling a second time must be a no-op.
        hw.terminate_secondary();
        assert!((hw.inv_pdf[0] - 4.0 * orig_hero_inv_pdf).abs() < 1e-12);
    }
}
