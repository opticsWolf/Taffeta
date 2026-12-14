//! Multi-line optical spectral sources with continuous inverse-CDF sampling and
//! discrete wavelength-set generation.
//!
//! A [`SpectralSource`] combines one or more [`SpectralLine`] components —
//! analytic profiles ([`LineShape::Gaussian`], [`LineShape::Lorentzian`],
//! [`LineShape::SplitGaussian`], [`LineShape::SkewNormal`]) or measured
//! spectra ([`LineShape::Tabulated`]) — into a single normalized probability
//! density `S(λ)` (in `nm⁻¹`).
//!
//! - **Continuous sampling** ([`SpectralSource::sample`]) inverts the exact
//!   piecewise-quadratic CDF of the combined density, preserving 1-D Sobol
//!   stratification without adding extra dimensions.
//! - **Discrete sampling** ([`SpectralSource::discrete_samples`]) produces a
//!   fixed `(wavelength_nm, weight)` set for sequential analyses, MTF, and
//!   deterministic waveguide runs, using either [`DiscreteSpacing::EqualPower`]
//!   (quantiles `(k + ½)/n` with equal weights, best for spectral integrals) or
//!   [`DiscreteSpacing::EqualSpacing`] (evenly spaced in wavelength or
//!   wavenumber across each line's support).

use crate::error::{Error, Result};
use crate::sampling::Spectrum;

/// Default truncation half-width in multiples of FWHM (`±3 FWHM`).
pub const DEFAULT_LINE_CUTOFF_FWHM: f64 = 3.0;

/// Conversion factor from FWHM to Gaussian standard deviation:
/// `σ = FWHM / (2 * sqrt(2 * ln 2))`.
const FWHM_TO_SIGMA: f64 = 0.424_660_900_144_009_53; // 1.0 / (2.0 * sqrt(2.0 * ln(2.0)))

/// Default grid step in nm when discretizing analytic line shapes for CDF
/// inversion. Narrow lines automatically use a finer step so every line has at
/// least `MIN_LINE_SAMPLES` knots across its support.
const DEFAULT_GRID_STEP_NM: f64 = 0.1;

/// Minimum number of grid knots across an analytic line's truncated support.
const MIN_LINE_SAMPLES: usize = 256;

/// Maximum number of grid knots for a single analytic line.
const MAX_LINE_SAMPLES: usize = 16_384;

/// Spectral profile shape of a [`SpectralLine`].
#[derive(Debug, Clone, PartialEq)]
pub enum LineShape {
    /// Symmetric Gaussian profile with full width at half maximum `fwhm_nm`.
    Gaussian {
        /// Full width at half maximum in nm (`> 0`).
        fwhm_nm: f64,
    },
    /// Symmetric Lorentzian (Cauchy) profile with full width at half maximum
    /// `fwhm_nm`.
    Lorentzian {
        /// Full width at half maximum in nm (`> 0`).
        fwhm_nm: f64,
    },
    /// Asymmetric split-Gaussian profile with independent blue (`λ <= λ₀`) and
    /// red (`λ > λ₀`) half-widths, keeping the peak strictly at `centre_nm`.
    SplitGaussian {
        /// Blue-side full width at half maximum in nm (`> 0`).
        fwhm_blue_nm: f64,
        /// Red-side full width at half maximum in nm (`> 0`).
        fwhm_red_nm: f64,
    },
    /// Azzalini skew-normal profile with scale derived from `fwhm_nm`
    /// (`ω = fwhm_nm / (2 sqrt(2 ln 2))`) and shape parameter `skew` (`α`),
    /// giving a lopsided profile with a smooth tail (`skew == 0` reduces to
    /// [`LineShape::Gaussian`]).
    SkewNormal {
        /// Reference full width at half maximum in nm (`> 0`; exact at `skew == 0`).
        fwhm_nm: f64,
        /// Skewness shape parameter `α` (finite; `> 0` skews toward red, `< 0`
        /// toward blue).
        skew: f64,
    },
    /// Measured or tabulated spectrum (for example an LED datasheet or CIE
    /// illuminant).
    Tabulated(Spectrum),
}

impl LineShape {
    fn validate(&self, centre_nm: f64, cutoff: f64) -> Result<()> {
        match self {
            Self::Gaussian { fwhm_nm } | Self::Lorentzian { fwhm_nm } => {
                check_positive(*fwhm_nm, "line FWHM")?;
                check_positive(centre_nm, "line centre wavelength")?;
                check_positive(cutoff, "line cutoff")?;
            }
            Self::SplitGaussian {
                fwhm_blue_nm,
                fwhm_red_nm,
            } => {
                check_positive(*fwhm_blue_nm, "split-Gaussian blue FWHM")?;
                check_positive(*fwhm_red_nm, "split-Gaussian red FWHM")?;
                check_positive(centre_nm, "line centre wavelength")?;
                check_positive(cutoff, "line cutoff")?;
            }
            Self::SkewNormal { fwhm_nm, skew } => {
                check_positive(*fwhm_nm, "skew-normal FWHM")?;
                if !skew.is_finite() {
                    return Err(Error::InvalidParameter(format!(
                        "skew-normal skew must be finite, got {skew}"
                    )));
                }
                check_positive(centre_nm, "line centre wavelength")?;
                check_positive(cutoff, "line cutoff")?;
            }
            Self::Tabulated(spec) => {
                let (lo, _) = spec.bounds();
                check_positive(lo, "tabulated spectrum min wavelength")?;
            }
        }
        Ok(())
    }

    /// Truncated support `(min_nm, max_nm)` of this line shape.
    fn support(&self, centre_nm: f64, cutoff: f64) -> (f64, f64) {
        match self {
            Self::Gaussian { fwhm_nm } | Self::Lorentzian { fwhm_nm } | Self::SkewNormal { fwhm_nm, .. } => {
                let half = cutoff * fwhm_nm;
                ((centre_nm - half).max(1.0), centre_nm + half)
            }
            Self::SplitGaussian {
                fwhm_blue_nm,
                fwhm_red_nm,
            } => {
                let lo = (centre_nm - cutoff * fwhm_blue_nm).max(1.0);
                let hi = centre_nm + cutoff * fwhm_red_nm;
                (lo, hi)
            }
            Self::Tabulated(spec) => spec.bounds(),
        }
    }

    /// Unnormalized profile value at `wavelength_nm`.
    #[inline]
    fn eval_unnormalized(&self, centre_nm: f64, wavelength_nm: f64) -> f64 {
        match self {
            Self::Gaussian { fwhm_nm } => {
                let sigma = fwhm_nm * FWHM_TO_SIGMA;
                let z = (wavelength_nm - centre_nm) / sigma;
                (-0.5 * z * z).exp()
            }
            Self::Lorentzian { fwhm_nm } => {
                let gamma = 0.5 * fwhm_nm;
                let z = (wavelength_nm - centre_nm) / gamma;
                1.0 / (1.0 + z * z)
            }
            Self::SplitGaussian {
                fwhm_blue_nm,
                fwhm_red_nm,
            } => {
                let fwhm = if wavelength_nm <= centre_nm {
                    *fwhm_blue_nm
                } else {
                    *fwhm_red_nm
                };
                let sigma = fwhm * FWHM_TO_SIGMA;
                let z = (wavelength_nm - centre_nm) / sigma;
                (-0.5 * z * z).exp()
            }
            Self::SkewNormal { fwhm_nm, skew } => {
                let omega = fwhm_nm * FWHM_TO_SIGMA;
                let z = (wavelength_nm - centre_nm) / omega;
                let phi = (-0.5 * z * z).exp();
                let cdf = 0.5 * (1.0 + erf_approx(skew * z * core::f64::consts::FRAC_1_SQRT_2));
                2.0 * phi * cdf
            }
            Self::Tabulated(spec) => spec.pdf(wavelength_nm),
        }
    }
}

/// One spectral emission line (or tabulated component) in a [`SpectralSource`].
#[derive(Debug, Clone, PartialEq)]
pub struct SpectralLine {
    /// Centre (nominal peak) wavelength in nm.
    pub centre_nm: f64,
    /// Relative optical power weight (`> 0`).
    pub weight: f64,
    /// Line profile shape.
    pub shape: LineShape,
    /// Truncation half-width in multiples of FWHM (default
    /// [`DEFAULT_LINE_CUTOFF_FWHM`] = `3.0`; ignored for
    /// [`LineShape::Tabulated`]).
    pub cutoff: f64,
}

impl SpectralLine {
    /// Creates a new spectral line with default truncation (`±3 FWHM`).
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if any parameter is invalid or
    /// non-finite.
    pub fn new(centre_nm: f64, weight: f64, shape: LineShape) -> Result<Self> {
        Self::with_cutoff(centre_nm, weight, shape, DEFAULT_LINE_CUTOFF_FWHM)
    }

    /// Creates a new spectral line with an explicit truncation in FWHMs.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if any parameter is invalid or
    /// non-finite.
    pub fn with_cutoff(centre_nm: f64, weight: f64, shape: LineShape, cutoff: f64) -> Result<Self> {
        check_positive(weight, "line weight")?;
        shape.validate(centre_nm, cutoff)?;
        let (lo, hi) = shape.support(centre_nm, cutoff);
        if hi <= lo {
            return Err(Error::InvalidParameter(format!("line support is empty: [{lo}, {hi}]")));
        }
        Ok(Self {
            centre_nm,
            weight,
            shape,
            cutoff,
        })
    }

    /// Convenience constructor for a Gaussian line with default `±3 FWHM`
    /// cutoff.
    ///
    /// # Errors
    /// Propagates validation errors from [`SpectralLine::new`].
    pub fn gaussian(centre_nm: f64, fwhm_nm: f64, weight: f64) -> Result<Self> {
        Self::new(centre_nm, weight, LineShape::Gaussian { fwhm_nm })
    }

    /// Convenience constructor for a Lorentzian line with default `±3 FWHM`
    /// cutoff.
    ///
    /// # Errors
    /// Propagates validation errors from [`SpectralLine::new`].
    pub fn lorentzian(centre_nm: f64, fwhm_nm: f64, weight: f64) -> Result<Self> {
        Self::new(centre_nm, weight, LineShape::Lorentzian { fwhm_nm })
    }

    /// Convenience constructor for an asymmetric split-Gaussian line with
    /// default `±3 FWHM` cutoff.
    ///
    /// # Errors
    /// Propagates validation errors from [`SpectralLine::new`].
    pub fn split_gaussian(centre_nm: f64, fwhm_blue_nm: f64, fwhm_red_nm: f64, weight: f64) -> Result<Self> {
        Self::new(
            centre_nm,
            weight,
            LineShape::SplitGaussian {
                fwhm_blue_nm,
                fwhm_red_nm,
            },
        )
    }

    /// Convenience constructor for a skew-normal line with default `±3 FWHM`
    /// cutoff.
    ///
    /// # Errors
    /// Propagates validation errors from [`SpectralLine::new`].
    pub fn skew_normal(centre_nm: f64, fwhm_nm: f64, skew: f64, weight: f64) -> Result<Self> {
        Self::new(centre_nm, weight, LineShape::SkewNormal { fwhm_nm, skew })
    }

    /// Convenience constructor for a tabulated spectrum component.
    ///
    /// The `centre_nm` is set to the mean wavelength of `spectrum`.
    ///
    /// # Errors
    /// Propagates validation errors from [`SpectralLine::new`].
    pub fn tabulated(spectrum: Spectrum, weight: f64) -> Result<Self> {
        let (lo, hi) = spectrum.bounds();
        let centre_nm = 0.5 * (lo + hi);
        Self::new(centre_nm, weight, LineShape::Tabulated(spectrum))
    }

    /// Updates the truncation half-width in FWHMs.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `cutoff` is not positive and
    /// finite.
    pub fn cutoff(mut self, cutoff: f64) -> Result<Self> {
        check_positive(cutoff, "line cutoff")?;
        self.shape.validate(self.centre_nm, cutoff)?;
        self.cutoff = cutoff;
        Ok(self)
    }

    /// Truncated wavelength support `(min_nm, max_nm)` of this line.
    #[must_use]
    pub fn support(&self) -> (f64, f64) {
        self.shape.support(self.centre_nm, self.cutoff)
    }

    /// Builds a normalized [`Spectrum`] representing this individual line's
    /// probability density over its support.
    fn to_spectrum(&self) -> Result<Spectrum> {
        if let LineShape::Tabulated(ref spec) = self.shape {
            return Ok(spec.clone());
        }
        let (lo, hi) = self.support();
        let span = hi - lo;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n_intervals = ((span / DEFAULT_GRID_STEP_NM).ceil() as usize).clamp(MIN_LINE_SAMPLES, MAX_LINE_SAMPLES);
        let mut knots = Vec::with_capacity(n_intervals + 2);
        #[allow(clippy::cast_precision_loss)]
        let step = span / n_intervals as f64;
        for i in 0..=n_intervals {
            #[allow(clippy::cast_precision_loss)]
            let wl = if i == n_intervals { hi } else { lo + i as f64 * step };
            knots.push(wl);
        }
        // Always include the exact centre wavelength so peaks (especially
        // SplitGaussian's slope change at centre_nm) sit on a knot.
        if self.centre_nm > lo && self.centre_nm < hi {
            let pos = knots.partition_point(|&w| w < self.centre_nm);
            if knots.get(pos).is_none_or(|&w| (w - self.centre_nm).abs() > 1e-12)
                && pos
                    .checked_sub(1)
                    .and_then(|p| knots.get(p))
                    .is_none_or(|&w| (w - self.centre_nm).abs() > 1e-12)
            {
                knots.insert(pos, self.centre_nm);
            }
        }
        let samples: Vec<(f64, f64)> = knots
            .into_iter()
            .map(|wl| (wl, self.shape.eval_unnormalized(self.centre_nm, wl).max(0.0)))
            .collect();
        Spectrum::new(&samples)
    }
}

/// Axis along which [`DiscreteSpacing::EqualSpacing`] places discrete
/// wavelength samples.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SpacingAxis {
    /// Uniformly spaced in vacuum wavelength `λ` (nm).
    #[default]
    Wavelength,
    /// Uniformly spaced in vacuum wavenumber `1 / λ` (`nm⁻¹`), weighted by the
    /// Jacobian `λ²` times the density so spectral integrals stay unbiased.
    Wavenumber,
}

/// Rule for generating a discrete `(wavelength_nm, weight)` set from a
/// [`SpectralSource`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DiscreteSpacing {
    /// Quantiles `(k + ½)/n` of each line's CDF with equal weights per sample
    /// within each line (default; lowest error for spectral integrals).
    #[default]
    EqualPower,
    /// Evenly spaced samples across each line's support in wavelength or
    /// wavenumber, weighted by the line density.
    EqualSpacing {
        /// Coordinate axis for uniform spacing.
        axis: SpacingAxis,
    },
}

/// How discrete sample counts are assigned across the lines of a
/// [`SpectralSource`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SampleAllocation {
    /// Distribute `total` samples across lines proportionally to their relative
    /// power weights (guaranteeing at least 1 sample per line when
    /// `total >= lines.len()`).
    Total(usize),
    /// Explicit sample count for each line (length must match `lines.len()`).
    PerLine(Vec<usize>),
}

/// Multi-line spectral source representing one normalized probability density
/// `S(λ)` over wavelength (in `nm⁻¹`).
///
/// Combines any number of [`SpectralLine`] components into:
/// - a continuous inverse-CDF sampler ([`Self::sample`], [`Self::pdf`]) usable
///   directly as a `WavelengthDomain` with no extra Sobol dimension;
/// - a discrete wavelength-set generator ([`Self::discrete_samples`]) for
///   sequential analyses, MTF, and deterministic waveguide traces.
#[derive(Debug, Clone, PartialEq)]
pub struct SpectralSource {
    lines: Vec<SpectralLine>,
    line_spectra: Vec<Spectrum>,
    normalized_weights: Vec<f64>,
    combined: Spectrum,
}

impl SpectralSource {
    /// Builds a normalized multi-line spectral source from `lines`.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if `lines` is empty or any line
    /// fails validation.
    pub fn new(lines: Vec<SpectralLine>) -> Result<Self> {
        if lines.is_empty() {
            return Err(Error::InvalidParameter(
                "spectral source requires at least one spectral line".into(),
            ));
        }
        let mut line_spectra = Vec::with_capacity(lines.len());
        let mut total_weight = 0.0;
        for line in &lines {
            check_positive(line.weight, "line weight")?;
            line.shape.validate(line.centre_nm, line.cutoff)?;
            line_spectra.push(line.to_spectrum()?);
            total_weight += line.weight;
        }
        let normalized_weights: Vec<f64> = lines.iter().map(|l| l.weight / total_weight).collect();

        // Build the combined piecewise-linear spectrum on the union of all
        // line knots (deduplicated within 1e-11 nm), adding zero-guard knots
        // immediately outside each line's support so disjoint narrow lines
        // (such as laser lines) have exact zero density in the gaps between
        // them.
        let combined = if line_spectra.len() == 1 {
            line_spectra[0].clone()
        } else {
            let mut raw_knots: Vec<f64> = Vec::new();
            for spec in &line_spectra {
                let wls = spec.wavelengths();
                let (lo, hi) = spec.bounds();
                let eps = ((hi - lo) * 1e-6).clamp(1e-9, 1e-4);
                if lo > eps {
                    raw_knots.push(lo - eps);
                }
                raw_knots.extend_from_slice(wls);
                raw_knots.push(hi + eps);
            }
            raw_knots.sort_by(|a, b| a.total_cmp(b));
            let mut knots: Vec<f64> = Vec::with_capacity(raw_knots.len());
            for wl in raw_knots {
                if knots.last().is_none_or(|&prev| (wl - prev).abs() > 1e-11) {
                    knots.push(wl);
                }
            }
            let samples: Vec<(f64, f64)> = knots
                .into_iter()
                .map(|wl| {
                    let mut p = 0.0;
                    for (spec, &w) in line_spectra.iter().zip(&normalized_weights) {
                        p += w * spec.pdf(wl);
                    }
                    (wl, p)
                })
                .collect();
            Spectrum::new(&samples)?
        };

        Ok(Self {
            lines,
            line_spectra,
            normalized_weights,
            combined,
        })
    }

    /// Convenience constructor for a single-line spectral source.
    ///
    /// # Errors
    /// Propagates errors from [`SpectralSource::new`].
    pub fn single(line: SpectralLine) -> Result<Self> {
        Self::new(vec![line])
    }

    /// The component lines of this source.
    #[must_use]
    pub fn lines(&self) -> &[SpectralLine] {
        &self.lines
    }

    /// Normalized relative power weights of each line (summing to `1.0`).
    #[must_use]
    pub fn normalized_weights(&self) -> &[f64] {
        &self.normalized_weights
    }

    /// Combined wavelength support `(min_nm, max_nm)`.
    #[must_use]
    pub fn bounds(&self) -> (f64, f64) {
        self.combined.bounds()
    }

    /// The underlying combined [`Spectrum`] used for inverse-CDF sampling.
    #[must_use]
    pub fn spectrum(&self) -> &Spectrum {
        &self.combined
    }

    /// Normalized probability density `S(λ)` in `nm⁻¹` at `wavelength_nm`.
    ///
    /// Returns `0.0` outside [`Self::bounds`].
    #[must_use]
    #[inline]
    pub fn pdf(&self, wavelength_nm: f64) -> f64 {
        self.combined.pdf(wavelength_nm)
    }

    /// Evaluates the inverse CDF at `u` in `[0, 1)`, returning a wavelength in
    /// nm.
    #[must_use]
    #[inline]
    pub fn sample(&self, u: f64) -> f64 {
        self.combined.sample(u)
    }

    /// Exact mean wavelength `E[λ]` of the combined continuous density, in nm.
    #[must_use]
    pub fn mean_wavelength_nm(&self) -> f64 {
        let mut mean = 0.0;
        let wls = self.combined.wavelengths();
        for i in 0..(wls.len() - 1) {
            let x0 = wls[i];
            let x1 = wls[i + 1];
            let dx = x1 - x0;
            let p0 = self.combined.pdf(x0);
            let p1 = self.combined.pdf(x1);
            // Exact integral of x * linear(p0, p1) over [x0, x1].
            mean += dx * (p0 * (2.0 * x0 + x1) + p1 * (x0 + 2.0 * x1)) / 6.0;
        }
        mean
    }

    /// Exact variance `Var[λ]` of the combined continuous density, in `nm²`.
    #[must_use]
    pub fn variance_nm2(&self) -> f64 {
        let mu = self.mean_wavelength_nm();
        let mut second = 0.0;
        let wls = self.combined.wavelengths();
        for i in 0..(wls.len() - 1) {
            let x0 = wls[i];
            let x1 = wls[i + 1];
            let dx = x1 - x0;
            let p0 = self.combined.pdf(x0);
            let p1 = self.combined.pdf(x1);
            // Exact integral of x² * linear(p0, p1) over [x0, x1]:
            // dx/12 * [ p0*(3 x0² + 2 x0 x1 + x1²) + p1*(x0² + 2 x0 x1 + 3 x1²) ]
            let a = 3.0 * x0 * x0 + 2.0 * x0 * x1 + x1 * x1;
            let b = x0 * x0 + 2.0 * x0 * x1 + 3.0 * x1 * x1;
            second += dx * (p0 * a + p1 * b) / 12.0;
        }
        (second - mu * mu).max(0.0)
    }

    /// Generates a discrete `(wavelength_nm, weight)` set whose weights sum to
    /// `1.0`.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if the sample allocation is zero,
    /// contains a zero per-line count, or does not match `lines.len()`.
    pub fn discrete_samples(&self, spacing: DiscreteSpacing, allocation: SampleAllocation) -> Result<Vec<(f64, f64)>> {
        let counts = self.resolve_counts(allocation)?;
        let total_n: usize = counts.iter().sum();
        let mut out = Vec::with_capacity(total_n);

        for (i, &n) in counts.iter().enumerate() {
            if n == 0 {
                continue;
            }
            let line_weight = self.normalized_weights[i];
            let spec = &self.line_spectra[i];
            match spacing {
                DiscreteSpacing::EqualPower => {
                    #[allow(clippy::cast_precision_loss)]
                    let inv_n = 1.0 / n as f64;
                    let w = line_weight * inv_n;
                    for k in 0..n {
                        #[allow(clippy::cast_precision_loss)]
                        let u = (k as f64 + 0.5) * inv_n;
                        let wl = spec.sample(u);
                        out.push((wl, w));
                    }
                }
                DiscreteSpacing::EqualSpacing { axis } => {
                    let (lo, hi) = spec.bounds();
                    let mut raw = Vec::with_capacity(n);
                    let mut sum_raw = 0.0;
                    #[allow(clippy::cast_precision_loss)]
                    let n_f = n as f64;
                    match axis {
                        SpacingAxis::Wavelength => {
                            let step = (hi - lo) / n_f;
                            for k in 0..n {
                                #[allow(clippy::cast_precision_loss)]
                                let wl = lo + (k as f64 + 0.5) * step;
                                let p = spec.pdf(wl);
                                raw.push((wl, p));
                                sum_raw += p;
                            }
                        }
                        SpacingAxis::Wavenumber => {
                            let nu_lo = 1.0 / hi;
                            let nu_hi = 1.0 / lo;
                            let step = (nu_hi - nu_lo) / n_f;
                            // Iterate from high wavenumber (low λ) to low
                            // wavenumber (high λ) so wavelengths stay sorted.
                            for k in (0..n).rev() {
                                #[allow(clippy::cast_precision_loss)]
                                let nu = nu_lo + (k as f64 + 0.5) * step;
                                let wl = 1.0 / nu;
                                // Jacobian |dλ/dν| = λ².
                                let p = spec.pdf(wl) * wl * wl;
                                raw.push((wl, p));
                                sum_raw += p;
                            }
                        }
                    }
                    if sum_raw > 0.0 {
                        let scale = line_weight / sum_raw;
                        for (wl, p) in raw {
                            out.push((wl, p * scale));
                        }
                    } else {
                        // Fallback if all midpoints hit zero (e.g. pathological
                        // sparse tabulated spectrum with n = 1).
                        let w = line_weight / n_f;
                        for (wl, _) in raw {
                            out.push((wl, w));
                        }
                    }
                }
            }
        }

        // Normalize for exact floating-point sum = 1.0.
        let sum: f64 = out.iter().map(|&(_, w)| w).sum();
        if sum > 0.0 {
            let inv = 1.0 / sum;
            for (_, w) in &mut out {
                *w *= inv;
            }
        }

        Ok(out)
    }

    fn resolve_counts(&self, allocation: SampleAllocation) -> Result<Vec<usize>> {
        let m = self.lines.len();
        match allocation {
            SampleAllocation::PerLine(counts) => {
                if counts.len() != m {
                    return Err(Error::InvalidParameter(format!(
                        "per-line sample count length {} does not match line count {m}",
                        counts.len()
                    )));
                }
                if counts.contains(&0) {
                    return Err(Error::InvalidParameter(
                        "every spectral line must receive at least 1 discrete sample".into(),
                    ));
                }
                Ok(counts)
            }
            SampleAllocation::Total(total) => {
                if total == 0 {
                    return Err(Error::InvalidParameter(
                        "total discrete sample count must be at least 1".into(),
                    ));
                }
                if total < m {
                    return Err(Error::InvalidParameter(format!(
                        "total discrete sample count ({total}) must be at least the number of lines ({m})"
                    )));
                }
                // Reserve 1 sample per line, then distribute the remainder
                // proportionally by normalized weight using largest-remainder.
                let extra = total - m;
                let mut counts = vec![1usize; m];
                #[allow(clippy::cast_precision_loss)]
                let extra_f = extra as f64;
                let mut remainders: Vec<(usize, f64)> = Vec::with_capacity(m);
                let mut assigned = 0usize;
                for (i, &w) in self.normalized_weights.iter().enumerate() {
                    let ideal = w * extra_f;
                    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                    let floor = ideal.floor() as usize;
                    counts[i] += floor;
                    assigned += floor;
                    remainders.push((i, ideal - ideal.floor()));
                }
                let leftover = extra - assigned;
                remainders.sort_by(|a, b| b.1.total_cmp(&a.1));
                for &(idx, _) in remainders.iter().take(leftover) {
                    counts[idx] += 1;
                }
                Ok(counts)
            }
        }
    }
}

fn check_positive(v: f64, name: &str) -> Result<()> {
    if !(v.is_finite() && v > 0.0) {
        return Err(Error::InvalidParameter(format!(
            "{name} must be positive and finite, got {v}"
        )));
    }
    Ok(())
}

/// High-accuracy `erf(x)` (max absolute error `< 1.5e-7`, Abramowitz & Stegun
/// 7.1.26, exact odd symmetry and saturation to `±1.0`).
#[inline]
fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let a = x.abs();
    if a >= 6.0 {
        return sign;
    }
    let t = 1.0 / (1.0 + 0.327_591_1 * a);
    let poly =
        t * (0.254_829_592 + t * (-0.284_496_736 + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    sign * (1.0 - poly * (-a * a).exp())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::sobol::sobol_unscrambled;

    #[test]
    fn gaussian_line_reproduces_analytic_fwhm_mean_and_variance() -> Result<()> {
        let centre = 532.0;
        let fwhm = 20.0;
        let line = SpectralLine::gaussian(centre, fwhm, 1.0)?;
        let src = SpectralSource::single(line)?;

        let peak = src.pdf(centre);
        let left_half = src.pdf(centre - 0.5 * fwhm);
        let right_half = src.pdf(centre + 0.5 * fwhm);
        assert!(
            ((left_half / peak) - 0.5).abs() < 1e-4,
            "left half-max ratio = {}",
            left_half / peak
        );
        assert!(
            ((right_half / peak) - 0.5).abs() < 1e-4,
            "right half-max ratio = {}",
            right_half / peak
        );
        assert!((src.mean_wavelength_nm() - centre).abs() < 1e-9);

        // Truncated at ±3 FWHM = ±7.064 σ, so variance matches σ² to < 1e-6.
        let sigma = fwhm * FWHM_TO_SIGMA;
        let rel_var = (src.variance_nm2() - sigma * sigma).abs() / (sigma * sigma);
        assert!(rel_var < 1e-4, "Gaussian variance relative error = {rel_var}");
        Ok(())
    }

    #[test]
    fn lorentzian_line_reproduces_analytic_fwhm_and_truncates() -> Result<()> {
        let centre = 635.0;
        let fwhm = 10.0;
        let line = SpectralLine::lorentzian(centre, fwhm, 1.0)?.cutoff(3.0)?;
        let src = SpectralSource::single(line)?;

        assert_eq!(src.bounds(), (605.0, 665.0));
        assert_eq!(src.pdf(604.9), 0.0);
        assert_eq!(src.pdf(665.1), 0.0);

        let peak = src.pdf(centre);
        let half = src.pdf(centre + 0.5 * fwhm);
        assert!(
            ((half / peak) - 0.5).abs() < 1e-4,
            "Lorentzian half-max ratio = {}",
            half / peak
        );
        assert!((src.mean_wavelength_nm() - centre).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn split_gaussian_keeps_peak_at_centre_and_is_asymmetric() -> Result<()> {
        let centre = 460.0;
        let fwhm_blue = 12.0;
        let fwhm_red = 30.0;
        let src = SpectralSource::single(SpectralLine::split_gaussian(centre, fwhm_blue, fwhm_red, 1.0)?)?;

        let peak = src.pdf(centre);
        // Peak must be strictly at centre_nm.
        for &offset in &[-5.0, -1.0, -0.2, 0.2, 1.0, 5.0] {
            assert!(
                src.pdf(centre + offset) < peak,
                "pdf at centre+{offset} ({}) >= peak ({peak})",
                src.pdf(centre + offset)
            );
        }
        // Independent half-maximum widths on blue and red sides.
        assert!(((src.pdf(centre - 0.5 * fwhm_blue) / peak) - 0.5).abs() < 1e-4);
        assert!(((src.pdf(centre + 0.5 * fwhm_red) / peak) - 0.5).abs() < 1e-4);
        // Mean is shifted toward the wider (red) side.
        assert!(src.mean_wavelength_nm() > centre + 2.0);
        Ok(())
    }

    #[test]
    fn skew_normal_reduces_to_gaussian_at_zero_and_skews_smoothly() -> Result<()> {
        let gauss = SpectralSource::single(SpectralLine::gaussian(550.0, 20.0, 1.0)?)?;
        let zero_skew = SpectralSource::single(SpectralLine::skew_normal(550.0, 20.0, 0.0, 1.0)?)?;
        for k in -20..=20 {
            let wl = 550.0 + f64::from(k) * 2.0;
            assert!((gauss.pdf(wl) - zero_skew.pdf(wl)).abs() < 1e-12);
        }

        let pos_skew = SpectralSource::single(SpectralLine::skew_normal(550.0, 20.0, 4.0, 1.0)?)?;
        let neg_skew = SpectralSource::single(SpectralLine::skew_normal(550.0, 20.0, -4.0, 1.0)?)?;
        assert!(pos_skew.mean_wavelength_nm() > 550.0 + 3.0);
        assert!(neg_skew.mean_wavelength_nm() < 550.0 - 3.0);
        // Mirror symmetry between +α and -α.
        assert!(((pos_skew.mean_wavelength_nm() - 550.0) + (neg_skew.mean_wavelength_nm() - 550.0)).abs() < 1e-6);
        Ok(())
    }

    #[test]
    fn discrete_samples_weights_sum_to_one_and_converge_to_continuous_moments() -> Result<()> {
        // Multi-line RGB LED source with mixed shapes.
        let tab = Spectrum::new(&[(610.0, 0.0), (630.0, 1.0), (650.0, 0.2), (665.0, 0.0)])?;
        let src = SpectralSource::new(vec![
            SpectralLine::split_gaussian(455.0, 14.0, 22.0, 1.0)?,
            SpectralLine::gaussian(528.0, 28.0, 2.0)?,
            SpectralLine::tabulated(tab, 1.5)?,
        ])?;

        let cont_mean = src.mean_wavelength_nm();
        let cont_var = src.variance_nm2();

        // Check all spacing rules and allocations sum to 1.0.
        for spacing in [
            DiscreteSpacing::EqualPower,
            DiscreteSpacing::EqualSpacing {
                axis: SpacingAxis::Wavelength,
            },
            DiscreteSpacing::EqualSpacing {
                axis: SpacingAxis::Wavenumber,
            },
        ] {
            let samples_total = src.discrete_samples(spacing, SampleAllocation::Total(60))?;
            assert_eq!(samples_total.len(), 60);
            let sum: f64 = samples_total.iter().map(|&(_, w)| w).sum();
            assert!((sum - 1.0).abs() < 1e-14, "spacing {spacing:?} weight sum = {sum}");

            let samples_per = src.discrete_samples(spacing, SampleAllocation::PerLine(vec![10, 20, 15]))?;
            assert_eq!(samples_per.len(), 45);
            let sum_per: f64 = samples_per.iter().map(|&(_, w)| w).sum();
            assert!((sum_per - 1.0).abs() < 1e-14);
        }

        // EqualPower mean & variance converge rapidly to the continuous density.
        let mut prev_mean_err = f64::INFINITY;
        let mut prev_var_err = f64::INFINITY;
        for &n in &[30usize, 120, 600] {
            let samples = src.discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(n))?;
            let mean: f64 = samples.iter().map(|&(wl, w)| wl * w).sum();
            let var: f64 = samples.iter().map(|&(wl, w)| (wl - mean).powi(2) * w).sum();
            let mean_err = (mean - cont_mean).abs();
            let var_err = (var - cont_var).abs() / cont_var;
            assert!(
                mean_err < prev_mean_err,
                "EqualPower mean error did not shrink at n={n}: {mean_err} vs {prev_mean_err}"
            );
            assert!(
                var_err < prev_var_err,
                "EqualPower var error did not shrink at n={n}: {var_err} vs {prev_var_err}"
            );
            prev_mean_err = mean_err;
            prev_var_err = var_err;
        }
        assert!(prev_mean_err < 1e-3, "n=600 EqualPower mean err = {prev_mean_err}");
        assert!(prev_var_err < 1e-3, "n=600 EqualPower var rel err = {prev_var_err}");

        // EqualSpacing in Wavelength and Wavenumber also converge to continuous moments.
        for axis in [SpacingAxis::Wavelength, SpacingAxis::Wavenumber] {
            let samples = src.discrete_samples(DiscreteSpacing::EqualSpacing { axis }, SampleAllocation::Total(600))?;
            let mean: f64 = samples.iter().map(|&(wl, w)| wl * w).sum();
            let var: f64 = samples.iter().map(|&(wl, w)| (wl - mean).powi(2) * w).sum();
            assert!(
                (mean - cont_mean).abs() < 1e-2,
                "EqualSpacing({axis:?}) mean {mean} vs {cont_mean}"
            );
            assert!(
                (var - cont_var).abs() / cont_var < 1e-2,
                "EqualSpacing({axis:?}) var {var} vs {cont_var}"
            );
        }

        // Continuous Sobol inverse-CDF matches continuous moments.
        const N_SOBOL: u32 = 8192;
        let mut s1 = 0.0;
        let mut s2 = 0.0;
        for i in 0..N_SOBOL {
            let wl = src.sample(sobol_unscrambled(i, 0));
            s1 += wl;
            s2 += wl * wl;
        }
        let emp_mean = s1 / f64::from(N_SOBOL);
        let emp_var = s2 / f64::from(N_SOBOL) - emp_mean * emp_mean;
        assert!((emp_mean - cont_mean).abs() < 0.05);
        assert!((emp_var - cont_var).abs() / cont_var < 1e-3);
        Ok(())
    }

    #[test]
    fn spectral_source_rejects_invalid_inputs() {
        assert!(SpectralSource::new(vec![]).is_err());
        assert!(SpectralLine::gaussian(550.0, 0.0, 1.0).is_err());
        assert!(SpectralLine::gaussian(550.0, 10.0, 0.0).is_err());
        assert!(SpectralLine::gaussian(0.0, 10.0, 1.0).is_err());
        assert!(SpectralLine::skew_normal(550.0, 10.0, f64::NAN, 1.0).is_err());
        let src = SpectralSource::single(
            SpectralLine::gaussian(550.0, 10.0, 1.0)
                .ok()
                .unwrap_or_else(|| unreachable!()),
        )
        .ok();
        if let Some(s) = src {
            assert!(
                s.discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::Total(0))
                    .is_err()
            );
            assert!(
                s.discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::PerLine(vec![0]))
                    .is_err()
            );
            assert!(
                s.discrete_samples(DiscreteSpacing::EqualPower, SampleAllocation::PerLine(vec![5, 5]))
                    .is_err()
            );
        }
    }
}
