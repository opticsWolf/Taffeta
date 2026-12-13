//! Stratification-preserving, zero-rejection domain maps from `[0, 1)^k`.
//!
//! Every map in this module is continuous (piecewise smooth) with constant or
//! analytically known Jacobian and uses no rejection sampling, so low-discrepancy
//! stratification of `[0, 1)^k` is preserved on the target optical domain.

use crate::error::{Error, Result};
use crate::types::Vec3;

/// Shirley–Chiu concentric disk mapping from `[0, 1)^2` onto the unit disk
/// `x² + y² <= 1`.
///
/// The Jacobian determinant is constant (`π`), so a uniform distribution on
/// `[0, 1)^2` maps to a uniform area distribution on the unit disk without
/// rejection or polar pinching near the origin.
#[inline]
#[must_use]
pub fn concentric_disk(u1: f64, u2: f64) -> (f64, f64) {
    let a = 2.0 * u1 - 1.0;
    let b = 2.0 * u2 - 1.0;
    if a == 0.0 && b == 0.0 {
        return (0.0, 0.0);
    }
    let (r, phi) = if a.abs() > b.abs() {
        (a, core::f64::consts::FRAC_PI_4 * (b / a))
    } else {
        (b, core::f64::consts::FRAC_PI_2 - core::f64::consts::FRAC_PI_4 * (a / b))
    };
    let (sin, cos) = phi.sin_cos();
    (r * cos, r * sin)
}

/// Uniform area-preserving map from `[0, 1)^2` onto the centred rectangle
/// `[-half_x, half_x) × [-half_y, half_y)`.
#[inline]
#[must_use]
pub fn rectangle(u1: f64, u2: f64, half_x: f64, half_y: f64) -> (f64, f64) {
    ((2.0 * u1 - 1.0) * half_x, (2.0 * u2 - 1.0) * half_y)
}

/// Maps `[0, 1)^2` onto a circular cone of field angles around `+z`, returning
/// a unit direction vector `(l, m, n)` with `n >= 0`.
///
/// # Convention
///
/// `half_angle_rad` is the cone's half-angle `θ_max` in radians (`0 <= θ_max <= π/2`;
/// values outside `[0, π/2]` are clamped). The map sends `(u1, u2)` through
/// [`concentric_disk`] onto the disk of transverse direction cosines
///
/// ```text
/// l² + m² <= sin²(θ_max),    n = sqrt(1 - l² - m²).
/// ```
///
/// Because `dl dm = cos(θ) dΩ`, a uniform distribution on `[0, 1)^2` produces a
/// **uniform distribution in projected solid angle (constant étendue / Lambertian
/// weighting)** across the cone, with `sin²(θ) = l² + m²` uniform on
/// `[0, sin²(θ_max)]`.
#[inline]
#[must_use]
pub fn field_cone(u1: f64, u2: f64, half_angle_rad: f64) -> Vec3 {
    let clamped = half_angle_rad.clamp(0.0, core::f64::consts::FRAC_PI_2);
    if clamped == 0.0 {
        return Vec3::new(0.0, 0.0, 1.0);
    }
    let rho_max = clamped.sin();
    let (dx, dy) = concentric_disk(u1, u2);
    let l = dx * rho_max;
    let m = dy * rho_max;
    let n = (1.0 - l * l - m * m).max(0.0).sqrt();
    Vec3::new(l, m, n)
}

/// Uniform map from `[0, 1)` onto the wavelength interval `[min_nm, max_nm)`.
#[inline]
#[must_use]
pub fn wavelength_band(u: f64, min_nm: f64, max_nm: f64) -> f64 {
    min_nm + u * (max_nm - min_nm)
}

/// Tabulated optical spectrum sampled through a piecewise-linear inverse CDF.
///
/// Given sorted `(wavelength_nm, weight)` pairs, the probability density
/// function is piecewise linear between consecutive knots and normalized to
/// unit integral. [`Spectrum::sample`] inverts the exact piecewise-quadratic
/// CDF in `O(log n)` time with no rejection, preserving 1-D stratification of
/// low-discrepancy inputs.
#[derive(Debug, Clone, PartialEq)]
pub struct Spectrum {
    wavelengths: Vec<f64>,
    weights: Vec<f64>,
    cdf: Vec<f64>,
    total_area: f64,
}

impl Spectrum {
    /// Builds a normalized piecewise-linear spectrum from `(wavelength_nm, weight)`
    /// samples.
    ///
    /// # Errors
    /// Returns [`Error::InvalidParameter`] if:
    /// - fewer than two samples are provided;
    /// - any wavelength or weight is non-finite;
    /// - wavelengths are not strictly increasing;
    /// - any weight is negative;
    /// - the piecewise-linear integral is not strictly positive.
    pub fn new(samples: &[(f64, f64)]) -> Result<Self> {
        if samples.len() < 2 {
            return Err(Error::InvalidParameter(
                "spectrum requires at least two (wavelength, weight) samples".into(),
            ));
        }
        let mut wavelengths = Vec::with_capacity(samples.len());
        let mut weights = Vec::with_capacity(samples.len());
        for (i, &(wl, w)) in samples.iter().enumerate() {
            if !wl.is_finite() || !w.is_finite() {
                return Err(Error::InvalidParameter(format!(
                    "non-finite spectrum sample at index {i}: ({wl}, {w})"
                )));
            }
            if w < 0.0 {
                return Err(Error::InvalidParameter(format!(
                    "negative spectrum weight at index {i}: {w}"
                )));
            }
            if i > 0 && wl <= wavelengths[i - 1] {
                return Err(Error::InvalidParameter(format!(
                    "spectrum wavelengths must be strictly increasing: {} <= {}",
                    wl,
                    wavelengths[i - 1]
                )));
            }
            wavelengths.push(wl);
            weights.push(w);
        }

        let mut cdf = Vec::with_capacity(samples.len());
        cdf.push(0.0);
        let mut accum = 0.0;
        for i in 0..(samples.len() - 1) {
            let area = 0.5 * (weights[i] + weights[i + 1]) * (wavelengths[i + 1] - wavelengths[i]);
            accum += area;
            cdf.push(accum);
        }
        if !(accum > 0.0 && accum.is_finite()) {
            return Err(Error::InvalidParameter(
                "spectrum total weight integral must be strictly positive".into(),
            ));
        }
        for c in &mut cdf {
            *c /= accum;
        }
        if let Some(last) = cdf.last_mut() {
            *last = 1.0;
        }

        Ok(Self {
            wavelengths,
            weights,
            cdf,
            total_area: accum,
        })
    }

    /// Wavelength support `(min_nm, max_nm)` of the spectrum.
    #[must_use]
    pub fn bounds(&self) -> (f64, f64) {
        (self.wavelengths[0], self.wavelengths[self.wavelengths.len() - 1])
    }

    /// Knot wavelengths in nm (strictly increasing).
    #[must_use]
    pub fn wavelengths(&self) -> &[f64] {
        &self.wavelengths
    }

    /// Unnormalized knot weights corresponding to [`Spectrum::wavelengths`].
    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Normalized piecewise-linear probability density (in `nm⁻¹`) at `wavelength_nm`.
    ///
    /// Returns `0.0` outside `[min_nm, max_nm]`.
    #[must_use]
    pub fn pdf(&self, wavelength_nm: f64) -> f64 {
        let last = self.wavelengths.len() - 1;
        if wavelength_nm < self.wavelengths[0] || wavelength_nm > self.wavelengths[last] {
            return 0.0;
        }
        if wavelength_nm == self.wavelengths[last] {
            return self.weights[last] / self.total_area;
        }
        let seg = self
            .wavelengths
            .partition_point(|&wl| wl <= wavelength_nm)
            .saturating_sub(1);
        let seg = seg.min(last - 1);
        let t = (wavelength_nm - self.wavelengths[seg]) / (self.wavelengths[seg + 1] - self.wavelengths[seg]);
        let w = self.weights[seg] + t * (self.weights[seg + 1] - self.weights[seg]);
        w / self.total_area
    }

    /// Evaluates the exact inverse CDF at `u` in `[0, 1)`, returning a
    /// wavelength in nm.
    ///
    /// Values of `u` outside `[0, 1)` are clamped to `[0, 1]`.
    #[must_use]
    pub fn sample(&self, u: f64) -> f64 {
        let u = u.clamp(0.0, 1.0);
        let last_seg = self.wavelengths.len() - 2;
        // Find the first segment with cdf[seg + 1] > u, skipping zero-area segments.
        let seg = self.cdf.partition_point(|&c| c <= u).saturating_sub(1).min(last_seg);

        let c0 = self.cdf[seg];
        let c1 = self.cdf[seg + 1];
        let dc = c1 - c0;
        if dc <= 0.0 {
            return self.wavelengths[seg];
        }
        let t = ((u - c0) / dc).clamp(0.0, 1.0);
        let w0 = self.weights[seg];
        let w1 = self.weights[seg + 1];

        // Solve 0.5 * (w1 - w0) * s^2 + w0 * s - 0.5 * t * (w0 + w1) = 0 in [0, 1]
        // via the cancellation-free form s = t * (w0 + w1) / (w0 + sqrt((1 - t) w0^2 + t w1^2)).
        let s = if t == 0.0 {
            0.0
        } else {
            let disc = ((1.0 - t) * w0 * w0 + t * w1 * w1).max(0.0).sqrt();
            (t * (w0 + w1) / (w0 + disc)).clamp(0.0, 1.0)
        };
        self.wavelengths[seg] + s * (self.wavelengths[seg + 1] - self.wavelengths[seg])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::sobol::sobol_unscrambled;

    #[test]
    fn concentric_disk_is_area_preserving() {
        // Check radial and angular uniformity using 2^14 = 16384 unscrambled Sobol points.
        const N: u32 = 16_384;
        const R_BINS: usize = 8;
        const A_BINS: usize = 8;
        let mut r_counts = [0usize; R_BINS];
        let mut a_counts = [0usize; A_BINS];

        for i in 0..N {
            let u1 = sobol_unscrambled(i, 0);
            let u2 = sobol_unscrambled(i, 1);
            let (x, y) = concentric_disk(u1, u2);
            let r2 = x * x + y * y;
            assert!(r2 <= 1.0 + 1e-15, "point ({x}, {y}) outside unit disk: r^2={r2}");

            // For uniform area on unit disk, r^2 is uniform on [0, 1].
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let rb = ((r2 * R_BINS as f64).floor() as usize).min(R_BINS - 1);
            r_counts[rb] += 1;

            if r2 > 0.0 {
                let mut angle = y.atan2(x);
                if angle < 0.0 {
                    angle += core::f64::consts::TAU;
                }
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let ab = ((angle / core::f64::consts::TAU * A_BINS as f64).floor() as usize).min(A_BINS - 1);
                a_counts[ab] += 1;
            }
        }

        let expected = f64::from(N) / R_BINS as f64;
        for (b, &c) in r_counts.iter().enumerate() {
            let rel = (c as f64 - expected).abs() / expected;
            assert!(
                rel < 0.02,
                "disk radial bin {b} count {c} vs expected {expected:.1} ({rel:.3})"
            );
        }
        for (b, &c) in a_counts.iter().enumerate() {
            let rel = (c as f64 - expected).abs() / expected;
            assert!(
                rel < 0.02,
                "disk angular bin {b} count {c} vs expected {expected:.1} ({rel:.3})"
            );
        }
    }

    #[test]
    fn rectangle_is_area_preserving() {
        const N: u32 = 4096;
        const BINS: usize = 8;
        let (hx, hy) = (3.5, 2.0);
        let mut grid = [0usize; BINS * BINS];

        for i in 0..N {
            let (x, y) = rectangle(sobol_unscrambled(i, 0), sobol_unscrambled(i, 1), hx, hy);
            assert!(x >= -hx && x < hx, "x={x} out of [-{hx}, {hx})");
            assert!(y >= -hy && y < hy, "y={y} out of [-{hy}, {hy})");
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let ix = (((x + hx) / (2.0 * hx)) * BINS as f64).floor() as usize;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let iy = (((y + hy) / (2.0 * hy)) * BINS as f64).floor() as usize;
            grid[ix.min(BINS - 1) * BINS + iy.min(BINS - 1)] += 1;
        }

        let expected = (N as usize) / (BINS * BINS);
        // 2-D Sobol (0, 12, 2)-net puts the exact expected count in every 8x8 dyadic cell!
        for (idx, &c) in grid.iter().enumerate() {
            assert_eq!(c, expected, "rectangle cell {idx}: got {c}, expected {expected}");
        }
    }

    #[test]
    fn field_cone_is_uniform_in_direction_cosines() {
        const N: u32 = 16_384;
        const BINS: usize = 8;
        let half_angle = 25.0_f64.to_radians();
        let sin_max = half_angle.sin();
        let sin2_max = sin_max * sin_max;
        let mut counts = [0usize; BINS];

        for i in 0..N {
            let d = field_cone(sobol_unscrambled(i, 0), sobol_unscrambled(i, 1), half_angle);
            assert!((d.norm() - 1.0).abs() < 1e-14, "non-unit cone dir: {}", d.norm());
            assert!(d.z >= 0.0);
            let rho2 = d.x * d.x + d.y * d.y;
            assert!(
                rho2 <= sin2_max + 1e-14,
                "rho^2={rho2} exceeds sin^2(half_angle)={sin2_max}"
            );
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let b = ((rho2 / sin2_max) * BINS as f64).floor() as usize;
            counts[b.min(BINS - 1)] += 1;
        }

        let expected = f64::from(N) / BINS as f64;
        for (b, &c) in counts.iter().enumerate() {
            let rel = (c as f64 - expected).abs() / expected;
            assert!(rel < 0.02, "cone rho^2 bin {b} count {c} vs expected {expected:.1}");
        }
        assert_eq!(field_cone(0.3, 0.7, 0.0), Vec3::new(0.0, 0.0, 1.0));
    }

    #[test]
    fn wavelength_band_is_uniform() {
        const N: u32 = 1024;
        const BINS: usize = 16;
        let (lo, hi) = (450.0, 650.0);
        let mut counts = [0usize; BINS];
        for i in 0..N {
            let wl = wavelength_band(sobol_unscrambled(i, 0), lo, hi);
            assert!(wl >= lo && wl < hi);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let b = (((wl - lo) / (hi - lo)) * BINS as f64).floor() as usize;
            counts[b.min(BINS - 1)] += 1;
        }
        let expected = (N as usize) / BINS;
        for (b, &c) in counts.iter().enumerate() {
            assert_eq!(c, expected, "wavelength bin {b}: got {c}, expected {expected}");
        }
    }

    #[test]
    fn spectrum_inverse_cdf_reproduces_tabulated_density() -> Result<()> {
        // Asymmetric, multi-segment spectrum with a zero endpoint and flat plateau.
        let table = [
            (450.0, 0.0),
            (500.0, 2.0),
            (550.0, 2.0),
            (600.0, 0.5),
            (650.0, 1.5),
            (700.0, 0.0),
        ];
        let spec = Spectrum::new(&table)?;
        assert_eq!(spec.bounds(), (450.0, 700.0));
        assert_eq!(spec.pdf(449.9), 0.0);
        assert_eq!(spec.pdf(700.1), 0.0);

        // Histogram of 2^15 = 32768 Sobol samples over 25 bins (10 nm each)
        // must match the exact integral of `spec.pdf` over each bin.
        const N: u32 = 32_768;
        const BINS: usize = 25;
        let (lo, hi) = spec.bounds();
        let width = (hi - lo) / BINS as f64;
        let mut counts = [0usize; BINS];

        for i in 0..N {
            let wl = spec.sample(sobol_unscrambled(i, 0));
            assert!(wl >= lo && wl <= hi, "wl={wl} out of [{lo}, {hi}]");
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let b = (((wl - lo) / width).floor() as usize).min(BINS - 1);
            counts[b] += 1;
        }

        for (b, &count) in counts.iter().enumerate() {
            let a = lo + b as f64 * width;
            let c = a + width;
            // Exact integral of piecewise-linear pdf over [a, c] (each bin lies within one segment).
            let exact_prob = 0.5 * (spec.pdf(a) + spec.pdf(c)) * width;
            let emp_prob = count as f64 / f64::from(N);
            assert!(
                (emp_prob - exact_prob).abs() < 2e-4,
                "spectrum bin {b} [{a}, {c}]: empirical {emp_prob:.6} vs exact {exact_prob:.6}"
            );
        }
        Ok(())
    }

    #[test]
    fn spectrum_rejects_invalid_tables() {
        assert!(Spectrum::new(&[(500.0, 1.0)]).is_err());
        assert!(Spectrum::new(&[(500.0, 1.0), (500.0, 1.0)]).is_err());
        assert!(Spectrum::new(&[(550.0, 1.0), (500.0, 1.0)]).is_err());
        assert!(Spectrum::new(&[(500.0, -1.0), (550.0, 2.0)]).is_err());
        assert!(Spectrum::new(&[(500.0, 0.0), (550.0, 0.0)]).is_err());
        assert!(Spectrum::new(&[(500.0, f64::NAN), (550.0, 1.0)]).is_err());
    }
}
