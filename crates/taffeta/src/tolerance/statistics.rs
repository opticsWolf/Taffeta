//! Confidence intervals of a yield and of a percentile.

use super::distribution::normal_quantile;

/// A value and the interval it lies in at the stated confidence.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    /// The estimate.
    pub value: f64,
    /// Lower end. Minus infinity when the sample is too small to give one.
    pub low: f64,
    /// Upper end. Infinity when the sample is too small to give one.
    pub high: f64,
}

/// The Wilson score interval of a share of `passed` out of `total`.
///
/// It stays inside 0 to 1, and a sample without a failure still gets a lower end
/// below 1.
#[must_use]
pub fn wilson_interval(passed: usize, total: usize, confidence: f64) -> Interval {
    if total == 0 {
        return Interval {
            value: f64::NAN,
            low: 0.0,
            high: 1.0,
        };
    }
    let n = total as f64;
    let share = passed as f64 / n;
    let z = normal_quantile(0.5 + 0.5 * confidence);
    let z2 = z * z;
    let centre = (share + 0.5 * z2 / n) / (1.0 + z2 / n);
    let half = z / (1.0 + z2 / n) * (share * (1.0 - share) / n + 0.25 * z2 / (n * n)).sqrt();
    Interval {
        value: share,
        low: if passed == 0 { 0.0 } else { (centre - half).max(0.0) },
        high: if passed == total { 1.0 } else { (centre + half).min(1.0) },
    }
}

/// A percentile of an ascending sample, with the interval its order statistics
/// give without assuming a distribution.
///
/// The interval runs from the `l`-th to the `u`-th smallest value, where the
/// binomial distribution puts at most half the allowed risk outside either.
#[must_use]
pub fn percentile_interval(sorted: &[f64], share: f64, confidence: f64) -> Interval {
    let n = sorted.len();
    if n == 0 {
        return Interval {
            value: f64::NAN,
            low: f64::NEG_INFINITY,
            high: f64::INFINITY,
        };
    }
    let share = share.clamp(0.0, 1.0);
    let rank = ((share * n as f64).ceil() as usize).clamp(1, n);
    let risk = 0.5 * (1.0 - confidence);
    let (mut lower, mut upper) = (None, None);
    let mut below = 0.0;
    // `below` is the chance that fewer than `k` values lie under the percentile.
    for k in 1..=n {
        below += binomial(n, k - 1, share);
        if below <= risk {
            lower = Some(k);
        }
        if upper.is_none() && 1.0 - below <= risk {
            upper = Some(k);
        }
    }
    Interval {
        value: sorted[rank - 1],
        low: lower.map_or(f64::NEG_INFINITY, |k| sorted[k - 1]),
        high: upper.map_or(f64::INFINITY, |k| sorted[k - 1]),
    }
}

/// The chance of exactly `k` hits in `n` tries.
fn binomial(n: usize, k: usize, share: f64) -> f64 {
    if share <= 0.0 || share >= 1.0 {
        return f64::from(u8::from(k == if share <= 0.0 { 0 } else { n }));
    }
    let k_small = k.min(n - k);
    let choose: f64 = (0..k_small).map(|i| ((n - i) as f64 / (k_small - i) as f64).ln()).sum();
    (choose + k as f64 * share.ln() + (n - k) as f64 * (-share).ln_1p()).exp()
}

/// The standard error of a mean of independent batches.
pub(crate) fn batch_standard_error(batches: &[f64]) -> f64 {
    let n = batches.len() as f64;
    let mean = batches.iter().sum::<f64>() / n;
    let square = batches.iter().map(|value| (value - mean).powi(2)).sum::<f64>();
    (square / (n - 1.0) / n).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_wilson_interval_matches_published_values() {
        // Newcombe (1998), Statistics in Medicine 17, 857, table I, method 3.
        for (passed, total, low, high) in [
            (81, 263, 0.2553, 0.3662),
            (15, 148, 0.0624, 0.1605),
            (0, 20, 0.0, 0.1611),
        ] {
            let interval = wilson_interval(passed, total, 0.95);
            assert!((interval.low - low).abs() < 5e-5, "{interval:?}");
            assert!((interval.high - high).abs() < 5e-5, "{interval:?}");
        }
        assert!(wilson_interval(64, 64, 0.95).low < 0.95);
    }

    #[test]
    fn the_median_interval_uses_the_tabulated_ranks() {
        // For n = 20 the 95 % interval of the median is the 6th to the 15th value.
        let sample: Vec<f64> = (1..=20).map(f64::from).collect();
        let interval = percentile_interval(&sample, 0.5, 0.95);
        assert_eq!((interval.low, interval.value, interval.high), (6.0, 10.0, 15.0));
    }

    #[test]
    fn a_small_sample_gives_a_high_percentile_no_upper_end() {
        let sample: Vec<f64> = (1..=20).map(f64::from).collect();
        let interval = percentile_interval(&sample, 0.98, 0.95);
        assert_eq!(interval.high, f64::INFINITY);
        assert!(interval.low.is_finite());
    }
}
