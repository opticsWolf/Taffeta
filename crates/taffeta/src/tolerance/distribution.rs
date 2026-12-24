//! How a tolerance limit becomes a random value.
//!
//! Every distribution is defined on `[-1, 1]`, where `±1` are the two limits of
//! the callout, and is sampled through its inverse CDF. One uniform number in
//! gives one value out, so a Sobol point keeps its stratification.

use crate::{Error, Result};

/// The largest number of standard deviations a limit may stand for.
const MAX_SIGMAS: f64 = 8.0;

/// The distribution of one tolerance between its limits.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Distribution {
    /// A normal distribution cut off at the limits, which lie `sigmas` standard
    /// deviations from the centre.
    TruncatedNormal {
        /// Standard deviations between the centre and a limit.
        sigmas: f64,
    },
    /// Every value between the limits is equally likely.
    Uniform,
    /// A density proportional to `1 − x²`, which falls to zero at the limits.
    Parabolic,
}

impl Default for Distribution {
    /// A truncated normal with the limits at 2σ.
    fn default() -> Self {
        Self::TruncatedNormal { sigmas: 2.0 }
    }
}

impl Distribution {
    /// Refuses a truncated normal whose `sigmas` cannot be sampled.
    pub(crate) fn check(self) -> Result<()> {
        match self {
            Self::TruncatedNormal { sigmas } if !(sigmas > 0.0 && sigmas <= MAX_SIGMAS) => {
                Err(Error::InvalidParameter(format!(
                    "a truncated normal needs its limits at more than 0 and at most {MAX_SIGMAS} standard \
                     deviations, got {sigmas}"
                )))
            }
            _ => Ok(()),
        }
    }

    /// The value in `[-1, 1]` below which the fraction `u` of all draws lies.
    #[must_use]
    pub fn quantile(self, u: f64) -> f64 {
        let u = u.clamp(0.0, 1.0);
        let value = match self {
            Self::Uniform => 2.0 * u - 1.0,
            Self::Parabolic => 2.0 * ((2.0 * u - 1.0).asin() / 3.0).sin(),
            Self::TruncatedNormal { sigmas } => {
                // Work in the upper half so the two halves mirror each other exactly.
                let offset = u - 0.5;
                let half = offset.abs() * (2.0 * normal_cdf(sigmas) - 1.0);
                (normal_quantile(0.5 + half) / sigmas).copysign(offset)
            }
        };
        value.clamp(-1.0, 1.0)
    }

    /// The standard deviation, as a fraction of the limit.
    #[must_use]
    pub fn std_dev(self) -> f64 {
        match self {
            Self::Uniform => 1.0 / 3.0_f64.sqrt(),
            Self::Parabolic => 1.0 / 5.0_f64.sqrt(),
            Self::TruncatedNormal { sigmas } => {
                let inside = 2.0 * normal_cdf(sigmas) - 1.0;
                (1.0 - 2.0 * sigmas * normal_pdf(sigmas) / inside).max(0.0).sqrt() / sigmas
            }
        }
    }
}

fn normal_pdf(x: f64) -> f64 {
    (-0.5 * x * x).exp() / std::f64::consts::TAU.sqrt()
}

/// The standard normal CDF from its everywhere-convergent series.
pub(crate) fn normal_cdf(x: f64) -> f64 {
    let mut term = x;
    let mut sum = x;
    let mut n = 1.0;
    while term.abs() > 1e-17 * sum.abs() {
        n += 2.0;
        term *= x * x / n;
        sum += term;
    }
    0.5 + sum * normal_pdf(x)
}

/// The standard normal quantile: Acklam's rational approximation, then one
/// Halley step in the region where the CDF series resolves it.
pub(crate) fn normal_quantile(p: f64) -> f64 {
    const A: [f64; 6] = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-3,
        -3.223_964_580_411_365e-1,
        -2.400_758_277_161_838,
        -2.549_732_539_343_734,
        4.374_664_141_464_968,
        2.938_163_982_698_783,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-3,
        3.224_671_290_700_398e-1,
        2.445_134_137_142_996,
        3.754_408_661_907_416,
    ];
    let horner = |coefficients: &[f64], x: f64| coefficients.iter().fold(0.0, |sum, c| sum * x + c);
    let p = p.clamp(1e-15, 1.0 - 1e-15);
    let tail = p.min(1.0 - p);
    let x = if tail < 0.024_25 {
        let q = (-2.0 * tail.ln()).sqrt();
        let lower = horner(&C, q) / (horner(&D, q) * q + 1.0);
        if p < 0.5 { lower } else { -lower }
    } else {
        let q = p - 0.5;
        let r = q * q;
        horner(&A, r) * q / (horner(&B, r) * r + 1.0)
    };
    if tail < 1e-9 {
        return x;
    }
    let error = (normal_cdf(x) - p) / normal_pdf(x);
    x - error / (1.0 + 0.5 * x * error)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_normal_quantile_inverts_the_cdf() {
        for (p, x) in [
            (0.975, 1.959_963_984_540_054),
            (0.99, 2.326_347_874_040_841),
            (0.5, 0.0),
        ] {
            assert!((normal_quantile(p) - x).abs() < 1e-12, "{p}: {}", normal_quantile(p));
            assert!((normal_quantile(1.0 - p) + x).abs() < 1e-12);
        }
    }

    #[test]
    fn every_distribution_spans_its_limits_and_has_its_stated_spread() {
        for distribution in [
            Distribution::default(),
            Distribution::TruncatedNormal { sigmas: 3.0 },
            Distribution::Uniform,
            Distribution::Parabolic,
        ] {
            assert!((distribution.quantile(0.0) + 1.0).abs() < 1e-9, "{distribution:?}");
            assert!((distribution.quantile(1.0) - 1.0).abs() < 1e-9, "{distribution:?}");
            assert_eq!(distribution.quantile(0.5), 0.0);
            let n = 20_000;
            let variance = (0..n)
                .map(|i| distribution.quantile((f64::from(i) + 0.5) / f64::from(n)).powi(2))
                .sum::<f64>()
                / f64::from(n);
            assert!(
                (variance.sqrt() - distribution.std_dev()).abs() < 1e-6,
                "{distribution:?}: {} against {}",
                variance.sqrt(),
                distribution.std_dev()
            );
        }
    }

    #[test]
    fn a_limit_at_no_or_too_many_sigmas_is_refused() {
        for sigmas in [0.0, -1.0, 9.0, f64::NAN] {
            assert!(Distribution::TruncatedNormal { sigmas }.check().is_err(), "{sigmas}");
        }
    }
}
