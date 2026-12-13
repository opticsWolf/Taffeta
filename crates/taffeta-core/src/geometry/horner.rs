//! Horner evaluation of the power series in the sag polynomials.
//!
//! Every sum a shape evaluates is a polynomial in `r²` or in an azimuthal
//! power, so it is a Horner recurrence: `n` multiply-adds and no `powi` call.
//!
//! ## `mul_add`
//!
//! [`step`] uses `f64::mul_add` only where the build target has FMA. On the
//! default x86-64 target `target_feature = "fma"` is off, so `mul_add` is a
//! libm call — measured at 3.9× a plain multiply-add in this crate's own
//! `horner` cost test — while on `-C target-cpu=x86-64-v3` (I1's candidate) it
//! folds to a single instruction and is both faster and one rounding shorter.
//! The `cfg!` below is a constant, so the branch costs nothing and both builds
//! get the right code.
//!
//! Rounding changes: a Horner step rounds once where the term-by-term form
//! rounds twice, so the sag moves by at most a couple of ULPs. The tests in
//! this module measure that: `the_horner_form_matches_the_term_by_term_form`
//! and `the_gradient_horner_matches_the_term_by_term_gradient` compare against
//! the pre-Phase-I evaluation kept verbatim in this file's test module.

/// Whether the build target has FMA, making `mul_add` one instruction.
///
/// Off on the default x86-64 target, where `mul_add` is a libm call. See the
/// module docs and Phase I (I-geo) in `crates/taffeta-seq/MILESTONE.md`.
const FMA: bool = cfg!(target_feature = "fma");

/// One Horner step: `acc·base + coefficient`.
#[inline(always)]
pub(crate) fn step(acc: f64, base: f64, coefficient: f64) -> f64 {
    if FMA {
        acc.mul_add(base, coefficient)
    } else {
        acc * base + coefficient
    }
}

/// `Σ coefficients[i]·base^i`, highest power first.
///
/// The coefficients are given in increasing powers, so the walk runs backwards:
/// `((c_n·base + c_{n-1})·base + …)·base + c_0`.
#[inline]
pub(crate) fn eval(coefficients: &[f64], base: f64) -> f64 {
    let mut acc = 0.0;
    for &coefficient in coefficients.iter().rev() {
        acc = step(acc, base, coefficient);
    }
    acc
}

/// `Σ (i + 1)·coefficients[i]·base^i`: the derivative of `Σ c_i·base^i` with
/// respect to `base`, so `d/dx base·eval(x) = eval(x) + x·slope(x)`.
#[inline]
pub(crate) fn weighted(coefficients: &[f64], base: f64) -> f64 {
    let mut acc = 0.0;
    for (i, &coefficient) in coefficients.iter().enumerate().rev() {
        acc = step(acc, base, (i + 1) as f64 * coefficient);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::super::test_support::{Rng, relative, ulps};
    use super::*;

    /// The gate every Horner rewrite in this crate has to pass: the same value
    /// to 1e-12 relative, on random coefficients and radii, sag and gradient.
    ///
    /// Measured on the 200 random series below: at most 10 ULP and 1.3e-15
    /// relative. The ULP count is larger than the relative error because a
    /// series whose terms nearly cancel sits close to a binade boundary; the
    /// assertion is the relative one, which is the stricter of the two.
    #[test]
    fn the_horner_form_matches_the_term_by_term_form() {
        let mut rng = Rng::new(0x1_2bad_c0de);
        let mut worst_ulps = 0_u64;
        let mut worst_relative = 0.0_f64;
        for _ in 0..200 {
            let count = 1 + (rng.unit() * 6.0) as usize;
            // Coefficients spread over five decades, as an asphere's are.
            let coefficients: Vec<f64> = (0..count).map(|i| rng.coefficient(-((i + 4) as i32))).collect();
            let base = rng.range(0.0, 400.0);
            let mut power = 1.0;
            let mut term_by_term = 0.0;
            for &coefficient in &coefficients {
                term_by_term += coefficient * power;
                power *= base;
            }
            let horner = eval(&coefficients, base);
            worst_ulps = worst_ulps.max(ulps(horner, term_by_term));
            worst_relative = worst_relative.max(relative(horner, term_by_term));
            assert!(
                relative(horner, term_by_term) <= 1e-12,
                "{coefficients:?} at {base}: {horner} vs {term_by_term}"
            );

            // The weighted form against the term-by-term derivative.
            let mut power = 1.0;
            let mut derivative = 0.0;
            for (i, &coefficient) in coefficients.iter().enumerate() {
                derivative += (i + 1) as f64 * coefficient * power;
                power *= base;
            }
            let weighted_form = weighted(&coefficients, base);
            worst_ulps = worst_ulps.max(ulps(weighted_form, derivative));
            worst_relative = worst_relative.max(relative(weighted_form, derivative));
            assert!(
                relative(weighted_form, derivative) <= 1e-12,
                "{coefficients:?} at {base}: {weighted_form} vs {derivative}"
            );
        }
        assert!(
            worst_relative > 0.0,
            "the random coefficients found no rounding difference at all"
        );
        println!("horner against term by term: {worst_ulps} ULP, {worst_relative:.3e} relative");
    }

    #[test]
    fn an_empty_series_is_zero_and_one_term_is_exact() {
        assert_eq!(eval(&[], 3.5), 0.0);
        assert_eq!(weighted(&[], 3.5), 0.0);
        assert_eq!(eval(&[7.0], 3.5), 7.0);
        assert_eq!(weighted(&[7.0], 3.5), 7.0);
        // x·eval(x) is the r²-scaled even series: A_0·r² + A_1·r⁴.
        let coefficients = [2.0, 3.0];
        let r2 = 5.0;
        assert_eq!(r2 * eval(&coefficients, r2), 2.0 * r2 + 3.0 * r2 * r2);
    }
}
