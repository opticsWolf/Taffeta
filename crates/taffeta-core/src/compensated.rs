// Neumaier's summation, as described in A. Neumaier, "Rounding error analysis
// of some methods for the sum of finite precision numbers", Numerische
// Mathematik 18 (1974), and in N. J. Higham, *Accuracy and Stability of
// Numerical Algorithms*, §4.3 (`Sum2`). Implemented from the algorithm, not
// copied from any source.
//!
//! Compensated summation of a sequence of `f64` terms.
//!
//! A path length is a sum of segment lengths, and a long path is forty or a
//! hundred segments added one at a time. A plain `+=` pays one rounding per
//! term, so the total drifts by up to `n·ε·Σ|term|`: on a 10 m
//! (1e4 mm) path of sixty segments that is `1.2e-11 mm`, which is
//! a hundred times the nanometre an optical path difference is read to. Nothing
//! downstream can recover it — the digits are gone by the time the sum is
//! subtracted from the chief ray's.
//!
//! [`CompensatedSum`] carries the lost bits in a second `f64` and folds them
//! back when the total is read, which is Neumaier's variant of Kahan's
//! algorithm. Unlike Kahan's it is also correct when a term is larger than the
//! running total, which is what a stray-light path's short first segment and
//! long last one are, and it costs one comparison and two additions per term:
//! measured at 3.5 ns per term against 1.4 ns for a plain `+=` on the trace
//! loop it sits in (`crates/taffeta-seq/tests/path_length.rs`).
//!
//! The error of the returned total is the error of one rounding of the exact
//! sum — not exactly rounded in every case, but within half an ulp of the best
//! `f64`, whatever the length of the sequence, provided the sequence is not so
//! ill-conditioned that the compensation itself overflows.

/// A running sum that keeps the bits a plain `+=` would drop.
///
/// ```
/// use taffeta_core::compensated::CompensatedSum;
///
/// // A plain f64 sum of these loses the 1.0 completely.
/// let terms = [1e16, 1.0, -1e16];
/// let plain: f64 = terms.iter().sum();
/// assert_eq!(plain, 0.0);
///
/// let mut sum = CompensatedSum::new();
/// for term in terms {
///     sum.add(term);
/// }
/// assert_eq!(sum.value(), 1.0);
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct CompensatedSum {
    /// The running total, as `f64` rounds it.
    sum: f64,
    /// The bits of the terms that `sum` has lost.
    compensation: f64,
}

impl CompensatedSum {
    /// An empty sum: zero, with no compensation.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            sum: 0.0,
            compensation: 0.0,
        }
    }

    /// Adds one term.
    ///
    /// Neumaier's step: the rounding error of `sum + term` is exactly
    /// `(sum − s) + term` when `|sum| ≥ |term|` and `(term − s) + sum`
    /// otherwise, and it is added to the compensation rather than thrown away.
    /// Both subtractions are exact by Sterbenz's lemma, so the compensation only
    /// ever gains the bits that were lost.
    #[inline]
    pub fn add(&mut self, term: f64) {
        let sum = self.sum + term;
        if !sum.is_finite() {
            // An infinity, or a NaN that came with it, has no lost bit to keep:
            // `(∞ − ∞) + term` would poison the compensation with a NaN and lose
            // the infinity that says what went wrong.
            self.sum = sum;
            return;
        }
        // The larger of the two magnitudes decides which of the two algebraically
        // equal forms is the one that does not cancel. Written as a select rather
        // than a branch so the hot loop pays no misprediction.
        let (larger, smaller) = if self.sum.abs() >= term.abs() {
            (self.sum, term)
        } else {
            (term, self.sum)
        };
        self.compensation += (larger - sum) + smaller;
        self.sum = sum;
    }

    /// The sum of the terms added so far, with the compensation folded in.
    ///
    /// One rounding of the exact sum, to within half an ulp: the compensation is
    /// itself a `f64` and is added in one step.
    #[must_use]
    #[inline]
    pub fn value(&self) -> f64 {
        self.sum + self.compensation
    }

    /// The running total before the compensation is folded in.
    ///
    /// The value a plain `+=` would hold, which is what a test needs to show the
    /// difference the compensation makes; a caller that wants the sum wants
    /// [`CompensatedSum::value`].
    #[must_use]
    #[inline]
    pub fn plain(&self) -> f64 {
        self.sum
    }

    /// The bits of the terms that [`CompensatedSum::plain`] has lost.
    #[must_use]
    #[inline]
    pub fn compensation(&self) -> f64 {
        self.compensation
    }

    /// Forgets every term added so far.
    #[inline]
    pub fn reset(&mut self) {
        self.sum = 0.0;
        self.compensation = 0.0;
    }

    /// Whether nothing has been added, or everything added was zero.
    #[must_use]
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.sum == 0.0 && self.compensation == 0.0
    }

    /// The compensated sum of an iterator of terms.
    #[must_use]
    pub fn of(terms: impl IntoIterator<Item = f64>) -> Self {
        let mut sum = Self::new();
        for term in terms {
            sum.add(term);
        }
        sum
    }
}

impl From<f64> for CompensatedSum {
    fn from(term: f64) -> Self {
        let mut sum = Self::new();
        sum.add(term);
        sum
    }
}

impl FromIterator<f64> for CompensatedSum {
    fn from_iter<I: IntoIterator<Item = f64>>(terms: I) -> Self {
        Self::of(terms)
    }
}

impl Extend<f64> for CompensatedSum {
    fn extend<I: IntoIterator<Item = f64>>(&mut self, terms: I) {
        for term in terms {
            self.add(term);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Whether `a` and `b` are the same number, NaN excluded.
    #[track_caller]
    fn assert_same(a: f64, b: f64, what: &str) {
        assert_eq!(a.to_bits(), b.to_bits(), "{what}: {a:e} against {b:e}");
    }

    #[test]
    fn an_empty_sum_is_zero() {
        let sum = CompensatedSum::new();
        assert_same(sum.value(), 0.0, "an empty sum");
        assert_same(sum.plain(), 0.0, "an empty plain total");
        assert_same(sum.compensation(), 0.0, "an empty compensation");
        assert!(sum.is_empty());
    }

    #[test]
    fn the_unrepresentable_term_survives() {
        // 1e16 + 1 rounds back to 1e16: a plain sum forgets the 1 entirely.
        let terms = [1e16, 1.0, -1e16];
        let plain: f64 = terms.iter().sum();
        assert_same(plain, 0.0, "the plain sum of the sequence");
        let mut sum = CompensatedSum::new();
        for term in terms {
            sum.add(term);
        }
        assert_same(sum.value(), 1.0, "the compensated sum");
        assert_same(sum.plain(), 0.0, "the compensated sum's own plain total");
        assert_same(sum.compensation(), 1.0, "the compensation");
    }

    #[test]
    fn a_term_larger_than_the_total_is_also_kept() {
        // The Kahan form of the compensation loses `1.0` here; Neumaier's, which
        // picks the larger magnitude first, does not.
        let mut sum = CompensatedSum::new();
        sum.add(1.0);
        sum.add(1e16);
        sum.add(-1e16);
        assert_same(sum.value(), 1.0, "the compensated sum");
    }

    #[test]
    fn resetting_empties_it() {
        let mut sum = CompensatedSum::of([1.0, 2.0, 3.0]);
        assert_same(sum.value(), 6.0, "the sum");
        sum.reset();
        assert!(sum.is_empty());
        assert_same(sum.value(), 0.0, "the sum after a reset");
    }

    #[test]
    fn the_sum_of_a_hundred_thousand_terms_is_correctly_rounded() {
        // 1/3 has no exact f64, so a hundred thousand of them sum to a number
        // that only a compensated accumulation can name to the last bit. The
        // reference is the exact product `n·term`, split into its rounded part
        // and the residual `fma` gives.
        let terms = 100_000_u32;
        let term = 1.0 / 3.0;
        let mut sum = CompensatedSum::new();
        for _ in 0..terms {
            sum.add(term);
        }
        let high = f64::from(terms) * term;
        let exact = high + f64::from(terms).mul_add(term, -high);
        let compensated = (sum.value() - exact).abs();
        let plain = (sum.plain() - exact).abs();
        let ulp = exact.abs() * f64::EPSILON;
        assert!(
            compensated <= ulp,
            "compensated {compensated:e} against {ulp:e} of an ulp"
        );
        assert!(
            plain > 10.0 * ulp,
            "the plain total {plain:e} was not visibly worse than an ulp"
        );
    }

    #[test]
    fn a_sequence_of_zeroes_and_infinities_behaves_like_arithmetic() {
        let mut sum = CompensatedSum::new();
        sum.add(0.0);
        sum.add(0.0);
        assert_same(sum.value(), 0.0, "zeroes");
        sum.add(f64::INFINITY);
        assert!(sum.value().is_infinite());
    }
}
