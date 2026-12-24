//! Unified pseudo-random and Owen-scrambled Sobol point sequence helper.
//!
//! [`Sequence`] lets callers switch between pseudo-random sampling and
//! Owen-scrambled Sobol sampling using the same scramble seed and dimension
//! count. Because `taffeta-core` has no external RNG dependency, the pseudo
//! variant uses a self-contained SplitMix64-seeded xoshiro256\*\* generator
//! (identical in design to `taffeta_waveguide::rng::Rng`).

use super::sobol::{MAX_SOBOL_DIMS, SobolIter, sobol_scrambled};

/// SplitMix64 finalizer: a bijection on `u64` with full avalanche.
#[inline]
pub(crate) const fn mix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Derives an independent 64-bit seed for stream `index` under base `seed`.
#[inline]
pub(crate) const fn stream_seed(seed: u64, index: u64) -> u64 {
    mix(seed ^ mix(index.wrapping_add(0x51ED_270B_9A3E_5F11)))
}

/// Domain salt of the [`Sequence::Pseudo`] points.
///
/// `taffeta_waveguide::Rng::stream_seed` is the same formula as
/// [`stream_seed`]. Without a salt, point `i` and the roulette stream of ray `i`
/// draw the same numbers when a caller passes one seed to both.
const PSEUDO_POINT_DOMAIN: u64 = 0x5053_4555_444F_5054;

/// Minimal self-contained xoshiro256\*\* PRNG seeded via SplitMix64.
#[derive(Debug, Clone)]
struct CoreRng {
    s: [u64; 4],
}

impl CoreRng {
    #[inline]
    const fn new(seed: u64) -> Self {
        Self {
            s: [mix(seed), mix(seed ^ 1), mix(seed ^ 2), mix(seed ^ 3)],
        }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let result = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    #[inline]
    #[allow(clippy::cast_precision_loss)]
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

/// Point-sequence family for quasi-Monte Carlo and pseudo-random sampling.
///
/// Defaults to [`Sequence::Sobol`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Sequence {
    /// Pseudo-random points drawn from a SplitMix64/xoshiro256\*\* stream.
    ///
    /// Indexed points have a seed domain of their own, so one seed can serve
    /// both a source and a roulette trace.
    Pseudo,
    /// Owen-scrambled Sobol low-discrepancy points (up to [`MAX_SOBOL_DIMS`]
    /// dimensions). Stratification guarantees hold for runs of `2^m` points
    /// starting at index `0`.
    #[default]
    Sobol,
}

impl Sequence {
    /// Evaluates a single `K`-dimensional point in `[0, 1)^K` at `(index, scramble_seed)`.
    ///
    /// Both variants are stateless and index-based, so parallel evaluation is
    /// bit-identical regardless of thread count.
    ///
    /// # Panics
    /// Panics for [`Sequence::Sobol`] if `K > MAX_SOBOL_DIMS`.
    #[inline]
    #[must_use]
    pub fn point<const K: usize>(self, index: u32, scramble_seed: u64) -> [f64; K] {
        let mut out = [0.0f64; K];
        self.fill_point(index, scramble_seed, &mut out);
        out
    }

    /// Fills `out` with a point in `[0, 1)^{out.len()}` at `(index, scramble_seed)`.
    ///
    /// # Panics
    /// Panics for [`Sequence::Sobol`] if `out.len() > MAX_SOBOL_DIMS`.
    #[inline]
    pub fn fill_point(self, index: u32, scramble_seed: u64, out: &mut [f64]) {
        match self {
            Self::Pseudo => {
                let seed = scramble_seed ^ PSEUDO_POINT_DOMAIN;
                let mut rng = CoreRng::new(stream_seed(seed, u64::from(index)));
                for slot in out.iter_mut() {
                    *slot = rng.next_f64();
                }
            }
            Self::Sobol => {
                assert!(
                    out.len() <= MAX_SOBOL_DIMS,
                    "Sobol dimension {} exceeds MAX_SOBOL_DIMS ({MAX_SOBOL_DIMS})",
                    out.len()
                );
                for (d, slot) in out.iter_mut().enumerate() {
                    *slot = sobol_scrambled(index, d, scramble_seed);
                }
            }
        }
    }

    /// Returns a fast sequential iterator yielding `K`-dimensional points in
    /// `[0, 1)^K` for `scramble_seed`.
    ///
    /// For [`Sequence::Sobol`], the iterator uses Gray-code order ([`SobolIter`]),
    /// preserving the exact `2^m` point sets starting from index `0`. For
    /// [`Sequence::Pseudo`], it draws sequentially from a xoshiro256\*\* stream
    /// seeded with `scramble_seed`. That stream is not salted: it equals the
    /// stream of a single-ray trace given `scramble_seed` itself, but no stream
    /// of a batch trace, which derives one seed per ray. Do not pass one seed to
    /// both this iterator and a single-ray roulette trace.
    ///
    /// # Panics
    /// Panics for [`Sequence::Sobol`] if `K > MAX_SOBOL_DIMS`.
    #[must_use]
    pub fn iter<const K: usize>(self, scramble_seed: u64) -> SequenceIter<K> {
        let inner = match self {
            Self::Pseudo => SequenceIterInner::Pseudo(CoreRng::new(scramble_seed)),
            Self::Sobol => SequenceIterInner::Sobol(SobolIter::scrambled(scramble_seed)),
        };
        SequenceIter { inner }
    }
}

#[derive(Debug, Clone)]
enum SequenceIterInner<const K: usize> {
    Pseudo(CoreRng),
    Sobol(SobolIter<K>),
}

/// Sequential iterator returned by [`Sequence::iter`].
#[derive(Debug, Clone)]
pub struct SequenceIter<const K: usize> {
    inner: SequenceIterInner<K>,
}

impl<const K: usize> Iterator for SequenceIter<K> {
    type Item = [f64; K];

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match &mut self.inner {
            SequenceIterInner::Pseudo(rng) => {
                let mut out = [0.0f64; K];
                for slot in &mut out {
                    *slot = rng.next_f64();
                }
                Some(out)
            }
            SequenceIterInner::Sobol(iter) => iter.next(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequence_points_and_iter_lie_in_unit_hypercube() {
        for seq in [Sequence::Pseudo, Sequence::Sobol] {
            for i in 0..64u32 {
                let p = seq.point::<5>(i, 0x1234);
                for x in p {
                    assert!((0.0..1.0).contains(&x));
                }
            }
            for p in seq.iter::<5>(0x1234).take(64) {
                for x in p {
                    assert!((0.0..1.0).contains(&x));
                }
            }
        }
    }

    #[test]
    fn sequence_is_unbiased_over_scrambles_for_both_variants() {
        // Integral of f(x, y) = 4 * x * y over [0, 1)^2 is 1.0.
        const N: usize = 64;
        const SCRAMBLES: u64 = 256;
        for seq in [Sequence::Pseudo, Sequence::Sobol] {
            let mut estimates = Vec::with_capacity(SCRAMBLES as usize);
            for s in 0..SCRAMBLES {
                let seed = stream_seed(0xABCD, s);
                let sum: f64 = seq.iter::<2>(seed).take(N).map(|[x, y]| 4.0 * x * y).sum();
                estimates.push(sum / N as f64);
            }
            #[allow(clippy::cast_precision_loss)]
            let r = estimates.len() as f64;
            let mean = estimates.iter().sum::<f64>() / r;
            let var = estimates.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (r - 1.0);
            let se = (var / r).sqrt();
            let z = (mean - 1.0).abs() / se;
            assert!(z < 3.5, "{seq:?}: mean {mean:.6} vs 1.0 ({z:.2} SE, se={se:.6})");
        }
    }
}
