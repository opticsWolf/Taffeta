// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/rng.rs (MIT OR Apache-2.0).
//! Deterministic pseudo-random numbers for the roulette mode.
//!
//! xoshiro256\*\* seeded through SplitMix64, the generator the collected
//! non-sequential tracer uses. The module has no dependency: `rand` is not in
//! the dependency set, and a wave of 64-bit integer operations is a few
//! nanoseconds per draw, which the tracer's geometry dominates anyway.
//!
//! Every input ray of a batch gets its own stream through
//! [`Rng::stream_seed`], so the result of a batch depends on the seed and the
//! ray index only, never on scheduling or thread count.

/// SplitMix64 finalizer: a bijection on `u64` with good avalanche.
#[inline]
const fn mix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// xoshiro256\*\* pseudo-random generator.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Rng {
    /// State.
    s: [u64; 4],
}

impl Rng {
    /// A generator seeded from any `u64` through SplitMix64.
    #[must_use]
    pub const fn new(seed: u64) -> Self {
        // SplitMix64 at four consecutive offsets; `mix` is const, so this is
        // an ordinary array literal.
        Self {
            s: [mix(seed), mix(seed ^ 1), mix(seed ^ 2), mix(seed ^ 3)],
        }
    }

    /// A seed for the stream of input ray `index` in a batch seeded with
    /// `seed`, decorrelated across indices and seeds.
    #[must_use]
    pub const fn stream_seed(seed: u64, index: u64) -> u64 {
        mix(seed ^ mix(index.wrapping_add(0x51ED_270B_9A3E_5F11)))
    }

    /// A deterministic, decorrelated stream seed for copy `copy` of outgoing
    /// `branch` at splitting `event` from a parent ray carrying `parent_seed`.
    ///
    /// Because every split copy derives its own stream purely from its parent's
    /// sample id and the local `(event, branch, copy)` coordinates, traces with
    /// splitting stay bit-identical for a given seed and any thread count.
    #[must_use]
    pub const fn split_seed(parent_seed: u64, event: u64, branch: u64, copy: u64) -> u64 {
        let a = mix(parent_seed ^ mix(event.wrapping_add(0x2545_F491_4F6C_DD1D)));
        let b = mix(branch.wrapping_add(0x9E37_79B9_7F4A_7C15));
        let c = mix(copy.wrapping_add(0xBF58_476D_1CE4_E5B9));
        mix(a ^ b ^ c.rotate_left(29))
    }

    /// Next raw 64-bit value.
    pub fn next_u64(&mut self) -> u64 {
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

    /// Uniform on `[0, 1)`, using the 53 bits a `f64` mantissa holds.
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reproducible_and_seed_sensitive() {
        let mut a = Rng::new(42);
        let mut b = Rng::new(42);
        for _ in 0..64 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
        let mut c = Rng::new(43);
        assert_ne!(Rng::new(42).next_u64(), c.next_u64());
    }

    #[test]
    fn uniform_on_unit_interval() {
        let mut rng = Rng::new(7);
        let n = 200_000;
        let mut sum = 0.0;
        let mut sum2 = 0.0;
        for _ in 0..n {
            let v = rng.next_f64();
            assert!((0.0..1.0).contains(&v));
            sum += v;
            sum2 += v * v;
        }
        #[allow(clippy::cast_precision_loss)]
        let n = n as f64;
        let mean = sum / n;
        let var = sum2 / n - mean * mean;
        assert!((mean - 0.5).abs() < 0.005, "mean {mean}");
        assert!((var - 1.0 / 12.0).abs() < 0.005, "var {var}");
    }

    #[test]
    fn stream_seeds_are_distinct() {
        let a = Rng::stream_seed(9, 0);
        let b = Rng::stream_seed(9, 1);
        let c = Rng::stream_seed(10, 0);
        assert_ne!(a, b);
        assert_ne!(a, c);
        assert_ne!(b, c);
    }
}
