//! A fingerprint of a trace: exact where it was recorded, tight everywhere.
//!
//! The math libraries of Windows, Linux and macOS differ in the last bit of
//! `sin`, `cos` and the like, and the fixtures use them. So the hash of all bits
//! holds only on the platform that recorded it. The weighted sums hold on every
//! platform, to [`TOLERANCE`] of the summed magnitude plus one rounding step for
//! each number. Some words hold only what rounding left behind.

/// Largest allowed change of a weighted sum, relative to the sum of magnitudes.
const TOLERANCE: f64 = 1e-13;

/// Whether this is the platform that recorded the hashes.
const RECORDED_HERE: bool = cfg!(all(windows, target_arch = "x86_64", target_env = "msvc"));

/// `W` words, each over its own sequence of numbers.
#[derive(Debug, Clone)]
pub struct Fingerprint<const W: usize> {
    hash: [u64; W],
    sum: [f64; W],
    magnitude: [f64; W],
    count: [u32; W],
}

impl<const W: usize> Fingerprint<W> {
    pub fn new() -> Self {
        Self {
            hash: [0xcbf2_9ce4_8422_2325; W],
            sum: [0.0; W],
            magnitude: [0.0; W],
            count: [0; W],
        }
    }

    /// Folds `value` into `word`. The hash is `(hash ^ bits) * FNV-prime`.
    pub fn mix(&mut self, word: usize, value: f64) {
        self.hash[word] = (self.hash[word] ^ value.to_bits()).wrapping_mul(0x100_0000_01b3);
        // Weights in [0.5, 1.5) that never repeat, so that two errors, or two
        // swapped numbers, do not cancel.
        let weight = 0.5 + (f64::from(self.count[word]) * 0.618_033_988_749_894_9).fract();
        self.count[word] += 1;
        self.sum[word] += weight * value;
        self.magnitude[word] += weight * value.abs();
    }

    /// Compares with the recorded hashes and sums.
    #[track_caller]
    pub fn check(&self, hash: [u64; W], sum: [f64; W], what: &str) {
        if RECORDED_HERE {
            assert_eq!(self.hash, hash, "{what}: a bit moved; sums {:?}", self.sum);
        }
        for word in 0..W {
            let error = (self.sum[word] - sum[word]).abs();
            let rounding = f64::from(self.count[word]) * f64::EPSILON;
            let limit = TOLERANCE * self.magnitude[word] + rounding;
            assert!(
                error <= limit,
                "{what}, word {word}: sum {:e} instead of {:e}, off by {error:.2e} of {:.2e}; all sums {:?}",
                self.sum[word],
                sum[word],
                self.magnitude[word],
                self.sum
            );
        }
    }
}
