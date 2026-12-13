//! Shared test scaffolding: a reproducible random source and the two distance
//! measures the Phase I comparisons report.
//!
//! Only compiled for tests, so nothing here reaches a release build.

/// A xorshift64* generator: reproducible without a dependency.
pub(crate) struct Rng(u64);

impl Rng {
    /// A generator from a seed; any non-zero seed is fine.
    pub(crate) const fn new(seed: u64) -> Self {
        Self(if seed == 0 { 0x9e37_79b9_7f4a_7c15 } else { seed })
    }

    /// The next raw word.
    pub(crate) fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    /// A uniform value in `[0, 1)`.
    pub(crate) fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// A uniform value in `[low, high)`.
    pub(crate) fn range(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * self.unit()
    }

    /// A uniform value in `[-1, 1)`.
    pub(crate) fn signed(&mut self) -> f64 {
        self.range(-1.0, 1.0)
    }

    /// A coefficient of the given decade, with a random sign.
    pub(crate) fn coefficient(&mut self, decade: i32) -> f64 {
        self.signed() * 10f64.powi(decade)
    }
}

/// Least-significant-bit distance between two finite `f64`s.
pub(crate) fn ulps(a: f64, b: f64) -> u64 {
    if a == b {
        return 0;
    }
    a.to_bits().abs_diff(b.to_bits())
}

/// Relative distance between two values, with a floor of the smallest normal so
/// a zero result is a distance rather than a division by zero.
pub(crate) fn relative(a: f64, b: f64) -> f64 {
    scaled(a, b, f64::MIN_POSITIVE)
}

/// Relative distance with an absolute floor: `|a − b| / max(|a|, |b|, floor)`.
///
/// A gradient that cancels from terms of order 0.2 down to `1e-5` cannot carry
/// `1e-12` of relative accuracy in its own right — its own reference value is
/// only defined to about `1e-17` — so [`Worst::record`] compares against a floor
/// and the tests that want a pure relative measure call [`relative`].
pub(crate) fn scaled(a: f64, b: f64, floor: f64) -> f64 {
    if a == b {
        return 0.0;
    }
    (a - b).abs() / a.abs().max(b.abs()).max(floor)
}

/// The default floor [`Worst::record`] divides by: a nanometre of sag, or a
/// nanoradian of slope, is already far below anything a design resolves.
pub(crate) const FLOOR: f64 = 1e-9;

/// Checks that `slab` contains every sag of `sag` on a dense sample of its own
/// disc: a grid across the disc, a fine rim walk, and the vertex.
///
/// This is the rigor half of the miss cull — the ray test may only reject a ray
/// whose line misses the slab, so the slab must never be narrower than the
/// shape. Returns how many points were inside the disc and defined.
pub(crate) fn check_slab(slab: &super::bounds::SagSlab, sag: impl Fn(f64, f64) -> Option<f64>) -> usize {
    let mut checked = 0_usize;
    let mut check = |x: f64, y: f64| {
        if x * x + y * y > slab.radius_mm * slab.radius_mm {
            return;
        }
        let Some(z) = sag(x, y) else { return };
        assert!(
            z >= slab.low && z <= slab.high,
            "sag {z} at ({x}, {y}) is outside [{}, {}] over r <= {}",
            slab.low,
            slab.high,
            slab.radius_mm
        );
        checked += 1;
    };
    check(0.0, 0.0);
    let steps = 129;
    // A grid wide enough to cover the disc, then the rim, where a monotone conic
    // and a polynomial departure both peak.
    let reach = slab.radius_mm.min(1e4);
    for iy in 0..steps {
        for ix in 0..steps {
            let x = -reach + 2.0 * reach * f64::from(ix) / f64::from(steps - 1);
            let y = -reach + 2.0 * reach * f64::from(iy) / f64::from(steps - 1);
            check(x, y);
        }
    }
    if reach.is_finite() {
        for step in 0..720 {
            let angle = core::f64::consts::TAU * f64::from(step) / 720.0;
            for fraction in [0.999, 0.999_9, 1.0] {
                check(fraction * reach * angle.cos(), fraction * reach * angle.sin());
            }
        }
    }
    checked
}

/// One comparison's worst case, for a test to assert on and print.
#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct Worst {
    /// Largest ULP distance seen.
    pub(crate) ulps: u64,
    /// Largest relative distance seen.
    pub(crate) relative: f64,
    /// How many values were compared.
    pub(crate) compared: usize,
    /// How many differed at all.
    pub(crate) differing: usize,
    /// The magnitude below which a value is compared absolutely, so a sum that
    /// cancels to noise is not asked for accuracy its terms cannot carry.
    pub(crate) floor: f64,
}

impl Worst {
    /// A comparison whose values are expected to reach `floor` in magnitude.
    ///
    /// A slope built from terms of order `0.2` cannot resolve a value that has
    /// cancelled to `1e-5` to better than `eps·0.2 % 1e-5 % 1e-11` relative, so
    /// a slope test states its own floor — a milliradian — and is then held to
    /// `1e-12` above it and `1e-15` below it.
    pub(crate) fn above(floor: f64) -> Self {
        Self {
            floor,
            ..Self::default()
        }
    }

    /// Records one pair, returning the relative distance over the floor.
    pub(crate) fn record(&mut self, new: f64, old: f64) -> f64 {
        self.compared += 1;
        let floor = if self.floor > 0.0 { self.floor } else { FLOOR };
        let distance = scaled(new, old, floor);
        if distance > 0.0 {
            self.differing += 1;
            self.ulps = self.ulps.max(ulps(new, old));
            self.relative = self.relative.max(distance);
        }
        distance
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_generator_is_reproducible_and_bounded() {
        let mut first = Rng::new(7);
        let mut second = Rng::new(7);
        for _ in 0..100 {
            let value = first.unit();
            assert_eq!(value, second.unit());
            assert!((0.0..1.0).contains(&value));
        }
        // A zero seed still produces a varied sequence.
        let mut zero = Rng::new(0);
        assert_ne!(zero.next(), zero.next());
    }

    #[test]
    fn the_distance_measures_agree_with_hand_values() {
        assert_eq!(ulps(1.0, 1.0), 0);
        assert_eq!(ulps(1.0, f64::from_bits(1.0_f64.to_bits() + 2)), 2);
        assert_eq!(relative(2.0, 2.0), 0.0);
        let nudged = 1.0 + 1e-15;
        assert!((relative(1.0, nudged) - (nudged - 1.0) / nudged).abs() < 1e-20);
        // A value that cancels to noise is compared against the floor.
        assert!((scaled(1e-20, 0.0, FLOOR) - 1e-11).abs() < 1e-13);
        assert_eq!(Worst::above(1e-3).floor, 1e-3);
        let mut worst = Worst::default();
        assert_eq!(worst.record(1.0, 1.0), 0.0);
        assert_eq!((worst.compared, worst.differing), (1, 0));
        worst.record(1.0, 1.0 + f64::EPSILON);
        assert_eq!((worst.compared, worst.differing, worst.ulps), (2, 1, 1));
    }
}
