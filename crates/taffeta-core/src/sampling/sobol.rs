//! Owen-scrambled 32-bit Sobol sequences using Joe–Kuo D6 direction numbers.
//!
//! Uses 32-bit Sobol direction numbers from Joe & Kuo (2008),
//! `new-joe-kuo-6.21201`, for up to [`MAX_SOBOL_DIMS`] dimensions, combined
//! with hash-based nested uniform (Owen) scrambling (Laine & Karras 2011;
//! Burley 2020).
//!
//! Every scramble seed defines an independent randomized low-discrepancy
//! point set:
//! - for any fixed `(index, dim)`, the scrambled output is uniformly
//!   distributed on `[0, 1)` over scramble seeds;
//! - for any fixed `scramble_seed` and `dim`, the first `2^m` points
//!   (`index = 0..2^m`) stratify with exactly one point in each base-2
//!   elementary interval `[j / 2^m, (j + 1) / 2^m)`;
//! - two-dimensional elementary intervals of volume `2^(-m)` for the leading
//!   Joe–Kuo pairs preserve `(t, m, 2)`-net balance on runs of `2^m` points
//!   starting at index `0`.
//!
//! # Power-of-two runs
//!
//! Stratification guarantees hold specifically for runs of `2^m` points
//! starting at index `0`. Taking a non-power-of-two prefix, starting at a
//! non-zero index, or striding through indices loses dyadic balance.
//!
//! Point-by-index evaluation ([`sobol_raw`], [`sobol_unscrambled`],
//! [`sobol_scrambled`]) is stateless, so parallel execution is bit-identical
//! regardless of thread count. [`SobolIter`] traverses the same `2^m` point
//! sets in Gray-code order using one XOR per dimension per step.

use super::sequence::stream_seed;

/// Maximum number of Sobol dimensions supported by the embedded Joe–Kuo table.
pub const MAX_SOBOL_DIMS: usize = 32;

/// Scale factor converting a 32-bit unsigned integer to `[0, 1)`.
const INV_2_POW_32: f64 = 1.0 / 4_294_967_296.0;

/// Joe–Kuo D6 (`new-joe-kuo-6.21201`) primitive polynomials and initial
/// direction numbers for Sobol dimensions 2..=32 (0-based dimensions 1..=31).
///
/// Each tuple is `(s, a, init)` where `s` is the polynomial degree, `a` packs
/// the interior GF(2) coefficients `a_1..a_{s-1}`, and `init[0..s]` holds the
/// initial odd direction numbers `m_1..m_s`.
const JOE_KUO: [(usize, u32, [u32; 7]); MAX_SOBOL_DIMS - 1] = [
    (1, 0, [1, 0, 0, 0, 0, 0, 0]),
    (2, 1, [1, 3, 0, 0, 0, 0, 0]),
    (3, 1, [1, 3, 1, 0, 0, 0, 0]),
    (3, 2, [1, 1, 1, 0, 0, 0, 0]),
    (4, 1, [1, 1, 3, 3, 0, 0, 0]),
    (4, 4, [1, 3, 5, 13, 0, 0, 0]),
    (5, 2, [1, 1, 5, 5, 17, 0, 0]),
    (5, 4, [1, 1, 5, 5, 5, 0, 0]),
    (5, 7, [1, 1, 7, 11, 19, 0, 0]),
    (5, 11, [1, 1, 5, 1, 1, 0, 0]),
    (5, 13, [1, 1, 1, 3, 11, 0, 0]),
    (5, 14, [1, 3, 5, 5, 31, 0, 0]),
    (6, 1, [1, 3, 3, 9, 7, 49, 0]),
    (6, 13, [1, 1, 1, 15, 21, 21, 0]),
    (6, 16, [1, 3, 1, 13, 27, 49, 0]),
    (6, 19, [1, 1, 1, 15, 7, 5, 0]),
    (6, 22, [1, 3, 1, 15, 13, 25, 0]),
    (6, 25, [1, 1, 5, 5, 19, 61, 0]),
    (7, 1, [1, 3, 7, 11, 23, 15, 103]),
    (7, 4, [1, 3, 7, 13, 13, 15, 69]),
    (7, 7, [1, 1, 3, 13, 7, 35, 63]),
    (7, 8, [1, 3, 5, 9, 1, 25, 53]),
    (7, 14, [1, 3, 1, 13, 9, 35, 107]),
    (7, 19, [1, 3, 1, 5, 27, 61, 31]),
    (7, 21, [1, 1, 5, 11, 19, 41, 61]),
    (7, 28, [1, 3, 5, 3, 3, 13, 69]),
    (7, 31, [1, 1, 7, 13, 1, 19, 1]),
    (7, 32, [1, 3, 7, 5, 13, 41, 59]),
    (7, 37, [1, 1, 3, 9, 25, 29, 41]),
    (7, 41, [1, 3, 5, 13, 23, 1, 55]),
    (7, 42, [1, 3, 7, 3, 13, 59, 17]),
];

/// Precomputes the 32-bit direction numbers `V[dim][bit]` at compile time.
const fn build_direction_numbers() -> [[u32; 32]; MAX_SOBOL_DIMS] {
    let mut table = [[0u32; 32]; MAX_SOBOL_DIMS];
    // Dimension 0: van der Corput in base 2.
    let mut bit = 0;
    while bit < 32 {
        table[0][bit] = 1u32 << (31 - bit);
        bit += 1;
    }
    let mut d = 1;
    while d < MAX_SOBOL_DIMS {
        let (s, a, init) = JOE_KUO[d - 1];
        let mut m = [0u32; 32];
        let mut i = 0;
        while i < s {
            m[i] = init[i];
            i += 1;
        }
        while i < 32 {
            let mut val = (m[i - s] << s) ^ m[i - s];
            let mut j = 1;
            while j < s {
                if ((a >> (s - 1 - j)) & 1) != 0 {
                    val ^= m[i - j] << j;
                }
                j += 1;
            }
            m[i] = val;
            i += 1;
        }
        let mut b = 0;
        while b < 32 {
            table[d][b] = m[b] << (31 - b);
            b += 1;
        }
        d += 1;
    }
    table
}

/// Precomputed 32-bit Sobol direction numbers for dimensions `0..MAX_SOBOL_DIMS`.
static DIRECTION_NUMBERS: [[u32; 32]; MAX_SOBOL_DIMS] = build_direction_numbers();

/// Laine–Karras hash-based permutation preserving trailing-bit prefix trees.
///
/// Every multiplier is even, so each `x ^= x * c` modifies bit `k` using only
/// strictly lower bits `0..k`.
#[inline]
const fn laine_karras_permutation(mut x: u32, seed: u32) -> u32 {
    x = x.wrapping_add(seed);
    x ^= x.wrapping_mul(0x6c50_b47c);
    x ^= x.wrapping_mul(0xb82f_1e52);
    x ^= x.wrapping_mul(0xc7af_e638);
    x ^= x.wrapping_mul(0x8d22_f6e6);
    x
}

/// Hash-based Owen nested uniform scrambling (Laine & Karras 2011; Burley 2020).
#[inline]
const fn owen_scramble(x: u32, seed: u32) -> u32 {
    laine_karras_permutation(x.reverse_bits(), seed).reverse_bits()
}

/// Derives an independent 32-bit scramble seed for dimension `dim`.
#[inline]
#[allow(clippy::cast_possible_truncation)]
const fn dimension_seed(scramble_seed: u64, dim: usize) -> u32 {
    (stream_seed(scramble_seed, dim as u64) >> 32) as u32
}

/// Unscrambled 32-bit Sobol integer for `(index, dim)`.
///
/// Stratification guarantees hold for runs of `2^m` points starting at
/// `index = 0`.
///
/// # Panics
/// Panics if `dim >= MAX_SOBOL_DIMS`.
#[inline]
#[must_use]
pub fn sobol_raw(index: u32, dim: usize) -> u32 {
    let dir = &DIRECTION_NUMBERS[dim];
    let mut x = 0u32;
    let mut i = index;
    while i != 0 {
        let tz = i.trailing_zeros() as usize;
        x ^= dir[tz];
        i &= i - 1;
    }
    x
}

/// Unscrambled Sobol point coordinate in `[0, 1)` for `(index, dim)`.
///
/// Stratification guarantees hold for runs of `2^m` points starting at
/// `index = 0`.
///
/// # Panics
/// Panics if `dim >= MAX_SOBOL_DIMS`.
#[inline]
#[must_use]
pub fn sobol_unscrambled(index: u32, dim: usize) -> f64 {
    f64::from(sobol_raw(index, dim)) * INV_2_POW_32
}

/// Owen-scrambled Sobol point coordinate in `[0, 1)` for `(index, dim)` under
/// `scramble_seed`.
///
/// Stratification guarantees hold for runs of `2^m` points starting at
/// `index = 0`.
///
/// # Panics
/// Panics if `dim >= MAX_SOBOL_DIMS`.
#[inline]
#[must_use]
pub fn sobol_scrambled(index: u32, dim: usize, scramble_seed: u64) -> f64 {
    let raw = sobol_raw(index, dim);
    let scrambled = owen_scramble(raw, dimension_seed(scramble_seed, dim));
    f64::from(scrambled) * INV_2_POW_32
}

/// Fast sequential Gray-code Sobol iterator over `K` dimensions (`K <= MAX_SOBOL_DIMS`).
///
/// Advances the raw Sobol state with a single XOR per dimension per step using
/// the Gray code `i ^ (i >> 1)`. For any power-of-two count `2^m` starting at
/// the beginning of the iterator, the emitted point set is identical to
/// `index = 0..2^m` in natural order (visited in Gray-code permutation), so
/// all dyadic elementary-interval stratification guarantees hold identically.
#[derive(Debug, Clone)]
pub struct SobolIter<const K: usize> {
    state: [u32; K],
    dim_seeds: [u32; K],
    scrambled: bool,
    index: u32,
    exhausted: bool,
}

impl<const K: usize> SobolIter<K> {
    /// Creates an Owen-scrambled sequential Sobol iterator for `K` dimensions.
    ///
    /// # Panics
    /// Panics if `K > MAX_SOBOL_DIMS`.
    #[must_use]
    pub fn scrambled(scramble_seed: u64) -> Self {
        assert!(
            K <= MAX_SOBOL_DIMS,
            "Sobol dimension {K} exceeds MAX_SOBOL_DIMS ({MAX_SOBOL_DIMS})"
        );
        let mut dim_seeds = [0u32; K];
        let mut d = 0;
        while d < K {
            dim_seeds[d] = dimension_seed(scramble_seed, d);
            d += 1;
        }
        Self {
            state: [0u32; K],
            dim_seeds,
            scrambled: true,
            index: 0,
            exhausted: false,
        }
    }

    /// Creates an unscrambled sequential Sobol iterator for `K` dimensions.
    ///
    /// # Panics
    /// Panics if `K > MAX_SOBOL_DIMS`.
    #[must_use]
    pub fn unscrambled() -> Self {
        assert!(
            K <= MAX_SOBOL_DIMS,
            "Sobol dimension {K} exceeds MAX_SOBOL_DIMS ({MAX_SOBOL_DIMS})"
        );
        Self {
            state: [0u32; K],
            dim_seeds: [0u32; K],
            scrambled: false,
            index: 0,
            exhausted: false,
        }
    }
}

impl<const K: usize> Iterator for SobolIter<K> {
    type Item = [f64; K];

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.exhausted {
            return None;
        }
        let mut out = [0.0f64; K];
        if self.scrambled {
            for d in 0..K {
                let s = owen_scramble(self.state[d], self.dim_seeds[d]);
                out[d] = f64::from(s) * INV_2_POW_32;
            }
        } else {
            for d in 0..K {
                out[d] = f64::from(self.state[d]) * INV_2_POW_32;
            }
        }

        if self.index == u32::MAX {
            self.exhausted = true;
        } else {
            // gray(i + 1) ^ gray(i) = 1 << i.trailing_ones().
            let bit = self.index.trailing_ones() as usize;
            for d in 0..K {
                self.state[d] ^= DIRECTION_NUMBERS[d][bit];
            }
            self.index += 1;
        }
        Some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Multiplies two polynomials in GF(2)[x] modulo `poly` (degree `s`).
    fn gf2_mul_mod(mut a: u32, mut b: u32, poly: u32, s: usize) -> u32 {
        let mut res = 0u32;
        let top = 1u32 << s;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= a;
            }
            a <<= 1;
            if (a & top) != 0 {
                a ^= poly;
            }
            b >>= 1;
        }
        res
    }

    /// Raises `base` to `exp` in GF(2)[x] / (poly).
    fn gf2_pow_mod(mut base: u32, mut exp: u32, poly: u32, s: usize) -> u32 {
        let mut res = 1u32;
        while exp != 0 {
            if (exp & 1) != 0 {
                res = gf2_mul_mod(res, base, poly, s);
            }
            base = gf2_mul_mod(base, base, poly, s);
            exp >>= 1;
        }
        res
    }

    #[test]
    fn joe_kuo_polynomials_are_primitive_and_initials_valid() {
        for (idx, &(s, a, init)) in JOE_KUO.iter().enumerate() {
            for (i, &m) in init.iter().enumerate().take(s) {
                assert!(m % 2 == 1, "dim {} m_{} = {} is not odd", idx + 2, i + 1, m);
                assert!(
                    m < (1u32 << (i + 1)),
                    "dim {} m_{} = {} out of range",
                    idx + 2,
                    i + 1,
                    m
                );
            }
            let poly = (1u32 << s) | (a << 1) | 1;
            let order = (1u32 << s) - 1;
            assert_eq!(
                gf2_pow_mod(2, order, poly, s),
                1,
                "dim {} poly {poly:#b} failed x^(2^s-1) == 1",
                idx + 2
            );
            let mut rem = order;
            let mut p = 2u32;
            while p * p <= rem {
                if rem.is_multiple_of(p) {
                    assert_ne!(
                        gf2_pow_mod(2, order / p, poly, s),
                        1,
                        "dim {} poly {poly:#b} has order dividing {}",
                        idx + 2,
                        order / p
                    );
                    while rem.is_multiple_of(p) {
                        rem /= p;
                    }
                }
                p += 1;
            }
            if rem > 1 && rem < order {
                assert_ne!(
                    gf2_pow_mod(2, order / rem, poly, s),
                    1,
                    "dim {} poly {poly:#b} has order dividing {}",
                    idx + 2,
                    order / rem
                );
            }
        }
    }

    #[test]
    fn points_lie_in_unit_interval() {
        for dim in 0..MAX_SOBOL_DIMS {
            for index in 0..256u32 {
                let u = sobol_unscrambled(index, dim);
                assert!((0.0..1.0).contains(&u), "unscrambled dim {dim} idx {index}: {u}");
                let s = sobol_scrambled(index, dim, 0x1234_5678_9ABC_DEF0);
                assert!((0.0..1.0).contains(&s), "scrambled dim {dim} idx {index}: {s}");
            }
        }
    }

    #[test]
    fn first_powers_of_two_stratify_1d_before_and_after_scrambling() {
        for m in 1..=8u32 {
            let n = 1usize << m;
            for dim in 0..MAX_SOBOL_DIMS {
                let mut seen_raw = vec![false; n];
                let mut seen_scr = vec![false; n];
                for index in 0..n {
                    #[allow(clippy::cast_possible_truncation)]
                    let idx = index as u32;
                    let raw = sobol_raw(idx, dim);
                    let bin_raw = (raw >> (32 - m)) as usize;
                    assert!(!seen_raw[bin_raw], "raw collision at m={m}, dim={dim}, bin={bin_raw}");
                    seen_raw[bin_raw] = true;

                    let scr = owen_scramble(raw, dimension_seed(99, dim));
                    let bin_scr = (scr >> (32 - m)) as usize;
                    assert!(
                        !seen_scr[bin_scr],
                        "scrambled collision at m={m}, dim={dim}, bin={bin_scr}"
                    );
                    seen_scr[bin_scr] = true;
                }
            }
        }
    }

    #[test]
    fn first_powers_of_two_stratify_2d_elementary_intervals() {
        // Dimensions (0, 1) form a (0, m, 2)-net in base 2: every dyadic
        // rectangle of width 2^(-k1) x 2^(-k2) with k1 + k2 = m contains
        // exactly 1 point among the first 2^m points, both unscrambled and
        // Owen-scrambled.
        for m in 2..=8u32 {
            let n = 1usize << m;
            for k1 in 0..=m {
                let k2 = m - k1;
                let nx = 1usize << k1;
                let ny = 1usize << k2;
                let mut seen_raw = vec![false; n];
                let mut seen_scr = vec![false; n];
                for index in 0..n {
                    #[allow(clippy::cast_possible_truncation)]
                    let idx = index as u32;
                    let r0 = sobol_raw(idx, 0);
                    let r1 = sobol_raw(idx, 1);
                    let bx = if k1 == 0 { 0 } else { (r0 >> (32 - k1)) as usize };
                    let by = if k2 == 0 { 0 } else { (r1 >> (32 - k2)) as usize };
                    let cell_raw = bx * ny + by;
                    assert!(
                        !seen_raw[cell_raw],
                        "2D raw collision m={m}, k=({k1},{k2}), cell=({bx},{by})"
                    );
                    seen_raw[cell_raw] = true;

                    let s0 = owen_scramble(r0, dimension_seed(42, 0));
                    let s1 = owen_scramble(r1, dimension_seed(42, 1));
                    let sbx = if k1 == 0 { 0 } else { (s0 >> (32 - k1)) as usize };
                    let sby = if k2 == 0 { 0 } else { (s1 >> (32 - k2)) as usize };
                    let cell_scr = sbx * ny + sby;
                    assert!(
                        !seen_scr[cell_scr],
                        "2D scrambled collision m={m}, k=({k1},{k2}), cell=({sbx},{sby}), nx={nx}"
                    );
                    seen_scr[cell_scr] = true;
                }
            }
        }
    }

    #[test]
    fn sobol_iter_matches_gray_code_point_set() {
        const N: usize = 256;
        let seed = 0xDEAD_BEEF_1234_5678;
        let iter_unscr: Vec<[f64; 5]> = SobolIter::<5>::unscrambled().take(N).collect();
        let iter_scr: Vec<[f64; 5]> = SobolIter::<5>::scrambled(seed).take(N).collect();

        for (i, (&pu, &ps)) in iter_unscr.iter().zip(&iter_scr).enumerate() {
            #[allow(clippy::cast_possible_truncation)]
            let g = (i as u32) ^ ((i as u32) >> 1);
            for d in 0..5 {
                assert_eq!(pu[d], sobol_unscrambled(g, d));
                assert_eq!(ps[d], sobol_scrambled(g, d, seed));
            }
        }
    }

    #[test]
    fn mean_over_scrambles_is_unbiased_for_known_integral() {
        // f(x) = prod_{d=0..8} (1 + 2 * x_d^2) has exact integral (1 + 2/3)^8 = (5/3)^8.
        const DIMS: usize = 8;
        const N: u32 = 32;
        const SCRAMBLES: u64 = 512;
        let exact = (5.0_f64 / 3.0).powi(DIMS as i32);

        let mut estimates = Vec::with_capacity(SCRAMBLES as usize);
        for s in 0..SCRAMBLES {
            let seed = stream_seed(0xCAFE_BABE, s);
            let mut sum = 0.0;
            for i in 0..N {
                let mut prod = 1.0;
                for d in 0..DIMS {
                    let x = sobol_scrambled(i, d, seed);
                    prod *= 1.0 + 2.0 * x * x;
                }
                sum += prod;
            }
            estimates.push(sum / f64::from(N));
        }

        #[allow(clippy::cast_precision_loss)]
        let count = estimates.len() as f64;
        let mean = estimates.iter().sum::<f64>() / count;
        let var = estimates.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (count - 1.0);
        let se = (var / count).sqrt();
        let z = (mean - exact).abs() / se;
        assert!(z < 3.5, "mean {mean:.6} vs exact {exact:.6} ({z:.2} SE, se={se:.6})");
    }

    #[test]
    fn different_scrambles_are_independent() {
        const SAMPLES: usize = 2048;
        let mut xs = Vec::with_capacity(SAMPLES);
        let mut ys = Vec::with_capacity(SAMPLES);
        for s in 0..SAMPLES as u64 {
            let seed_a = stream_seed(101, s);
            let seed_b = stream_seed(202, s);
            #[allow(clippy::cast_possible_truncation)]
            let index = (s % 64) as u32;
            #[allow(clippy::cast_possible_truncation)]
            let dim = (s as usize / 64) % MAX_SOBOL_DIMS;
            xs.push(sobol_scrambled(index, dim, seed_a));
            ys.push(sobol_scrambled(index, dim, seed_b));
        }
        #[allow(clippy::cast_precision_loss)]
        let n = SAMPLES as f64;
        let mx = xs.iter().sum::<f64>() / n;
        let my = ys.iter().sum::<f64>() / n;
        let mut cov = 0.0;
        let mut vx = 0.0;
        let mut vy = 0.0;
        for (&x, &y) in xs.iter().zip(&ys) {
            let dx = x - mx;
            let dy = y - my;
            cov += dx * dy;
            vx += dx * dx;
            vy += dy * dy;
        }
        let corr = cov / (vx * vy).sqrt();
        assert!(corr.abs() < 0.08, "cross-scramble correlation too large: {corr:.4}");
    }
}
