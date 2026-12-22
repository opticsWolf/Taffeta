use std::ops::{Add, BitAnd, BitAndAssign, BitOr, BitOrAssign, BitXor, Div, Mul, Neg, Not, Sub};

use taffeta_core::Vec3;
use wide::{CmpEq, CmpGe, CmpGt, CmpLe, CmpLt, f64x4 as WideF64x4};

/// Four-lane `f64` SIMD token.
///
/// Implementations are zero-sized `Copy` tokens so values of [`Simd4::F`] can
/// carry their token without extra register or stack footprint.
pub(super) trait Simd4: Copy {
    type F: Lanes<Simd = Self>;

    fn zero(self) -> Self::F;
    fn one(self) -> Self::F;
    fn splat(self, value: f64) -> Self::F;
    fn load(self, array: [f64; 4]) -> Self::F;
    fn mask(self, bits: [bool; 4]) -> Self::F;

    #[inline(always)]
    fn vec_zero(self) -> V<Self::F> {
        let z = self.zero();
        V { x: z, y: z, z }
    }
}

/// Four `f64` lanes with explicit SIMD operations.
pub(super) trait Lanes:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + BitAnd<Output = Self>
    + BitOr<Output = Self>
    + BitXor<Output = Self>
    + Neg<Output = Self>
    + Not<Output = Self>
    + BitAndAssign
    + BitOrAssign
    + Add<f64, Output = Self>
    + Sub<f64, Output = Self>
    + Mul<f64, Output = Self>
    + Div<f64, Output = Self>
{
    type Simd: Simd4<F = Self>;

    fn simd(self) -> Self::Simd;
    fn to_array(self) -> [f64; 4];
    fn cmp_eq(self, rhs: Self) -> Self;
    fn cmp_ge(self, rhs: Self) -> Self;
    fn cmp_gt(self, rhs: Self) -> Self;
    fn cmp_le(self, rhs: Self) -> Self;
    fn cmp_lt(self, rhs: Self) -> Self;
    fn blend(self, t: Self, f: Self) -> Self;
    fn abs(self) -> Self;
    fn sqrt(self) -> Self;
    fn max(self, rhs: Self) -> Self;
    fn min(self, rhs: Self) -> Self;
    fn is_finite(self) -> Self;
    fn flip_signs(self, signs: Self) -> Self;
    fn move_mask(self) -> i32;

    #[inline(always)]
    fn any(self) -> bool {
        self.move_mask() != 0
    }

    #[inline(always)]
    fn all(self) -> bool {
        self.move_mask() == 0b1111
    }

    #[inline(always)]
    fn none(self) -> bool {
        self.move_mask() == 0
    }
}

/// Baseline portable 4-lane backend backed by `wide::f64x4` (SSE2 on baseline
/// x86-64, NEON on aarch64).
#[derive(Clone, Copy)]
pub(super) struct Fallback;

#[derive(Clone, Copy)]
pub(super) struct FallbackF(WideF64x4);

impl Simd4 for Fallback {
    type F = FallbackF;

    #[inline(always)]
    fn zero(self) -> Self::F {
        FallbackF(WideF64x4::ZERO)
    }

    #[inline(always)]
    fn one(self) -> Self::F {
        FallbackF(WideF64x4::ONE)
    }

    #[inline(always)]
    fn splat(self, value: f64) -> Self::F {
        FallbackF(WideF64x4::splat(value))
    }

    #[inline(always)]
    fn load(self, array: [f64; 4]) -> Self::F {
        FallbackF(WideF64x4::new(array))
    }

    #[inline(always)]
    fn mask(self, bits: [bool; 4]) -> Self::F {
        FallbackF(WideF64x4::new(bits.map(|b| if b { 1.0 } else { 0.0 })).cmp_gt(WideF64x4::ZERO))
    }
}

impl Lanes for FallbackF {
    type Simd = Fallback;

    #[inline(always)]
    fn simd(self) -> Self::Simd {
        Fallback
    }

    #[inline(always)]
    fn to_array(self) -> [f64; 4] {
        self.0.to_array()
    }

    #[inline(always)]
    fn cmp_eq(self, rhs: Self) -> Self {
        Self(self.0.cmp_eq(rhs.0))
    }

    #[inline(always)]
    fn cmp_ge(self, rhs: Self) -> Self {
        Self(self.0.cmp_ge(rhs.0))
    }

    #[inline(always)]
    fn cmp_gt(self, rhs: Self) -> Self {
        Self(self.0.cmp_gt(rhs.0))
    }

    #[inline(always)]
    fn cmp_le(self, rhs: Self) -> Self {
        Self(self.0.cmp_le(rhs.0))
    }

    #[inline(always)]
    fn cmp_lt(self, rhs: Self) -> Self {
        Self(self.0.cmp_lt(rhs.0))
    }

    #[inline(always)]
    fn blend(self, t: Self, f: Self) -> Self {
        Self(self.0.blend(t.0, f.0))
    }

    #[inline(always)]
    fn abs(self) -> Self {
        Self(self.0.abs())
    }

    #[inline(always)]
    fn sqrt(self) -> Self {
        Self(self.0.sqrt())
    }

    #[inline(always)]
    fn max(self, rhs: Self) -> Self {
        Self(self.0.max(rhs.0))
    }

    #[inline(always)]
    fn min(self, rhs: Self) -> Self {
        Self(self.0.min(rhs.0))
    }

    #[inline(always)]
    fn is_finite(self) -> Self {
        Self(self.0.is_finite())
    }

    #[inline(always)]
    fn flip_signs(self, signs: Self) -> Self {
        Self(self.0.flip_signs(signs.0))
    }

    #[inline(always)]
    fn move_mask(self) -> i32 {
        self.0.move_mask()
    }
}

impl Add for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}

impl Sub for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}

impl Mul for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        Self(self.0 * rhs.0)
    }
}

impl Div for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        Self(self.0 / rhs.0)
    }
}

impl BitAnd for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn bitand(self, rhs: Self) -> Self {
        Self(self.0 & rhs.0)
    }
}

impl BitOr for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn bitor(self, rhs: Self) -> Self {
        Self(self.0 | rhs.0)
    }
}

impl BitXor for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn bitxor(self, rhs: Self) -> Self {
        Self(self.0 ^ rhs.0)
    }
}

impl Neg for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self(-self.0)
    }
}

impl Not for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn not(self) -> Self {
        Self(!self.0)
    }
}

impl BitAndAssign for FallbackF {
    #[inline(always)]
    fn bitand_assign(&mut self, rhs: Self) {
        self.0 &= rhs.0;
    }
}

impl BitOrAssign for FallbackF {
    #[inline(always)]
    fn bitor_assign(&mut self, rhs: Self) {
        self.0 |= rhs.0;
    }
}

impl Add<f64> for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: f64) -> Self {
        Self(self.0 + rhs)
    }
}

impl Sub<f64> for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: f64) -> Self {
        Self(self.0 - rhs)
    }
}

impl Mul<f64> for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: f64) -> Self {
        Self(self.0 * rhs)
    }
}

impl Div<f64> for FallbackF {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: f64) -> Self {
        Self(self.0 / rhs)
    }
}

#[cfg(target_arch = "x86_64")]
pub(super) use avx2::Avx2;

#[cfg(target_arch = "x86_64")]
mod avx2 {
    use std::arch::x86_64::{__m256d, _CMP_EQ_OQ, _CMP_GE_OQ, _CMP_GT_OQ, _CMP_LE_OQ, _CMP_LT_OQ};
    use std::ops::{Add, BitAnd, BitAndAssign, BitOr, BitOrAssign, BitXor, Div, Mul, Neg, Not, Sub};

    use pulp::bytemuck;
    use pulp::x86::V3;

    use super::{Lanes, Simd4};

    /// Runtime-dispatched four-lane `f64` backend for CPUs with the
    /// `pulp::x86::V3` feature set, including AVX2 and FMA.
    #[derive(Clone, Copy)]
    pub struct Avx2(pub V3);

    #[derive(Clone, Copy)]
    pub struct Avx2F {
        simd: V3,
        v: __m256d,
    }

    impl Avx2F {
        #[inline(always)]
        fn new(simd: V3, v: __m256d) -> Self {
            Self { simd, v }
        }
    }

    impl Simd4 for Avx2 {
        type F = Avx2F;

        #[inline(always)]
        fn zero(self) -> Self::F {
            Avx2F::new(self.0, self.0.avx._mm256_setzero_pd())
        }

        #[inline(always)]
        fn one(self) -> Self::F {
            self.splat(1.0)
        }

        #[inline(always)]
        fn splat(self, value: f64) -> Self::F {
            Avx2F::new(self.0, self.0.avx._mm256_set1_pd(value))
        }

        #[inline(always)]
        fn load(self, array: [f64; 4]) -> Self::F {
            Avx2F::new(
                self.0,
                self.0.avx._mm256_setr_pd(array[0], array[1], array[2], array[3]),
            )
        }

        #[inline(always)]
        fn mask(self, bits: [bool; 4]) -> Self::F {
            let raw = bits.map(|b| f64::from_bits(if b { u64::MAX } else { 0 }));
            self.load(raw)
        }
    }

    impl Lanes for Avx2F {
        type Simd = Avx2;

        #[inline(always)]
        fn simd(self) -> Self::Simd {
            Avx2(self.simd)
        }

        #[inline(always)]
        fn to_array(self) -> [f64; 4] {
            let pulp::f64x4(a, b, c, d) = bytemuck::cast(self.v);
            [a, b, c, d]
        }

        #[inline(always)]
        fn cmp_eq(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_cmp_pd::<_CMP_EQ_OQ>(self.v, rhs.v))
        }

        #[inline(always)]
        fn cmp_ge(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_cmp_pd::<_CMP_GE_OQ>(self.v, rhs.v))
        }

        #[inline(always)]
        fn cmp_gt(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_cmp_pd::<_CMP_GT_OQ>(self.v, rhs.v))
        }

        #[inline(always)]
        fn cmp_le(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_cmp_pd::<_CMP_LE_OQ>(self.v, rhs.v))
        }

        #[inline(always)]
        fn cmp_lt(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_cmp_pd::<_CMP_LT_OQ>(self.v, rhs.v))
        }

        #[inline(always)]
        fn blend(self, t: Self, f: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_blendv_pd(f.v, t.v, self.v))
        }

        #[inline(always)]
        fn abs(self) -> Self {
            let mask = self.simd.avx._mm256_set1_pd(f64::from_bits(u64::MAX >> 1));
            Self::new(self.simd, self.simd.avx._mm256_and_pd(self.v, mask))
        }

        #[inline(always)]
        fn sqrt(self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_sqrt_pd(self.v))
        }

        #[inline(always)]
        fn max(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_max_pd(self.v, rhs.v))
        }

        #[inline(always)]
        fn min(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_min_pd(self.v, rhs.v))
        }

        #[inline(always)]
        fn is_finite(self) -> Self {
            let inf = self.simd.avx._mm256_set1_pd(f64::INFINITY);
            Self::new(self.simd, self.simd.avx._mm256_cmp_pd::<_CMP_LT_OQ>(self.abs().v, inf))
        }

        #[inline(always)]
        fn flip_signs(self, signs: Self) -> Self {
            let sign_bit = self.simd.avx._mm256_set1_pd(-0.0);
            let mask = self.simd.avx._mm256_and_pd(signs.v, sign_bit);
            Self::new(self.simd, self.simd.avx._mm256_xor_pd(self.v, mask))
        }

        #[inline(always)]
        fn move_mask(self) -> i32 {
            self.simd.avx._mm256_movemask_pd(self.v)
        }
    }

    impl Add for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn add(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_add_pd(self.v, rhs.v))
        }
    }

    impl Sub for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn sub(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_sub_pd(self.v, rhs.v))
        }
    }

    impl Mul for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn mul(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_mul_pd(self.v, rhs.v))
        }
    }

    impl Div for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn div(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_div_pd(self.v, rhs.v))
        }
    }

    impl BitAnd for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn bitand(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_and_pd(self.v, rhs.v))
        }
    }

    impl BitOr for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn bitor(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_or_pd(self.v, rhs.v))
        }
    }

    impl BitXor for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn bitxor(self, rhs: Self) -> Self {
            Self::new(self.simd, self.simd.avx._mm256_xor_pd(self.v, rhs.v))
        }
    }

    impl Neg for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn neg(self) -> Self {
            let sign_bit = self.simd.avx._mm256_set1_pd(-0.0);
            Self::new(self.simd, self.simd.avx._mm256_xor_pd(self.v, sign_bit))
        }
    }

    impl Not for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn not(self) -> Self {
            let all_ones = self.simd.avx._mm256_set1_pd(f64::from_bits(u64::MAX));
            Self::new(self.simd, self.simd.avx._mm256_xor_pd(self.v, all_ones))
        }
    }

    impl BitAndAssign for Avx2F {
        #[inline(always)]
        fn bitand_assign(&mut self, rhs: Self) {
            *self = *self & rhs;
        }
    }

    impl BitOrAssign for Avx2F {
        #[inline(always)]
        fn bitor_assign(&mut self, rhs: Self) {
            *self = *self | rhs;
        }
    }

    impl Add<f64> for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn add(self, rhs: f64) -> Self {
            self + self.simd().splat(rhs)
        }
    }

    impl Sub<f64> for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn sub(self, rhs: f64) -> Self {
            self - self.simd().splat(rhs)
        }
    }

    impl Mul<f64> for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn mul(self, rhs: f64) -> Self {
            self * self.simd().splat(rhs)
        }
    }

    impl Div<f64> for Avx2F {
        type Output = Self;
        #[inline(always)]
        fn div(self, rhs: f64) -> Self {
            self / self.simd().splat(rhs)
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct V<F: Lanes> {
    pub x: F,
    pub y: F,
    pub z: F,
}

impl<F: Lanes> V<F> {
    #[inline(always)]
    pub fn cross(self, rhs: Self) -> Self {
        Self {
            x: self.y * rhs.z - self.z * rhs.y,
            y: self.z * rhs.x - self.x * rhs.z,
            z: self.x * rhs.y - self.y * rhs.x,
        }
    }

    #[inline(always)]
    pub fn from_lanes(simd: F::Simd, lanes: [Vec3; 4]) -> Self {
        Self {
            x: simd.load(lanes.map(|v| v.x)),
            y: simd.load(lanes.map(|v| v.y)),
            z: simd.load(lanes.map(|v| v.z)),
        }
    }

    #[inline(always)]
    pub fn into_lanes(self) -> [Vec3; 4] {
        let [x, y, z] = [self.x.to_array(), self.y.to_array(), self.z.to_array()];
        std::array::from_fn(|i| Vec3::new(x[i], y[i], z[i]))
    }

    #[inline(always)]
    pub fn translated(self, offset: Vec3) -> Self {
        Self {
            x: self.x + offset.x,
            y: self.y + offset.y,
            z: self.z + offset.z,
        }
    }

    #[inline(always)]
    pub fn dot(self, rhs: Self) -> F {
        self.x * rhs.x + self.y * rhs.y + self.z * rhs.z
    }

    #[inline(always)]
    pub fn scaled(self, scale: F) -> Self {
        Self {
            x: self.x * scale,
            y: self.y * scale,
            z: self.z * scale,
        }
    }

    #[inline(always)]
    pub fn plus(self, rhs: Self) -> Self {
        Self {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
            z: self.z + rhs.z,
        }
    }

    #[inline(always)]
    pub fn minus(self, rhs: Self) -> Self {
        Self {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
            z: self.z - rhs.z,
        }
    }

    #[inline(always)]
    pub fn divided_by(self, norm: F) -> Self {
        Self {
            x: self.x / norm,
            y: self.y / norm,
            z: self.z / norm,
        }
    }

    #[inline(always)]
    pub fn normalized(self) -> (Self, F) {
        let norm = self.dot(self).sqrt();
        (self.divided_by(norm), norm)
    }

    #[inline(always)]
    pub fn finite(self) -> F {
        self.x.is_finite() & self.y.is_finite() & self.z.is_finite()
    }

    #[inline(always)]
    pub fn blend(mask: F, yes: Self, no: Self) -> Self {
        Self {
            x: mask.blend(yes.x, no.x),
            y: mask.blend(yes.y, no.y),
            z: mask.blend(yes.z, no.z),
        }
    }
}

#[inline(always)]
pub(super) fn each(bits: i32) -> impl Iterator<Item = usize> {
    (0..4).filter(move |&i| bits & (1 << i) != 0)
}
