use taffeta_core::Vec3;
use wide::{CmpGt, f64x4};

pub(super) type F = f64x4;

#[derive(Clone, Copy)]
pub(super) struct V {
    pub x: F,
    pub y: F,
    pub z: F,
}

impl V {
    pub const ZERO: Self = Self {
        x: F::ZERO,
        y: F::ZERO,
        z: F::ZERO,
    };

    #[inline]
    pub fn cross(self, rhs: Self) -> Self {
        Self {
            x: self.y * rhs.z - self.z * rhs.y,
            y: self.z * rhs.x - self.x * rhs.z,
            z: self.x * rhs.y - self.y * rhs.x,
        }
    }

    #[inline]
    pub fn from_lanes(lanes: [Vec3; 4]) -> Self {
        Self {
            x: F::new(lanes.map(|v| v.x)),
            y: F::new(lanes.map(|v| v.y)),
            z: F::new(lanes.map(|v| v.z)),
        }
    }

    #[inline]
    pub fn into_lanes(self) -> [Vec3; 4] {
        let [x, y, z] = [self.x.to_array(), self.y.to_array(), self.z.to_array()];
        std::array::from_fn(|i| Vec3::new(x[i], y[i], z[i]))
    }

    #[inline]
    pub fn translated(self, offset: Vec3) -> Self {
        Self {
            x: self.x + offset.x,
            y: self.y + offset.y,
            z: self.z + offset.z,
        }
    }

    #[inline]
    pub fn dot(self, rhs: Self) -> F {
        self.x * rhs.x + self.y * rhs.y + self.z * rhs.z
    }

    #[inline]
    pub fn scaled(self, scale: F) -> Self {
        Self {
            x: self.x * scale,
            y: self.y * scale,
            z: self.z * scale,
        }
    }

    #[inline]
    pub fn plus(self, rhs: Self) -> Self {
        Self {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
            z: self.z + rhs.z,
        }
    }

    #[inline]
    pub fn minus(self, rhs: Self) -> Self {
        Self {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
            z: self.z - rhs.z,
        }
    }

    #[inline]
    pub fn divided_by(self, norm: F) -> Self {
        Self {
            x: self.x / norm,
            y: self.y / norm,
            z: self.z / norm,
        }
    }

    #[inline]
    pub fn normalized(self) -> (Self, F) {
        let norm = self.dot(self).sqrt();
        (self.divided_by(norm), norm)
    }

    #[inline]
    pub fn finite(self) -> F {
        self.x.is_finite() & self.y.is_finite() & self.z.is_finite()
    }

    #[inline]
    pub fn blend(mask: F, yes: Self, no: Self) -> Self {
        Self {
            x: mask.blend(yes.x, no.x),
            y: mask.blend(yes.y, no.y),
            z: mask.blend(yes.z, no.z),
        }
    }
}

#[inline]
pub(super) fn mask(bits: [bool; 4]) -> F {
    F::new(bits.map(|b| if b { 1.0 } else { 0.0 })).cmp_gt(F::ZERO)
}

#[inline]
pub(super) fn each(bits: i32) -> impl Iterator<Item = usize> {
    (0..4).filter(move |&i| bits & (1 << i) != 0)
}
