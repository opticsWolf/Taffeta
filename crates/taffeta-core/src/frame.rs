// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/surface/coordinate_break.rs (MIT OR Apache-2.0).
// Merges tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/frame.rs (MIT OR Apache-2.0).
// `folded` follows Optiland, optiland/coordinate_system.py and the mirror handling in
// optiland/surfaces/surface_group.py (MIT): translated, not copied.
//! Rigid frames and coordinate breaks.
//!
//! A [`Frame`] is the placement of a local frame in global coordinates,
//! `p_global = R·p_local + origin` with `R` right-handed. Geometry stays in
//! local coordinates — vertex at the origin, light along +z — and the frame is
//! the only thing that knows where that is. Lengths are mm; angles are radians
//! except where a name says `deg`.
//!
//! Rotation order and signs: `R = Rz(γ)·Ry(β)·Rx(α)`, so the local axes are
//! the global axes turned about global +x by `α`, then about global +y by
//! `β`, then about global +z by `γ` (extrinsic x-y-z, equivalently intrinsic
//! Z-Y-X). Optiland's `CoordinateSystem.localize` applies `rotate_z`,
//! `rotate_y`, `rotate_x` in that order and therefore agrees. Every rotation
//! is right-handed, so `α > 0` turns local +z toward −y, `β > 0` turns local
//! +z toward +x, and `γ > 0` turns local +x toward +y.
//!
//! Changes from the sources:
//! - OpticsLab's `CoordinateBreak` and `SurfaceTransform` are one [`Frame`]:
//!   the break yields a frame instead of transforming rays itself, and the
//!   inverse is built once and cached instead of a transpose per call.
//! - The rotation is a unit quaternion rather than Euler angles re-expanded
//!   with three sin/cos per point (tpt-optics' field layout), so the frame and
//!   its inverse stay exact inverses of each other.
//! - Non-finite input is an error instead of a NaN-poisoned frame.
//! - [`CoordinateBreak::reversed`], the return break, is derived from the
//!   exact inverse rather than by negating the tilts, which is only right for
//!   a single tilt axis.

use nalgebra::{Isometry3, Matrix3, Point3, Rotation3, Translation3, Unit, UnitQuaternion};
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::types::{Hit, Ray, Vec3};

/// Radians per degree, for the `_deg` constructors and [`CoordinateBreak`].
const DEG: f64 = core::f64::consts::PI / 180.0;
/// Below this the Euler decomposition treats `cos(tilt_y)` as zero (gimbal
/// lock) and folds the remaining rotation into `tilt_x`.
const GIMBAL: f64 = 1e-9;
/// A direction shorter than this has no orientation.
const MIN_NORM: f64 = 1e-15;

/// A rigid placement: a surface's local frame written in global coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Frame {
    /// Local → global.
    local_to_global: Isometry3<f64>,
    /// Global → local, the inverse of `local_to_global`, built once.
    global_to_local: Isometry3<f64>,
}

impl Frame {
    /// The identity frame: local coordinates are global coordinates.
    #[must_use]
    pub fn identity() -> Self {
        Self {
            local_to_global: Isometry3::identity(),
            global_to_local: Isometry3::identity(),
        }
    }

    /// An unturned frame whose origin sits at `origin` (mm).
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if `origin` is not finite.
    pub fn translation(origin: Vec3) -> Result<Self> {
        Self::from_tilts_rad(origin, 0.0, 0.0, 0.0)
    }

    /// A frame at `origin` turned by Euler tilts given in degrees.
    ///
    /// The tilts are about the global x, y and z axes, applied in that order
    /// (`R = Rz·Ry·Rx`), all right-handed; see the module documentation.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if any input is not finite.
    pub fn from_tilts_deg(origin: Vec3, tilt_x_deg: f64, tilt_y_deg: f64, tilt_z_deg: f64) -> Result<Self> {
        Self::from_tilts_rad(origin, tilt_x_deg * DEG, tilt_y_deg * DEG, tilt_z_deg * DEG)
    }

    /// A frame at `origin` turned by Euler tilts given in radians; the same
    /// convention as [`Frame::from_tilts_deg`].
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if any input is not finite.
    pub fn from_tilts_rad(origin: Vec3, tilt_x_rad: f64, tilt_y_rad: f64, tilt_z_rad: f64) -> Result<Self> {
        let tilts = Vec3::new(tilt_x_rad, tilt_y_rad, tilt_z_rad);
        check_finite(tilts, "tilts")?;
        Self::from_quaternion(origin, rotation_from_tilts(tilts))
    }

    /// A frame with an arbitrary rotation: local vectors map to global ones by
    /// `rotation`, and the frame's origin is `origin` (mm).
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if `origin` is not finite.
    pub fn from_rotation(origin: Vec3, rotation: &Rotation3<f64>) -> Result<Self> {
        Self::from_quaternion(origin, UnitQuaternion::from_rotation_matrix(rotation))
    }

    /// A frame whose origin is `origin` (mm) and whose local +z points along
    /// `axis`.
    ///
    /// Local x and y follow from the shortest turn carrying global +z onto
    /// `axis`; for an `axis` exactly opposite +z that turn is 180° about
    /// global +x, so local x stays global x.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if `origin` is not finite, or if `axis`
    /// is not finite or has zero length.
    pub fn looking_along(origin: Vec3, axis: Vec3) -> Result<Self> {
        let axis = unit(axis, "axis")?;
        Self::from_quaternion(origin, shortest_rotation(Vec3::z(), axis, Vec3::x()))
    }

    /// Builds the frame from a rotation that is orthonormal by construction.
    fn from_quaternion(origin: Vec3, rotation: UnitQuaternion<f64>) -> Result<Self> {
        check_finite(origin, "origin")?;
        if !rotation.as_vector().iter().all(|c| c.is_finite()) {
            return Err(Error::NumericalSingularity("frame rotation is not finite".into()));
        }
        let local_to_global = Isometry3::from_parts(Translation3::from(origin), rotation);
        Ok(Self {
            local_to_global,
            global_to_local: local_to_global.inverse(),
        })
    }

    /// The frame's origin in global coordinates (mm).
    #[must_use]
    pub fn origin(&self) -> Vec3 {
        self.local_to_global.translation.vector
    }

    /// The frame's local +z axis in global coordinates (unit).
    #[must_use]
    pub fn axis(&self) -> Vec3 {
        self.to_global_direction(Vec3::z())
    }

    /// The frame's rotation `R`, local → global.
    #[must_use]
    pub fn rotation_matrix(&self) -> Matrix3<f64> {
        self.local_to_global.rotation.to_rotation_matrix().into_inner()
    }

    /// Whether the rotation is exactly the identity, so a vector passes through
    /// unchanged and a point moves by the translation alone.
    ///
    /// A sequential stack is a chain of translations nine times in ten (every
    /// row of a Cooke triplet, every row of any untilted prescription), and a
    /// quaternion rotation is twenty multiplies a caller does not need. The test
    /// is on the stored quaternion, not on the matrix: a unit scalar part and a
    /// zero vector part, `(w, i, j, k) = (±1, 0, 0, 0)`, is the only form that
    /// rotates **exactly** nothing, and it is the form [`Frame::translation`]
    /// produces, because `sin(0°)` is `0` and the product of three of them is
    /// `(1, 0, 0, 0)` to the bit.
    ///
    /// The negation `(−1, 0, 0, 0)` is the same rotation and is exact too: the
    /// quaternion sandwich is `t·w + q×t + v` with `t = 0`, which is `v` either
    /// way.
    ///
    /// nalgebra stores the coordinates vector-first, `(i, j, k, w)`, so the
    /// scalar part is the **last** slot. Reading the first one instead asks
    /// "is this an exact half turn about local x?", which is the answer for a
    /// 180° [`Rotation3`] and the wrong fast path for it.
    #[must_use]
    #[inline]
    fn is_unrotated(&self) -> bool {
        let q = self.local_to_global.rotation.as_vector();
        q[3].abs() == 1.0 && q[0] == 0.0 && q[1] == 0.0 && q[2] == 0.0
    }

    /// Global point → local point.
    #[must_use]
    #[inline]
    pub fn to_local_point(&self, point: Vec3) -> Vec3 {
        if self.is_unrotated() {
            // `R⁻¹ = I` exactly, and the cached inverse's translation is `−t`,
            // so this is `point + (−t)`.
            return point + self.global_to_local.translation.vector;
        }
        self.global_to_local.transform_point(&Point3::from(point)).coords
    }

    /// Local point → global point.
    #[must_use]
    #[inline]
    pub fn to_global_point(&self, point: Vec3) -> Vec3 {
        if self.is_unrotated() {
            return point + self.local_to_global.translation.vector;
        }
        self.local_to_global.transform_point(&Point3::from(point)).coords
    }

    /// Global direction → local direction (no translation).
    #[must_use]
    #[inline]
    pub fn to_local_direction(&self, direction: Vec3) -> Vec3 {
        if self.is_unrotated() {
            return direction;
        }
        self.global_to_local.transform_vector(&direction)
    }

    /// Local direction → global direction (no translation).
    #[must_use]
    #[inline]
    pub fn to_global_direction(&self, direction: Vec3) -> Vec3 {
        if self.is_unrotated() {
            return direction;
        }
        self.local_to_global.transform_vector(&direction)
    }

    /// Global ray → local ray, keeping wavelength and energy.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if the transformed direction underflows.
    #[inline]
    pub fn to_local_ray(&self, ray: &Ray) -> Result<Ray> {
        Ray::new(
            self.to_local_point(ray.origin),
            self.to_local_direction(ray.direction),
            ray.wavelength_nm,
            ray.energy,
        )
    }

    /// Local ray → global ray, keeping wavelength and energy.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if the transformed direction underflows.
    pub fn to_global_ray(&self, ray: &Ray) -> Result<Ray> {
        Ray::new(
            self.to_global_point(ray.origin),
            self.to_global_direction(ray.direction),
            ray.wavelength_nm,
            ray.energy,
        )
    }

    /// Local hit → global hit: point and normal are turned, while `t` (a
    /// distance along the ray) and `front_face` are frame independent.
    #[must_use]
    #[inline]
    pub fn to_global_hit(&self, hit: &Hit) -> Hit {
        Hit {
            t: hit.t,
            point: self.to_global_point(hit.point),
            normal: self.to_global_direction(hit.normal),
            front_face: hit.front_face,
        }
    }

    /// The frame reached by walking this frame and then `inner`, i.e. `inner`
    /// given relative to `self`: `(a.then(b)).to_global_point(p)` equals
    /// `a.to_global_point(b.to_global_point(p))`.
    #[must_use]
    pub fn then(&self, inner: &Frame) -> Frame {
        Frame {
            local_to_global: self.local_to_global * inner.local_to_global,
            // (A·B)⁻¹ written as B⁻¹·A⁻¹, so the cached inverse stays exact.
            global_to_local: inner.global_to_local * self.global_to_local,
        }
    }

    /// The exact inverse placement.
    #[must_use]
    pub fn inverse(&self) -> Frame {
        Frame {
            local_to_global: self.global_to_local,
            global_to_local: self.local_to_global,
        }
    }

    /// The frame that continues along `reflected_axis` after a fold at this
    /// frame's vertex.
    ///
    /// `self` is the frame of the folding mirror (its local +z is the mirror
    /// normal) and `reflected_axis` the unit direction the beam leaves it;
    /// [`crate::snell::reflect`] gives that from the incident direction and
    /// the mirror normal. The vertex is kept and the whole frame takes the
    /// shortest turn carrying its local +z onto `reflected_axis`, so a
    /// thickness measured after the fold runs along the new axis:
    ///
    /// ```text
    /// let after = mirror.folded(reflected)?;
    /// let next  = after.then(&Frame::translation(Vec3::new(0.0, 0.0, thickness))?);
    /// ```
    ///
    /// This is what Optiland does by rewriting the following surfaces'
    /// coordinate systems once a mirror has folded the beam. A 45° tilt of the
    /// mirror about x sends local +z to global +y, a −45° tilt to −y. When
    /// `reflected_axis` is exactly opposite the local +z (a mirror at normal
    /// incidence) the fold turns 180° about this frame's local x axis.
    ///
    /// # Convention: total internal reflection does not fold
    ///
    /// A fold is declared, not discovered. [`crate::snell::refract`] returning
    /// `None` makes an interaction emit a
    /// [`crate::BranchKind::TotalInternalReflection`] branch and the ray does
    /// reflect inside the face's frame — but `folded` is not called for it, so
    /// the frames that follow are *not* turned and the axis keeps going
    /// straight on. A sequential prescription therefore declares the face
    /// where total internal reflection must redirect the rest of the system as
    /// [`crate::interaction::Reflective`], which is how sequential prisms and
    /// periscopes are written anyway; a beam whose route depends on where it
    /// hit is non-sequential work, and `taffeta-waveguide` traces it with
    /// per-branch geometry instead.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if `origin` is not finite, or if
    /// `reflected_axis` is not finite or has zero length.
    pub fn folded(&self, reflected_axis: Vec3) -> Result<Self> {
        let axis = unit(reflected_axis, "reflected axis")?;
        let fold = shortest_rotation(self.axis(), axis, self.to_global_direction(Vec3::x()));
        Self::from_quaternion(self.origin(), fold * self.local_to_global.rotation)
    }
}

impl core::ops::Mul for Frame {
    type Output = Self;

    /// Composition, as [`Frame::then`]: `(a * b).to_global_point(p)` is
    /// `a.to_global_point(b.to_global_point(p))`.
    fn mul(self, rhs: Self) -> Self {
        self.then(&rhs)
    }
}

/// A decenter and tilt of the coordinate system, in Zemax's order-flag
/// parameterisation (OpticsLab's `CoordinateBreak`).
///
/// The break describes the *new* local frame inside the parent one, so a
/// sequential system applies breaks with [`Frame::then`]:
/// `frame = frame.then(&break.to_frame()?)`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CoordinateBreak {
    /// Decenter in mm, along the parent x, y and z axes when
    /// [`CoordinateBreak::tilt_first`] is false.
    pub decenter_mm: Vec3,
    /// Tilts about x, y and z in degrees, right-handed, applied as
    /// `Rz·Ry·Rx`; see the module documentation for the signs.
    pub tilt_deg: Vec3,
    /// Order flag: `false` (Zemax order 0, the default) decenters first and
    /// then tilts about the decentered vertex; `true` tilts first and then
    /// decenters along the tilted axes.
    pub tilt_first: bool,
}

impl Default for CoordinateBreak {
    fn default() -> Self {
        Self {
            decenter_mm: Vec3::zeros(),
            tilt_deg: Vec3::zeros(),
            tilt_first: false,
        }
    }
}

impl CoordinateBreak {
    /// A break that decenters and then tilts (Zemax order flag 0).
    #[must_use]
    pub fn new(decenter_mm: Vec3, tilt_deg: Vec3) -> Self {
        Self {
            decenter_mm,
            tilt_deg,
            tilt_first: false,
        }
    }

    /// The same break, made tilt-then-decenter (Zemax order flag 1).
    #[must_use]
    pub fn with_tilt_first(self) -> Self {
        Self {
            tilt_first: true,
            ..self
        }
    }

    /// The frame this break produces: the new local frame as placed in the
    /// parent one.
    ///
    /// Decenter-then-tilt puts the new origin at `decenter_mm`; tilt-then-
    /// decenter decenters along the tilted axes, so the origin lands at
    /// `R·decenter_mm`. Either way the rotation is `R = Rz·Ry·Rx`.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if the decenter or a tilt is not finite.
    pub fn to_frame(&self) -> Result<Frame> {
        let tilts = self.tilt_deg * DEG;
        check_finite(self.decenter_mm, "break decenter")?;
        check_finite(tilts, "break tilt")?;
        let rotation = rotation_from_tilts(tilts);
        let origin = if self.tilt_first {
            rotation * self.decenter_mm
        } else {
            self.decenter_mm
        };
        Frame::from_quaternion(origin, rotation)
    }

    /// The break, written decenter-then-tilt, that places `frame`.
    ///
    /// Several breaks in a row become one this way: combine their frames with
    /// [`Frame::then`] and read the result back.
    #[must_use]
    pub fn from_frame(frame: &Frame) -> Self {
        Self::new(frame.origin(), tilts_from_matrix(&frame.rotation_matrix()) / DEG)
    }

    /// The break that undoes this one — the usual return break placed after a
    /// fold mirror — as the exact inverse of [`CoordinateBreak::to_frame`]:
    /// `b.to_frame()?.then(&b.reversed()?.to_frame()?)` is the identity.
    ///
    /// The reversed break is written decenter-then-tilt, which expresses the
    /// exact inverse of any break. Its tilts are the Z-Y-X Euler angles of the
    /// inverse rotation, so they are the negated tilts only when a single tilt
    /// axis is used.
    ///
    /// # Errors
    /// [`Error::NumericalSingularity`] if the decenter or a tilt is not finite.
    pub fn reversed(&self) -> Result<Self> {
        Ok(Self::from_frame(&self.to_frame()?.inverse()))
    }
}

/// Rejects a non-finite vector.
fn check_finite(v: Vec3, what: &str) -> Result<()> {
    if v.iter().all(|c| c.is_finite()) {
        Ok(())
    } else {
        Err(Error::NumericalSingularity(format!("{what} is not finite: {v:?}")))
    }
}

/// Normalizes a direction, rejecting non-finite or zero-length input.
fn unit(v: Vec3, what: &str) -> Result<Vec3> {
    check_finite(v, what)?;
    let norm = v.norm();
    if norm < MIN_NORM {
        return Err(Error::NumericalSingularity(format!("{what} has zero length")));
    }
    Ok(v / norm)
}

/// The rotation `Rz(tilts.z)·Ry(tilts.y)·Rx(tilts.x)` built from unit
/// quaternions, so it is orthonormal to machine precision by construction.
fn rotation_from_tilts(tilts: Vec3) -> UnitQuaternion<f64> {
    let x = Unit::new_normalize(Vec3::x());
    let y = Unit::new_normalize(Vec3::y());
    let z = Unit::new_normalize(Vec3::z());
    UnitQuaternion::from_axis_angle(&z, tilts.z)
        * UnitQuaternion::from_axis_angle(&y, tilts.y)
        * UnitQuaternion::from_axis_angle(&x, tilts.x)
}

/// The tilts `(x, y, z)` whose [`rotation_from_tilts`] is `r`: the inverse of
/// that mapping, for `R = Rz·Ry·Rx` (`r00 = cosy·cosz`, `r10 = cosy·sinz`,
/// `r20 = −siny`, `r21 = sinx·cosy`, `r22 = cosx·cosy`).
///
/// At gimbal lock (`|tilt_y| = 90°`) only the combination `tilt_x ∓ tilt_z` is
/// determined; all of it is put into `tilt_x` and `tilt_z` is zero, which
/// reconstructs the same rotation.
fn tilts_from_matrix(r: &Matrix3<f64>) -> Vec3 {
    let (r00, r01) = (r[(0, 0)], r[(0, 1)]);
    let (r10, r11) = (r[(1, 0)], r[(1, 1)]);
    let (r20, r21, r22) = (r[(2, 0)], r[(2, 1)], r[(2, 2)]);
    let cos_y = r00.hypot(r10);
    let tilt_y = (-r20).atan2(cos_y);
    if cos_y > GIMBAL {
        Vec3::new(r21.atan2(r22), tilt_y, r10.atan2(r00))
    } else if r20 < 0.0 {
        // tilt_y = +90°: r01 = sin(tilt_x − tilt_z), r11 = cos(tilt_x − tilt_z).
        Vec3::new(r01.atan2(r11), tilt_y, 0.0)
    } else {
        // tilt_y = −90°: r01 = −sin(tilt_x + tilt_z), r11 = cos(tilt_x + tilt_z).
        Vec3::new((-r01).atan2(r11), tilt_y, 0.0)
    }
}

/// The shortest rotation carrying `from` onto `to`, both unit; when they are
/// exactly opposite, 180° about `fallback_axis` projected perpendicular to
/// `from`.
fn shortest_rotation(from: Vec3, to: Vec3, fallback_axis: Vec3) -> UnitQuaternion<f64> {
    if let Some(q) = UnitQuaternion::rotation_between(&from, &to) {
        return q;
    }
    let mut axis = fallback_axis - from * from.dot(&fallback_axis);
    if axis.norm() < GIMBAL {
        axis = Vec3::x() - from * from.dot(&Vec3::x());
    }
    if axis.norm() < GIMBAL {
        axis = Vec3::y() - from * from.dot(&Vec3::y());
    }
    UnitQuaternion::from_axis_angle(&Unit::new_normalize(axis), core::f64::consts::PI)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::snell;
    use crate::types::lines;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    const TOL: f64 = 1e-12;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    fn assert_close(got: Vec3, want: Vec3, what: &str) {
        let delta = (got - want).norm();
        assert!(delta <= TOL, "{what}: got {got:?}, want {want:?}, |Δ| = {delta:e}");
    }

    fn ray(o: [f64; 3], d: [f64; 3]) -> Result<Ray> {
        Ray::new(Vec3::from(o), Vec3::from(d), lines::D, 1.0)
    }

    /// Asserts that `f` is the identity placement, tested on points rather
    /// than on its components.
    fn assert_identity(f: &Frame, what: &str) {
        assert_close(f.origin(), Vec3::zeros(), what);
        for p in [v(0.0, 0.0, 0.0), v(1.0, -2.0, 3.0), v(-40.0, 7.5, 0.25)] {
            assert_close(f.to_global_point(p), p, what);
            assert_close(f.to_local_point(p), p, what);
        }
    }

    // Ported from tpt-optics frame.rs::translation_only.
    #[test]
    fn translation_only() -> TestResult {
        let f = Frame::translation(v(1.0, 2.0, 3.0))?;
        assert_close(
            f.to_global_point(v(0.5, 0.5, 0.5)),
            v(1.5, 2.5, 3.5),
            "translation only",
        );
        Ok(())
    }

    // A half turn about x is not the identity: nalgebra stores a quaternion
    // vector-first, so an exact 180° rotation is `(1, 0, 0, 0)` — the form a
    // scalar-first test reads as "unrotated" and then skips the rotation on,
    // placing every point and direction as if the frame were a translation.
    #[test]
    fn a_half_turn_about_x_rotates() -> TestResult {
        let rotation = Rotation3::from_matrix_unchecked(Matrix3::from_columns(&[Vec3::x(), -Vec3::y(), -Vec3::z()]));
        let f = Frame::from_rotation(v(0.0, 0.0, -10.0), &rotation)?;
        assert_close(f.to_global_direction(Vec3::y()), -Vec3::y(), "Rx(180°) y→−y");
        assert_close(f.to_global_direction(Vec3::z()), -Vec3::z(), "Rx(180°) z→−z");
        assert_close(
            f.to_global_point(v(1.0, 2.0, 0.0)),
            v(1.0, -2.0, -10.0),
            "Rx(180°) keeps local x and turns y and z",
        );
        // The unrotated fast path has to answer in both directions: a
        // translation is the frame whose rotation is exactly nothing, and the
        // cached inverse's translation is `−origin`, so global → local **adds**
        // it. (Getting this wrong is invisible while the identity is never
        // recognised as such.)
        let t = Frame::translation(v(1.0, 2.0, -3.0))?;
        assert_close(
            t.to_local_point(v(1.5, 2.5, -2.5)),
            v(0.5, 0.5, 0.5),
            "a translation back",
        );
        assert_close(
            t.to_global_point(v(0.5, 0.5, 0.5)),
            v(1.5, 2.5, -2.5),
            "a translation out",
        );
        // Any other rotation about x has a non-zero vector part in either
        // order, and the same rule has to answer for it too.
        let third = Frame::from_tilts_rad(Vec3::zeros(), 2.0, 0.0, 0.0)?;
        assert_close(
            third.to_global_direction(Vec3::y()),
            v(0.0, -0.4161468365471424, 0.9092974268256817),
            "Rx(2 rad)",
        );
        Ok(())
    }

    // Ported from tpt-optics frame.rs::rotation_preserves_norm.
    #[test]
    fn rotation_preserves_norm() -> TestResult {
        let f = Frame::from_tilts_rad(Vec3::zeros(), 0.3, -1.1, 2.0)?;
        let d = v(0.2, -0.5, 0.84);
        assert!((f.to_global_direction(d).norm() - d.norm()).abs() < TOL);
        assert!((f.rotation_matrix().determinant() - 1.0).abs() < TOL);
        Ok(())
    }

    // Ported from tpt-optics frame.rs::axis_rotations, extended to all three
    // axes and to the documented signs.
    #[test]
    fn axis_rotations() -> TestResult {
        let quarter = core::f64::consts::FRAC_PI_2;
        let about_x = Frame::from_tilts_rad(Vec3::zeros(), quarter, 0.0, 0.0)?;
        assert_close(about_x.to_global_direction(Vec3::y()), Vec3::z(), "Rx(90°) y→z");
        assert_close(about_x.to_global_direction(Vec3::z()), -Vec3::y(), "Rx(90°) z→−y");
        let about_y = Frame::from_tilts_rad(Vec3::zeros(), 0.0, quarter, 0.0)?;
        assert_close(about_y.to_global_direction(Vec3::z()), Vec3::x(), "Ry(90°) z→x");
        let about_z = Frame::from_tilts_rad(Vec3::zeros(), 0.0, 0.0, quarter)?;
        assert_close(about_z.to_global_direction(Vec3::x()), Vec3::y(), "Rz(90°) x→y");
        Ok(())
    }

    #[test]
    fn euler_order_is_rz_ry_rx() -> TestResult {
        let (a, b, c) = (0.3, -1.1, 2.0);
        let f = Frame::from_tilts_rad(Vec3::zeros(), a, b, c)?;
        let rx = Rotation3::from_axis_angle(&Unit::new_normalize(Vec3::x()), a);
        let ry = Rotation3::from_axis_angle(&Unit::new_normalize(Vec3::y()), b);
        let rz = Rotation3::from_axis_angle(&Unit::new_normalize(Vec3::z()), c);
        let expected = rz.into_inner() * ry.into_inner() * rx.into_inner();
        for p in [v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0)] {
            assert_close(
                f.to_global_direction(p),
                expected * p,
                "Rz·Ry·Rx matches from_axis_angle",
            );
        }
        // Sign convention in words: a positive x tilt tips +z toward −y.
        let small_x = Frame::from_tilts_deg(Vec3::zeros(), 1.0, 0.0, 0.0)?;
        assert!(small_x.axis().y < 0.0);
        Ok(())
    }

    #[test]
    fn to_local_then_to_global_is_identity() -> TestResult {
        let f = Frame::from_tilts_deg(v(3.0, -2.0, 5.0), 12.0, -35.0, 61.0)?;
        for p in [v(0.0, 0.0, 0.0), v(1.0, 2.0, 3.0), v(-4.0, 0.5, 7.0)] {
            assert_close(f.to_global_point(f.to_local_point(p)), p, "point");
            assert_close(f.to_local_point(f.to_global_point(p)), p, "point back");
        }
        for d in [Vec3::x(), v(0.1, 0.2, 0.97), v(-0.5, 0.5, 0.7)] {
            let d = d.normalize();
            assert_close(f.to_global_direction(f.to_local_direction(d)), d, "direction");
            assert_close(f.to_local_direction(f.to_global_direction(d)), d, "direction back");
        }
        let r = Ray::new(v(1.0, 2.0, 3.0), v(0.1, 0.2, 0.97), lines::F, 0.8)?;
        let there = f.to_local_ray(&r)?;
        let back = f.to_global_ray(&there)?;
        assert_close(back.origin, r.origin, "ray origin");
        assert_close(back.direction, r.direction, "ray direction");
        assert_eq!(back.wavelength_nm, r.wavelength_nm);
        assert_eq!(back.energy, r.energy);
        let back_again = f.to_local_ray(&f.to_global_ray(&there)?)?;
        assert_close(back_again.origin, there.origin, "local ray origin");
        assert_close(back_again.direction, there.direction, "local ray direction");
        Ok(())
    }

    // Ported from OpticsLab coordinate_break.rs::coordinate_break_roundtrip.
    #[test]
    fn coordinate_break_roundtrip() -> TestResult {
        let cb = CoordinateBreak {
            decenter_mm: v(5.0, -2.0, 1.0),
            tilt_deg: v(10.0, -5.0, 15.0),
            tilt_first: false,
        };
        let initial = ray([1.0, 2.0, 3.0], [0.1, 0.2, 0.9746794])?;
        let frame = cb.to_frame()?;
        let forward = frame.to_local_ray(&initial)?;
        let roundtrip = frame.to_global_ray(&forward)?;
        assert_close(roundtrip.origin, initial.origin, "break round-trip origin");
        assert_close(roundtrip.direction, initial.direction, "break round-trip direction");
        Ok(())
    }

    #[test]
    fn break_order_flag_places_the_origin() -> TestResult {
        // A 90° z tilt with a +x decenter: decenter-first keeps the origin on
        // the parent x axis, tilt-first decenters along the turned +x axis.
        let decenter_then_tilt = CoordinateBreak::new(v(1.0, 0.0, 0.0), v(0.0, 0.0, 90.0));
        assert_close(
            decenter_then_tilt.to_frame()?.origin(),
            v(1.0, 0.0, 0.0),
            "decenter then tilt",
        );
        let tilt_then_decenter = decenter_then_tilt.with_tilt_first();
        let frame = tilt_then_decenter.to_frame()?;
        assert_close(frame.origin(), v(0.0, 1.0, 0.0), "tilt then decenter");
        assert_close(frame.axis(), Vec3::z(), "z tilt leaves +z alone");
        // An unturned break is a pure translation, whichever the order.
        let still = CoordinateBreak::new(v(2.0, -3.0, 4.0), Vec3::zeros());
        assert_close(still.to_frame()?.origin(), v(2.0, -3.0, 4.0), "plain decenter");
        assert_close(
            still.with_tilt_first().to_frame()?.origin(),
            v(2.0, -3.0, 4.0),
            "tilt first with no tilt",
        );
        Ok(())
    }

    #[test]
    fn break_followed_by_reversed_is_identity() -> TestResult {
        let breaks = [
            CoordinateBreak::new(v(5.0, -2.0, 1.0), v(10.0, -5.0, 15.0)),
            // Single-axis tilts, including the plain fold mirror.
            CoordinateBreak::new(Vec3::zeros(), v(0.0, 45.0, 0.0)),
            CoordinateBreak::new(v(1.0, 2.0, 3.0), v(-90.0, 0.0, 0.0)),
            // Gimbal lock: only tilt_x ± tilt_z is observable.
            CoordinateBreak::new(v(0.0, 1.5, 0.0), v(20.0, 90.0, -30.0)),
            // Tilt-then-decenter, which the reversed break still expresses.
            CoordinateBreak::new(v(3.0, 0.0, -2.0), v(15.0, 25.0, -35.0)).with_tilt_first(),
        ];
        for cb in breaks {
            let frame = cb.to_frame()?;
            let reversed = cb.reversed()?;
            let after = frame.then(&reversed.to_frame()?);
            let before = reversed.to_frame()?.then(&frame);
            assert_identity(&after, &format!("reversed after {cb:?}"));
            assert_identity(&before, &format!("reversed before {cb:?}"));
        }
        Ok(())
    }

    #[test]
    fn fold_about_x_sends_local_z_to_global_y() -> TestResult {
        let mirror = Frame::from_tilts_deg(v(0.0, 0.0, 40.0), 45.0, 0.0, 0.0)?;
        let reflected = snell::reflect(&Vec3::z(), &mirror.axis());
        assert_close(reflected, v(0.0, 1.0, 0.0), "45° fold reflects to +y");
        let after = mirror.folded(reflected)?;
        assert_close(after.axis(), v(0.0, 1.0, 0.0), "folded axis");
        assert_close(after.origin(), mirror.origin(), "folded vertex");
        // A thickness after the fold runs along the new axis.
        let next = after.then(&Frame::translation(v(0.0, 0.0, 25.0))?);
        assert_close(next.origin(), v(0.0, 25.0, 40.0), "thickness along the fold");
        // The other sign of the same fold goes to −y.
        let mirror = Frame::from_tilts_deg(Vec3::zeros(), -45.0, 0.0, 0.0)?;
        let reflected = snell::reflect(&Vec3::z(), &mirror.axis());
        assert_close(reflected, v(0.0, -1.0, 0.0), "−45° fold reflects to −y");
        assert_close(mirror.folded(reflected)?.axis(), v(0.0, -1.0, 0.0), "folded axis −y");
        // Normal incidence: a 180° turn about local x leaves +x alone.
        let back = Frame::identity().folded(v(0.0, 0.0, -1.0))?;
        assert_close(back.axis(), v(0.0, 0.0, -1.0), "normal-incidence fold axis");
        assert_close(
            back.to_global_direction(Vec3::x()),
            Vec3::x(),
            "normal-incidence fold keeps x",
        );
        Ok(())
    }

    #[test]
    fn composition_is_associative() -> TestResult {
        let a = Frame::from_tilts_deg(v(1.0, 2.0, 3.0), 10.0, 20.0, 30.0)?;
        let b = Frame::from_tilts_deg(v(-4.0, 0.5, 2.0), -15.0, 40.0, -5.0)?;
        let c = Frame::from_tilts_deg(v(0.0, 0.0, 7.0), 33.0, -12.0, 8.0)?;
        let left = a.then(&b).then(&c);
        let right = a.then(&b.then(&c));
        for p in [v(0.0, 0.0, 0.0), v(1.0, -2.0, 3.0), v(-10.0, 4.0, 0.5)] {
            assert_close(left.to_global_point(p), right.to_global_point(p), "associativity");
        }
        // `then` nests inside out, and `*` is the same operation.
        assert_close(
            a.then(&b).to_global_point(v(1.0, 2.0, 3.0)),
            a.to_global_point(b.to_global_point(v(1.0, 2.0, 3.0))),
            "then nests",
        );
        assert_close(
            (a * b).to_global_point(v(1.0, 2.0, 3.0)),
            a.then(&b).to_global_point(v(1.0, 2.0, 3.0)),
            "mul is then",
        );
        Ok(())
    }

    #[test]
    fn inverse_undoes_composition() -> TestResult {
        let a = Frame::from_tilts_deg(v(1.0, 2.0, 3.0), 10.0, 20.0, 30.0)?;
        let b = Frame::from_tilts_deg(v(-4.0, 0.5, 2.0), -15.0, 40.0, -5.0)?;
        assert_identity(&a.then(&a.inverse()), "a then a⁻¹");
        assert_identity(&a.then(&b).inverse().then(&(a.then(&b))), "(a·b)⁻¹ then a·b");
        let left = a.then(&b).inverse();
        let right = b.inverse().then(&a.inverse());
        assert_close(
            left.to_global_point(v(1.0, -2.0, 3.0)),
            right.to_global_point(v(1.0, -2.0, 3.0)),
            "(a·b)⁻¹ = b⁻¹·a⁻¹",
        );
        Ok(())
    }

    #[test]
    fn looking_along_aligns_local_z() -> TestResult {
        for axis in [Vec3::z(), Vec3::x(), v(0.0, 1.0, 0.0), v(-1.0, 1.0, 1.0), -Vec3::z()] {
            let f = Frame::looking_along(v(1.0, 2.0, 3.0), axis)?;
            assert_close(f.origin(), v(1.0, 2.0, 3.0), "looking_along origin");
            assert_close(f.axis(), axis.normalize(), "looking_along axis");
            assert_close(f.to_local_direction(f.axis()), Vec3::z(), "axis is local +z");
        }
        assert!(Frame::looking_along(Vec3::zeros(), Vec3::zeros()).is_err());
        Ok(())
    }

    #[test]
    fn hit_to_global_turns_point_and_normal() -> TestResult {
        let f = Frame::from_tilts_deg(v(0.0, 0.0, 40.0), 90.0, 0.0, 0.0)?;
        let hit = Hit {
            t: 12.5,
            point: v(2.0, 0.0, 3.0),
            normal: v(0.0, 0.0, -1.0),
            front_face: false,
        };
        let global = f.to_global_hit(&hit);
        assert_close(global.point, v(2.0, -3.0, 40.0), "hit point");
        assert_close(global.normal, v(0.0, 1.0, 0.0), "hit normal");
        assert_eq!(global.t, hit.t);
        assert_eq!(global.front_face, hit.front_face);
        assert_close(
            global.normal,
            f.to_global_direction(hit.normal),
            "normal turns with the frame",
        );
        Ok(())
    }

    #[test]
    fn non_finite_input_is_rejected() {
        assert!(Frame::translation(v(f64::NAN, 0.0, 0.0)).is_err());
        assert!(Frame::from_tilts_rad(Vec3::zeros(), 0.0, f64::INFINITY, 0.0).is_err());
        assert!(Frame::looking_along(Vec3::zeros(), v(0.0, 0.0, 0.0)).is_err());
        assert!(Frame::identity().folded(v(0.0, f64::NAN, 0.0)).is_err());
        let bad = CoordinateBreak {
            decenter_mm: v(0.0, 0.0, 1.0),
            tilt_deg: v(f64::NAN, 0.0, 0.0),
            tilt_first: false,
        };
        assert!(bad.to_frame().is_err());
        assert!(bad.reversed().is_err());
    }
}
