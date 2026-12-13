// Follows Optiland, optiland/fields/field.py and fields/field_group.py: translated, not copied.
//! Fields and pupils.
//!
//! A [`Field`] names a point of the object: either an object-space angle (an
//! object at infinity) or an object height (a finite object). A [`Pupil`] names
//! a point of the aperture stop in **normalized** coordinates, `(0, 0)` the
//! centre and radius 1 the stop edge, so one sampling pattern serves any stop
//! size and any field.
//!
//! The pair is resolved into a launchable ray by [`crate::aiming::Launcher`],
//! which knows where the entrance pupil is and how to hit the stop with a real
//! ray.

use taffeta_core::types::{Vec2, Vec3};

use crate::error::{Result, SeqError};
use crate::system::Conjugate;

/// A point of the object.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Field {
    /// An angular field: `x` is the angle in the y–z plane (toward +x) and `y`
    /// the angle in the x–z plane (toward +y), both in degrees, measured in
    /// object space against the optical axis.
    Angle {
        /// Angle toward +x, degrees.
        x_deg: f64,
        /// Angle toward +y, degrees.
        y_deg: f64,
    },
    /// An object height: the object point at `(x, y)` in mm, on an object plane
    /// at the conjugate distance.
    Height {
        /// Height along x in mm.
        x_mm: f64,
        /// Height along y in mm.
        y_mm: f64,
    },
}

impl Field {
    /// The on-axis field.
    #[must_use]
    pub fn on_axis() -> Self {
        Self::Angle { x_deg: 0.0, y_deg: 0.0 }
    }

    /// A meridional angular field of `y_deg` degrees (a fan in the y–z plane).
    #[must_use]
    pub fn angle_y(y_deg: f64) -> Self {
        Self::Angle { x_deg: 0.0, y_deg }
    }

    /// An angular field.
    #[must_use]
    pub fn angle(x_deg: f64, y_deg: f64) -> Self {
        Self::Angle { x_deg, y_deg }
    }

    /// An object height in mm.
    #[must_use]
    pub fn height(x_mm: f64, y_mm: f64) -> Self {
        Self::Height { x_mm, y_mm }
    }

    /// The field type's name, for messages.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Angle { .. } => "angle",
            Self::Height { .. } => "height",
        }
    }

    /// The angles in degrees, when the field is angular.
    #[must_use]
    pub fn angles_deg(&self) -> Option<Vec2> {
        match self {
            Self::Angle { x_deg, y_deg } => Some(Vec2::new(*x_deg, *y_deg)),
            Self::Height { .. } => None,
        }
    }

    /// The height in mm, when the field is a height.
    #[must_use]
    pub fn height_mm(&self) -> Option<Vec2> {
        match self {
            Self::Height { x_mm, y_mm } => Some(Vec2::new(*x_mm, *y_mm)),
            Self::Angle { .. } => None,
        }
    }

    /// The object-space unit direction of the field's chief ray, for an
    /// angular field.
    ///
    /// The two angles compose as in Optiland's field sampling:
    /// `k = (sin θx·cos θy, sin θy, cos θx·cos θy)` with the convention
    /// `kz = √(1 − kx² − ky²)`, so a field of `(θ, 0)` tilts in x and `(0, θ)`
    /// in y with the same magnitude.
    #[must_use]
    pub fn direction(&self) -> Option<Vec3> {
        let angles = self.angles_deg()?;
        Some(direction_from_angles(angles.x, angles.y))
    }

    /// Checks the field against an object conjugate.
    ///
    /// # Errors
    /// [`SeqError::FieldConjugateMismatch`]: an angle needs an object at
    /// infinity, a height needs a finite object distance.
    pub fn check_conjugate(&self, conjugate: Conjugate) -> Result<()> {
        match (self, conjugate) {
            (Self::Angle { .. }, Conjugate::Infinite) | (Self::Height { .. }, Conjugate::Finite { .. }) => Ok(()),
            (field, conjugate) => Err(SeqError::FieldConjugateMismatch {
                field: field.name(),
                conjugate: conjugate.name(),
            }),
        }
    }

    /// The magnitude of the field in degrees (for angular fields) or mm (for
    /// heights), used to order and weight fields.
    #[must_use]
    pub fn magnitude(&self) -> f64 {
        match self {
            Self::Angle { x_deg, y_deg } => x_deg.hypot(*y_deg),
            Self::Height { x_mm, y_mm } => x_mm.hypot(*y_mm),
        }
    }
}

/// The unit direction of a ray leaving the object at the given angles.
///
/// `x_deg` is the angle toward +x and `y_deg` the angle toward +y, both in
/// object space against the optical axis; the direction is
/// `normalize(tan θx, tan θy, 1)`, which is exact for the meridional rays and
/// keeps the sign of `cos` for wide fields.
#[must_use]
pub fn direction_from_angles(x_deg: f64, y_deg: f64) -> Vec3 {
    Vec3::new(x_deg.to_radians().tan(), y_deg.to_radians().tan(), 1.0).normalize()
}

/// A set of fields.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FieldGroup {
    fields: Vec<Field>,
}

impl FieldGroup {
    /// A group from a list of fields.
    #[must_use]
    pub fn new(fields: Vec<Field>) -> Self {
        Self { fields }
    }

    /// A group with only the on-axis field.
    #[must_use]
    pub fn on_axis() -> Self {
        Self {
            fields: vec![Field::on_axis()],
        }
    }

    /// A meridional fan of `count` angular fields spanning `±half_field_deg`.
    #[must_use]
    pub fn fan(half_field_deg: f64, count: usize) -> Self {
        if count == 0 {
            return Self::default();
        }
        if count == 1 {
            return Self {
                fields: vec![Field::angle_y(half_field_deg)],
            };
        }
        let fields = (0..count)
            .map(|i| {
                let t = i as f64 / (count - 1) as f64;
                Field::angle_y(-half_field_deg + 2.0 * half_field_deg * t)
            })
            .collect();
        Self { fields }
    }

    /// Appends a field.
    pub fn push(&mut self, field: Field) {
        self.fields.push(field);
    }

    /// Appends a field, for chaining.
    #[must_use]
    pub fn with(mut self, field: Field) -> Self {
        self.push(field);
        self
    }

    /// The fields in order.
    #[must_use]
    pub fn fields(&self) -> &[Field] {
        &self.fields
    }

    /// Number of fields.
    #[must_use]
    pub fn len(&self) -> usize {
        self.fields.len()
    }

    /// Whether the group is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.fields.is_empty()
    }

    /// The largest field magnitude in the group.
    #[must_use]
    pub fn max_magnitude(&self) -> Option<f64> {
        self.fields.iter().map(Field::magnitude).reduce(f64::max)
    }

    /// Checks every field against a conjugate.
    ///
    /// # Errors
    /// See [`Field::check_conjugate`].
    pub fn check_conjugate(&self, conjugate: Conjugate) -> Result<()> {
        self.fields.iter().try_for_each(|f| f.check_conjugate(conjugate))
    }
}

/// A point of the aperture stop in normalized coordinates.
///
/// `(0, 0)` is the stop centre and the unit circle the stop edge; `|p| > 1` is
/// outside the stop, which the trace reports as an aperture block rather than
/// refusing here, so a sampler can deliberately overshoot.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Pupil {
    /// Normalized x coordinate along the stop's local x.
    pub px: f64,
    /// Normalized y coordinate along the stop's local y.
    pub py: f64,
}

impl Pupil {
    /// The stop centre.
    #[must_use]
    pub fn on_axis() -> Self {
        Self::default()
    }

    /// A normalized pupil coordinate.
    #[must_use]
    pub const fn new(px: f64, py: f64) -> Self {
        Self { px, py }
    }

    /// The normalized radial coordinate.
    #[must_use]
    pub fn radius(&self) -> f64 {
        self.px.hypot(self.py)
    }

    /// The polar angle in radians, `atan2(py, px)`.
    #[must_use]
    pub fn angle_rad(&self) -> f64 {
        self.py.atan2(self.px)
    }

    /// A pupil point from polar coordinates.
    #[must_use]
    pub fn from_polar(radius: f64, angle_rad: f64) -> Self {
        Self {
            px: radius * angle_rad.cos(),
            py: radius * angle_rad.sin(),
        }
    }

    /// Whether the point is inside the stop.
    #[must_use]
    pub fn is_inside(&self) -> bool {
        self.radius() <= 1.0
    }

    /// Scales the coordinates by `factor`.
    #[must_use]
    pub fn scaled(&self, factor: f64) -> Self {
        Self {
            px: self.px * factor,
            py: self.py * factor,
        }
    }

    /// Converts to a 2-D geometry vector.
    #[must_use]
    pub fn to_vec2(&self) -> Vec2 {
        Vec2::new(self.px, self.py)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_angular_field_tilts_by_its_angle() {
        let d = Field::angle_y(10.0).direction().unwrap_or_default();
        assert!((d.y / d.z - 10.0_f64.to_radians().tan()).abs() < 1e-12, "{d:?}");
        assert!(d.x.abs() < 1e-15);
        assert!((d.norm() - 1.0).abs() < 1e-15);
    }

    #[test]
    fn an_x_field_tilts_toward_x() {
        let d = Field::angle(5.0, 0.0).direction().unwrap_or_default();
        assert!(d.x > 0.0 && d.y.abs() < 1e-15);
    }

    #[test]
    fn a_height_field_needs_a_finite_object() {
        assert!(
            Field::height(1.0, 0.0)
                .check_conjugate(Conjugate::Finite { distance_mm: 50.0 })
                .is_ok()
        );
        assert!(Field::height(1.0, 0.0).check_conjugate(Conjugate::Infinite).is_err());
        assert!(Field::angle_y(3.0).check_conjugate(Conjugate::Infinite).is_ok());
        assert!(
            Field::angle_y(3.0)
                .check_conjugate(Conjugate::Finite { distance_mm: 50.0 })
                .is_err()
        );
    }

    #[test]
    fn the_field_group_fan_spans_the_range() {
        let g = FieldGroup::fan(10.0, 3);
        assert_eq!(g.len(), 3);
        assert!((g.fields()[0].magnitude() - 10.0).abs() < 1e-12);
        assert!((g.fields()[2].magnitude() - 10.0).abs() < 1e-12);
        assert!(g.fields()[1].magnitude() < 1e-12);
        assert!((g.max_magnitude().unwrap_or(0.0) - 10.0).abs() < 1e-12);
    }

    #[test]
    fn pupil_polar_round_trip() {
        let p = Pupil::from_polar(0.5, 0.3);
        assert!((p.radius() - 0.5).abs() < 1e-12);
        assert!((p.angle_rad() - 0.3).abs() < 1e-12);
        assert!(p.is_inside());
        assert!(!Pupil::new(1.2, 0.0).is_inside());
    }
}
