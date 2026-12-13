//! A sequential lens's output as a waveguide source: the projector.
//!
//! An AR combiner is fed by a projector that images the virtual image at
//! infinity: each field point leaves the projector as a **collimated** beam, at
//! the field's angle. This module turns that sentence into a
//! [`SourceGrid`]:
//!
//! ```text
//!   sequential lens                           waveguide
//!   field angles ──trace──► beam angles ─┐
//!   exit pupil   ──size───► pupil grid ──┴──► SourceGrid at the in-coupler
//! ```
//!
//! # What is traced and what is assumed
//!
//! - **The field angles are the chief rays'.** For every distinct x and y
//!   coordinate of the projector's fields, a chief ray (pupil centre) is
//!   launched and traced, and the direction it leaves the last surface with is
//!   the beam's direction. For a projector that images at infinity that
//!   direction is exactly the collimated beam's; for a focal projector it is the
//!   chief ray's, i.e. the direction in which the field reaches the exit pupil.
//!   A ray the projector vignettes is an error naming the field, not a silently
//!   missing sample.
//! - **The pupil is the paraxial exit pupil.** Its diameter becomes a
//!   [`PupilGrid::disc`] at the launch
//!   plane, so the source samples the beam the projector really delivers. A
//!   projector with no stop has no paraxial exit pupil and is refused: mark one
//!   of its rows the stop
//!   ([`with_stop`](taffeta_seq::SequentialSystem::with_stop)) first.
//! - **Every pupil point of a field shares the field's direction.** That is the
//!   collimated-projector assumption; a projector whose beam converges at the
//!   in-coupler needs a source grid per pupil point, which is not what a
//!   [`SourceGrid`] models.
//! - **The field grid is a product.** A [`FieldGrid`]
//!   is `θx × θy`, so the projector's own fields are reduced to their distinct x
//!   and y coordinates. For a rotationally symmetric projector the mapping from
//!   field to beam angle is radial and the product grid is exact; for an
//!   asymmetric one the diagonal is interpolated between the axes.
//! - **The launch plane is the exit pupil.** The source starts on the plane
//!   through the exit pupil, facing the plate, so the cone the in-coupler sees
//!   is the projector's. The gap only moves the start plane; a collimated beam's
//!   angles are the same anywhere.

use taffeta_core::types::Vec3;
use taffeta_seq::aiming::Launcher;
use taffeta_seq::{Field, FieldGroup, SequentialSystem};
use taffeta_waveguide::{FieldGrid, PupilGrid, SourceGrid};

use crate::error::{Error, Result};

/// Where the projector looks, and from how far.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProjectorPlacement {
    /// Centre of the in-coupler on the plate's incident face, in the waveguide's
    /// own frame, mm.
    pub in_coupler_center_mm: Vec3,
    /// The direction the projector looks along, from the projector toward the
    /// plate: the lens's own optical axis in the waveguide's frame.
    pub forward: Vec3,
    /// The lens's own up axis in the waveguide's frame; it fixes the roll of the
    /// field grid.
    pub up: Vec3,
    /// Distance in mm from the launch plane back to the in-coupler; `None` takes
    /// the projector's paraxial exit pupil distance.
    pub exit_pupil_gap_mm: Option<f64>,
}

impl ProjectorPlacement {
    /// A projector aimed along `forward` at the in-coupler centre, with +y as
    /// its up axis.
    #[must_use]
    pub fn new(in_coupler_center_mm: Vec3, forward: Vec3) -> Self {
        Self {
            in_coupler_center_mm,
            forward,
            up: Vec3::y(),
            exit_pupil_gap_mm: None,
        }
    }

    /// Sets the lens's up axis in the waveguide's frame.
    #[must_use]
    pub fn up(mut self, up: Vec3) -> Self {
        self.up = up;
        self
    }

    /// Pins the distance from the launch plane to the in-coupler.
    #[must_use]
    pub fn exit_pupil_gap_mm(mut self, exit_pupil_gap_mm: f64) -> Self {
        self.exit_pupil_gap_mm = Some(exit_pupil_gap_mm);
        self
    }
}

/// The source a projector delivers, with the numbers that explain it.
#[derive(Debug, Clone)]
pub struct ProjectorSource {
    /// The grid to trace through the waveguide.
    pub grid: SourceGrid,
    /// Diameter of the paraxial exit pupil in mm, the pupil grid's extent.
    pub exit_pupil_diameter_mm: f64,
    /// Distance in mm from the projector's last vertex to the launch plane.
    pub exit_pupil_distance_mm: f64,
    /// The beam angles per grid axis, in radians, in the source's own basis.
    pub beam_angles_rad: (Vec<f64>, Vec<f64>),
}

impl ProjectorSource {
    /// The beam angles per grid axis, in degrees.
    #[must_use]
    pub fn beam_angles_deg(&self) -> (Vec<f64>, Vec<f64>) {
        let to_degrees = |values: &[f64]| values.iter().map(|v| v.to_degrees()).collect();
        (to_degrees(&self.beam_angles_rad.0), to_degrees(&self.beam_angles_rad.1))
    }
}

/// Turns a projector's fields and exit pupil into a source at a waveguide's
/// in-coupler.
///
/// `pupil_rings` is how many concentric rings of pupil points the exit pupil is
/// sampled with; the innermost sample is the pupil centre.
///
/// # Errors
/// [`Error::InvalidParameter`] for a field list that mixes angles and heights, a
/// placement whose forward and up axes are degenerate, a non-finite exit pupil
/// or gap, or a field the projector vignettes; plus the sequential engine's own
/// errors while the chief rays are traced.
pub fn projector_source(
    system: &SequentialSystem,
    fields: &FieldGroup,
    wavelength_nm: f64,
    pupil_rings: usize,
    placement: &ProjectorPlacement,
) -> Result<ProjectorSource> {
    if fields.is_empty() {
        return Err(Error::InvalidParameter("a projector needs at least one field".into()));
    }
    let forward = unit(placement.forward, "the projector's forward axis")?;
    let up = unit(placement.up, "the projector's up axis")?;
    if up.cross(&forward).norm() < 1e-9 {
        return Err(Error::InvalidParameter(
            "the projector's up axis is parallel to its forward axis, so the field grid has no \
             roll"
                .into(),
        ));
    }
    let resolved = system.resolve()?;
    let launcher = Launcher::new(&resolved, wavelength_nm)?;
    let exit_pupil = launcher.paraxial().exit_pupil()?;
    if !(exit_pupil.diameter_mm.is_finite() && exit_pupil.diameter_mm > 0.0) {
        return Err(Error::InvalidParameter(format!(
            "the projector's exit pupil has a diameter of {} mm, which no launch plane can \
             sample",
            exit_pupil.diameter_mm
        )));
    }
    let gap = match placement.exit_pupil_gap_mm {
        Some(gap) => gap,
        None if exit_pupil.position_mm.is_finite() => exit_pupil.position_mm,
        None => {
            return Err(Error::InvalidParameter(
                "the projector's exit pupil is at infinity, so it has no launch plane; give the \
                 distance explicitly with `ProjectorPlacement::exit_pupil_gap_mm`"
                    .into(),
            ));
        }
    };
    if !(gap.is_finite() && gap >= 0.0) {
        return Err(Error::InvalidParameter(format!(
            "the launch plane is {gap} mm in front of the in-coupler; the gap must be finite and \
             non-negative"
        )));
    }

    let (x_axis, y_axis) = axes(fields)?;
    let (beam_x, beam_y) = (
        axis_angles(&launcher, &x_axis, Axis::X)?,
        axis_angles(&launcher, &y_axis, Axis::Y)?,
    );

    let origin = placement.in_coupler_center_mm - forward * gap;
    let grid = SourceGrid::with_axes(origin, forward, up, vec![wavelength_nm])?
        .with_fields(FieldGrid::new(beam_x.clone(), beam_y.clone())?)?
        .with_pupil(PupilGrid::disc(exit_pupil.diameter_mm, pupil_rings)?)?;
    Ok(ProjectorSource {
        grid,
        exit_pupil_diameter_mm: exit_pupil.diameter_mm,
        exit_pupil_distance_mm: gap,
        beam_angles_rad: (beam_x, beam_y),
    })
}

/// One axis of the field grid.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Axis {
    /// The x axis.
    X,
    /// The y axis.
    Y,
}

/// The distinct field coordinates of each axis, in the field's own unit.
fn axes(fields: &FieldGroup) -> Result<(Vec<FieldCoordinate>, Vec<FieldCoordinate>)> {
    let mut x_values = Vec::new();
    let mut y_values = Vec::new();
    let mut angular = None;
    for field in fields.fields() {
        let (coordinate, is_angular) = match field {
            Field::Angle { x_deg, y_deg } => ((*x_deg, *y_deg), true),
            Field::Height { x_mm, y_mm } => ((*x_mm, *y_mm), false),
        };
        match angular {
            None => angular = Some(is_angular),
            Some(seen) if seen != is_angular => {
                return Err(Error::InvalidParameter(
                    "a projector's fields mix angles and object heights, which is one conjugate or \
                     the other, not both"
                        .into(),
                ));
            }
            Some(_) => {}
        }
        x_values.push(coordinate.0);
        y_values.push(coordinate.1);
    }
    let is_angular = angular.unwrap_or(true);
    Ok((
        distinct(x_values)
            .into_iter()
            .map(|value| FieldCoordinate {
                value,
                is_angular,
                axis: Axis::X,
            })
            .collect(),
        distinct(y_values)
            .into_iter()
            .map(|value| FieldCoordinate {
                value,
                is_angular,
                axis: Axis::Y,
            })
            .collect(),
    ))
}

/// One field coordinate of one axis.
#[derive(Debug, Clone, Copy, PartialEq)]
struct FieldCoordinate {
    /// The coordinate: degrees for an angle, mm for a height.
    value: f64,
    /// Whether the coordinate is an angle.
    is_angular: bool,
    /// Which axis it belongs to.
    axis: Axis,
}

impl FieldCoordinate {
    /// The field this coordinate is the axis axis of.
    fn field(&self) -> Field {
        match (self.is_angular, self.axis) {
            (true, Axis::X) => Field::angle(self.value, 0.0),
            (true, Axis::Y) => Field::angle(0.0, self.value),
            (false, Axis::X) => Field::height(self.value, 0.0),
            (false, Axis::Y) => Field::height(0.0, self.value),
        }
    }
}

/// The distinct, sorted values of one coordinate list.
///
/// Two values that agree to a part in a million of their magnitude are one
/// field, so a file that writes `10` and `10.0000000000001` samples it once.
fn distinct(mut values: Vec<f64>) -> Vec<f64> {
    values.sort_by(|left, right| left.partial_cmp(right).unwrap_or(core::cmp::Ordering::Equal));
    values.dedup_by(|left, right| {
        let scale = left.abs().max(right.abs()).max(1.0);
        (*left - *right).abs() <= 1e-9 * scale
    });
    values
}

/// The beam angles of one axis, in radians, in the source's own basis.
fn axis_angles(launcher: &Launcher<'_>, axis: &[FieldCoordinate], which: Axis) -> Result<Vec<f64>> {
    let mut angles = Vec::with_capacity(axis.len());
    for coordinate in axis {
        let field = coordinate.field();
        let traced = launcher.trace(field, taffeta_seq::Pupil::on_axis())?;
        if let Some(blocked) = traced.blocked {
            return Err(Error::InvalidParameter(format!(
                "the projector does not carry the field {:?}: {} at surface {}",
                field,
                blocked.name(),
                blocked.surface()
            )));
        }
        let direction = traced.exit.direction;
        // The source's basis is the lens's own: +z along the axis, +x to the
        // grid's right, +y up, so the angles are the direction's components.
        let angle = match which {
            Axis::X => direction.x.clamp(-1.0, 1.0).asin(),
            Axis::Y => direction.y.atan2(direction.z),
        };
        if !angle.is_finite() {
            return Err(Error::InvalidParameter(format!(
                "the projector leaves the field {:?} with a direction of {direction}, which has no \
                 angle",
                field
            )));
        }
        angles.push(angle);
    }
    Ok(angles)
}

/// A finite unit vector.
fn unit(v: Vec3, what: &str) -> Result<Vec3> {
    let norm = v.norm();
    if !(norm.is_finite() && norm > 1e-12) {
        return Err(Error::InvalidParameter(format!(
            "{what} must be a non-zero finite vector, got {v}"
        )));
    }
    Ok(v / norm)
}
