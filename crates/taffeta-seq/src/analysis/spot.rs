// Follows Optiland, optiland/analysis/spot_diagram/core.py and
// optiland/analysis/ray_fan.py: translated, not copied.
//! Spot diagrams and ray fans.
//!
//! A spot diagram is the set of image-plane intersections of the rays that fill
//! the pupil, one point per sample, in the **image surface's local frame** so
//! that a tilted or folded image plane is measured in its own coordinates. Its
//! size is reported as an RMS radius (the standard deviation of the point cloud
//! about its centroid) and as a geometric radius (the largest distance from the
//! centroid).
//!
//! On a **curved image** the points of a [`SpotDiagram`] and the values of a
//! [`RayFan`] are projections along the image's axis on the plane of its vertex. On
//! a surface that slopes by `β` the spot is longer than that by `1/cos β` in the
//! direction of the slope. [`SurfaceSpot`] measures it along the surface.
//!
//! Blocked rays stay in the diagram with their [`BlockReason`], so a reader sees
//! which part of the pupil the aperture cut off instead of losing the ray.

use taffeta_core::types::{Vec2, Vec3};

use crate::aiming::{AimingMode, Launcher};
use crate::error::Result;
use crate::field::{Field, Pupil};
use crate::system::ResolvedSystem;
use crate::trace::BlockReason;

use super::sampling::{FanAxis, PupilPattern};
use super::tangent::TangentPlane;

/// One sampled ray of a spot diagram.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpotPoint {
    /// Normalized pupil coordinate the ray was launched for.
    pub pupil: Pupil,
    /// Image-surface local `(x, y)` in mm, when the ray reached the image: on a
    /// curved image, the hit projected on the vertex plane.
    pub point: Option<Vec2>,
    /// Why the ray did not reach the image, if it did not.
    pub blocked: Option<BlockReason>,
}

/// The image-plane intersections of a sampled pupil.
#[derive(Debug, Clone, PartialEq)]
pub struct SpotDiagram {
    /// The field the diagram was traced for.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// The sampled rays, in pattern order.
    pub points: Vec<SpotPoint>,
    /// Centroid of the unblocked points, image-local mm.
    pub centroid: Vec2,
    /// RMS radius about the centroid, mm.
    pub rms_radius_mm: f64,
    /// Largest distance from the centroid, mm.
    pub geometric_radius_mm: f64,
    /// The chief ray's image point (pupil centre), mm.
    pub chief: Option<Vec2>,
}

impl SpotDiagram {
    /// Traces the pattern through the system.
    ///
    /// # Errors
    /// The launch errors of [`Launcher::launch`].
    pub fn compute(
        system: &ResolvedSystem,
        field: Field,
        wavelength_nm: f64,
        pattern: PupilPattern,
        mode: AimingMode,
    ) -> Result<Self> {
        let launcher = Launcher::new(system, wavelength_nm)?.with_mode(mode);
        Self::compute_with(&launcher, field, pattern)
    }

    /// Traces the pattern with a prepared launcher (which may carry a pupil
    /// radius override or a tolerance).
    ///
    /// # Errors
    /// The launch errors of [`Launcher::launch`].
    pub fn compute_with(launcher: &Launcher<'_>, field: Field, pattern: PupilPattern) -> Result<Self> {
        let hits = Hits::trace(launcher, field, pattern)?;
        Ok(hits.diagram(field, launcher.wavelength_nm(), |hit| Vec2::new(hit.x, hit.y)))
    }

    /// Builds the statistics of an existing point set.
    #[must_use]
    pub fn from_points(field: Field, wavelength_nm: f64, points: Vec<SpotPoint>) -> Self {
        let used: Vec<Vec2> = points.iter().filter_map(|p| p.point).collect();
        let (centroid, rms_radius_mm, geometric_radius_mm) = statistics(&used);
        Self {
            field,
            wavelength_nm,
            points,
            centroid,
            rms_radius_mm,
            geometric_radius_mm,
            chief: None,
        }
    }

    /// Number of rays that reached the image.
    #[must_use]
    pub fn used(&self) -> usize {
        self.points.iter().filter(|p| p.point.is_some()).count()
    }

    /// Number of rays an aperture, a miss, absorption or an evanescent order
    /// removed.
    #[must_use]
    pub fn blocked(&self) -> usize {
        self.points.iter().filter(|p| p.point.is_none()).count()
    }

    /// The unblocked image points.
    #[must_use]
    pub fn coordinates(&self) -> Vec<Vec2> {
        self.points.iter().filter_map(|p| p.point).collect()
    }

    /// The maximum distance from the centroid, i.e. the geometric spot radius.
    #[must_use]
    pub fn radius_from(&self, origin: Vec2) -> f64 {
        self.points
            .iter()
            .filter_map(|p| p.point)
            .map(|p| (p - origin).norm())
            .fold(0.0_f64, f64::max)
    }
}

/// The image hits of a sampled pupil, in the image's local frame.
struct Hits {
    rays: Vec<(Pupil, Option<Vec3>, Option<BlockReason>)>,
    chief: Option<Vec3>,
}

impl Hits {
    fn trace(launcher: &Launcher<'_>, field: Field, pattern: PupilPattern) -> Result<Self> {
        let mut rays = Vec::with_capacity(pattern.count());
        let mut chief = None;
        let pupils = pattern.points();
        let traces = launcher.trace_pupils(field, &pupils)?;
        for (pupil, result) in pupils.into_iter().zip(traces) {
            let blocked = result.summary.blocked;
            let hit = result.image.filter(|_| blocked.is_none()).map(|r| r.local);
            if pupil == Pupil::on_axis() {
                chief = hit;
            }
            rays.push((pupil, hit, blocked));
        }
        if matches!(pattern, PupilPattern::Sobol { .. }) && chief.is_none() {
            chief = launcher
                .trace_pupils(field, &[Pupil::on_axis()])?
                .first()
                .filter(|result| result.summary.blocked.is_none())
                .and_then(|result| result.image)
                .map(|r| r.local);
        }
        Ok(Self { rays, chief })
    }

    /// The diagram of the hits as `flatten` maps them.
    fn diagram(&self, field: Field, wavelength_nm: f64, flatten: impl Fn(&Vec3) -> Vec2) -> SpotDiagram {
        let points = self
            .rays
            .iter()
            .map(|(pupil, hit, blocked)| SpotPoint {
                pupil: *pupil,
                point: hit.as_ref().map(&flatten),
                blocked: *blocked,
            })
            .collect();
        SpotDiagram {
            chief: self.chief.as_ref().map(&flatten),
            ..SpotDiagram::from_points(field, wavelength_nm, points)
        }
    }
}

/// A spot measured on the image surface instead of in projection.
///
/// A spot is small against the radius of the image, so the tangent plane and the
/// distances in space nearly agree. Where they do not, the spot is too large for
/// one plane.
#[derive(Debug, Clone)]
pub struct SurfaceSpot {
    /// The tangent plane at the chief ray's image point.
    pub plane: TangentPlane,
    /// The spot in that plane. Its coordinates count from the contact point.
    ///
    /// [`Mtf::geometric_from_spot`](super::Mtf::geometric_from_spot) and
    /// [`GeometricPsf::from_spot`](super::GeometricPsf::from_spot) take it as any
    /// other diagram.
    pub diagram: SpotDiagram,
    /// Centroid of the hits in space, image-local mm. It lies off a curved surface.
    pub centroid: Vec3,
    /// RMS distance in space from [`Self::centroid`], mm.
    pub rms_radius_mm: f64,
    /// Largest distance in space from [`Self::centroid`], mm.
    pub geometric_radius_mm: f64,
}

impl SurfaceSpot {
    /// Traces the pattern with a prepared launcher.
    ///
    /// # Errors
    /// The launch errors of [`Launcher::launch`] and the errors of
    /// [`TangentPlane::at_field`].
    pub fn compute_with(launcher: &Launcher<'_>, field: Field, pattern: PupilPattern) -> Result<Self> {
        let plane = TangentPlane::at_field(launcher, field)?;
        let hits = Hits::trace(launcher, field, pattern)?;
        let used: Vec<Vec3> = hits.rays.iter().filter_map(|ray| ray.1).collect();
        let n = used.len().max(1) as f64;
        let centroid = used.iter().sum::<Vec3>() / n;
        let squares = || used.iter().map(|hit| (hit - centroid).norm_squared());
        Ok(Self {
            plane,
            diagram: hits.diagram(field, launcher.wavelength_nm(), |hit| plane.project(hit)),
            centroid,
            rms_radius_mm: (squares().sum::<f64>() / n).sqrt(),
            geometric_radius_mm: squares().fold(0.0, f64::max).sqrt(),
        })
    }
}

/// Centroid, RMS radius and geometric radius of a point set.
///
/// An empty set reports zeros; a single point reports zero radii, which is the
/// honest answer for a perfectly corrected axial point.
#[must_use]
pub fn statistics(points: &[Vec2]) -> (Vec2, f64, f64) {
    if points.is_empty() {
        return (Vec2::zeros(), 0.0, 0.0);
    }
    let n = points.len() as f64;
    let centroid = points.iter().fold(Vec2::zeros(), |a, p| a + p) / n;
    let mean_square = points.iter().map(|p| (p - centroid).norm_squared()).sum::<f64>() / n;
    let geometric = points.iter().map(|p| (p - centroid).norm()).fold(0.0_f64, f64::max);
    (centroid, mean_square.max(0.0).sqrt(), geometric)
}

/// One sampled point of a ray fan.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FanPoint {
    /// Normalized pupil coordinate.
    pub pupil: Pupil,
    /// Image-local transverse coordinate in mm, perpendicular to the fan axis
    /// (`y` for a tangential fan, `x` for a sagittal one). On a curved image it is
    /// projected on the vertex plane.
    pub transverse_mm: Option<f64>,
    /// Why the ray did not reach the image, if it did not.
    pub blocked: Option<BlockReason>,
}

/// A transverse ray fan: image height against pupil coordinate.
#[derive(Debug, Clone, PartialEq)]
pub struct RayFan {
    /// The field the fan was traced for.
    pub field: Field,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Which plane the fan lies in.
    pub axis: FanAxis,
    /// The samples, from `−1` to `+1`.
    pub points: Vec<FanPoint>,
}

impl RayFan {
    /// Traces a fan of `samples` rays across the pupil.
    ///
    /// # Errors
    /// The launch errors of [`Launcher::launch`].
    pub fn compute(
        system: &ResolvedSystem,
        field: Field,
        wavelength_nm: f64,
        axis: FanAxis,
        samples: usize,
        mode: AimingMode,
    ) -> Result<Self> {
        let launcher = Launcher::new(system, wavelength_nm)?.with_mode(mode);
        Self::compute_with(&launcher, field, axis, samples)
    }

    /// Traces a fan with a prepared launcher.
    ///
    /// # Errors
    /// The launch errors of [`Launcher::launch`].
    pub fn compute_with(launcher: &Launcher<'_>, field: Field, axis: FanAxis, samples: usize) -> Result<Self> {
        let mut points = Vec::new();
        let pupils = PupilPattern::fan_points(axis, samples);
        let traces = launcher.trace_pupils(field, &pupils)?;
        for (pupil, result) in pupils.into_iter().zip(traces) {
            let transverse_mm = result
                .image
                .filter(|_| result.summary.blocked.is_none())
                .map(|r| match axis {
                    FanAxis::Tangential => r.local.y,
                    FanAxis::Sagittal => r.local.x,
                });
            points.push(FanPoint {
                pupil,
                transverse_mm,
                blocked: result.summary.blocked,
            });
        }
        Ok(Self {
            field,
            wavelength_nm: launcher.wavelength_nm(),
            axis,
            points,
        })
    }

    /// The transverse values of the unblocked samples.
    #[must_use]
    pub fn values(&self) -> Vec<f64> {
        self.points.iter().filter_map(|p| p.transverse_mm).collect()
    }

    /// The pupil coordinates matching [`RayFan::values`].
    #[must_use]
    pub fn abscissae(&self) -> Vec<f64> {
        self.points
            .iter()
            .filter(|p| p.transverse_mm.is_some())
            .map(|p| match self.axis {
                FanAxis::Tangential => p.pupil.py,
                FanAxis::Sagittal => p.pupil.px,
            })
            .collect()
    }

    /// Peak-to-valley transverse aberration in mm.
    #[must_use]
    pub fn peak_to_valley_mm(&self) -> f64 {
        let values = self.values();
        match (
            values.iter().copied().reduce(f64::min),
            values.iter().copied().reduce(f64::max),
        ) {
            (Some(lo), Some(hi)) => hi - lo,
            _ => 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn statistics_of_a_symmetric_cloud() {
        let points = vec![
            Vec2::new(1.0, 0.0),
            Vec2::new(-1.0, 0.0),
            Vec2::new(0.0, 1.0),
            Vec2::new(0.0, -1.0),
        ];
        let (centroid, rms, geo) = statistics(&points);
        assert!(centroid.norm() < 1e-15);
        assert!((rms - 1.0).abs() < 1e-15);
        assert!((geo - 1.0).abs() < 1e-15);
    }

    #[test]
    fn an_empty_cloud_has_zero_radii() {
        let (centroid, rms, geo) = statistics(&[]);
        assert_eq!(centroid, Vec2::zeros());
        assert_eq!((rms, geo), (0.0, 0.0));
    }

    #[test]
    fn a_single_point_has_no_size() {
        let (centroid, rms, geo) = statistics(&[Vec2::new(3.0, -2.0)]);
        assert!((centroid - Vec2::new(3.0, -2.0)).norm() < 1e-15);
        assert_eq!((rms, geo), (0.0, 0.0));
    }
}
