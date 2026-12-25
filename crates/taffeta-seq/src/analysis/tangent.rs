//! The tangent plane of a curved image, for spots and frequencies measured along
//! the surface instead of in projection on the vertex plane.

use taffeta_core::surface_map::{LocalAxes, smooth_shape};
use taffeta_core::types::{Vec2, Vec3};
use taffeta_core::{Frame, Surface};

use crate::aiming::Launcher;
use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};

/// A plane that touches the image surface, in the image's local frame.
///
/// Its axes are the image's own, turned by the shortest rotation that takes the
/// image's `z` to the normal ([`LocalAxes`]). For a field in `y` on a surface of
/// revolution, `y` then runs along the meridian. On a flat image the plane is the
/// image itself, with its origin at the contact point.
#[derive(Debug, Clone, Copy)]
pub struct TangentPlane {
    /// The contact point, mm.
    pub point: Vec3,
    /// The unit axes in the plane, and the normal on the image's `+z` side.
    pub axes: LocalAxes,
}

impl TangentPlane {
    /// The plane at `point`, a point on `surface` in the surface's own frame.
    ///
    /// # Errors
    /// [`SeqError::Core`] for a surface without a normal everywhere; see
    /// [`taffeta_core::surface_map`].
    pub fn at(surface: &Surface, point: Vec3) -> Result<Self> {
        let geometry = surface.geometry.as_ref();
        smooth_shape(geometry)?;
        Ok(Self {
            point,
            axes: LocalAxes::curved(&Frame::identity(), geometry, &point)?,
        })
    }

    /// The plane where the chief ray of `field` meets the image.
    ///
    /// Without a chief ray, as behind a central obscuration, it is the plane above
    /// the mean of the marginal rays' image points.
    ///
    /// # Errors
    /// The launch errors of [`Launcher::launch`], [`SeqError::NoSurfaces`] without
    /// an image, [`SeqError::Analysis`] when none of these rays reaches it, and the
    /// errors of [`Self::at`].
    pub fn at_field(launcher: &Launcher<'_>, field: Field) -> Result<Self> {
        let image = &launcher.system().image().ok_or(SeqError::NoSurfaces)?.surface;
        let hits = |pupils: &[Pupil]| -> Result<Vec<Vec3>> {
            let traces = launcher.trace_pupils(field, pupils)?;
            Ok(traces.iter().filter_map(|t| t.image).map(|r| r.local).collect())
        };
        if let Some(&chief) = hits(&[Pupil::on_axis()])?.first() {
            return Self::at(image, chief);
        }
        let rim = hits(&MARGINAL)?;
        let mean = rim.iter().sum::<Vec3>() / rim.len().max(1) as f64;
        let sag = image.geometry.sag(mean.x, mean.y).filter(|_| !rim.is_empty());
        let z = sag.ok_or_else(|| {
            SeqError::Analysis("neither the chief ray nor a marginal ray reaches the image to find its slope".into())
        })?;
        Self::at(image, Vec3::new(mean.x, mean.y, z))
    }

    /// A point of the image's local frame, projected at right angles on the plane.
    #[must_use]
    pub fn project(&self, local: &Vec3) -> Vec2 {
        let offset = local - self.point;
        Vec2::new(offset.dot(&self.axes.x), offset.dot(&self.axes.y))
    }

    /// The angle in degrees between the plane and the image's vertex plane.
    #[must_use]
    pub fn slope_deg(&self) -> f64 {
        self.axes.z.x.hypot(self.axes.z.y).atan2(self.axes.z.z).to_degrees()
    }
}

/// The marginal rays: both ends of pupil `x`, then of pupil `y`.
pub(super) const MARGINAL: [Pupil; 4] = [
    Pupil { px: -1.0, py: 0.0 },
    Pupil { px: 1.0, py: 0.0 },
    Pupil { px: 0.0, py: -1.0 },
    Pupil { px: 0.0, py: 1.0 },
];
