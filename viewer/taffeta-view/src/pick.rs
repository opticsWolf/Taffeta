use taffeta_core::{Ray, Result, Vec3};

use taffeta_export::mesh::UNBOUNDED_RADIUS_MM;

use crate::{Role, ViewScene};

/// A section plane in world space. Positive signed distance is clipped.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SectionPlane {
    /// Point on the plane.
    pub origin: Vec3,
    /// Unit normal pointing towards the clipped half.
    pub normal: Vec3,
}

impl SectionPlane {
    /// Signed offset in millimetres from the plane.
    pub fn distance(&self, point: Vec3) -> f64 {
        self.normal.dot(&(point - self.origin))
    }
}

/// The nearest visible hit on an analytic surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pick {
    /// Index of the selected display element.
    pub element: usize,
    /// Index of the selected surface within the element.
    pub surface: usize,
    /// Exact world-space hit point, in millimetres.
    pub point: Vec3,
    /// World-space hit normal, oriented towards the camera.
    pub normal: Vec3,
    /// Distance from the camera ray origin, in millimetres.
    pub distance: f64,
}

/// Section planes and exact picking for a display scene.
pub trait Picking {
    /// Construct a longitudinal section through the first optical surface's
    /// resolved axis. The preferred normal preserves the meridional fan in
    /// sequential layouts and the expansion axis of a waveguide plate.
    fn section_plane(&self) -> SectionPlane;

    /// Find a forward, unvignetted hit using the original analytic surfaces.
    fn pick(&self, ray: &Ray, section: Option<SectionPlane>) -> Result<Option<Pick>>;
}

impl Picking for ViewScene {
    fn section_plane(&self) -> SectionPlane {
        let frame = self
            .elements
            .iter()
            .flat_map(|e| &e.surfaces)
            .next()
            .map(|s| s.surface.frame);
        let (origin, axis) = frame.map_or((Vec3::zeros(), Vec3::z()), |frame| {
            (frame.origin(), frame.axis())
        });
        let has_plate = self.elements.iter().any(|e| e.role == Role::Plate);
        let preferred = if has_plate { Vec3::y() } else { Vec3::x() };
        let up = if axis.dot(&preferred).abs() >= 0.9 {
            Vec3::z()
        } else {
            preferred
        };
        let normal = (up - axis * up.dot(&axis)).normalize();
        SectionPlane { origin, normal }
    }

    fn pick(&self, ray: &Ray, section: Option<SectionPlane>) -> Result<Option<Pick>> {
        const EPS_MM: f64 = 1e-8;
        let mut nearest: Option<(Pick, bool)> = None;
        for (element, object) in self.elements.iter().enumerate() {
            let overlay = matches!(
                object.role,
                Role::InCoupler | Role::OutCoupler | Role::Fold | Role::Prism
            );
            for (surface, face) in object.surfaces.iter().enumerate() {
                let mut min = EPS_MM;
                while let Some(hit) = face.surface.intersect(ray, min)? {
                    if hit.vignetted || hit.global.t < min {
                        break;
                    }
                    if face.surface.aperture.is_none()
                        && hit.local.point.xy().norm() > UNBOUNDED_RADIUS_MM
                    {
                        break;
                    }
                    if section.is_some_and(|plane| plane.distance(hit.global.point) > EPS_MM) {
                        min = hit.global.t + EPS_MM;
                        if min <= hit.global.t {
                            break;
                        }
                        continue;
                    }
                    let distance = hit.global.t;
                    if nearest.is_none_or(|(old, old_overlay)| {
                        distance < old.distance - EPS_MM
                            || ((distance - old.distance).abs() <= EPS_MM
                                && overlay
                                && !old_overlay)
                    }) {
                        nearest = Some((
                            Pick {
                                element,
                                surface,
                                point: hit.global.point,
                                normal: hit.global.normal,
                                distance,
                            },
                            overlay,
                        ));
                    }
                    break;
                }
            }
        }
        Ok(nearest.map(|(pick, _)| pick))
    }
}
