use taffeta_core::nalgebra::{Isometry3, Matrix4, Orthographic3, Perspective3, Point3};
use taffeta_core::{Vec2, Vec3};

/// Available viewport projections and their world axes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CameraView {
    /// Free perspective orbit.
    #[default]
    Perspective,
    /// Orthographic XY plane.
    Top,
    /// Orthographic XZ plane.
    Side,
    /// Orthographic YZ plane.
    Front,
}

/// Orbit or orthographic camera in world millimetres.
#[derive(Clone, Debug, PartialEq)]
pub struct Camera {
    /// Projection and orientation.
    pub kind: CameraView,
    /// View an orthographic plane from the opposite side.
    pub reversed: bool,
    /// Half-depth of the fitted orthographic scene in millimetres.
    pub ortho_depth: f64,
    /// Orbit pivot.
    pub target: Vec3,
    /// Distance from the pivot, in millimetres.
    pub distance: f64,
    /// Angle from positive Z towards positive X, in radians.
    pub yaw: f64,
    /// Elevation above the XZ plane, in radians.
    pub pitch: f64,
}

impl Default for Camera {
    fn default() -> Self {
        Self {
            kind: CameraView::Perspective,
            reversed: false,
            ortho_depth: 0.0,
            target: Vec3::zeros(),
            distance: 45.0,
            yaw: 0.8,
            pitch: 0.5,
        }
    }
}

impl Camera {
    const FOV_Y: f64 = std::f64::consts::FRAC_PI_4;

    /// Camera position in world coordinates.
    pub fn eye(&self) -> Vec3 {
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        let axis = match self.kind {
            CameraView::Perspective => Vec3::new(sy * cp, sp, cy * cp),
            CameraView::Top => Vec3::z(),
            CameraView::Side => Vec3::y(),
            CameraView::Front => Vec3::x(),
        };
        let sign = if self.reversed && self.kind != CameraView::Perspective {
            -1.0
        } else {
            1.0
        };
        self.target + sign * self.distance * axis
    }

    /// World-to-view matrix, looking down negative view Z.
    pub fn view(&self) -> Matrix4<f64> {
        let up = if self.kind == CameraView::Side {
            Vec3::x()
        } else {
            Vec3::y()
        };
        Isometry3::look_at_rh(&Point3::from(self.eye()), &Point3::from(self.target), &up)
            .to_homogeneous()
    }

    /// View-to-clip projection with depth in the wgpu zero-to-one range.
    pub fn projection(&self, aspect: f64) -> Matrix4<f64> {
        let mut projection = if self.kind == CameraView::Perspective {
            Perspective3::new(
                aspect,
                Self::FOV_Y,
                self.distance * 0.001,
                self.distance * 100.0,
            )
            .to_homogeneous()
        } else {
            let h = self.distance * (Self::FOV_Y * 0.5).tan();
            Orthographic3::new(
                -h * aspect,
                h * aspect,
                -h,
                h,
                -self.ortho_near_offset(),
                (self.distance * 100.0).max(self.distance + self.ortho_depth),
            )
            .to_homogeneous()
        };
        let depth = (projection.row(2) + projection.row(3)) * 0.5;
        projection.set_row(2, &depth);
        projection
    }

    /// Orbit by horizontal and vertical angles in radians.
    pub fn orbit(&mut self, yaw: f64, pitch: f64) {
        if self.kind != CameraView::Perspective {
            return;
        }
        self.yaw = (self.yaw + yaw).rem_euclid(std::f64::consts::TAU);
        let limit = std::f64::consts::FRAC_PI_2 - 0.001;
        self.pitch = (self.pitch + pitch).clamp(-limit, limit);
    }

    /// Enter perspective orbit from the current view direction, keeping the pivot and zoom.
    pub fn enter_orbit(&mut self) {
        if self.kind == CameraView::Perspective {
            return;
        }
        let direction = (self.eye() - self.target).normalize();
        let (yaw, pitch) = if self.kind == CameraView::Side {
            let yaw = if self.reversed {
                std::f64::consts::FRAC_PI_2
            } else {
                -std::f64::consts::FRAC_PI_2
            };
            (
                yaw,
                direction.y.signum() * (std::f64::consts::FRAC_PI_2 - 0.001),
            )
        } else {
            (direction.x.atan2(direction.z), 0.0)
        };
        self.kind = CameraView::Perspective;
        self.reversed = false;
        self.yaw = yaw;
        self.pitch = pitch;
    }

    /// Move the pivot so a dragged point follows the pointer.
    pub fn pan(&mut self, delta: Vec2, viewport_height: f64) {
        let scale = 2.0 * self.distance * (Self::FOV_Y * 0.5).tan() / viewport_height;
        let view = self.view();
        self.target += scale
            * (-delta.x * view.fixed_view::<1, 3>(0, 0).transpose()
                + delta.y * view.fixed_view::<1, 3>(1, 0).transpose());
    }

    /// Zoom by a logarithmic increment around the pivot.
    pub fn zoom(&mut self, delta: f64) {
        self.distance = (self.distance * (-delta).exp()).clamp(0.001, 1.0e9);
    }

    /// Frame a bounding sphere even in a narrow viewport.
    pub fn fit(&mut self, center: Vec3, radius: f64, aspect: f64) {
        self.target = center;
        let vertical = Self::FOV_Y * 0.5;
        let horizontal = (vertical.tan() * aspect).atan();
        self.distance = 1.1 * radius.max(0.001) / vertical.min(horizontal).sin();
    }

    /// Frame points along the actual horizontal and vertical camera axes.
    /// The depth extent is kept in the orthographic clipping volume.
    pub fn fit_orthographic(&mut self, points: impl IntoIterator<Item = Vec3>, aspect: f64) {
        let view = self.view();
        let axes = view.fixed_view::<3, 3>(0, 0).into_owned();
        let mut points = points.into_iter().map(|world| axes * world);
        let Some(first) = points.next() else {
            return;
        };
        let (min, max) = points.fold((first, first), |(min, max), p| (min.inf(&p), max.sup(&p)));
        let half = (max - min) * 0.5;
        self.target = axes.transpose() * ((max + min) * 0.5);
        self.distance = 1.12 * half.y.max(half.x / aspect).max(0.001) / (Self::FOV_Y * 0.5).tan();
        self.ortho_depth = half.z * 1.12;
    }

    fn ortho_near_offset(&self) -> f64 {
        (self.distance * 10.0).max(self.ortho_depth)
    }

    /// Return the eye and unit ray through an NDC point (positive Y up).
    pub fn screen_ray(&self, ndc: Vec2, aspect: f64) -> (Vec3, Vec3) {
        let scale = (Self::FOV_Y * 0.5).tan();
        let offset = Vec3::new(ndc.x * aspect * scale, ndc.y * scale, 0.0);
        let view = self.view();
        let rotation = view.fixed_view::<3, 3>(0, 0).transpose();
        if self.kind == CameraView::Perspective {
            let direction = rotation * (offset - Vec3::z());
            (self.eye(), direction.normalize())
        } else {
            let direction = -(rotation * Vec3::z());
            (
                self.eye() + self.distance * (rotation * offset)
                    - self.ortho_near_offset() * direction,
                direction,
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orthographic_fit_uses_projected_extent_and_margin() {
        for kind in [CameraView::Top, CameraView::Side, CameraView::Front] {
            let mut camera = Camera {
                kind,
                ..Camera::default()
            };
            let points = [Vec3::new(-8., -16., -70.), Vec3::new(12., -12., 90.)];
            let aspect = 1.5;
            camera.fit_orthographic(points, aspect);
            let screen_extent = points
                .into_iter()
                .map(|p| {
                    let clip = camera.projection(aspect)
                        * camera.view()
                        * Point3::from(p).to_homogeneous();
                    clip.x.abs().max(clip.y.abs())
                })
                .fold(0.0, f64::max);
            assert!((screen_extent - 1.0 / 1.12).abs() < 1e-10);
            if kind == CameraView::Side {
                let longitudinal = camera.view() * Vec3::z().push(0.0);
                assert!(longitudinal.x > 0.999);
            }
        }
    }

    #[test]
    fn orbit_preserves_radius_and_center_ray() {
        let mut camera = Camera::default();
        camera.orbit(0.7, -0.3);
        let (eye, direction) = camera.screen_ray(Vec2::zeros(), 2.0);
        assert!(((eye - camera.target).norm() - camera.distance).abs() < 1e-12);
        assert!((eye + direction * camera.distance - camera.target).norm() < 1e-12);
    }

    #[test]
    fn screen_ray_projects_back_to_cursor() {
        let mut camera = Camera::default();
        camera.pan(Vec2::new(23.0, -49.0), 400.0);
        camera.zoom(0.7);
        let ndc = Vec2::new(0.72, -0.31);
        let (eye, direction) = camera.screen_ray(ndc, 1.7);
        let point = Point3::from(eye + direction * 10.0);
        let clip = camera.projection(1.7) * camera.view() * point.to_homogeneous();
        assert!((clip.xy() / clip.w - ndc).norm() < 1e-12);
        assert!((0.0..1.0).contains(&(clip.z / clip.w)));
    }

    #[test]
    fn fit_uses_narrower_field_of_view() {
        let mut camera = Camera::default();
        let center = Vec3::new(2.0, 5.0, -7.0);
        camera.fit(center, 20.0, 1.0);
        let wide = camera.distance;
        camera.fit(center, 20.0, 0.5);
        assert!(camera.distance > wide);
        assert_eq!(camera.target, center);
    }

    #[test]
    fn orthographic_rays_are_parallel_and_project_to_the_cursor() {
        for (kind, reversed) in [CameraView::Top, CameraView::Side, CameraView::Front]
            .into_iter()
            .flat_map(|kind| [(kind, false), (kind, true)])
        {
            let camera = Camera {
                kind,
                reversed,
                ..Camera::default()
            };
            let ndc = Vec2::new(0.35, -0.65);
            let (origin, direction) = camera.screen_ray(ndc, 1.7);
            assert!((camera.screen_ray(Vec2::zeros(), 1.7).1 - direction).norm() < 1e-12);
            let point = Point3::from(origin + direction * camera.distance * 11.0);
            let clip = camera.projection(1.7) * camera.view() * point.to_homogeneous();
            assert!((clip.xy() / clip.w - ndc).norm() < 1e-12);
            assert!((0.0..1.0).contains(&(clip.z / clip.w)));
        }
    }

    #[test]
    fn entering_orbit_preserves_the_view_direction_and_zoom() {
        for kind in [CameraView::Top, CameraView::Side, CameraView::Front] {
            let mut camera = Camera {
                kind,
                reversed: true,
                ..Camera::default()
            };
            let eye = camera.eye();
            camera.enter_orbit();
            assert_eq!(camera.kind, CameraView::Perspective);
            assert!((camera.eye() - eye).norm() < 0.002 * camera.distance);
        }
    }
}
