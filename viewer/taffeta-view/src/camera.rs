use taffeta_core::nalgebra::{Isometry3, Matrix4, Perspective3, Point3};
use taffeta_core::{Vec2, Vec3};

/// Perspective orbit camera in world millimetres, with world Y up.
#[derive(Clone, Debug, PartialEq)]
pub struct Camera {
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
        self.target + self.distance * Vec3::new(sy * cp, sp, cy * cp)
    }

    /// World-to-view matrix, looking down negative view Z.
    pub fn view(&self) -> Matrix4<f64> {
        Isometry3::look_at_rh(
            &Point3::from(self.eye()),
            &Point3::from(self.target),
            &Vec3::y(),
        )
        .to_homogeneous()
    }

    /// View-to-clip projection with depth in the wgpu zero-to-one range.
    pub fn projection(&self, aspect: f64) -> Matrix4<f64> {
        let mut projection = Perspective3::new(
            aspect,
            Self::FOV_Y,
            self.distance * 0.001,
            self.distance * 100.0,
        )
        .to_homogeneous();
        let depth = (projection.row(2) + projection.row(3)) * 0.5;
        projection.set_row(2, &depth);
        projection
    }

    /// Orbit by horizontal and vertical angles in radians.
    pub fn orbit(&mut self, yaw: f64, pitch: f64) {
        self.yaw = (self.yaw + yaw).rem_euclid(std::f64::consts::TAU);
        let limit = std::f64::consts::FRAC_PI_2 - 0.001;
        self.pitch = (self.pitch + pitch).clamp(-limit, limit);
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

    /// Return the eye and unit ray through an NDC point (positive Y up).
    pub fn screen_ray(&self, ndc: Vec2, aspect: f64) -> (Vec3, Vec3) {
        let scale = (Self::FOV_Y * 0.5).tan();
        let direction = Vec3::new(ndc.x * aspect * scale, ndc.y * scale, -1.0);
        let world = self.view().fixed_view::<3, 3>(0, 0).transpose() * direction;
        (self.eye(), world.normalize())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
