//! A generic base shape plus a Noll-indexed Zernike sag departure.
//!
//! The conic-base [`Zernike`](super::Zernike) geometry is the rotationally fast
//! path for a conic with a freeform departure. ISO 10110 form tolerances also
//! apply to asphere bases, so [`SagDelta`] carries any [`Geometry`] as the base
//! and adds the Zernike terms of a [`Zernike`] on top. The `Zernike`'s own
//! curvature and conic constant are ignored: use [`Zernike`](super::Zernike)
//! directly when the base is a conic, or construct the delta with
//! [`Zernike::delta`](super::Zernike::delta).

use std::sync::Arc;

use nalgebra::Matrix3;

use super::{Geometry, RadialProfile, Shape, Zernike, make_hit, newton, shape_operator_fd};
use crate::aperture::Aperture;
use crate::types::{Hit, Ray, Vec3};

/// A base surface plus a Zernike sag departure.
///
/// ```text
/// z(x, y) = z_base(x, y) + Σ C_j Z_j(x / r_norm, y / r_norm)
/// ```
///
/// only the Zernike part of [`SagDelta::zernike`] is added. Its base conic
/// fields are ignored, so a delta built with `Zernike::delta` (zero base) and
/// one built with the same coefficients are equivalent. A zero-coefficient
/// delta delegates every geometry door to `base` bit for bit and keeps the
/// base's radial [`Geometry::radial_profile`] so the packet solver still sees a
/// plain conic or asphere.
#[derive(Debug, Clone)]
pub struct SagDelta {
    /// The base shape, for example a conic or an asphere.
    pub base: Arc<dyn Geometry>,
    /// The Zernike departure; only its Zernike polynomial terms are used.
    pub zernike: Zernike,
    /// Lateral position `[x, y]` of the Zernike centre in mm.
    pub decenter_mm: [f64; 2],
}

impl SagDelta {
    /// A base plus the Zernike departure `zernike`.
    #[must_use]
    pub fn new(base: Arc<dyn Geometry>, zernike: Zernike) -> Self {
        Self {
            base,
            zernike,
            decenter_mm: [0.0; 2],
        }
    }

    /// Moves the centre of the Zernike terms to `[x, y]` mm.
    #[must_use]
    pub fn with_decenter(mut self, decenter_mm: [f64; 2]) -> Self {
        self.decenter_mm = decenter_mm;
        self
    }

    /// The departure and its gradient at `(x, y)`.
    fn departure(&self, x: f64, y: f64) -> (f64, f64, f64) {
        self.zernike
            .zernike_part(x - self.decenter_mm[0], y - self.decenter_mm[1])
    }

    /// A base plus Noll-indexed Zernike coefficients over `norm_radius_mm`.
    ///
    /// # Errors
    /// See [`Zernike::delta`].
    pub fn from_coefficients(
        base: Arc<dyn Geometry>,
        norm_radius_mm: f64,
        coefficients: Vec<(usize, f64)>,
    ) -> crate::Result<Self> {
        Ok(Self::new(base, Zernike::delta(norm_radius_mm, coefficients)?))
    }

    /// Whether the departure has no non-zero coefficient.
    #[must_use]
    pub fn is_zero_delta(&self) -> bool {
        self.zernike.coefficients.iter().all(|&(_, c)| c == 0.0)
    }

    /// The intersection behind both [`Geometry`] doors.
    fn solve(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let seed = newton::seed(ray, t_min, aperture, self.base.base_conic())?;
        let t = newton::refine(ray, seed, |x, y| self.sag(x, y), |x, y| self.sag_gradient(x, y))?;
        let point = ray.at(t);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t, point, normal))
    }
}

impl Geometry for SagDelta {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::ZernikeDeparture {
            base: Box::new(self.base.shape()?),
            departure: self.zernike.clone(),
            decenter_mm: self.decenter_mm,
        })
    }

    fn radial_profile(&self) -> Option<RadialProfile<'_>> {
        if self.is_zero_delta() {
            self.base.radial_profile()
        } else {
            None
        }
    }

    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        if self.is_zero_delta() {
            return self.base.sag(x, y);
        }
        let base = self.base.sag(x, y)?;
        let (departure, _, _) = self.departure(x, y);
        Some(base + departure)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        if self.is_zero_delta() {
            return self.base.sag_gradient(x, y);
        }
        let (mut zx, mut zy) = self.base.sag_gradient(x, y)?;
        let (_, dx, dy) = self.departure(x, y);
        zx += dx;
        zy += dy;
        Some((zx, zy))
    }

    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        if self.is_zero_delta() {
            self.base.shape_operator(p)
        } else {
            shape_operator_fd(self, p)
        }
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        if self.is_zero_delta() {
            self.base.intersect(ray, t_min, aperture)
        } else {
            self.solve(ray, t_min, aperture)
        }
    }

    fn intersect_in_aperture(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        if self.is_zero_delta() {
            self.base.intersect_in_aperture(ray, t_min, aperture)
        } else {
            self.solve(ray, t_min, aperture)
        }
    }

    fn paraxial_curvature(&self) -> f64 {
        self.base.paraxial_curvature()
    }

    fn base_conic(&self) -> Option<super::Conic> {
        self.base.base_conic()
    }

    fn radial_coefficients(&self) -> (&[f64], &[f64]) {
        if self.is_zero_delta() {
            self.base.radial_coefficients()
        } else {
            (&[], &[])
        }
    }

    fn is_rotationally_symmetric(&self) -> bool {
        if self.is_zero_delta() {
            return self.base.is_rotationally_symmetric();
        }
        self.base.is_rotationally_symmetric()
            && self.decenter_mm == [0.0; 2]
            && self
                .zernike
                .coefficients
                .iter()
                .all(|&(j, c)| c == 0.0 || super::noll_to_nm(j).is_some_and(|(_, m)| m == 0))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::{Asphere, Conic, Zernike};
    use crate::types::{Ray, Vec3, lines};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn ray(origin: [f64; 3], direction: [f64; 3]) -> crate::Result<Ray> {
        Ray::new(Vec3::from(origin), Vec3::from(direction), lines::D, 1.0)
    }

    #[test]
    fn zero_delta_is_bit_identical_to_the_base() -> TestResult {
        let base: Arc<dyn Geometry> = Arc::new(Asphere::from_curvature(0.02, -0.5, vec![0.0, 1e-5])?);
        let delta = SagDelta::from_coefficients(Arc::clone(&base), 10.0, vec![(5, 0.0), (6, 0.0)])?;
        assert!(delta.is_zero_delta());
        assert!(delta.radial_profile().is_some(), "the packet fast path must survive");
        for (x, y) in [(0.0, 0.0), (2.5, -1.25), (7.0, 4.0)] {
            let a = base.sag(x, y).map(f64::to_bits);
            let b = delta.sag(x, y).map(f64::to_bits);
            assert_eq!(a, b, "sag at ({x}, {y})");
            let ga = base.sag_gradient(x, y);
            let gb = delta.sag_gradient(x, y);
            assert_eq!(
                ga.map(|(zx, zy)| (zx.to_bits(), zy.to_bits())),
                gb.map(|(zx, zy)| (zx.to_bits(), zy.to_bits())),
                "gradient at ({x}, {y})"
            );
        }
        let r = ray([0.5, -0.3, -10.0], [0.01, 0.02, 1.0])?;
        let hit_a = base.intersect(&r, 0.0, None).ok_or("base hit")?;
        let hit_b = delta.intersect(&r, 0.0, None).ok_or("delta hit")?;
        assert_eq!(hit_a.t.to_bits(), hit_b.t.to_bits());
        assert_eq!(hit_a.point.map(f64::to_bits), hit_b.point.map(f64::to_bits));
        Ok(())
    }

    #[test]
    fn sag_and_gradient_add_the_zernike_departure_to_an_asphere() -> TestResult {
        let base = Asphere::from_curvature(0.02, -0.5, vec![0.0, 1e-5])?;
        let zernike = Zernike::delta(8.0, vec![(5, 0.0004), (6, -0.0002), (11, 0.0001)])?;
        let delta = SagDelta::new(Arc::new(base.clone()), zernike.clone());
        assert!(!delta.is_zero_delta());
        assert!(!delta.is_rotationally_symmetric(), "astigmatism is not rotational");
        for (x, y) in [(0.0, 0.0), (1.5, 2.0), (-3.0, 4.5), (6.0, -2.0)] {
            let expected = base.sag(x, y).ok_or("base sag")? + zernike.sag(x, y).ok_or("zernike sag")?;
            let got = delta.sag(x, y).ok_or("delta sag")?;
            assert!((got - expected).abs() < 1e-15, "sag at ({x}, {y}): {got} vs {expected}");

            let h = 1e-6;
            let gx = (delta.sag(x + h, y).ok_or("sag")? - delta.sag(x - h, y).ok_or("sag")?) / (2.0 * h);
            let gy = (delta.sag(x, y + h).ok_or("sag")? - delta.sag(x, y - h).ok_or("sag")?) / (2.0 * h);
            let (ax, ay) = delta.sag_gradient(x, y).ok_or("gradient")?;
            assert!((ax - gx).abs() < 1e-9, "∂z/∂x at ({x}, {y}): {ax} vs {gx}");
            assert!((ay - gy).abs() < 1e-9, "∂z/∂y at ({x}, {y}): {ay} vs {gy}");
        }
        Ok(())
    }

    #[test]
    fn intersection_lands_on_the_departed_surface() -> TestResult {
        let base = Asphere::from_curvature(0.02, -0.5, vec![0.0, 1e-5])?;
        let delta = SagDelta::from_coefficients(Arc::new(base), 8.0, vec![(5, 0.001)])?;
        let r = ray([0.7, -0.4, -15.0], [0.01, -0.02, 1.0])?;
        let hit = delta.intersect(&r, 0.0, None).ok_or("hit")?;
        let z = delta.sag(hit.point.x, hit.point.y).ok_or("sag")?;
        assert!((hit.point.z - z).abs() < 1e-10, "hit z {} vs sag {z}", hit.point.z);
        assert!(hit.t > 0.0);
        Ok(())
    }

    #[test]
    fn a_conic_base_can_use_the_existing_zernike_geometry() -> TestResult {
        // The design note: for a conic base the existing Zernike is enough.
        let conic: Arc<dyn Geometry> = Arc::new(Conic::from_curvature(0.02, 0.0)?);
        let zernike = Zernike::from_curvature(0.02, 0.0, 8.0, vec![(5, 0.001)])?;
        let delta = SagDelta::new(conic, Zernike::delta(8.0, vec![(5, 0.001)])?);
        for (x, y) in [(0.0, 0.0), (2.0, 3.0), (-4.0, 1.5)] {
            let a = zernike.sag(x, y).ok_or("zernike sag")?;
            let b = delta.sag(x, y).ok_or("delta sag")?;
            assert!((a - b).abs() < 1e-15, "sag at ({x}, {y}): {a} vs {b}");
        }
        Ok(())
    }
}
