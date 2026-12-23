//! The Fresnel lens surface: fine facets on a smooth substrate.
//!
//! The facets are taken as infinitely fine. A ray meets the **substrate** and
//! refracts as if the surface there had the slope of the substrate plus the
//! slope of the **facet profile**:
//!
//! ```text
//! where the ray lands:  z = z_substrate(x, y)
//! how it refracts:      ∇z = ∇z_substrate + ∇z_facets
//! ```
//!
//! That is the usual sequential model, good while the groove depth is small
//! next to the aperture. It gives ray directions, not wavefronts: the path
//! length through the individual grooves is not modelled, so phase results
//! (OPD, PSF, MTF from the wavefront) through such a surface mean nothing.
//! Draft faces and the light they lose are not modelled either.

use nalgebra::Matrix3;

use super::{Asphere, Geometry, Shape, make_hit};
use crate::aperture::Aperture;
use crate::types::{Hit, Ray, Vec3};

/// A facet profile on a substrate.
#[derive(Debug, Clone, PartialEq)]
pub struct Fresnel {
    /// The smooth shape the grooves are cut into; flat for most lenses.
    pub substrate: Asphere,
    /// The continuous profile the facets are cut from.
    pub facets: Asphere,
}

impl Fresnel {
    /// A facet profile on a substrate.
    #[must_use]
    pub fn new(substrate: Asphere, facets: Asphere) -> Self {
        Self { substrate, facets }
    }

    /// A facet profile on a flat substrate.
    #[must_use]
    pub fn flat(facets: Asphere) -> Self {
        Self {
            substrate: Asphere {
                curvature: 0.0,
                conic_constant: 0.0,
                even_coefficients: Vec::new(),
                odd_coefficients: Vec::new(),
            },
            facets,
        }
    }

    /// The slopes that decide refraction, substrate and facets together.
    fn facet_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let (sx, sy) = self.substrate.sag_gradient(x, y)?;
        let (fx, fy) = self.facets.sag_gradient(x, y)?;
        Some((sx + fx, sy + fy))
    }
}

impl Geometry for Fresnel {
    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        self.substrate.sag(x, y)
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        self.substrate.sag_gradient(x, y)
    }

    fn normal(&self, p: &Vec3) -> Option<Vec3> {
        let (zx, zy) = self.facet_gradient(p.x, p.y)?;
        Some(Vec3::new(zx, zy, -1.0).normalize())
    }

    /// `dn = S·dp` for a displacement along the *substrate*. The facet normal
    /// is not the substrate's, so `S` is not symmetric here: it reads the
    /// lateral displacement alone, which is what changes the facet slope.
    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        const STEP: f64 = 1e-5;
        let (zx, zy) = self.facet_gradient(p.x, p.y)?;
        let (right, left) = (
            self.facet_gradient(p.x + STEP, p.y)?,
            self.facet_gradient(p.x - STEP, p.y)?,
        );
        let (up, down) = (
            self.facet_gradient(p.x, p.y + STEP)?,
            self.facet_gradient(p.x, p.y - STEP)?,
        );
        let half = 0.5 / STEP;
        let (zxx, zyy) = ((right.0 - left.0) * half, (up.1 - down.1) * half);
        let zxy = 0.5 * ((right.1 - left.1) + (up.0 - down.0)) * half;
        let g = Vec3::new(zx, zy, -1.0);
        let inverse_length = 1.0 / g.norm();
        let n = g * inverse_length;
        let hessian = Matrix3::new(zxx, zxy, 0.0, zxy, zyy, 0.0, 0.0, 0.0, 0.0);
        Some((Matrix3::identity() - n * n.transpose()) * hessian * inverse_length)
    }

    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let landing = self.substrate.intersect(ray, t_min, aperture)?;
        let normal = self.normal(&landing.point)?;
        Some(make_hit(ray, landing.t, landing.point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        self.substrate.paraxial_curvature() + self.facets.paraxial_curvature()
    }

    fn is_rotationally_symmetric(&self) -> bool {
        true
    }

    fn shape(&self) -> Option<Shape> {
        Some(Shape::Fresnel(self.clone()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::lines;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    #[test]
    fn the_ray_lands_on_the_substrate_and_sees_the_facets() -> TestResult {
        let facets = Asphere::from_radius(50.0, -0.5, vec![0.0, 1e-7])?;
        let g = Fresnel::flat(facets.clone());
        let ray = Ray::new(Vec3::new(6.0, -3.0, -10.0), Vec3::z(), lines::D, 1.0)?;
        let hit = g.intersect(&ray, 1e-9, None).ok_or("hit")?;
        assert!(hit.point.z.abs() < 1e-15 && (hit.t - 10.0).abs() < 1e-12);
        let (zx, zy) = facets.sag_gradient(6.0, -3.0).ok_or("gradient")?;
        assert!((hit.normal - Vec3::new(zx, zy, -1.0).normalize()).norm() < 1e-15);
        assert!((g.paraxial_curvature() - 0.02).abs() < 1e-15);
        Ok(())
    }
}
