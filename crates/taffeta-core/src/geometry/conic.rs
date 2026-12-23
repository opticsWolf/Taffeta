// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/conic.rs (MIT OR Apache-2.0).
// Root selection follows Optiland, optiland/geometries/standard.py
// (`_conic_intersection_distance`) and optiland/surfaces/standard_surface.py
// (`_aperture_aware_distance`): translated, not copied.
//! Conic surfaces: sphere, ellipsoids, paraboloid, hyperboloids and plane.
//!
//! Sign convention: `c > 0` puts the center of curvature on the +z side.
//!
//! Changes from OpticsLab:
//! - The vertex sits at the local origin; placement is the frame's job, and
//!   clipping is the surface's job, so there is no `vertex_z` or semi-diameter.
//! - A root is on the sag sheet exactly when `1 − (1+k)·c·z >= 0`. This
//!   algebraic test replaces the `1e-4` sag-residual check, which wrongly
//!   rejected or accepted roots far from the vertex.
//! - Among valid roots, those inside the aperture win (off-axis mirrors),
//!   then the nearest forward root, then the root nearest the vertex.

use nalgebra::Matrix3;
use serde::{Deserialize, Serialize};

use super::{Geometry, Shape, make_hit};
use crate::aperture::Aperture;
use crate::error::{Error, Result};
use crate::types::{Hit, Ray, Vec3};

/// Curvatures below this are treated as a plane.
const FLAT: f64 = 1e-15;
/// Slack on the sheet test `1 − (1+k)cz >= 0`, which is dimensionless.
const SHEET_TOL: f64 = 1e-10;

/// A conic of revolution about z.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Conic {
    /// Vertex curvature `c = 1/R` in 1/mm (0 for a plane).
    pub curvature: f64,
    /// Conic constant `k`: 0 sphere, −1 paraboloid, < −1 hyperboloid,
    /// (−1, 0) prolate and > 0 oblate ellipsoid.
    pub conic_constant: f64,
}

impl Conic {
    /// Conic from a radius of curvature in mm (`f64::INFINITY` for a plane).
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if the radius is zero or any input is NaN
    /// or the conic constant is infinite.
    pub fn from_radius(radius_mm: f64, conic_constant: f64) -> Result<Self> {
        if radius_mm.is_nan() || radius_mm.abs() < 1e-15 {
            return Err(Error::InvalidSurface(format!(
                "radius must be non-zero, got {radius_mm}"
            )));
        }
        let c = if radius_mm.is_infinite() { 0.0 } else { 1.0 / radius_mm };
        Self::from_curvature(c, conic_constant)
    }

    /// Conic from a curvature in 1/mm.
    ///
    /// # Errors
    /// [`Error::InvalidSurface`] if either input is non-finite.
    pub fn from_curvature(curvature: f64, conic_constant: f64) -> Result<Self> {
        if !curvature.is_finite() || !conic_constant.is_finite() {
            return Err(Error::InvalidSurface("conic parameters must be finite".into()));
        }
        Ok(Self {
            curvature,
            conic_constant,
        })
    }

    /// Sphere of the given radius in mm.
    ///
    /// # Errors
    /// See [`Conic::from_radius`].
    pub fn sphere(radius_mm: f64) -> Result<Self> {
        Self::from_radius(radius_mm, 0.0)
    }

    /// The plane z = 0.
    #[must_use]
    pub const fn plane() -> Self {
        Self {
            curvature: 0.0,
            conic_constant: 0.0,
        }
    }

    /// Radius of curvature in mm (infinite for a plane).
    #[must_use]
    pub fn radius(&self) -> f64 {
        if self.curvature.abs() < FLAT {
            f64::INFINITY
        } else {
            1.0 / self.curvature
        }
    }

    fn is_flat(&self) -> bool {
        self.curvature.abs() < FLAT
    }

    /// `1 − (1+k)·c·z`: non-negative on the sheet the sag describes.
    #[inline]
    fn sheet(&self, z: f64) -> f64 {
        1.0 - (1.0 + self.conic_constant) * self.curvature * z
    }

    /// Second partial derivatives `(∂²z/∂x², ∂²z/∂x∂y, ∂²z/∂y²)` of the sag
    /// graph `z = sag(x, y)`, or `None` at or beyond the turning point.
    #[inline]
    pub(crate) fn sag_hessian(&self, x: f64, y: f64) -> Option<(f64, f64, f64)> {
        let c = self.curvature;
        if self.is_flat() {
            return Some((0.0, 0.0, 0.0));
        }
        let kp1 = 1.0 + self.conic_constant;
        let radicand = 1.0 - kp1 * c * c * (x * x + y * y);
        if radicand.is_nan() || radicand <= 0.0 {
            return None;
        }
        let s = radicand.sqrt();
        let inv_s = 1.0 / s;
        let c_inv_s = c * inv_s;
        let factor = kp1 * c * c * c * inv_s * inv_s * inv_s;
        Some((c_inv_s + factor * x * x, factor * x * y, c_inv_s + factor * y * y))
    }
}

impl Geometry for Conic {
    fn shape(&self) -> Option<Shape> {
        Some(Shape::Conic(*self))
    }

    fn radial_profile(&self) -> Option<super::RadialProfile<'_>> {
        Some(super::RadialProfile::Conic(*self))
    }

    fn base_conic(&self) -> Option<Self> {
        Some(*self)
    }

    fn sag(&self, x: f64, y: f64) -> Option<f64> {
        let c = self.curvature;
        let r2 = x * x + y * y;
        if !r2.is_finite() {
            return None;
        }
        if self.is_flat() || r2 == 0.0 {
            return Some(0.0);
        }
        let radicand = 1.0 - (1.0 + self.conic_constant) * c * c * r2;
        if radicand < 0.0 {
            return None;
        }
        Some(c * r2 / (1.0 + radicand.sqrt()))
    }

    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let c = self.curvature;
        if self.is_flat() {
            return Some((0.0, 0.0));
        }
        let radicand = 1.0 - (1.0 + self.conic_constant) * c * c * (x * x + y * y);
        // NaN-safe: also rejects a NaN radicand.
        if radicand.is_nan() || radicand <= 0.0 {
            return None;
        }
        let s = radicand.sqrt();
        Some((c * x / s, c * y / s))
    }

    /// Normal from the implicit quadric `c(x²+y²) − 2z + (1+k)cz² = 0`; this
    /// stays finite at the turning point where the sag gradient diverges.
    #[inline]
    fn normal(&self, p: &Vec3) -> Option<Vec3> {
        let c = self.curvature;
        let g = Vec3::new(c * p.x, c * p.y, (1.0 + self.conic_constant) * c * p.z - 1.0);
        let n2 = g.norm_squared();
        if !(n2 > 1e-30 && n2.is_finite()) {
            return None;
        }
        Some(g / n2.sqrt())
    }

    /// Exact shape operator from the implicit quadric `g = (cx, cy, (1+k)cz − 1)`.
    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        if self.is_flat() {
            return Some(Matrix3::zeros());
        }
        let c = self.curvature;
        let cz = (1.0 + self.conic_constant) * c;
        let g = Vec3::new(c * p.x, c * p.y, cz * p.z - 1.0);
        let n2 = g.norm_squared();
        if !(n2 > 1e-30 && n2.is_finite()) {
            return None;
        }
        let inv_l = 1.0 / n2.sqrt();
        let n = g * inv_l;
        let proj = Matrix3::identity() - n * n.transpose();
        let diag = Matrix3::from_diagonal(&Vec3::new(c, c, cz));
        Some(proj * diag * proj * inv_l)
    }

    #[inline]
    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        let p = ray.origin;
        let d = ray.direction;

        if self.is_flat() {
            if d.z.abs() < 1e-15 {
                return None;
            }
            let t = -p.z / d.z;
            let mut point = ray.at(t);
            point.z = 0.0;
            return Some(make_hit(ray, t, point, Vec3::new(0.0, 0.0, -1.0)));
        }

        // A t² + B t + C = 0 for c(x²+y²) − 2z + (1+k)cz² = 0 along the ray.
        let c = self.curvature;
        let kk = 1.0 + self.conic_constant;
        let a = c * (d.x * d.x + d.y * d.y + kk * d.z * d.z);
        let b = 2.0 * (c * (p.x * d.x + p.y * d.y + kk * p.z * d.z) - d.z);
        let cc = c * (p.x * p.x + p.y * p.y + kk * p.z * p.z) - 2.0 * p.z;

        let disc = b * b - 4.0 * a * cc;
        if disc < 0.0 || !disc.is_finite() {
            return None;
        }
        // Citardauque form: no cancellation as A → 0.
        let q = -0.5 * (b + b.signum() * disc.sqrt());
        let mut roots = [f64::NAN; 2];
        if q != 0.0 {
            roots[0] = cc / q;
            if a != 0.0 {
                roots[1] = q / a;
            }
        } else if a != 0.0 {
            // b = 0 and disc = 0: double root at -b/2a = 0.
            roots[0] = 0.0;
        }

        // Candidates on the sag sheet, with their rank. The rank is
        // `(forward, in the aperture)`: a forward hit inside the aperture first,
        // then any forward hit, then a virtual one nearest the vertex. The point
        // itself is built only where its coordinates are needed — the sheet test
        // and the forward ranking want `z` alone — and once more for the winner,
        // which is the same `ray.at(t)` either way.
        let mut rank_best = 3_u8;
        let mut t_best = 0.0_f64;
        let mut key_best = 0.0_f64;
        for &t in &roots {
            if !t.is_finite() {
                continue;
            }
            if self.sheet(p.z + d.z * t) < -SHEET_TOL {
                continue;
            }
            let (rank, key) = if t >= t_min {
                let in_aperture = aperture.is_some_and(|ap| {
                    let point = ray.at(t);
                    ap.contains(point.x, point.y)
                });
                match (aperture.is_some(), in_aperture) {
                    (false, _) => (0, t),
                    (true, true) => (0, t),
                    (true, false) => (1, t),
                }
            } else {
                // Nearest the vertex, which needs the whole point.
                (2, ray.at(t).norm_squared())
            };
            // Forward ranks: nearest t wins; fallback: nearest the vertex.
            if rank_best == 3 || rank < rank_best || (rank == rank_best && key < key_best) {
                rank_best = rank;
                t_best = t;
                key_best = key;
            }
        }
        if rank_best == 3 {
            return None;
        }

        let point = ray.at(t_best);
        let normal = self.normal(&point)?;
        Some(make_hit(ray, t_best, point, normal))
    }

    fn paraxial_curvature(&self) -> f64 {
        self.curvature
    }

    fn is_rotationally_symmetric(&self) -> bool {
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn ray(o: [f64; 3], d: [f64; 3]) -> Result<Ray> {
        Ray::new(Vec3::from(o), Vec3::from(d), 587.56, 1.0)
    }

    fn hit(g: &Conic, r: &Ray) -> core::result::Result<Hit, &'static str> {
        g.intersect(r, 1e-9, None).ok_or("no hit")
    }

    #[test]
    fn plane_sag_and_radius() {
        let p = Conic::plane();
        assert_eq!(p.sag(0.0, 0.0), Some(0.0));
        assert_eq!(p.sag(5.0, 0.0), Some(0.0));
        assert_eq!(p.radius(), f64::INFINITY);
        assert!(Conic::from_radius(0.0, 0.0).is_err());
        assert!(Conic::from_radius(f64::NAN, 0.0).is_err());
    }

    #[test]
    fn parabola_sag() -> TestResult {
        let g = Conic::from_radius(100.0, -1.0)?;
        assert!((g.sag(10.0, 0.0).ok_or("sag")? - 0.5).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn sphere_hit_matches_circle() -> TestResult {
        let g = Conic::sphere(50.0)?;
        let h = hit(&g, &ray([0.0, 15.0, -10.0], [0.0, 0.0, 1.0])?)?;
        assert!((h.point.z - (50.0 - (2500.0_f64 - 225.0).sqrt())).abs() < 1e-12);
        assert!(h.front_face);
        assert!(h.normal.z < 0.0);
        Ok(())
    }

    #[test]
    fn near_flat_is_continuous() -> TestResult {
        let r = ray([0.0, 5.0, -10.0], [0.0, 0.0, 1.0])?;
        let a = hit(&Conic::plane(), &r)?;
        let b = hit(&Conic::from_curvature(1e-12, 0.0)?, &r)?;
        assert!((a.t - b.t).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn hits_satisfy_implicit_equation() -> TestResult {
        for (radius, k) in [(50.0, 0.0), (80.0, -1.0), (60.0, -2.5), (40.0, 0.5)] {
            let g = Conic::from_radius(radius, k)?;
            let c = g.curvature;
            for y in [2.0, 5.0, 9.0, 12.0] {
                let h = hit(&g, &ray([1.0, y, -15.0], [0.05, 0.02, 0.9984988733])?)?;
                let (x, y, z) = (h.point.x, h.point.y, h.point.z);
                let f = c * (x * x + y * y) - 2.0 * z + (1.0 + k) * c * z * z;
                assert!(f.abs() < 1e-12, "residual {f} for R={radius}, k={k}");
            }
        }
        Ok(())
    }

    #[test]
    fn normal_matches_analytic_form() -> TestResult {
        for (radius, k, x, y) in [
            (50.0, 0.0, 10.0, 15.0),
            (60.0, -0.6, 8.0, 12.0),
            (100.0, -1.0, 14.0, 18.0),
            (75.0, -2.0, 9.0, 16.0),
            (40.0, 0.5, 5.0, 7.0),
        ] {
            let g = Conic::from_radius(radius, k)?;
            let c = g.curvature;
            let r2: f64 = x * x + y * y;
            let z = g.sag(x, y).ok_or("sag")?;
            let n = g.normal(&Vec3::new(x, y, z)).ok_or("normal")?;
            let denom = (1.0 - k * c * c * r2).sqrt();
            let expect = Vec3::new(c * x, c * y, -(1.0 - (1.0 + k) * c * c * r2).sqrt()) / denom;
            assert!((n - expect).norm() < 1e-12);
            // Agrees with the sag-gradient normal.
            let (zx, zy) = g.sag_gradient(x, y).ok_or("grad")?;
            assert!((n - Vec3::new(zx, zy, -1.0).normalize()).norm() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn sphere_normal_points_from_center() -> TestResult {
        for radius in [100.0, -100.0] {
            let g = Conic::sphere(radius)?;
            let (x, y) = (28.0, 35.0);
            let p = Vec3::new(x, y, g.sag(x, y).ok_or("sag")?);
            let center = Vec3::new(0.0, 0.0, radius);
            let n = g.normal(&p).ok_or("normal")?;
            // −z oriented: equals (p − center)/R for either sign of R.
            assert!((n - (p - center) / radius).norm() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn domain_boundary() -> TestResult {
        let g = Conic::sphere(50.0)?;
        assert!(g.sag(50.0, 0.0).is_some());
        assert!(g.sag(50.001, 0.0).is_none());
        assert!(g.sag_gradient(50.0, 0.0).is_none()); // vertical tangent
        let n = g.normal(&Vec3::new(50.0, 0.0, 50.0)).ok_or("normal")?;
        assert!((n - Vec3::x()).norm() < 1e-14);
        assert!(g.normal(&Vec3::new(0.0, 0.0, 50.0)).is_none()); // center of curvature
        let oblate = Conic::from_radius(50.0, 1.0)?;
        assert!(oblate.sag(50.0 / 2.0_f64.sqrt() + 1.0, 0.0).is_none());
        Ok(())
    }

    #[test]
    fn backward_ray_falls_back_to_vertex_root() -> TestResult {
        let g = Conic::sphere(60.0)?;
        let h = hit(&g, &ray([0.0, 0.0, -10.0], [0.0, 0.0, -1.0])?)?;
        assert!((h.t + 10.0).abs() < 1e-12, "virtual hit behind the ray, t = {}", h.t);
        assert!(!h.front_face);
        Ok(())
    }

    #[test]
    fn skips_far_side_of_sphere() -> TestResult {
        // From the center of curvature heading +z: the only forward root is the
        // far side (off the sag sheet), so the vertex root behind wins.
        let g = Conic::sphere(50.0)?;
        let h = hit(&g, &ray([0.0, 0.0, 50.0], [0.0, 0.0, 1.0])?)?;
        assert!(h.point.z.abs() < 1e-12 && h.t < 0.0);
        Ok(())
    }

    #[test]
    fn skips_second_hyperboloid_sheet() -> TestResult {
        // R = 60, k = −2.5: the other sheet crosses the axis at z = −80.
        let g = Conic::from_radius(60.0, -2.5)?;
        let h = hit(&g, &ray([0.0, 0.0, -200.0], [0.0, 0.0, 1.0])?)?;
        assert!(h.point.z.abs() < 1e-12, "z = {}", h.point.z);
        Ok(())
    }

    #[test]
    fn off_axis_parabola_prefers_aperture() -> TestResult {
        // Paraboloid z = r²/200, ray along +x at z = 5 crosses at x = ±√1000.
        let g = Conic::from_radius(100.0, -1.0)?;
        let r = ray([-50.0, 0.0, 5.0], [1.0, 0.0, 0.0])?;
        let x0 = 1000.0_f64.sqrt();
        let near = g.intersect(&r, 1e-9, None).ok_or("no hit")?;
        assert!((near.point.x + x0).abs() < 1e-9);
        let ap = Aperture::circular(5.0).decentered(x0, 0.0);
        let far = g.intersect(&r, 1e-9, Some(&ap)).ok_or("no hit")?;
        assert!((far.point.x - x0).abs() < 1e-9);
        assert!((far.normal.dot(&r.direction)) <= 0.0);
        Ok(())
    }

    #[test]
    fn missing_ray() -> TestResult {
        let g = Conic::sphere(10.0)?;
        assert!(
            g.intersect(&ray([0.0, 30.0, -5.0], [0.0, 0.0, 1.0])?, 1e-9, None)
                .is_none()
        );
        Ok(())
    }
}
