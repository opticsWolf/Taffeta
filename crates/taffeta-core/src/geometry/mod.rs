//! Surface shapes in their local frame.
//!
//! Every geometry has its vertex at the local origin and its axis along +z,
//! and it does not know about apertures, materials or placement; those
//! belong to the surface. The trait follows Optiland's `BaseGeometry`
//! (`optiland/geometries/base.py`), translated rather than copied.
//!
//! Shapes: [`Conic`]; [`Asphere`] with even and odd terms; [`Biconic`] and
//! [`Toroidal`]; the freeforms [`XyPolynomial`] and [`Zernike`] (Noll
//! indices); and the Forbes orthogonal aspheres [`ForbesQcon`] and
//! [`ForbesQbfs`]. Every freeform intersects through the shared [`newton`]
//! iteration, seeded on the exact root of its conic base.

mod asphere;
mod biconic;
mod conic;
mod forbes;
pub mod newton;
mod polynomial;

pub use asphere::Asphere;
pub use biconic::{Biconic, Toroidal};
pub use conic::Conic;
pub use forbes::{ForbesQbfs, ForbesQcon};
pub use polynomial::{XyPolynomial, XyTerm, Zernike, noll_to_nm};

use crate::aperture::Aperture;
use crate::types::{Hit, Ray, Vec3};

/// A surface shape `z = sag(x, y)` in local coordinates (mm).
pub trait Geometry: Send + Sync + core::fmt::Debug {
    /// Sag in mm at (x, y), or `None` where the surface is undefined.
    fn sag(&self, x: f64, y: f64) -> Option<f64>;

    /// Partial derivatives (∂z/∂x, ∂z/∂y), or `None` where undefined or
    /// infinite.
    fn sag_gradient(&self, x: f64, y: f64) -> Option<(f64, f64)>;

    /// Unit normal at a point on the surface, oriented toward −z
    /// (`n.z < 0` wherever the surface is a graph over (x, y)).
    fn normal(&self, p: &Vec3) -> Option<Vec3> {
        let (zx, zy) = self.sag_gradient(p.x, p.y)?;
        Some(Vec3::new(zx, zy, -1.0).normalize())
    }

    /// Intersects a ray given in the local frame.
    ///
    /// Prefers, in order: hits with `t >= t_min` inside `aperture`; any hit
    /// with `t >= t_min`; and otherwise the valid hit nearest the vertex,
    /// whatever its sign, so sequential traces through virtual surfaces
    /// still find them. Callers that need a forward hit check `hit.t`.
    /// The returned normal faces the incoming ray.
    fn intersect(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit>;

    /// Paraxial (vertex) curvature in 1/mm, used by paraxial tracing.
    fn paraxial_curvature(&self) -> f64;

    /// Conic base prescription, when the geometry is defined by a conic.
    fn base_conic(&self) -> Option<Conic> {
        None
    }

    /// Even and odd radial departures from the conic base, in power order.
    fn radial_coefficients(&self) -> (&[f64], &[f64]) {
        (&[], &[])
    }

    /// Whether the shape is rotationally symmetric about z.
    fn is_rotationally_symmetric(&self) -> bool {
        false
    }
}

/// Builds a [`Hit`] from a point and the geometry's −z-oriented normal.
#[inline]
pub(crate) fn make_hit(ray: &Ray, t: f64, point: Vec3, geometric_normal: Vec3) -> Hit {
    let front_face = ray.direction.dot(&geometric_normal) < 0.0;
    let normal = if front_face { geometric_normal } else { -geometric_normal };
    Hit { t, point, normal, front_face }
}
