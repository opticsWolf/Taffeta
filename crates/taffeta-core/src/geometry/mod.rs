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
mod bounds;
mod conic;
#[cfg(test)]
mod cull_tests;
mod forbes;
mod horner;
pub mod newton;
mod polynomial;
#[cfg(test)]
mod test_support;

pub use asphere::Asphere;
pub use biconic::{Biconic, Toroidal};
pub use conic::Conic;
pub use forbes::{ForbesQbfs, ForbesQcon};
pub use polynomial::{XyPolynomial, XyTerm, Zernike, noll_to_nm};

use crate::aperture::Aperture;
use crate::types::{Hit, Ray, Vec3};

/// Complete prescription of a geometry using the built-in radial solver.
#[derive(Debug, Clone, Copy)]
pub enum RadialProfile<'a> {
    /// A plane or an undeformed conic.
    Conic(Conic),
    /// A conic with even and odd radial departures.
    Asphere(&'a Asphere),
}

impl RadialProfile<'_> {
    /// Evaluates the described prescription using the built-in sag kernel.
    #[must_use]
    pub fn sag(self, x: f64, y: f64) -> Option<f64> {
        match self {
            Self::Conic(conic) => conic.sag(x, y),
            Self::Asphere(asphere) => asphere.sag(x, y),
        }
    }
}

/// A surface shape `z = sag(x, y)` in local coordinates (mm).
pub trait Geometry: Send + Sync + core::fmt::Debug {
    /// Opts in to a radial batch solver with the supplied complete prescription.
    ///
    /// A description promises the built-in shape's sag, normal, intersection
    /// domain and choice among roots. Display-only approximations must return
    /// `None`.
    fn radial_profile(&self) -> Option<RadialProfile<'_>> {
        None
    }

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

    /// [`Geometry::intersect`] for a caller that discards every hit outside
    /// `aperture`.
    ///
    /// The answer is `intersect`'s, bit for bit, except that it may be `None`
    /// where `intersect` returns a hit whose point `aperture` does not contain:
    /// the miss test may then prove the miss over the aperture instead of the
    /// shape's whole domain, which skips the solver for far more rays. A
    /// sequential trace must not use it — it records such a hit as
    /// `BlockReason::Aperture` — and a non-sequential scene search, which drops
    /// vignetted hits, should. The default is `intersect` itself.
    fn intersect_in_aperture(&self, ray: &Ray, t_min: f64, aperture: Option<&Aperture>) -> Option<Hit> {
        self.intersect(ray, t_min, aperture)
    }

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
    let normal = if front_face {
        geometric_normal
    } else {
        -geometric_normal
    };
    Hit {
        t,
        point,
        normal,
        front_face,
    }
}
