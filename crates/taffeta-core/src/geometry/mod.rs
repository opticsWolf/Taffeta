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
//! [`ForbesQbfs`]; the Powell roof [`AcylindricalRoof`]; the cone [`Axicon`];
//! and the [`Fresnel`] lens. [`SagDelta`] adds Zernike terms to any of them, and
//! [`Shape`] holds any of their prescriptions. Every freeform intersects through the shared [`newton`]
//! iteration, seeded on the exact root of its conic base.

mod asphere;
mod axicon;
mod biconic;
mod bounds;
mod conic;
#[cfg(test)]
mod cull_tests;
mod forbes;
mod fresnel_lens;
mod horner;
pub mod newton;
mod polynomial;
mod powell;
mod sag_delta;
mod shape;
#[cfg(test)]
mod test_support;

pub use asphere::Asphere;
pub use axicon::Axicon;
pub use biconic::{Biconic, Toroidal};
pub use conic::Conic;
pub use forbes::{ForbesQbfs, ForbesQcon};
pub use fresnel_lens::Fresnel;
pub use polynomial::{XyPolynomial, XyTerm, Zernike, fringe_to_noll, noll_to_nm};
pub use powell::AcylindricalRoof;
pub use sag_delta::SagDelta;
pub use shape::Shape;

use nalgebra::Matrix3;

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

    /// Shape operator (Weingarten map) of the −z-oriented unit normal at local
    /// surface point `p`, in 1/mm.
    ///
    /// Returns the symmetric 3×3 matrix `S` such that `dn = S · dp` for any
    /// tangent displacement `dp` on the surface at `p`, with `S · n = 0` and
    /// `nᵀ · S = 0`. For a sphere of curvature `c = 1/R`, `S = c (I − n nᵀ)`.
    /// For a hit on the back face (`!hit.front_face`), where `hit.normal` is
    /// the negated geometric normal, the normal differential is `−S · dp`.
    ///
    /// The default implementation evaluates `S` by central finite differences
    /// of [`Geometry::normal`] in the tangent plane; all built-in analytic
    /// shapes override this with exact closed-form derivatives.
    fn shape_operator(&self, p: &Vec3) -> Option<Matrix3<f64>> {
        shape_operator_fd(self, p)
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

    /// Paraxial vertex curvatures in 1/mm along the local `x` and `y`
    /// meridians, `(c_x, c_y)`.
    ///
    /// The default is the rotationally symmetric answer `(c, c)` from
    /// [`Geometry::paraxial_curvature`]; shapes with independent meridians
    /// ([`Biconic`], [`Toroidal`]) override it, so a first‑order model can
    /// keep the two meridians apart instead of silently averaging them.
    fn paraxial_curvatures(&self) -> (f64, f64) {
        let c = self.paraxial_curvature();
        (c, c)
    }

    /// The biconic prescription of this shape, when it is one.
    ///
    /// The Format 1 exporter reads this to emit a `biconic` geometry; shapes
    /// that are not biconics return `None`.
    fn biconic(&self) -> Option<Biconic> {
        None
    }

    /// The full prescription, for a built-in shape.
    ///
    /// Writers read this; a shape from outside this crate returns `None` and
    /// cannot be written to a file.
    fn shape(&self) -> Option<Shape> {
        None
    }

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

/// Builds the symmetric 3×3 shape operator `S` (`dn = S · dp`, `S · n = 0`)
/// for a graph `z = f(x, y)` from its first partials `(fx, fy)` and second
/// partials `(fxx, fxy, fyy)`.
#[inline]
pub(crate) fn shape_operator_from_derivatives(fx: f64, fy: f64, fxx: f64, fxy: f64, fyy: f64) -> Matrix3<f64> {
    let g = Vec3::new(fx, fy, -1.0);
    let inv_l = 1.0 / g.norm();
    let n = g * inv_l;
    let proj = Matrix3::identity() - n * n.transpose();
    let hess = Matrix3::new(fxx, fxy, 0.0, fxy, fyy, 0.0, 0.0, 0.0, 0.0);
    proj * hess * proj * inv_l
}

/// Central finite-difference fallback for [`Geometry::shape_operator`].
///
/// Steps `±h` along two orthonormal tangent vectors at `p`, projects the
/// perturbed points onto `z = sag(x, y)`, and differentiates [`Geometry::normal`].
pub fn shape_operator_fd<G: Geometry + ?Sized>(geom: &G, p: &Vec3) -> Option<Matrix3<f64>> {
    let n = geom.normal(p)?;
    // Orthonormal tangent basis (t1, t2) with t1 ⊥ n, t2 = n × t1.
    let ref_axis = if n.x.abs() < 0.9 { Vec3::x() } else { Vec3::y() };
    let t1 = (ref_axis - n * ref_axis.dot(&n)).normalize();
    let t2 = n.cross(&t1);

    let h = 1e-6;
    let eval_normal = |x: f64, y: f64| -> Option<Vec3> {
        let z = geom.sag(x, y)?;
        geom.normal(&Vec3::new(x, y, z))
    };

    let n1_plus = eval_normal(p.x + h * t1.x, p.y + h * t1.y)?;
    let n1_minus = eval_normal(p.x - h * t1.x, p.y - h * t1.y)?;
    let mut dn1 = (n1_plus - n1_minus) / (2.0 * h);
    dn1 -= n * dn1.dot(&n);

    let n2_plus = eval_normal(p.x + h * t2.x, p.y + h * t2.y)?;
    let n2_minus = eval_normal(p.x - h * t2.x, p.y - h * t2.y)?;
    let mut dn2 = (n2_plus - n2_minus) / (2.0 * h);
    dn2 -= n * dn2.dot(&n);

    let raw = dn1 * t1.transpose() + dn2 * t2.transpose();
    Some(0.5 * (raw + raw.transpose()))
}
