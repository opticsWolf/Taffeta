// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/surface/mod.rs (MIT OR Apache-2.0).
// Stopping rules follow Optiland, optiland/geometries/newton_raphson.py
// (`_effective_tolerance`, `_sign_preserving_floor`) and the aperture-aware
// seed of optiland/surfaces/standard_surface.py (`_aperture_aware_distance`):
// translated, not copied.
//! Ray/sag intersection by Newton iteration.
//!
//! Every freeform shape here is a graph `z = sag(x, y)` over the vertex
//! tangent plane, so a ray `p(t) = origin + t·d` hits it at the root of
//!
//! ```text
//! f(t)  = p.z(t) − sag(p.x(t), p.y(t))
//! f'(t) = d.z − ∂z/∂x·d.x − ∂z/∂y·d.y
//! ```
//!
//! [`seed`] picks the starting distance and [`refine`] iterates it. The seed
//! is the base conic's intersection when the shape has one: that root is
//! analytic, and [`Conic::intersect`] already prefers a forward hit inside the
//! aperture. Shapes without a conic base start on the vertex plane `z = 0`.
//!
//! Changes from OpticsLab:
//! - OpticsLab's loops (`surface/mod.rs`, `surface/asphere.rs`,
//!   `surface/biconic.rs`) run a fixed 35 iterations on an absolute
//!   `|Δz| < 1e-11 mm` residual and accept a `|Δt| < 1e-12 mm` step without
//!   checking the residual, which silently returns a point off the surface on
//!   an ill-conditioned hit; here the residual and the step are both
//!   scale-aware (round-off floors in the style of Optiland's
//!   `_effective_tolerance`), the step rule can only end a *converged*
//!   iteration, and a stalled, singular, non-finite or out-of-domain iteration
//!   returns `None`.
//! - OpticsLab seeds every shape on the vertex plane, so steep aspheres fail;
//!   the base-conic seed is what makes them converge.
//! - No vignetting is reported here: geometry answers "did the ray hit the
//!   shape" and the surface clips (see [`Geometry::intersect`]).
//!
//! [`Conic::intersect`]: super::Conic::intersect
//! [`Geometry::intersect`]: super::Geometry::intersect

use super::Geometry;
use super::conic::Conic;
use crate::aperture::Aperture;
use crate::types::Ray;

/// Base tolerance on the sag residual, in mm.
const BASE_RESIDUAL_TOL: f64 = 1e-10;
/// Multiplier on the machine epsilon for both round-off floors. Optiland uses
/// 8 for the residual and 32 for the slope; one conservative value serves both
/// at f64.
const EPS_MULTIPLIER: f64 = 8.0;
/// A step below this fraction of the distance travelled cannot improve the
/// hit, so a still-unconverged iteration has stalled.
const STALL_RELATIVE: f64 = 1e-13;
/// Iteration cap. An ordinary hit takes three to five steps.
const MAX_ITERATIONS: usize = 50;

/// Residual tolerance in mm at a distance `t` with sag `z`.
///
/// The residual can only be driven down to about `eps·|position|`, so the
/// absolute tolerance is raised to that round-off floor: for a hit 1 m away
/// the floor is 8e-16·1e3 ≈ 1e-12 mm, still far below the 1e-10 mm default.
fn residual_tolerance(t: f64, z: f64) -> f64 {
    let scale = t.abs().max(z.abs()).max(1.0);
    BASE_RESIDUAL_TOL.max(EPS_MULTIPLIER * f64::EPSILON * scale)
}

/// Starting distance for [`refine`]: the base conic's hit, or the vertex-plane
/// crossing when the shape has no conic base.
///
/// `t_min` and `aperture` are forwarded to the base conic, so the seed already
/// honours the trait's preference order (forward hit inside the aperture
/// first, the root nearest the vertex last).
#[must_use]
pub fn seed(ray: &Ray, t_min: f64, aperture: Option<&Aperture>, base: Option<Conic>) -> Option<f64> {
    if let Some(hit) = base.and_then(|base| base.intersect(ray, t_min, aperture)) {
        return Some(hit.t);
    }
    if ray.direction.z.abs() < 1e-15 {
        // The ray never crosses the vertex plane and there is no conic to fall
        // back on.
        return None;
    }
    Some(-ray.origin.z / ray.direction.z)
}

/// Newton iteration on `f(t) = p.z − sag(p.x, p.y)` from `seed`.
///
/// Returns the converged ray parameter, or `None` when the iteration leaves
/// the sag domain (a `sag` or `gradient` closure returning `None`), turns
/// non-finite, grazes the surface (`f' ≈ 0`, no isolated root), stalls below
/// round-off with the residual still above tolerance, or exhausts
/// its iteration limit (50).
pub fn refine<F, G>(ray: &Ray, seed: f64, sag: F, gradient: G) -> Option<f64>
where
    F: Fn(f64, f64) -> Option<f64>,
    G: Fn(f64, f64) -> Option<(f64, f64)>,
{
    let d = ray.direction;
    let mut t = seed;
    for _ in 0..MAX_ITERATIONS {
        let p = ray.at(t);
        let z = sag(p.x, p.y)?;
        let residual = p.z - z;
        if !(z.is_finite() && residual.is_finite()) {
            return None;
        }
        if residual.abs() <= residual_tolerance(t, z) {
            return Some(t);
        }
        let (zx, zy) = gradient(p.x, p.y)?;
        let slope = d.z - (zx * d.x + zy * d.y);
        let scale = (zx * d.x).abs() + (zy * d.y).abs() + d.z.abs();
        if !slope.is_finite() || slope.abs() <= EPS_MULTIPLIER * f64::EPSILON * scale.max(1.0) {
            return None;
        }
        let step = residual / slope;
        let next = t - step;
        if !step.is_finite() || !next.is_finite() {
            return None;
        }
        if step.abs() <= STALL_RELATIVE * next.abs().max(1.0) {
            return None;
        }
        t = next;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::Vec3;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    /// `z = r²/200`: the parabola `c = 1/100, k = −1`.
    fn parabola_sag(x: f64, y: f64) -> Option<f64> {
        Some((x * x + y * y) / 200.0)
    }

    fn parabola_gradient(x: f64, y: f64) -> Option<(f64, f64)> {
        Some((x / 100.0, y / 100.0))
    }

    fn ray(o: [f64; 3], d: [f64; 3]) -> crate::error::Result<Ray> {
        Ray::new(Vec3::from(o), Vec3::from(d), 587.56, 1.0)
    }

    #[test]
    fn tolerance_rises_with_the_hit_distance() {
        // Below the round-off floor of a 1 m hit the absolute tolerance is
        // raised, so a distant but perfectly converged root is not rejected.
        assert!((residual_tolerance(10.0, 1.0) - BASE_RESIDUAL_TOL).abs() < 1e-20);
        assert!(residual_tolerance(1e6, 0.0) > BASE_RESIDUAL_TOL);
    }

    #[test]
    fn refinement_matches_the_analytic_conic() -> TestResult {
        let conic = Conic::from_radius(100.0, -1.0)?;
        for y in [0.0, 5.0, 12.0] {
            let r = ray([1.0, y, -25.0], [0.02, 0.01, 1.0])?;
            let expected = conic.intersect(&r, 1e-9, None).ok_or("no conic hit")?;
            let start = seed(&r, 1e-9, None, Some(conic)).ok_or("no seed")?;
            let t = refine(&r, start, parabola_sag, parabola_gradient).ok_or("no refine")?;
            assert!((t - expected.t).abs() < 1e-10, "t = {t}, conic t = {}", expected.t);
        }
        Ok(())
    }

    #[test]
    fn seed_prefers_the_base_conic() -> TestResult {
        let conic = Conic::sphere(50.0)?;
        let r = ray([0.0, 15.0, -10.0], [0.0, 0.0, 1.0])?;
        let expected = conic.intersect(&r, 1e-9, None).ok_or("no conic hit")?;
        assert!((seed(&r, 1e-9, None, Some(conic)).ok_or("no seed")? - expected.t).abs() < 1e-15);
        // Without a base conic the vertex plane seeds the iteration.
        assert!((seed(&r, 1e-9, None, None).ok_or("no seed")? - 10.0).abs() < 1e-15);
        // A ray parallel to the vertex plane has no seed of its own.
        assert!(seed(&ray([0.0, 0.0, 5.0], [1.0, 0.0, 0.0])?, 1e-9, None, None).is_none());
        Ok(())
    }

    #[test]
    fn refinement_converges_from_the_vertex_plane() -> TestResult {
        // A sphere is not a parabola, so the plane seed is a rough guess and
        // the iteration has to do the work.
        let conic = Conic::sphere(60.0)?;
        let r = ray([3.0, 4.0, -20.0], [0.0, 0.0, 1.0])?;
        let expected = conic.intersect(&r, 1e-9, None).ok_or("no conic hit")?;
        let t = refine(
            &r,
            20.0,
            |x, y| conic.sag(x, y),
            |x, y| conic.sag_gradient(x, y),
        )
        .ok_or("no refine")?;
        assert!((t - expected.t).abs() < 1e-10, "t = {t}, conic t = {}", expected.t);
        Ok(())
    }

    #[test]
    fn refinement_rejects_a_missing_surface() -> TestResult {
        let r = ray([0.0, 0.0, -10.0], [0.0, 0.0, 1.0])?;
        assert!(refine(&r, 10.0, |_, _| None, parabola_gradient).is_none());
        Ok(())
    }

    #[test]
    fn refinement_rejects_a_non_finite_sag() -> TestResult {
        let r = ray([0.0, 0.0, -10.0], [0.0, 0.0, 1.0])?;
        assert!(refine(&r, 10.0, |_, _| Some(f64::NAN), parabola_gradient).is_none());
        Ok(())
    }

    #[test]
    fn refinement_rejects_a_glancing_ray() -> TestResult {
        // Along +x at z = 5 over the plane z = 0: the residual never changes,
        // so f' vanishes and there is no isolated root.
        let r = ray([-10.0, 0.0, 5.0], [1.0, 0.0, 0.0])?;
        assert!(refine(&r, 10.0, |_, _| Some(0.0), |_, _| Some((0.0, 0.0))).is_none());
        Ok(())
    }

    #[test]
    fn refinement_rejects_a_singular_slope() -> TestResult {
        let r = ray([0.0, 0.0, -10.0], [0.0, 0.0, 1.0])?;
        assert!(refine(&r, 10.0, |_, _| Some(0.5), |_, _| None).is_none());
        Ok(())
    }
}
