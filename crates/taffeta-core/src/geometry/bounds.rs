//! Conservative sag bounds, and the ray test that proves a miss before the
//! Newton solver runs.
//!
//! Every freeform here is a graph `z = sag(x, y)` whose Newton intersection
//! costs a seed plus three to five sag/gradient evaluations. A ray that cannot
//! reach the shape at all — a stray ray, or one that passes the surface's
//! cylinder above or below it — pays for all of that and then returns `None`.
//! The test here proves such a ray cannot hit, from a slab of `z` the shape's
//! own coefficients bound, so the solver is skipped.
//!
//! ## What the bound covers
//!
//! [`SagSlab`] is a `z`-interval that contains every sag of a shape over a
//! disc of its local frame, and the disc's radius. The ray is intersected with
//! the disc's cylinder and with the slab, and only a ray whose *line* meets
//! neither is rejected. Two consequences, both deliberate:
//!
//! - The test never looks at `t_min`. [`Geometry::intersect`] also answers a
//!   virtual hit behind the launch point (a sequential trace through a virtual
//!   surface needs it), so a line that crosses the slab behind the launch point
//!   can still produce the answer, and is kept.
//! - The bound covers the shape's **defined domain**, not the surface's clear
//!   aperture. A ray whose only hit is outside the aperture is a *vignetted
//!   hit*: the sequential engine records it as `BlockReason::Aperture` with its
//!   segment and optical path, and the waveguide discards it. Clipping the test
//!   to the aperture would turn the first into a plain miss, so the caller
//!   chooses: see [`Region`].
//!
//! Every bound is rigorous — an absolute-value bound on the polynomial
//! coefficients over the disc, or a monotone conic's endpoint — and padded by
//! [`PAD_RELATIVE`] so that a bound which rounds down by a few ULPs cannot
//! reject a real hit. `cull_tests` compares the culled result against the
//! unculled one, hit for hit and bit for bit, over random, grazing and near-edge
//! rays.

use crate::aperture::Aperture;
use crate::types::Ray;

use super::horner;

/// Relative padding on every bound, so a bound that rounds down by a few ULPs
/// cannot reject a real hit.
const PAD_RELATIVE: f64 = 1e-12;

/// Curvatures below this are a plane in [`Conic`](super::Conic); the domain
/// helper here has to agree with it.
const FLAT: f64 = 1e-15;

/// The region the miss test proves a ray cannot reach.
///
/// Chosen per call by the [`Geometry`](super::Geometry) door the caller uses:
///
/// - [`Region::Domain`], behind [`Geometry::intersect`](super::Geometry::intersect):
///   the shape's whole defined domain. A ray whose only hit lies outside the
///   aperture is still solved, so the sequential tracer keeps recording it as
///   `BlockReason::Aperture` with its segment and optical path.
/// - [`Region::Aperture`], behind
///   [`Geometry::intersect_in_aperture`](super::Geometry::intersect_in_aperture):
///   the domain clipped to the aperture's radial extent. For a caller that
///   discards every hit outside the aperture anyway (the waveguide's scene
///   search), so the only answers it changes are ones that caller throws away.
///
/// The share each saves is measured by
/// `cull_tests::the_share_of_newton_calls_the_cull_saves`: 72–99 % of the Newton
/// calls on a freeform or stray-light ray set with the aperture, 7–51 % with the
/// domain alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Region {
    /// The shape's defined domain; every answer is the solver's.
    Domain,
    /// The domain clipped to the aperture; hits outside it may become `None`.
    Aperture,
}

/// Whether the miss test may reject a line whose only crossing of the slab lies
/// behind the launch point (`t < t_min`).
///
/// Off: [`Geometry::intersect`] also answers a hit behind the launch point (a
/// "virtual" hit), which `missing_ray_and_backward_fallback` in `asphere.rs`
/// pins, so the test keeps those rays. Turning it on culls more — a ray that has
/// left a surface behind it can no longer be counted as hitting it — and no
/// trace changes, because both tracers treat a hit at `t < 0` as a miss
/// (`BlockReason::Miss` in the sequential engine, a discarded hit in the
/// waveguide); only the geometry-level answer for a backward ray does.
const REQUIRE_FORWARD_HITS: bool = false;

/// A `z`-interval containing every sag of a shape over a disc of its local
/// frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SagSlab {
    /// Lowest sag over the disc, padded.
    pub low: f64,
    /// Highest sag over the disc, padded.
    pub high: f64,
    /// Radius of the disc the bound holds over, in mm. `f64::INFINITY` for a
    /// shape defined over the whole plane whose sag is a single value (a
    /// plane); a shape whose sag grows without bound over the plane has no slab
    /// at all.
    pub radius_mm: f64,
}

impl SagSlab {
    /// A slab from rigorous bounds, padded by [`PAD_RELATIVE`] of its scale.
    ///
    /// `low` and `high` must already contain every sag; this only widens them.
    pub(crate) fn new(low: f64, high: f64, radius_mm: f64) -> Self {
        // Only the sags set the padding: the disc's radius may be infinite, and
        // padding by it would widen the slab to the whole axis.
        let scale = low.abs().max(high.abs()).max(1.0);
        let pad = PAD_RELATIVE * scale;
        Self {
            low: low.min(high) - pad,
            high: low.max(high) + pad,
            radius_mm,
        }
    }

    /// The same slab over a smaller disc.
    ///
    /// A bound over a region bounds every sub-region, so only the cylinder
    /// shrinks: no coefficient work is repeated.
    #[must_use]
    pub(crate) fn clipped_to(&self, radius_mm: f64) -> Self {
        Self {
            radius_mm: self.radius_mm.min(radius_mm),
            ..*self
        }
    }
}

/// The slab the miss test uses for a shape bounded by `domain`, given the
/// aperture of the surface it sits on. `None` disables the test for this call.
///
/// The aperture can only ever *narrow* the region, and only for
/// [`Region::Aperture`]. An obscuration is left alone: what it transmits is
/// outside its own shape, which is not bounded by its extent.
pub(crate) fn for_aperture(domain: Option<SagSlab>, aperture: Option<&Aperture>, region: Region) -> Option<SagSlab> {
    let slab = domain?;
    if region == Region::Domain {
        return Some(slab);
    }
    match aperture {
        Some(aperture) if !aperture.is_obscuration => {
            let radius = aperture.max_radial_extent();
            if radius.is_finite() {
                Some(slab.clipped_to(radius))
            } else {
                None
            }
        }
        // No aperture, or an obscuration: nothing to clip to.
        _ => Some(slab),
    }
}

#[cfg(test)]
std::thread_local! {
    /// Whether this thread's miss tests run.
    ///
    /// A test that compares the culled answer against the unculled one — and
    /// the cost test that prices both — turns the test off for its own thread,
    /// so it cannot disturb another test running beside it. A release build has
    /// no switch: [`enabled`] is a constant there and the branch folds away.
    static ENABLED: core::cell::Cell<bool> = const { core::cell::Cell::new(true) };
}

/// Whether this thread's miss tests run. Always true outside tests.
#[inline]
fn enabled() -> bool {
    #[cfg(test)]
    {
        ENABLED.with(core::cell::Cell::get)
    }
    #[cfg(not(test))]
    {
        true
    }
}

/// Turns the miss test off (or on) for the calling thread. Tests only.
#[cfg(test)]
pub(crate) fn set_enabled(enabled: bool) {
    ENABLED.with(|slot| slot.set(enabled));
}

#[cfg(test)]
std::thread_local! {
    /// How many rays this thread's miss tests have rejected, for the tests that
    /// report the share of Newton calls the cull saves.
    static CULLED: core::cell::Cell<u64> = const { core::cell::Cell::new(0) };
}

/// How many rays this thread's miss test has rejected since the last
/// [`reset_culled`].
#[cfg(test)]
pub(crate) fn culled() -> u64 {
    CULLED.with(core::cell::Cell::get)
}

/// Restarts this thread's [`culled`] count at zero.
#[cfg(test)]
pub(crate) fn reset_culled() {
    CULLED.with(|slot| slot.set(0));
}

/// Whether the solver can be skipped for this ray: it provably cannot hit.
///
/// One line for each shape's `intersect`, which is what keeps the shapes free
/// of the region bookkeeping: they hand over the slab of their own domain.
#[inline]
pub(crate) fn misses(
    ray: &Ray,
    t_min: f64,
    domain: Option<SagSlab>,
    aperture: Option<&Aperture>,
    region: Region,
) -> bool {
    if !enabled() {
        return false;
    }
    let missed = for_aperture(domain, aperture, region).is_some_and(|slab| !reaches(ray, t_min, &slab));
    #[cfg(test)]
    if missed {
        CULLED.with(|count| count.set(count.get() + 1));
    }
    missed
}

/// `Σ coefficients[i]·base^i`, with every coefficient taken as its magnitude:
/// the largest value the series can reach for `0 ≤ base`.
pub(crate) fn abs_series(coefficients: &[f64], base: f64) -> f64 {
    let mut acc = 0.0;
    for &coefficient in coefficients.iter().rev() {
        acc = horner::step(acc, base, coefficient.abs());
    }
    acc
}

/// The `z`-slab of a conic base `(curvature, conic_constant)` over the sheet it
/// is defined on, as `(low, high, radius_mm)`.
///
/// The sheet `1 − (1+k)c²r² >= 0` ends at `r = 1/(|c|√(1+k))`; `z` is monotone
/// in `r` there, so its extremes are the vertex (`0`) and the rim (`c·r²`).
/// `None` when the sheet is unbounded in `r` and the sag with it (a paraboloid
/// or hyperboloid base, where `k <= −1`).
pub(crate) fn conic_sheet_slab(curvature: f64, conic_constant: f64) -> Option<(f64, f64, f64)> {
    if curvature.abs() < FLAT {
        // [`Conic::sag`](super::Conic) answers `0` for a flat base whatever `k`
        // is, so the domain is the whole plane and the sag is one value.
        return Some((0.0, 0.0, f64::INFINITY));
    }
    let sheet = (1.0 + conic_constant) * curvature * curvature;
    // `<= 0` also catches a NaN sheet.
    if sheet <= 0.0 {
        return None;
    }
    let radius = 1.0 / sheet.sqrt();
    let rim = curvature * radius * radius;
    Some((rim.min(0.0), rim.max(0.0), radius))
}

/// Whether the ray's line can reach the slab inside its disc.
///
/// `false` only when no point `origin + t·direction`, for any `t` at all, lies
/// inside both the disc and the slab. Non-finite inputs answer `true` (keep the
/// solver): the cost of a miss is a nuisance, and a wrong reject is a wrong
/// result.
#[inline]
pub(crate) fn reaches(ray: &Ray, t_min: f64, slab: &SagSlab) -> bool {
    let (p, d) = (ray.origin, ray.direction);
    if !p.iter().chain(d.iter()).all(|value| value.is_finite()) {
        return true;
    }
    // The `z` interval, from the two crossings of the slab's planes.
    let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
    if d.z == 0.0 {
        if p.z < slab.low || p.z > slab.high {
            return false;
        }
    } else {
        let first = (slab.low - p.z) / d.z;
        let second = (slab.high - p.z) / d.z;
        low = first.min(second);
        high = first.max(second);
    }
    // The disc's interval, from the two crossings of its cylinder. An unbounded
    // disc constrains nothing, and its infinite radius would turn the
    // quadratic's constant term infinite: a plane's slab is its `z` alone.
    if slab.radius_mm.is_finite() {
        if d.x == 0.0 && d.y == 0.0 {
            if p.x * p.x + p.y * p.y > slab.radius_mm * slab.radius_mm {
                return false;
            }
        } else {
            let a = d.x * d.x + d.y * d.y;
            let b = 2.0 * (p.x * d.x + p.y * d.y);
            let c = p.x * p.x + p.y * p.y - slab.radius_mm * slab.radius_mm;
            let discriminant = b * b - 4.0 * a * c;
            if discriminant < 0.0 {
                return false;
            }
            // Citardauque form, so a ray nearly parallel to the axis keeps its
            // roots: this is the form `Conic::intersect` uses.
            let root = discriminant.sqrt();
            let q = -0.5 * (b + b.signum() * root);
            let (first, second) = if q == 0.0 { (0.0, 0.0) } else { (c / q, q / a) };
            low = low.max(first.min(second));
            high = high.min(first.max(second));
        }
    }

    if low.is_nan() || high.is_nan() {
        return true;
    }
    if REQUIRE_FORWARD_HITS {
        low = low.max(t_min);
    }
    low <= high
}

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used)]

    use super::*;
    use crate::types::Vec3;

    fn ray(o: [f64; 3], d: [f64; 3]) -> Ray {
        Ray::new(Vec3::from(o), Vec3::from(d), 587.56, 1.0).expect("a ray")
    }

    #[test]
    fn padding_widens_the_bound() {
        let slab = SagSlab::new(-1.0, 2.0, 10.0);
        assert!(slab.low < -1.0 && slab.high > 2.0);
        assert_eq!(slab.radius_mm, 10.0);
        assert!(slab.high - 2.0 < 1e-9, "the padding must stay small");
    }

    /// Whether the test keeps the ray, at a forward launch.
    fn kept(ray: Ray, slab: &SagSlab) -> bool {
        reaches(&ray, 0.0, slab)
    }

    #[test]
    fn a_line_that_never_crosses_the_slab_is_rejected() {
        let slab = SagSlab::new(-1.0, 1.0, 10.0);
        // Along +z from below: it crosses the slab ahead of the launch point.
        assert!(kept(ray([0.0, 0.0, -20.0], [0.0, 0.0, 1.0]), &slab));
        // A line parallel to the vertex plane above the slab, or below it,
        // never crosses it; one level with it does.
        assert!(!kept(ray([-50.0, 0.0, 5.0], [1.0, 0.0, 0.0]), &slab));
        assert!(!kept(ray([-50.0, 0.0, -5.0], [1.0, 0.0, 0.0]), &slab));
        assert!(kept(ray([-50.0, 0.0, 0.0], [1.0, 0.0, 0.0]), &slab));
    }

    #[test]
    fn a_line_that_misses_the_disc_is_rejected() {
        let slab = SagSlab::new(-1.0, 1.0, 10.0);
        // Along +z at r = 20: never inside the disc.
        assert!(!kept(ray([20.0, 0.0, -50.0], [0.0, 0.0, 1.0]), &slab));
        // A passing line that misses the cylinder entirely.
        assert!(!kept(ray([-50.0, 20.0, 0.0], [1.0, 0.0, 0.0]), &slab));
        // A ray grazing the disc's edge along z is kept, and so is one that
        // runs tangent to the cylinder.
        assert!(kept(ray([10.0, 0.0, -20.0], [0.0, 0.0, 1.0]), &slab));
        assert!(kept(ray([-50.0, 10.0, 0.0], [1.0, 0.0, 0.0]), &slab));
    }

    #[test]
    fn a_hit_behind_the_launch_point_is_kept() {
        // A virtual hit: the line crosses the slab, at negative t. The geometry
        // traits answer these, so the test must not reject them.
        let slab = SagSlab::new(-1.0, 1.0, 10.0);
        assert!(kept(ray([0.0, 0.0, 20.0], [0.0, 0.0, 1.0]), &slab));
        const { assert!(!REQUIRE_FORWARD_HITS, "the virtual-hit policy changed") };
    }

    #[test]
    fn a_slab_of_infinite_radius_only_tests_the_plane() {
        // A plane at z = 0: any line crossing z = 0 may hit it, anywhere.
        let slab = SagSlab::new(0.0, 0.0, f64::INFINITY);
        assert!(kept(ray([500.0, -300.0, -1.0], [0.0, 0.0, 1.0]), &slab));
        assert!(!kept(ray([500.0, -300.0, 1.0], [1.0, 0.0, 0.0]), &slab));
        assert!(!kept(ray([0.0, 0.0, 5.0], [1.0, 0.1, 0.0]), &slab));
    }

    #[test]
    fn a_non_finite_ray_keeps_the_solver() {
        // `Ray::new` rejects these, so they come from a deserialised or
        // hand-built ray: a wild value must not be turned into a wrong miss.
        let slab = SagSlab::new(-1.0, 1.0, 10.0);
        for (origin, direction) in [
            ([f64::NAN, 0.0, -1.0], [0.0, 0.0, 1.0]),
            ([0.0, 0.0, f64::NAN], [0.0, 0.0, 1.0]),
            ([0.0, 0.0, -1.0], [f64::INFINITY, 0.0, 0.0]),
            ([0.0, 0.0, -1.0], [0.0, 0.0, f64::NAN]),
        ] {
            let wild = Ray {
                origin: Vec3::from(origin),
                direction: Vec3::from(direction),
                wavelength_nm: 587.56,
                energy: 1.0,
            };
            assert!(kept(wild, &slab), "{origin:?} {direction:?}");
        }
    }

    #[test]
    fn clipping_only_shrinks_the_disc() {
        let slab = SagSlab::new(-1.0, 1.0, 30.0);
        assert_eq!(slab.clipped_to(10.0).radius_mm, 10.0);
        assert_eq!(slab.clipped_to(50.0).radius_mm, 30.0);
        assert_eq!(slab.clipped_to(10.0).high, slab.high);
    }

    #[test]
    fn the_aperture_narrows_the_region_only_when_asked() {
        let slab = Some(SagSlab::new(-1.0, 1.0, 30.0));
        let aperture = Aperture::circular(10.0);
        assert_eq!(
            for_aperture(slab, Some(&aperture), Region::Domain)
                .expect("a slab")
                .radius_mm,
            30.0
        );
        assert_eq!(
            for_aperture(slab, Some(&aperture), Region::Aperture)
                .expect("a slab")
                .radius_mm,
            10.0
        );
        // A decentred aperture clips to its far edge, not its own radius.
        let shifted = Aperture::circular(6.0).decentered(4.0, -3.0);
        assert_eq!(
            for_aperture(slab, Some(&shifted), Region::Aperture)
                .expect("a slab")
                .radius_mm,
            11.0
        );
        for region in [Region::Domain, Region::Aperture] {
            // No domain bound means no test at all.
            assert!(for_aperture(None, Some(&aperture), region).is_none());
            // An obscuration transmits outside its own extent, so it cannot clip.
            let blocked = Aperture::circular(10.0).obscuration();
            assert_eq!(
                for_aperture(slab, Some(&blocked), region).expect("a slab").radius_mm,
                30.0
            );
            // No aperture: nothing to clip to.
            assert_eq!(for_aperture(slab, None, region).expect("a slab").radius_mm, 30.0);
        }
    }
}
