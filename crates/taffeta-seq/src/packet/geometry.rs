use taffeta_core::aperture::ApertureShape;
use taffeta_core::geometry::{Asphere, Geometry, RadialProfile};
use taffeta_core::{Aperture, Conic, Ray};

use super::lanes::{Lanes, Simd4, V, each};

pub(super) struct Intersection<F: Lanes> {
    pub t: F,
    pub point: V<F>,
    pub normal: V<F>,
    pub hit: F,
    pub fallback: F,
}

#[inline(always)]
pub(super) fn aperture_mask<F: Lanes>(simd: F::Simd, aperture: Option<&Aperture>, point: V<F>) -> F {
    let Some(ap) = aperture else {
        return !simd.zero();
    };
    let x = point.x - ap.decenter_x_mm;
    let y = point.y - ap.decenter_y_mm;
    let r2 = x * x + y * y;
    let inside = match ap.shape {
        ApertureShape::Circular { radius_mm } => r2.cmp_le(simd.splat(radius_mm * radius_mm)),
        ApertureShape::Annular {
            inner_radius_mm,
            outer_radius_mm,
        } => {
            r2.cmp_ge(simd.splat(inner_radius_mm * inner_radius_mm))
                & r2.cmp_le(simd.splat(outer_radius_mm * outer_radius_mm))
        }
        _ => {
            let x = point.x.to_array();
            let y = point.y.to_array();
            return simd.mask(std::array::from_fn(|i| ap.contains(x[i], y[i])));
        }
    };
    let transmitted = if ap.is_obscuration { !inside } else { inside };
    transmitted & point.x.is_finite() & point.y.is_finite()
}

#[inline(always)]
fn conic<F: Lanes>(simd: F::Simd, conic: Conic, p: V<F>, d: V<F>, aperture: Option<&Aperture>) -> Intersection<F> {
    let zero = simd.zero();
    let one = simd.one();
    let c = simd.splat(conic.curvature);
    if conic.curvature.abs() < 1e-15 {
        let t = -p.z / d.z;
        let mut point = p.plus(d.scaled(t));
        point.z = zero;
        return Intersection {
            t,
            point,
            normal: V {
                x: zero,
                y: zero,
                z: -one,
            },
            hit: !d.z.abs().cmp_lt(simd.splat(1e-15)),
            fallback: zero,
        };
    }
    let kk = simd.splat(1.0 + conic.conic_constant);
    let kc = kk * c;
    let a = c * (d.x * d.x + d.y * d.y + kk * d.z * d.z);
    let b = simd.splat(2.0) * (c * (p.x * d.x + p.y * d.y + kk * p.z * d.z) - d.z);
    let cc = c * (p.x * p.x + p.y * p.y + kk * p.z * p.z) - simd.splat(2.0) * p.z;
    let disc = b * b - simd.splat(4.0) * a * cc;
    let q = simd.splat(-0.5) * (b + disc.sqrt().flip_signs(b));
    let q_zero = q.cmp_eq(zero);
    let a_nonzero = !a.cmp_eq(zero);
    let t0 = q_zero.blend(zero, cc / q);
    let t1 = q / a;
    let valid_disc = disc.is_finite() & disc.cmp_ge(zero);
    let valid0 = valid_disc & (!q_zero | a_nonzero) & t0.is_finite();
    let valid1 = valid_disc & !q_zero & a_nonzero & t1.is_finite();
    let sheet = |z: F| !(one - kc * z).cmp_lt(simd.splat(-1e-10));
    let valid0 = valid0 & sheet(p.z + d.z * t0);
    let valid1 = valid1 & sheet(p.z + d.z * t1);
    let mut choose1 = valid1 & !valid0;
    if (valid0 & valid1).any() {
        let p0 = p.plus(d.scaled(t0));
        let p1 = p.plus(d.scaled(t1));
        let forward0 = t0.cmp_ge(zero);
        let forward1 = t1.cmp_ge(zero);
        let clear0 = aperture_mask(simd, aperture, p0);
        let clear1 = aperture_mask(simd, aperture, p1);
        // Order by forward, then aperture (on forward roots only), then nearest.
        // A strict comparison preserves the first root on a tie.
        let nearer = (forward1 & t1.cmp_lt(t0)) | (!forward1 & p1.dot(p1).cmp_lt(p0.dot(p0)));
        let same_direction = !(forward0 ^ forward1);
        choose1 |= valid1
            & ((forward1 & !forward0)
                | (same_direction & ((forward1 & clear1 & !clear0) | ((!forward1 | !(clear0 ^ clear1)) & nearer))));
    }
    let t = choose1.blend(t1, t0);
    let point = p.plus(d.scaled(t));
    let g = V {
        x: c * point.x,
        y: c * point.y,
        z: kc * point.z - one,
    };
    let n2 = g.dot(g);
    let normal = g.divided_by(n2.sqrt());
    let hit = (valid0 | valid1) & simd.splat(1e-30).cmp_lt(n2) & n2.is_finite();
    Intersection {
        t,
        point,
        normal,
        hit,
        fallback: zero,
    }
}

/// Run at most three Newton updates per lane. At each check use the scalar
/// solver's residual tolerance, so it returns the same iterate when it stops.
#[inline(always)]
fn asphere<F: Lanes>(
    simd: F::Simd,
    asphere: &Asphere,
    p: V<F>,
    d: V<F>,
    aperture: Option<&Aperture>,
    live: F,
) -> Intersection<F> {
    let base = Conic {
        curvature: asphere.curvature,
        conic_constant: asphere.conic_constant,
    };
    let seed = conic(simd, base, p, d, aperture);
    let origins = p.into_lanes();
    let directions = d.into_lanes();
    let mut pending = [false; 4];
    let mut hit = [false; 4];
    let mut times = seed.hit.blend(seed.t, -p.z / d.z).to_array();
    let mut normals = [taffeta_core::Vec3::zeros(); 4];
    let rays: [Ray; 4] = std::array::from_fn(|i| Ray {
        origin: origins[i],
        direction: directions[i],
        wavelength_nm: 1.0,
        energy: 1.0,
    });
    let seed_hit_bits = seed.hit.move_mask();
    for i in each(live.move_mask()) {
        pending[i] = (seed_hit_bits & (1 << i) != 0 || directions[i].z.abs() >= 1e-15)
            && asphere.may_intersect(&rays[i], 0.0, aperture);
    }
    let mut fallback = [false; 4];
    for step in 0..=3 {
        for i in each(simd.mask(pending).move_mask()) {
            let ray = &rays[i];
            let t = times[i];
            let point = ray.at(t);
            let Some(z) = asphere.sag(point.x, point.y) else {
                pending[i] = false;
                fallback[i] = true;
                continue;
            };
            let residual = point.z - z;
            let tolerance = 1e-10_f64.max(8.0 * f64::EPSILON * t.abs().max(z.abs()).max(1.0));
            if residual.is_finite() && residual.abs() <= tolerance {
                if let Some(normal) = asphere.normal(&point) {
                    hit[i] = true;
                    normals[i] = normal;
                }
                pending[i] = false;
                continue;
            }
            if step < 3
                && let Some(next) = newton_update(asphere, ray, point, t, residual)
            {
                times[i] = next;
            } else {
                pending[i] = false;
                fallback[i] = true;
            }
        }
    }
    let t = simd.load(times);
    Intersection {
        t,
        point: p.plus(d.scaled(t)),
        normal: V::from_lanes(simd, normals),
        hit: simd.mask(hit),
        fallback: simd.mask(fallback),
    }
}

#[inline(always)]
fn newton_update(asphere: &Asphere, ray: &Ray, point: taffeta_core::Vec3, t: f64, residual: f64) -> Option<f64> {
    let (zx, zy) = asphere.sag_gradient(point.x, point.y)?;
    let x = zx * ray.direction.x;
    let y = zy * ray.direction.y;
    let slope = ray.direction.z - (x + y);
    let scale = (x.abs() + y.abs() + ray.direction.z.abs()).max(1.0);
    if !slope.is_finite() || slope.abs() <= 8.0 * f64::EPSILON * scale {
        return None;
    }
    let step = residual / slope;
    let next = t - step;
    (step.is_finite() && next.is_finite() && step.abs() > 1e-13 * next.abs().max(1.0)).then_some(next)
}

#[inline(always)]
pub(super) fn intersect<F: Lanes>(
    simd: F::Simd,
    profile: RadialProfile<'_>,
    p: V<F>,
    d: V<F>,
    ap: Option<&Aperture>,
    live: F,
) -> Intersection<F> {
    match profile {
        RadialProfile::Conic(shape) => conic(simd, shape, p, d, ap),
        RadialProfile::Asphere(shape) => asphere(simd, shape, p, d, ap, live),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::packet::lanes::Fallback;
    use taffeta_core::Vec3;

    #[test]
    fn a_slow_asphere_lane_is_queued_while_its_neighbours_finish() -> taffeta_core::Result<()> {
        let shape = Asphere::from_curvature(0.0, 0.0, vec![0.0, 0.01])?;
        let direction = Vec3::new(0.2, 0.0, 0.96_f64.sqrt());
        let origin = Vec3::new(1.0, 0.0, -12.0);
        let easy = Vec3::new(0.0, 0.0, -12.0);
        let simd = Fallback;
        let result = asphere(
            simd,
            &shape,
            V::from_lanes(simd, [easy, origin, easy, easy]),
            V::from_lanes(simd, [Vec3::z(), direction, Vec3::z(), Vec3::z()]),
            None,
            !simd.zero(),
        );
        assert_eq!(result.hit.move_mask(), 0b1101);
        assert_eq!(result.fallback.move_mask(), 0b0010);
        assert!(
            shape
                .intersect(&Ray::new(origin, direction, 550.0, 1.0)?, 0.0, None)
                .is_some()
        );
        Ok(())
    }
}
