// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-geometric/src/snell.rs (MIT OR Apache-2.0).
//! Vector laws of reflection, refraction and diffraction.
//!
//! The normal may point either way; each function orients it against the
//! incident direction itself. Changes from tpt-optics: plain f64, wavelength in
//! nm and phase gradients in rad/mm, and a 3D phase gradient whose normal
//! component is projected out.

use crate::types::Vec3;

/// Returns `n` flipped if needed so that `d · n <= 0`.
#[inline]
fn against(d: &Vec3, n: &Vec3) -> Vec3 {
    if d.dot(n) > 0.0 { -n } else { *n }
}

/// Reflected direction, `d − 2(d·n)n`.
#[must_use]
#[inline]
pub fn reflect(d: &Vec3, n: &Vec3) -> Vec3 {
    d - n * (2.0 * d.dot(n))
}

/// Refracted direction from index `n1` into `n2`, or `None` on total internal
/// reflection.
#[must_use]
#[inline]
pub fn refract(d: &Vec3, n: &Vec3, n1: f64, n2: f64) -> Option<Vec3> {
    let n = against(d, n);
    let eta = n1 / n2;
    let cos_i = -d.dot(&n);
    let k = 1.0 - eta * eta * (1.0 - cos_i * cos_i);
    if k < 0.0 {
        return None;
    }
    Some((d * eta + n * (eta * cos_i - k.sqrt())).normalize())
}

/// Outcome of a refracting interface where TIR is possible.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Bend {
    /// The ray crossed the interface.
    Refracted(Vec3),
    /// Total internal reflection.
    Reflected(Vec3),
}

impl Bend {
    /// The outgoing direction, whichever case applies.
    #[must_use]
    pub fn direction(&self) -> Vec3 {
        match self {
            Self::Refracted(v) | Self::Reflected(v) => *v,
        }
    }
}

/// Refracts, or reflects on total internal reflection.
#[must_use]
#[inline]
pub fn refract_or_reflect(d: &Vec3, n: &Vec3, n1: f64, n2: f64) -> Bend {
    refract(d, n, n1, n2).map_or_else(|| Bend::Reflected(reflect(d, n)), Bend::Refracted)
}

/// Which side of the surface a diffracted order leaves on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// Transmitted order (continues through the surface, into index `n2`).
    Transmit,
    /// Reflected order (back into the incident medium; pass `n2 = n1`).
    Reflect,
}

/// Direction of a diffracted order.
///
/// Conserves tangential optical momentum including the phase kick,
/// `n₂·s₂,ₜ = n₁·s₁,ₜ + (λ/2π)·∇Φ`. `phase_gradient` is ∇Φ in rad/mm at the hit
/// point, already multiplied by the diffraction order; any component along
/// the normal is ignored. For a linear grating of period Λ (mm) and grating
/// vector direction `g`, order `m` has `∇Φ = m·2π/Λ·g`.
///
/// Returns `None` when the order is evanescent.
#[must_use]
#[inline]
pub fn diffract(
    d: &Vec3,
    n: &Vec3,
    n1: f64,
    n2: f64,
    wavelength_nm: f64,
    phase_gradient: &Vec3,
    side: Side,
) -> Option<Vec3> {
    let n = against(d, n);
    let lambda_mm = wavelength_nm * 1e-6;
    let d_t = d - n * d.dot(&n);
    let g_t = phase_gradient - n * phase_gradient.dot(&n);
    let p = d_t * n1 + g_t * (lambda_mm / core::f64::consts::TAU);
    let pz2 = n2 * n2 - p.norm_squared();
    if pz2 < 0.0 {
        return None;
    }
    // Against-normal convention: transmitted continues along -n, reflected along +n.
    let sign = match side {
        Side::Transmit => -1.0,
        Side::Reflect => 1.0,
    };
    Some((p + n * (sign * pz2.sqrt())) / n2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_1_SQRT_2, TAU};

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn reflection_law() {
        let r = reflect(&Vec3::new(0.0, 0.0, -1.0), &Vec3::z());
        assert!((r - Vec3::z()).norm() < 1e-15);
    }

    #[test]
    fn normal_incidence_passes_straight() {
        let d = Vec3::new(0.0, 0.0, -1.0);
        for n in [Vec3::z(), -Vec3::z()] {
            let t = refract(&d, &n, 1.0, 1.5).unwrap_or_default();
            assert!((t - d).norm() < 1e-12);
        }
    }

    #[test]
    fn snell_45_degrees() {
        let d = Vec3::new(FRAC_1_SQRT_2, 0.0, -FRAC_1_SQRT_2);
        let t = refract(&d, &Vec3::z(), 1.0, 1.5).unwrap_or_default();
        assert!(close((-t.z).acos().to_degrees(), 28.1255, 1e-3));
        assert!(close(t.x * 1.5, FRAC_1_SQRT_2, 1e-12));
        assert!(close(t.norm(), 1.0, 1e-12));
    }

    #[test]
    fn tir_reflects() {
        let d = Vec3::new(FRAC_1_SQRT_2, 0.0, -FRAC_1_SQRT_2);
        assert!(refract(&d, &Vec3::z(), 1.5, 1.0).is_none());
        match refract_or_reflect(&d, &Vec3::z(), 1.5, 1.0) {
            Bend::Reflected(r) => assert!((r - Vec3::new(FRAC_1_SQRT_2, 0.0, FRAC_1_SQRT_2)).norm() < 1e-12),
            Bend::Refracted(_) => panic!("expected TIR"),
        }
        let d2 = Vec3::new(0.5, 0.0, -(3.0_f64).sqrt() / 2.0);
        let t = refract(&d2, &Vec3::z(), 1.5, 1.0).unwrap_or_default();
        assert!(close(t.x, 0.75, 1e-12));
    }

    #[test]
    fn grating_first_order() {
        // Normal incidence, Λ = 2λ: sin θ = 0.5.
        let d = Vec3::new(0.0, 0.0, -1.0);
        let lam_nm = 1000.0;
        let grad = Vec3::new(TAU / (2.0 * lam_nm * 1e-6), 0.0, 0.0);
        let t = diffract(&d, &Vec3::z(), 1.0, 1.0, lam_nm, &grad, Side::Transmit).unwrap_or_default();
        assert!(close(t.x, 0.5, 1e-12));
        assert!(close(t.z, -(3.0_f64).sqrt() / 2.0, 1e-12));
        let r = diffract(&d, &Vec3::z(), 1.0, 1.0, lam_nm, &grad, Side::Reflect).unwrap_or_default();
        assert!(close(r.x, 0.5, 1e-12));
        assert!(close(r.z, (3.0_f64).sqrt() / 2.0, 1e-12));
        // Λ < λ at normal incidence: evanescent.
        let grad2 = Vec3::new(TAU / (0.5 * lam_nm * 1e-6), 0.0, 0.0);
        assert!(diffract(&d, &Vec3::z(), 1.0, 1.0, lam_nm, &grad2, Side::Transmit).is_none());
    }

    #[test]
    fn zero_order_matches_snell() {
        let d = Vec3::new(0.3, 0.2, -1.0).normalize();
        let t = refract(&d, &Vec3::z(), 1.0, 1.6).unwrap_or_default();
        let g = diffract(&d, &Vec3::z(), 1.0, 1.6, 550.0, &Vec3::zeros(), Side::Transmit).unwrap_or_default();
        assert!((t - g).norm() < 1e-12);
    }

    #[test]
    fn waveguide_in_coupler_reaches_tir() {
        // 532 nm, normal incidence onto a 380 nm pitch grating into n = 1.8 glass:
        // n sinθ = 532/380 = 1.4 > 1, so the order is guided by TIR at the glass-air face.
        let d = Vec3::new(0.0, 0.0, -1.0);
        let grad = Vec3::new(TAU / 380e-6, 0.0, 0.0);
        let t = diffract(&d, &Vec3::z(), 1.0, 1.8, 532.0, &grad, Side::Transmit).unwrap_or_default();
        assert!(close(1.8 * t.x, 532.0 / 380.0, 1e-12));
        assert!(refract(&t, &Vec3::z(), 1.8, 1.0).is_none());
    }
}
