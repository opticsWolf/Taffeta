// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-core/src/fresnel.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-core/src/fresnel.rs (MIT OR Apache-2.0).
//! Fresnel coefficients of a single planar interface.
//!
//! Indices are complex, `n + ik` with `k >= 0` for absorbing media, so the
//! same formulas cover dielectrics, metals and total internal reflection.
//! Multilayer coatings are handled by navette, not here.

use nalgebra::Complex;

/// Complex refractive index `n + ik`.
pub type Index = Complex<f64>;

/// Complex Fresnel amplitude coefficients.
///
/// The s and p pairs are in the basis of [`crate::polarization`], which is
/// navette's (Macleod's) convention: `p̂` carries no reflection flip, so a bare
/// interface reflects and transmits both polarizations alike at normal
/// incidence (`rp` agrees with `rs`) and they part only away from it — at
/// Brewster's angle `rp` vanishes while `rs` does not.
///
/// `tp` is the **full-field** p amplitude, `|E_t|/|E_i|` along `p̂`; a coating
/// answer from `taffeta-coatings` is `cosθ₂/cosθ₁` times this. Use
/// [`crate::polarization::JonesMatrix::from_coating_amplitudes`] to build a
/// Jones matrix from that one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Amplitudes {
    /// s (TE) reflection amplitude.
    pub rs: Complex<f64>,
    /// p (TM) reflection amplitude.
    pub rp: Complex<f64>,
    /// s transmission amplitude.
    pub ts: Complex<f64>,
    /// p transmission amplitude, as a full-field ratio.
    pub tp: Complex<f64>,
    /// Complex cosine of the transmitted angle.
    pub cos_t: Complex<f64>,
}

/// Amplitude coefficients for light from `n1` onto `n2` with real
/// incidence cosine `cos_i` (taken as its absolute value).
///
/// `rp = (n₁cosθ₂ − n₂cosθ₁)/(n₁cosθ₂ + n₂cosθ₁)` is positive against `rs` at
/// normal incidence, as [`crate::polarization`] documents; `rp` still vanishes
/// at Brewster's angle and `|rp|²` is still the p reflectance, so every power
/// in [`power`] is unchanged by the sign.
#[must_use]
pub fn amplitudes(n1: Index, n2: Index, cos_i: f64) -> Amplitudes {
    let c1 = Complex::new(cos_i.abs().min(1.0), 0.0);
    let s1 = Complex::new((1.0 - c1.re * c1.re).max(0.0).sqrt(), 0.0);
    let s2 = s1 * n1 / n2;
    // Principal root: Im(cos_t) >= 0, the decaying branch for n + ik.
    let c2 = (Complex::new(1.0, 0.0) - s2 * s2).sqrt();
    let a = n1 * c1;
    let b = n2 * c2;
    let rs = (a - b) / (a + b);
    let rp = (n1 * c2 - n2 * c1) / (n1 * c2 + n2 * c1);
    let ts = (a * 2.0) / (a + b);
    let tp = (a * 2.0) / (n2 * c1 + n1 * c2);
    Amplitudes { rs, rp, ts, tp, cos_t: c2 }
}

/// Power coefficients for one interface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Power {
    /// s reflectance.
    pub rs: f64,
    /// p reflectance.
    pub rp: f64,
    /// s transmittance (power flux through the interface).
    pub ts: f64,
    /// p transmittance.
    pub tp: f64,
}

impl Power {
    /// Unpolarized reflectance.
    #[must_use]
    pub fn r(&self) -> f64 {
        0.5 * (self.rs + self.rp)
    }
    /// Unpolarized transmittance.
    #[must_use]
    pub fn t(&self) -> f64 {
        0.5 * (self.ts + self.tp)
    }
}

/// Reflectance and transmittance from a transparent medium `n1` (real)
/// onto `n2`, which may absorb.
///
/// Transmittance is the power flux leaving the interface into `n2`; it is
/// zero under total internal reflection.
///
/// A caller that needs the amplitudes as well wants [`amplitudes_and_power`],
/// which evaluates [`amplitudes`] once instead of twice.
#[must_use]
pub fn power(n1: f64, n2: Index, cos_i: f64) -> Power {
    let n1c = Complex::new(n1, 0.0);
    power_of(n1, n2, cos_i, &amplitudes(n1c, n2, cos_i))
}

/// The channel powers of amplitudes already computed: the flux arithmetic of
/// [`power`] without a second [`amplitudes`] call.
///
/// `n1` is the incident index's real part, exactly as [`power`] takes it: the
/// flux ratio is defined for a transparent incident medium, and the amplitudes
/// carry the rest. `cos_i` enters only through that ratio, so it is the same
/// argument `a` was computed at.
///
/// The answer is [`power`]'s bit for bit whenever `a` is [`amplitudes`] of the
/// same indices and angle.
#[must_use]
pub fn power_of(n1: f64, n2: Index, cos_i: f64, a: &Amplitudes) -> Power {
    let c1 = cos_i.abs().min(1.0);
    // Normal flux ratio: Re(n2 cos_t) / (n1 cos_i) for s, Re(conj(n2) cos_t) / (n1 cos_i) for p.
    let denom = n1 * c1;
    let (fs, fp) = if denom > 0.0 {
        ((n2 * a.cos_t).re / denom, (n2.conj() * a.cos_t).re / denom)
    } else {
        (0.0, 0.0)
    };
    Power {
        rs: a.rs.norm_sqr(),
        rp: a.rp.norm_sqr(),
        ts: (a.ts.norm_sqr() * fs).max(0.0),
        tp: (a.tp.norm_sqr() * fp).max(0.0),
    }
}

/// The amplitudes and the channel powers, from one [`amplitudes`] evaluation.
///
/// The interaction that splits a hit needs the powers for its branch weights and
/// a polarization trace needs the amplitudes; computing the two together is what
/// makes one evaluation of the Fresnel answer enough for both. The powers are
/// [`power_of`] of the amplitudes above, which is [`power`] of the same
/// arguments whenever the incident index is real — every medium the crate
/// models: an absorbing body is a coating's business, not a medium's.
#[must_use]
pub fn amplitudes_and_power(n1: Index, n2: Index, cos_i: f64) -> (Amplitudes, Power) {
    let a = amplitudes(n1, n2, cos_i);
    let p = power_of(n1.re, n2, cos_i, &a);
    (a, p)
}

/// Brewster angle `atan(n2/n1)` in radians.
#[must_use]
pub fn brewster_angle(n1: f64, n2: f64) -> f64 {
    (n2 / n1).atan()
}

/// Critical angle for TIR from `n1` into `n2` in radians, if `n1 > n2`.
#[must_use]
pub fn critical_angle(n1: f64, n2: f64) -> Option<f64> {
    (n1 > n2).then(|| (n2 / n1).asin())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn re(n: f64) -> Index {
        Complex::new(n, 0.0)
    }

    #[test]
    fn normal_incidence_glass() {
        let p = power(1.0, re(1.5), 1.0);
        assert!((p.rs - 0.04).abs() < 1e-12 && (p.rp - 0.04).abs() < 1e-12);
        assert!((p.r() + p.t() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn normal_incidence_has_rp_equal_rs() {
        // The sign convention of `crate::polarization` (navette's): a
        // reflection does not flip the p axis, so a bare interface reflects s
        // and p with the same sign — and transmits them alike.
        for n2 in [re(1.5), re(1.0), re(2.4), Complex::new(0.96, 6.69)] {
            let a = amplitudes(re(1.0), n2, 1.0);
            assert!((a.rp - a.rs).norm() < 1e-15, "n2 = {n2:?}: {:?} vs {:?}", a.rp, a.rs);
            assert!((a.tp - a.ts).norm() < 1e-15, "n2 = {n2:?}: {:?} vs {:?}", a.tp, a.ts);
        }
    }

    #[test]
    fn energy_conserved_dielectric() {
        for deg in [0.0_f64, 15.0, 30.0, 45.0, 60.0, 75.0, 89.0] {
            let p = power(1.0, re(1.7), deg.to_radians().cos());
            assert!((p.rs + p.ts - 1.0).abs() < 1e-12, "s at {deg}");
            assert!((p.rp + p.tp - 1.0).abs() < 1e-12, "p at {deg}");
        }
    }

    #[test]
    fn one_evaluation_gives_the_powers_bit_for_bit() {
        // `amplitudes_and_power` is one `amplitudes` call and the flux
        // arithmetic on top of it, and `power_of` is that arithmetic alone: the
        // powers are `power`'s bit for bit, and the amplitudes are
        // `amplitudes`'s. That identity is what lets an interaction compute a
        // hit's Fresnel answer once and let the polarization trace read it back
        // without moving a number.
        for n2 in [re(1.5), re(1.0), re(2.4), Complex::new(0.96, 6.69)] {
            for n1 in [1.0_f64, 1.5] {
                for deg in [0.0_f64, 15.0, 30.0, 45.0, 60.0, 75.0, 89.0, 90.0] {
                    let cos_i = deg.to_radians().cos();
                    let want = power(n1, n2, cos_i);
                    let a_want = amplitudes(re(n1), n2, cos_i);
                    let (a, p) = amplitudes_and_power(re(n1), n2, cos_i);
                    assert_eq!(a, a_want, "{n1} -> {n2:?} at {deg}");
                    assert_eq!(power_of(n1, n2, cos_i, &a), want, "{n1} -> {n2:?} at {deg}");
                    assert!(
                        [p.rs, p.rp, p.ts, p.tp]
                            .iter()
                            .zip([want.rs, want.rp, want.ts, want.tp])
                            .all(|(got, want)| got.to_bits() == want.to_bits()),
                        "{n1} -> {n2:?} at {deg}: {p:?} vs {want:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn brewster_zeroes_rp() {
        let th = brewster_angle(1.0, 1.5);
        assert!(power(1.0, re(1.5), th.cos()).rp < 1e-20);
    }

    #[test]
    fn tir_is_total() {
        let th = critical_angle(1.5, 1.0).unwrap_or_default() + 0.1;
        let p = power(1.5, re(1.0), th.cos());
        assert!((p.rs - 1.0).abs() < 1e-12 && (p.rp - 1.0).abs() < 1e-12);
        assert!(p.ts.abs() < 1e-12 && p.tp.abs() < 1e-12);
    }

    #[test]
    fn metal_absorbs() {
        // Aluminium near 550 nm, n ≈ 0.96 + 6.69i: R ≈ 0.916 at normal incidence.
        let p = power(1.0, Complex::new(0.96, 6.69), 1.0);
        let expect = ((0.96_f64 - 1.0).powi(2) + 6.69 * 6.69) / ((0.96_f64 + 1.0).powi(2) + 6.69 * 6.69);
        assert!((p.r() - expect).abs() < 1e-12);
        assert!((p.r() + p.t() - 1.0).abs() < 1e-12);
    }
}
