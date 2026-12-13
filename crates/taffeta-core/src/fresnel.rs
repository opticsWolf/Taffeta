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
#[inline]
pub fn amplitudes(n1: Index, n2: Index, cos_i: f64) -> Amplitudes {
    if n1.im == 0.0
        && n2.im == 0.0
        && let Some(a) = transparent_amplitudes(n1.re, n2.re, cos_i)
    {
        return a;
    }
    amplitudes_complex(n1, n2, cos_i)
}

/// [`amplitudes`] for two transparent media, or `None` past the critical angle,
/// where `cos θ₂` turns imaginary.
///
/// **Same numbers, fewer of them.** When both indices are real, every quantity
/// in [`amplitudes_complex`] is real: `num_complex`' square root already takes
/// the real branch (`im == 0`, `re >= 0` → one `sqrt`), and the quotient
/// `(a ± b)` that a complex division computes as `(ac + bd)/(c² + d²)` with
/// `d = 0` is `((a)(b)…)/(b²)` — three multiplies and one divide instead of a
/// complex multiply, a norm and two divides. This function spells out exactly
/// that arithmetic, in the order `num_complex` performs it, so the powers are
/// bit-identical rather than merely equal:
/// `a * c` is a multiply, not a fused multiply-add, and the division is by
/// `(a + b) * (a + b)`, not by `a + b`.
fn transparent_amplitudes(n1: f64, n2: f64, cos_i: f64) -> Option<Amplitudes> {
    let c1 = cos_i.abs().min(1.0);
    let s1 = (1.0 - c1 * c1).max(0.0).sqrt();
    // (s1 * n1) / n2 as `num_complex` divides by a real: by `n2 * n2`.
    let s2 = s1 * n1 * n2 / (n2 * n2);
    let radicand = 1.0 - s2 * s2;
    if radicand < 0.0 {
        // Total internal reflection: cos θ₂ is imaginary, and the complex door
        // is the one that knows what that means.
        return None;
    }
    let c2 = radicand.sqrt();
    let a = n1 * c1;
    let b = n2 * c2;
    // `(p - q) / (p + q)` as the complex door computes it, for real p and q: the
    // quotient's numerator times its denominator, over the denominator squared.
    let quotient = |p: f64, q: f64| {
        let den = p + q;
        (p - q) * den / (den * den)
    };
    let rs = quotient(a, b);
    let rp = quotient(n1 * c2, n2 * c1);
    // `ts` and `tp` divide the same numerator `2a` by a denominator of their own.
    let ab = a + b;
    let ts = (a * 2.0) * ab / (ab * ab);
    let tden = n2 * c1 + n1 * c2;
    let tp = (a * 2.0) * tden / (tden * tden);
    Some(Amplitudes {
        rs: Complex::new(rs, 0.0),
        rp: Complex::new(rp, 0.0),
        ts: Complex::new(ts, 0.0),
        tp: Complex::new(tp, 0.0),
        cos_t: Complex::new(c2, 0.0),
    })
}

/// [`amplitudes`] in complex arithmetic: the door for an absorbing medium.
#[must_use]
fn amplitudes_complex(n1: Index, n2: Index, cos_i: f64) -> Amplitudes {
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
    Amplitudes {
        rs,
        rp,
        ts,
        tp,
        cos_t: c2,
    }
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
    #[inline]
    pub fn r(&self) -> f64 {
        0.5 * (self.rs + self.rp)
    }
    /// Unpolarized transmittance.
    #[must_use]
    #[inline]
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
#[inline]
pub fn power(n1: f64, n2: Index, cos_i: f64) -> Power {
    if n2.im == 0.0
        && let Some((_, power)) = transparent_pair(n1, n2.re, cos_i)
    {
        return power;
    }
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
#[inline]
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
#[inline]
pub fn amplitudes_and_power(n1: Index, n2: Index, cos_i: f64) -> (Amplitudes, Power) {
    if n1.im == 0.0
        && n2.im == 0.0
        && let Some(pair) = transparent_pair(n1.re, n2.re, cos_i)
    {
        return pair;
    }
    let a = amplitudes(n1, n2, cos_i);
    let p = power_of(n1.re, n2, cos_i, &a);
    (a, p)
}

/// The amplitudes and the powers of a transparent pair of media, from
/// [`transparent_amplitudes`] and the flux arithmetic of [`power_of`] spelled
/// out for real numbers.
///
/// `(n₂·cos θ₂).re` and `(conj(n₂)·cos θ₂).re` are the same real product when
/// `n₂` and `cos θ₂` are real, so one divide serves both polarizations: the
/// powers are still [`power_of`]'s bit for bit, because `x − (−0.0)` leaves a
/// non-zero `x` alone and only a zero changes sign, which `max(0, ·)` then
/// erases.
fn transparent_pair(n1: f64, n2: f64, cos_i: f64) -> Option<(Amplitudes, Power)> {
    let a = transparent_amplitudes(n1, n2, cos_i)?;
    let c1 = cos_i.abs().min(1.0);
    let denom = n1 * c1;
    let flux = if denom > 0.0 { (n2 * a.cos_t.re) / denom } else { 0.0 };
    let power = Power {
        rs: a.rs.re * a.rs.re,
        rp: a.rp.re * a.rp.re,
        ts: (a.ts.re * a.ts.re * flux).max(0.0),
        tp: (a.tp.re * a.tp.re * flux).max(0.0),
    };
    Some((a, power))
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
    fn the_transparent_door_is_the_complex_door_bit_for_bit() {
        // `transparent_amplitudes` resells the complex arithmetic for real
        // indices. It must be a *reformulation*, not an approximation: the
        // amplitudes are equal and the powers are the complex door's to the bit,
        // at every angle on and off the critical one, for index pairs a lens
        // stack actually uses. A tolerance here would hide exactly the rounding
        // the waveguide ledger digests.
        //
        // The one degenerate input, two *equal* media at exactly grazing
        // incidence, has no answer in either door — 0/0 — so NaN counts as
        // equal to NaN and nothing else is forgiven.
        let same = |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
        let same_complex =
            |a: Complex<f64>, b: Complex<f64>| (same(a.re, b.re) && same(a.im, b.im)) || (a.is_nan() && b.is_nan());
        let same_amplitudes = |a: &Amplitudes, b: &Amplitudes| {
            same_complex(a.rs, b.rs)
                && same_complex(a.rp, b.rp)
                && same_complex(a.ts, b.ts)
                && same_complex(a.tp, b.tp)
                && same_complex(a.cos_t, b.cos_t)
        };
        let indices = [1.0_f64, 1.000_3, 1.4, 1.5168, 1.6204, 1.784_7, 2.4];
        for &n1 in &indices {
            for &n2 in &indices {
                for step in 0..=2000 {
                    // cos from 1 down to −1, through the critical angle.
                    let cos_i = 1.0 - 2.0 * f64::from(step) / 2000.0;
                    let want = amplitudes_complex(re(n1), re(n2), cos_i);
                    let want_power = power_of(n1, re(n2), cos_i, &want);
                    let got = amplitudes(re(n1), re(n2), cos_i);
                    let (a, p) = amplitudes_and_power(re(n1), re(n2), cos_i);
                    assert!(
                        same_amplitudes(&got, &want),
                        "{n1} -> {n2} at cos {cos_i}: {got:?} vs {want:?}"
                    );
                    assert!(same_amplitudes(&a, &want), "{n1} -> {n2} at cos {cos_i}");
                    for (got, want) in [p.rs, p.rp, p.ts, p.tp].iter().zip([
                        want_power.rs,
                        want_power.rp,
                        want_power.ts,
                        want_power.tp,
                    ]) {
                        assert!(same(*got, want), "{n1} -> {n2} at cos {cos_i}: {p:?} vs {want_power:?}");
                    }
                    let single = power(n1, re(n2), cos_i);
                    let want = [want_power.rs, want_power.rp, want_power.ts, want_power.tp];
                    for (got, want) in [single.rs, single.rp, single.ts, single.tp].iter().zip(want) {
                        assert!(same(*got, want), "{n1} -> {n2} at cos {cos_i}");
                    }
                }
            }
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
