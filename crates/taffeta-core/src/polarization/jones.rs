// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-polarization/src/jones.rs (MIT OR Apache-2.0),
// and OpticsLab @ c17e08a, crates/optics-core/src/polarization.rs (MIT OR Apache-2.0).
//! Jones calculus: coherent, fully polarized light as 2-vectors of complex
//! amplitudes and 2×2 complex operators, plus the global-frame 3×3
//! polarization ray-tracing matrix of one surface hit.
//!
//! Both vectors live in the plane transverse to the propagation direction, in
//! the `(ŝ, p̂)` basis of [`crate::polarization::sp_basis`]; the sign convention
//! — which fixes `r_p = +r_s` at normal incidence — is documented once, at the
//! [module level](crate::polarization).
//!
//! # The 3×3 form
//!
//! A 2×2 Jones matrix only makes sense relative to a basis that changes from
//! surface to surface, so a global-frame field vector cannot be pushed through
//! a hit with it. The 3×3 *polarization ray-tracing matrix* of Chipman and Yun
//! does the same job in world coordinates,
//!
//! ```text
//! P = Σ_j a_j · out_j ⊗ in_j,      in_j ∈ {ŝ, p̂_in},  out_j ∈ {ŝ, p̂_out}
//! ```
//!
//! which for a diagonal (isotropic-coating) matrix is
//! [`JonesMatrix::prt_matrix`]. Since `out_j` is transverse to the outgoing
//! direction, `P·E` is too, for any input `E`.

use nalgebra::{Matrix3, Vector3};
use serde::{Deserialize, Serialize};

use crate::fresnel::Index;
use crate::snell::Side;
use crate::types::Vec3;

/// A Jones vector: the two transverse complex field amplitudes in the
/// `(ŝ, p̂)` basis of the hit (or any other transverse pair, for a waveplate
/// in the lab).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct JonesVector {
    /// Component along `ŝ` (or the local `+x` of a component calculation).
    pub ex: Index,
    /// Component along `p̂` (or the local `+y`).
    pub ey: Index,
}

impl JonesVector {
    /// A vector from its two components.
    #[must_use]
    pub fn new(ex: Index, ey: Index) -> Self {
        Self { ex, ey }
    }

    /// A vector from its s and p amplitudes, the pair a coating answers with.
    #[must_use]
    pub fn from_sp(s: Index, p: Index) -> Self {
        Self { ex: s, ey: p }
    }

    /// `+x` (horizontal) linear polarization of unit intensity.
    #[must_use]
    pub fn linear_horizontal() -> Self {
        Self::new(Index::new(1.0, 0.0), Index::new(0.0, 0.0))
    }

    /// `+y` (vertical) linear polarization of unit intensity.
    #[must_use]
    pub fn linear_vertical() -> Self {
        Self::new(Index::new(0.0, 0.0), Index::new(1.0, 0.0))
    }

    /// Linear polarization at `angle` rad counterclockwise from `+x`, unit
    /// intensity.
    #[must_use]
    pub fn linear_at(angle: f64) -> Self {
        Self::new(Index::new(angle.cos(), 0.0), Index::new(angle.sin(), 0.0))
    }

    /// Linear polarization at `+45°`, unit intensity.
    #[must_use]
    pub fn linear_45() -> Self {
        Self::linear_at(core::f64::consts::FRAC_PI_4)
    }

    /// Linear polarization at `−45°`, unit intensity.
    #[must_use]
    pub fn linear_135() -> Self {
        Self::linear_at(-core::f64::consts::FRAC_PI_4)
    }

    /// Right circular polarization `(1, −i)/√2` (IEEE / `S₃ < 0` convention),
    /// unit intensity.
    #[must_use]
    pub fn circular_right() -> Self {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        Self::new(Index::new(h, 0.0), Index::new(0.0, -h))
    }

    /// Left circular polarization `(1, +i)/√2`, unit intensity.
    #[must_use]
    pub fn circular_left() -> Self {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        Self::new(Index::new(h, 0.0), Index::new(0.0, h))
    }

    /// Total field intensity `|E_x|² + |E_y|²`.
    #[must_use]
    pub fn intensity(&self) -> f64 {
        self.ex.norm_sqr() + self.ey.norm_sqr()
    }

    /// The same state scaled to unit intensity; a zero vector is returned
    /// unchanged.
    #[must_use]
    pub fn normalized(&self) -> Self {
        let intensity = self.intensity();
        if intensity <= f64::MIN_POSITIVE {
            return *self;
        }
        let scale = 1.0 / intensity.sqrt();
        Self::new(self.ex * scale, self.ey * scale)
    }

    /// The state after the operator `m`: `m · self`.
    #[must_use]
    pub fn apply(&self, m: &JonesMatrix) -> Self {
        Self::new(m.a * self.ex + m.b * self.ey, m.c * self.ex + m.d * self.ey)
    }

    /// The local linear azimuth `½·arg(E_x·conj(E_y) + E_y·conj(E_x))` in rad,
    /// i.e. the orientation of the major axis for a fully polarized state.
    #[must_use]
    pub fn azimuth(&self) -> f64 {
        0.5 * (2.0 * (self.ex * self.ey.conj()).re).atan2(self.ex.norm_sqr() - self.ey.norm_sqr())
    }
}

/// A 2×2 complex Jones matrix, row-major: `[[a, b], [c, d]]`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct JonesMatrix {
    /// Element `(0, 0)`: `s → s`.
    pub a: Index,
    /// Element `(0, 1)`: `p → s`.
    pub b: Index,
    /// Element `(1, 0)`: `s → p`.
    pub c: Index,
    /// Element `(1, 1)`: `p → p`.
    pub d: Index,
}

impl JonesMatrix {
    /// A matrix from its row-major elements.
    #[must_use]
    pub fn new(a: Index, b: Index, c: Index, d: Index) -> Self {
        Self { a, b, c, d }
    }

    /// The identity.
    #[must_use]
    pub fn identity() -> Self {
        Self::new(Index::new(1.0, 0.0), Index::new(0.0, 0.0), Index::new(0.0, 0.0), Index::new(1.0, 0.0))
    }

    /// The diagonal operator of an isotropic interface or coating:
    /// `diag(s, p)` with the amplitudes in the [module
    /// convention](crate::polarization) — for a reflection `p` is `r_p`
    /// (which is `+r_s` at normal incidence), for a transmission `p` is `t_p`
    /// as a *field* ratio, while a coating answers with the tangential one:
    /// see [`Self::from_coating_amplitudes`], which does that conversion.
    #[must_use]
    pub fn from_amplitudes(s: Index, p: Index) -> Self {
        Self::new(s, Index::new(0.0, 0.0), Index::new(0.0, 0.0), p)
    }

    /// The diagonal operator of one side of a coating hit, from the amplitudes
    /// a coating answers with, `(rs, rp, ts, tp)`, and the two media.
    ///
    /// `taffeta-coatings` reports navette's (Macleod's) coefficients, which is
    /// the convention of this module for `r_s, r_p, t_s` — `t_p` excepted: a
    /// thin-film answer carries the **tangential**-field `t_p`, which is
    /// `cosθ₂/cosθ₁` times the field one. A Jones vector is a field, so the
    /// transmission here multiplies it back:
    /// `t_p^field = t_p^tangential · cosθ₁/cosθ₂`.
    ///
    /// `cos_i` is the incidence cosine in `n1`, and `side` picks the pair:
    /// `(rs, rp)` for [`Side::Reflect`], `(ts, tp)` for [`Side::Transmit`].
    /// `cosθ₂` is the principal branch of `√(1 − (n₁sinθ₁/n₂)²)`.
    ///
    /// # At and beyond the critical angle
    ///
    /// For a lossless exit medium `cosθ₂` is zero exactly at the critical angle
    /// and imaginary past it, so `t_p^field = t_p^tangential · cosθ₁/cosθ₂` has
    /// no value there — and no power leaves the interface either way. The
    /// transmission is defined as that limit, `t_s = t_p = 0`:
    /// `diag(0, 0)`. At grazing incidence the same entry vanishes without a
    /// limit being needed (`cosθ₁ = 0`, the ratio is zero), and nothing is
    /// transmitted there either. An **absorbing** exit medium has no such limit
    /// to take (its cosine stays complex and nonzero, so light does enter the
    /// metal) and keeps the ratio as it stands.
    #[must_use]
    pub fn from_coating_amplitudes(
        amplitudes: (Index, Index, Index, Index),
        cos_i: f64,
        n1: Index,
        n2: Index,
        side: Side,
    ) -> Self {
        let (rs, rp, ts, tp) = amplitudes;
        match side {
            Side::Reflect => Self::from_amplitudes(rs, rp),
            Side::Transmit => match field_cosines(cos_i, n1, n2) {
                Some((cos_i, cos_t)) => Self::from_amplitudes(ts, tp * (cos_i / cos_t)),
                None => Self::from_amplitudes(Index::new(0.0, 0.0), Index::new(0.0, 0.0)),
            },
        }
    }

    /// A diagonal operator from real, non-negative transmittances (a
    /// diattenuator without retardance).
    #[must_use]
    pub fn from_transmissions(t_s: f64, t_p: f64) -> Self {
        Self::from_amplitudes(Index::new(t_s, 0.0), Index::new(t_p, 0.0))
    }

    /// `self · other` (apply `other` first).
    #[must_use]
    pub fn mul_matrix(&self, other: &Self) -> Self {
        Self::new(
            self.a * other.a + self.b * other.c,
            self.a * other.b + self.b * other.d,
            self.c * other.a + self.d * other.c,
            self.c * other.b + self.d * other.d,
        )
    }

    /// The determinant `a·d − b·c`.
    #[must_use]
    pub fn determinant(&self) -> Index {
        self.a * self.d - self.b * self.c
    }

    /// The same operator with its axes rotated by `theta` rad:
    /// `R(theta)·self·R(−theta)`.
    #[must_use]
    pub fn rotated(&self, theta: f64) -> Self {
        rotation(theta).mul_matrix(&self.mul_matrix(&rotation(-theta)))
    }

    /// A linear polarizer with its transmission axis at `theta` rad.
    #[must_use]
    pub fn polarizer(theta: f64) -> Self {
        let (c, s) = (theta.cos(), theta.sin());
        Self::new(
            Index::new(c * c, 0.0),
            Index::new(c * s, 0.0),
            Index::new(c * s, 0.0),
            Index::new(s * s, 0.0),
        )
    }

    /// A retarder with retardance `delta` rad (slow minus fast axis) and fast
    /// axis at `theta` rad: `diag(1, e^{iδ})` in the fast-axis frame, rotated.
    #[must_use]
    pub fn waveplate(delta: f64, theta: f64) -> Self {
        let retard = Index::new(delta.cos(), delta.sin());
        Self::new(Index::new(1.0, 0.0), Index::new(0.0, 0.0), Index::new(0.0, 0.0), retard).rotated(theta)
    }

    /// A quarter-wave plate with fast axis at `theta` rad.
    #[must_use]
    pub fn quarter_wave(theta: f64) -> Self {
        Self::waveplate(core::f64::consts::FRAC_PI_2, theta)
    }

    /// A half-wave plate with fast axis at `theta` rad.
    #[must_use]
    pub fn half_wave(theta: f64) -> Self {
        Self::waveplate(core::f64::consts::PI, theta)
    }

    /// A circular retarder (optical rotator) turning the azimuth by `theta`.
    #[must_use]
    pub fn rotator(theta: f64) -> Self {
        rotation(theta)
    }

    /// A linear diattenuator with amplitude transmissions `t_fast` and
    /// `t_slow` along the axes at `theta` rad.
    #[must_use]
    pub fn diattenuator(t_fast: f64, t_slow: f64, theta: f64) -> Self {
        Self::new(
            Index::new(t_fast, 0.0),
            Index::new(0.0, 0.0),
            Index::new(0.0, 0.0),
            Index::new(t_slow, 0.0),
        )
        .rotated(theta)
    }

    /// The global-frame polarization ray-tracing matrix of a hit, in the
    /// convention documented at the [module level](crate::polarization):
    ///
    /// ```text
    /// P = a·ŝ⊗ŝ + b·ŝ⊗p̂_in + c·p̂_out⊗ŝ + d·p̂_out⊗p̂_in
    /// ```
    ///
    /// so that `P·E_in` is the outgoing field in world coordinates and
    /// `P·E_in · k̂_out = 0` for any incident `E_in` transverse to `k̂_in`.
    /// `normal` may point either way, and `k_out` is the reflected or the
    /// refracted direction — `side` says which, because it decides the sign of
    /// `p̂_out` (see [`crate::polarization::p_out`]).
    ///
    /// A perfect mirror — the surface that reverses the tangential field — is
    /// `diag(−1, −1)` here: at a normal-incidence reflection `p̂_out = +p̂_in`,
    /// so both channels carry the π phase. [`Self::from_amplitudes`] gives it
    /// as `from_amplitudes(−1, −1)`.
    #[must_use]
    pub fn prt_matrix(&self, k_in: &Vec3, normal: &Vec3, k_out: &Vec3, side: Side) -> Matrix3<Index> {
        let (s_hat, p_in) = crate::polarization::sp_basis(k_in, normal);
        let p_out = crate::polarization::p_out(&s_hat, k_out, side);
        let (m_ss, m_sp, m_ps, m_pp) = (
            outer(&s_hat, &s_hat),
            outer(&s_hat, &p_in),
            outer(&p_out, &s_hat),
            outer(&p_out, &p_in),
        );
        let mut p = Matrix3::zeros();
        for i in 0..3 {
            for j in 0..3 {
                p[(i, j)] = self.a * m_ss[(i, j)]
                    + self.b * m_sp[(i, j)]
                    + self.c * m_ps[(i, j)]
                    + self.d * m_pp[(i, j)];
            }
        }
        p
    }
}

/// `a ⊗ b = a·bᵀ`, the 3×3 outer product of two real vectors.
fn outer(a: &Vec3, b: &Vec3) -> Matrix3<f64> {
    let mut m = Matrix3::zeros();
    for i in 0..3 {
        for j in 0..3 {
            m[(i, j)] = a[i] * b[j];
        }
    }
    m
}

/// The two cosines of a coating hit, `(cosθ₁, cosθ₂)`, when the exit has a
/// **propagating** cosine to divide by.
///
/// `None` where it has not: for a lossless exit medium `1 − sin²θ₂` is real and
/// `≤ 0` exactly at and beyond the critical angle, which is where
/// [`JonesMatrix::from_coating_amplitudes`] takes its transmission to be the
/// limit zero. An absorbing exit medium gives that difference a nonzero
/// imaginary part, so the wave does enter and the ratio is well defined; a
/// vanishing cosine is refused in both cases rather than divided by.
fn field_cosines(cos_i: f64, n1: Index, n2: Index) -> Option<(Index, Index)> {
    if n2.norm() <= f64::MIN_POSITIVE {
        return None;
    }
    let cos_i = cos_i.abs().clamp(0.0, 1.0);
    let sin_t = Index::new((1.0 - cos_i * cos_i).max(0.0).sqrt(), 0.0) * n1 / n2;
    let cos_t_sq = Index::new(1.0, 0.0) - sin_t * sin_t;
    if cos_t_sq.im == 0.0 && cos_t_sq.re <= 0.0 {
        return None;
    }
    let cos_t = cos_t_sq.sqrt();
    let finite = cos_t.norm().is_finite() && cos_t.norm() > f64::MIN_POSITIVE;
    finite.then(|| (Index::new(cos_i, 0.0), cos_t))
}

/// The 2-D field rotation `R(θ) = [[cosθ, −sinθ], [sinθ, cosθ]]`, which turns
/// the polarization azimuth by `+θ`.
#[must_use]
pub fn rotation(theta: f64) -> JonesMatrix {
    let (c, s) = (theta.cos(), theta.sin());
    JonesMatrix::new(
        Index::new(c, 0.0),
        Index::new(-s, 0.0),
        Index::new(s, 0.0),
        Index::new(c, 0.0),
    )
}

/// A complex 3-vector, the type [`JonesMatrix::prt_matrix`] acts on.
pub type ComplexField = Vector3<Index>;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fresnel;

    const TOL: f64 = 1e-12;

    fn re(x: f64) -> Index {
        Index::new(x, 0.0)
    }

    fn approx(a: Index, b: Index, tol: f64) -> bool {
        (a - b).norm() < tol
    }

    #[test]
    fn malus_law() {
        let p0 = JonesMatrix::polarizer(0.0);
        let p90 = JonesMatrix::polarizer(core::f64::consts::FRAC_PI_2);
        let p45 = JonesMatrix::polarizer(core::f64::consts::FRAC_PI_4);
        let crossed = JonesVector::linear_horizontal().apply(&p90.mul_matrix(&p0));
        assert!(crossed.intensity() < TOL);
        let diagonal = JonesVector::linear_horizontal().apply(&p45.mul_matrix(&p0));
        assert!((diagonal.intensity() - 0.5).abs() < TOL);
        let parallel = JonesVector::linear_horizontal().apply(&p0.mul_matrix(&p0));
        assert!((parallel.intensity() - 1.0).abs() < TOL);
        // Malus at an arbitrary angle: cos².
        for deg in [10.0_f64, 30.0, 60.0, 75.0] {
            let theta = deg.to_radians();
            let m = JonesMatrix::polarizer(theta).mul_matrix(&JonesMatrix::polarizer(0.0));
            let out = JonesVector::linear_horizontal().apply(&m);
            assert!((out.intensity() - theta.cos().powi(2)).abs() < TOL, "at {deg} deg");
        }
    }

    #[test]
    fn quarter_wave_turns_linear_45_into_circular() {
        let qwp = JonesMatrix::quarter_wave(0.0);
        let out = JonesVector::linear_45().apply(&qwp);
        assert!((out.ex.norm() - out.ey.norm()).abs() < TOL, "|ex|={} |ey|={}", out.ex.norm(), out.ey.norm());
        let phase = (out.ey * out.ex.conj()).arg();
        assert!((phase.abs() - core::f64::consts::FRAC_PI_2).abs() < TOL);
        assert!((out.intensity() - 1.0).abs() < TOL);
        // And the reverse: circular light through a QWP comes out linear.
        let back = JonesVector::circular_right().apply(&JonesMatrix::quarter_wave(0.0));
        assert!((back.ex.norm() - back.ey.norm()).abs() < TOL);
        let linear_phase = (back.ey * back.ex.conj()).arg();
        assert!(linear_phase.abs() < 1e-12 || (linear_phase.abs() - core::f64::consts::PI).abs() < TOL);
    }

    #[test]
    fn lossless_retarders_are_unitary() {
        for deg in [0.0_f64, 15.0, 45.0, 90.0] {
            for delta in [0.0_f64, 0.3, core::f64::consts::FRAC_PI_2, core::f64::consts::PI] {
                let m = JonesMatrix::waveplate(delta, deg.to_radians());
                let d = m.determinant();
                assert!((d.norm() - 1.0).abs() < TOL, "det {d:?}");
                for input in [
                    JonesVector::linear_horizontal(),
                    JonesVector::linear_vertical(),
                    JonesVector::linear_45(),
                    JonesVector::circular_right(),
                ] {
                    let out = input.apply(&m);
                    assert!((out.intensity() - 1.0).abs() < TOL, "not unitary");
                }
            }
        }
    }

    #[test]
    fn half_wave_flips_the_azimuth_about_its_axis() {
        let hwp = JonesMatrix::half_wave(0.0);
        let out = JonesVector::linear_at(core::f64::consts::FRAC_PI_3).apply(&hwp);
        let expected = JonesVector::linear_at(-core::f64::consts::FRAC_PI_3);
        assert!(approx(out.ex, expected.ex, TOL) && approx(out.ey, expected.ey, TOL));
        let hwp45 = JonesMatrix::half_wave(core::f64::consts::FRAC_PI_4);
        let x_to_y = JonesVector::linear_horizontal().apply(&hwp45);
        assert!(x_to_y.ex.norm() < TOL && (x_to_y.ey.norm() - 1.0).abs() < TOL);
    }

    #[test]
    fn rotated_polarizer_passes_its_own_axis() {
        let theta = 0.4;
        let p = JonesMatrix::from_amplitudes(re(1.0), re(0.0)).rotated(theta);
        let pass = JonesVector::linear_at(theta).apply(&p);
        assert!((pass.intensity() - 1.0).abs() < TOL);
        let block = JonesVector::linear_at(theta + core::f64::consts::FRAC_PI_2).apply(&p);
        assert!(block.intensity() < TOL);
    }

    #[test]
    fn bare_interface_rp_equals_rs_at_normal_incidence() {
        // This is the convention test: the s and p reflection amplitudes of an
        // uncoated interface, from this crate's Fresnel module, must agree in
        // sign at normal incidence in the basis of this module (p̂_out = +p̂_in
        // for a reflection, so no flip lands on the coefficient).
        let a = fresnel::amplitudes(re(1.0), re(1.52), 1.0);
        assert!(a.rs.im.abs() < TOL && a.rp.im.abs() < TOL);
        assert!(a.rs.re < 0.0, "air to glass must reflect with r_s < 0: {}", a.rs.re);
        assert!((a.rp.re - a.rs.re).abs() < TOL, "r_p = {} must be +r_s = {}", a.rp.re, a.rs.re);
        // And the Jones matrix built from that pair carries the reflectance on
        // both diagonal entries: R = |r|².
        let j = JonesMatrix::from_amplitudes(a.rs, a.rp);
        let p = fresnel::power(1.0, re(1.52), 1.0);
        assert!((j.a.norm_sqr() - p.rs).abs() < TOL);
        assert!((j.d.norm_sqr() - p.rp).abs() < TOL);
        // Transmission keeps t_p = t_s at normal incidence.
        assert!((a.tp - a.ts).norm() < TOL);
        // Brewster: r_p vanishes, r_s does not.
        let theta_b = fresnel::brewster_angle(1.0, 1.52);
        let b = fresnel::amplitudes(re(1.0), re(1.52), theta_b.cos());
        assert!(b.rp.norm() < 1e-15, "r_p at Brewster = {}", b.rp.norm());
        assert!(b.rs.norm() > 0.1);
    }

    #[test]
    fn from_coating_amplitudes_recovers_the_fresnel_field_ratio() {
        // A bare interface: the coating door takes navette's tangential t_p and
        // the Fresnel door returns the field one, so going through the former
        // must land on the latter — signs included, which is what makes the
        // two conventions one convention.
        let (n1, n2) = (re(1.0), re(1.52));
        for deg in [0.0_f64, 10.0, 30.0, 45.0, 60.0, 75.0] {
            let cos_i = deg.to_radians().cos();
            let field = fresnel::amplitudes(n1, n2, cos_i);
            // navette-style amplitudes of the same interface: r_p passed
            // through, t_p = t_p^field · cosθ₂/cosθ₁.
            let tangential_tp = field.tp * field.cos_t.re / cos_i;
            let amplitudes = (field.rs, field.rp, field.ts, tangential_tp);
            let reflect = JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, Side::Reflect);
            let transmit = JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, Side::Transmit);
            assert!(approx(reflect.a, field.rs, TOL) && approx(reflect.d, field.rp, TOL), "reflection at {deg}");
            assert!(approx(transmit.a, field.ts, TOL), "t_s at {deg}");
            assert!(approx(transmit.d, field.tp, TOL), "t_p at {deg}: {:?} vs {:?}", transmit.d, field.tp);
        }
    }

    #[test]
    fn a_coating_jones_matrix_carries_the_tangential_conversion() {
        // t_p of a coating is the tangential-field ratio, so the transmitted
        // Jones entry is not it: it is that times cosθ₁/cosθ₂. A wrong
        // convention would show up here as a ratio of the two cosines.
        let (n1, n2) = (re(1.0), re(1.6));
        let cos_i = 0.6;
        let amplitudes = (re(0.1), re(0.2), re(0.3), Index::new(0.4, -0.05));
        let transmit = JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, Side::Transmit);
        let cos_t = (1.0 - (n1.re * (1.0 - cos_i * cos_i).sqrt() / n2.re).powi(2)).sqrt();
        let want = amplitudes.3 * Index::new(cos_i / cos_t, 0.0);
        assert!(approx(transmit.d, want, TOL), "{:?} vs {want:?}", transmit.d);
        assert!(!approx(transmit.d, amplitudes.3, 1e-6), "{:?} must not be the raw t_p", transmit.d);
        // The reflection side is the raw pair, with no cosine anywhere.
        let reflect = JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, Side::Reflect);
        assert!(approx(reflect.a, amplitudes.0, TOL) && approx(reflect.d, amplitudes.1, TOL));
    }

    #[test]
    fn transmission_is_the_zero_limit_at_and_beyond_the_critical_angle() {
        // `t_p^field = t_p^tangential·cosθ₁/cosθ₂` has no value where
        // `cosθ₂ = 0`, and no power leaves the interface from there on, so the
        // transmission is that limit: the zero operator — not the raw `t_p`,
        // and not the infinity the division would give.
        let (n1, n2) = (re(1.5), re(1.0));
        let critical = (1.0 - (1.0_f64 / 1.5).powi(2)).sqrt();
        let amplitudes = (re(0.1), re(0.2), re(0.3), Index::new(0.4, -0.05));
        for cos_i in [critical, critical - 1e-9, critical - 1e-3, 0.3] {
            let transmit = JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, Side::Transmit);
            for entry in [transmit.a, transmit.b, transmit.c, transmit.d] {
                assert!(entry.norm() == 0.0, "cos = {cos_i}: {entry:?} must be zero");
            }
            // The reflection is untouched by the limit and stays finite.
            let reflect = JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, Side::Reflect);
            assert!(approx(reflect.a, amplitudes.0, TOL) && approx(reflect.d, amplitudes.1, TOL));
        }
        // Just inside the propagating side the entry is finite: steep, not
        // broken, which is why the limit has to be taken at the angle itself.
        for cos_i in [critical + 1e-6, critical + 1e-3, 0.9] {
            let transmit = JonesMatrix::from_coating_amplitudes(amplitudes, cos_i, n1, n2, Side::Transmit);
            assert!(transmit.a.norm().is_finite() && transmit.d.norm().is_finite(), "cos = {cos_i}");
        }
        // An absorbing exit medium has no critical angle to take a limit at:
        // the wave does enter the metal, so the cosine conversion stays in
        // force even where an evanescent exit would have stopped it.
        let transmit = JonesMatrix::from_coating_amplitudes(amplitudes, 0.6, re(1.0), Index::new(0.96, 6.69), Side::Transmit);
        assert!(transmit.d.norm() > 0.0 && transmit.d.norm().is_finite(), "{:?}", transmit.d);
    }

    /// A real direction as a complex 3-vector.
    fn cvec(v: &Vec3) -> ComplexField {
        ComplexField::new(re(v.x), re(v.y), re(v.z))
    }

    #[test]
    fn prt_matrix_of_an_ideal_mirror_conserves_intensity_and_stays_transverse() {
        // A perfect mirror reverses the tangential field: diag(-1, -1) in the
        // convention, because p̂ runs on unflipped through a reflection, so both
        // channels carry the π phase.
        let mirror = JonesMatrix::from_amplitudes(re(-1.0), re(-1.0));
        let k_in = Vec3::new(0.4, -0.2, -1.0).normalize();
        let normal = Vec3::z();
        let k_out = crate::snell::reflect(&k_in, &normal);
        let p = mirror.prt_matrix(&k_in, &normal, &k_out, Side::Reflect);
        let (s, p_in) = crate::polarization::sp_basis(&k_in, &normal);
        for state in [
            JonesVector::linear_horizontal(),
            JonesVector::linear_45(),
            JonesVector::circular_left(),
        ] {
            let e_in = cvec(&s) * state.ex + cvec(&p_in) * state.ey;
            let e_out = p * e_in;
            let along = e_out.dot(&cvec(&k_out.normalize()));
            assert!(along.norm() < 1e-12, "not transverse: {along:?}");
            let intensity: f64 = e_out.iter().map(|z| z.norm_sqr()).sum();
            assert!((intensity - 1.0).abs() < 1e-12, "|E|² = {intensity}");
            // The mirror really is the tangential reversal of the whole field,
            // `−E + 2(E·n̂)n̂`, not just its s channel.
            let n = cvec(&normal);
            let expected = e_in.map(|z| -z) + n * (e_in.dot(&n) * 2.0);
            assert!(
                e_out.iter().zip(expected.iter()).all(|(a, b)| (a - b).norm() < 1e-12),
                "a perfect mirror must reverse the whole tangential field: {e_out:?} vs {expected:?}"
            );
        }
    }

    #[test]
    fn prt_matrix_agrees_with_the_local_diagonal_on_s_and_p() {
        // A partial mirror: the 3×3 form must reproduce the 2×2 amplitudes on
        // each basis vector, for reflection and for transmission.
        let j = JonesMatrix::from_amplitudes(Index::new(0.3, 0.2), Index::new(-0.3, -0.2));
        let k_in = Vec3::new(0.3, 0.0, -1.0).normalize();
        let normal = Vec3::z();
        let (s, p_in) = crate::polarization::sp_basis(&k_in, &normal);
        let transmitted = crate::snell::refract(&k_in, &normal, 1.0, 1.5);
        let Some(transmitted) = transmitted else {
            panic!("1.0 to 1.5 must refract");
        };
        for (k_out, side) in [(crate::snell::reflect(&k_in, &normal), Side::Reflect), (transmitted, Side::Transmit)] {
            let p = j.prt_matrix(&k_in, &normal, &k_out, side);
            let p_ok = crate::polarization::p_out(&s, &k_out, side);
            let out_s = p * cvec(&s);
            let out_p = p * cvec(&p_in);
            assert!(approx(out_s.dot(&cvec(&s)), j.a, 1e-12), "s channel");
            assert!(approx(out_p.dot(&cvec(&p_ok)), j.d, 1e-12), "p channel");
            assert!(out_s.dot(&cvec(&p_ok)).norm() < 1e-12 && out_p.dot(&cvec(&s)).norm() < 1e-12);
            assert!(out_s.dot(&cvec(&k_out)).norm() < 1e-12 && out_p.dot(&cvec(&k_out)).norm() < 1e-12);
        }
    }

    #[test]
    fn intensity_normalization_and_azimuth() {
        assert!((JonesVector::linear_45().intensity() - 1.0).abs() < TOL);
        assert!((JonesVector::circular_right().intensity() - 1.0).abs() < TOL);
        assert!((JonesVector::linear_at(0.7).azimuth() - 0.7).abs() < TOL);
        let scaled = JonesVector::new(re(2.0), re(0.0)).normalized();
        assert!((scaled.ex - re(1.0)).norm() < TOL);
        let zero = JonesVector::new(Index::new(0.0, 0.0), Index::new(0.0, 0.0)).normalized();
        assert!(zero.intensity() == 0.0);
    }
}
