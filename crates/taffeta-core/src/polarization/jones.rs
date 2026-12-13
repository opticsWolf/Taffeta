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

impl JonesVector {
    /// The field this state stands for as a world-frame 3-vector,
    /// `E = E_s ŝ + E_p p̂`, from the two transverse unit vectors of the hit.
    #[must_use]
    pub fn to_field(&self, s_hat: &Vec3, p_hat: &Vec3) -> ComplexField {
        as_complex(s_hat) * self.ex + as_complex(p_hat) * self.ey
    }

    /// The Stokes parameters of this fully polarized state, in the `(ŝ, p̂)`
    /// basis the two components are written in.
    #[must_use]
    pub fn stokes(&self) -> Stokes {
        Stokes::from_sp(self.ex, self.ey)
    }

    /// The two orthogonal unit states an unpolarized beam is decomposed into:
    /// `s` and `p` of the basis they are written in.
    ///
    /// They carry half the power each, their Stokes vectors add in `S₀` and
    /// cancel in `S₁`, `S₂` and `S₃`, and every *power* of an unpolarized trace
    /// is the sum of the two — which is what makes an incoherent sum of these
    /// two the scalar answer, not an average of amplitudes.
    #[must_use]
    pub fn orthogonal_pair() -> [Self; 2] {
        [
            Self::from_sp(Index::new(1.0, 0.0), Index::new(0.0, 0.0)),
            Self::from_sp(Index::new(0.0, 0.0), Index::new(1.0, 0.0)),
        ]
    }
}

/// The Stokes parameters of a field, in a stated `(ŝ, p̂)` basis.
///
/// `S₀` is the total power, `S₁` the linear difference along the basis axes,
/// `S₂` the linear difference at 45°, and `S₃` the circular difference in the
/// IEEE convention — `S₃ < 0` for [`JonesVector::circular_right`], as its own
/// documentation states. A field assembled from several incoherent parts adds
/// their Stokes vectors, which is what makes an unpolarized input the sum of two
/// orthogonal states.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct Stokes {
    /// Total power, `|E_s|² + |E_p|²`.
    pub s0: f64,
    /// `|E_s|² − |E_p|²`, the linear difference along the basis axes.
    pub s1: f64,
    /// `2·Re(E_s E_p*)`, the linear difference at 45°.
    pub s2: f64,
    /// `−2·Im(E_s E_p*)`, the circular difference (IEEE: right circular is
    /// negative).
    pub s3: f64,
}

impl Stokes {
    /// The Stokes vector of the two components written in one `(ŝ, p̂)` basis.
    #[must_use]
    pub fn from_sp(s: Index, p: Index) -> Self {
        let cross = s * p.conj();
        Self {
            s0: s.norm_sqr() + p.norm_sqr(),
            s1: s.norm_sqr() - p.norm_sqr(),
            s2: 2.0 * cross.re,
            s3: -2.0 * cross.im,
        }
    }

    /// The Stokes vector of a world-frame field, projected onto the stated
    /// transverse basis.
    #[must_use]
    pub fn from_field(field: &ComplexField, s_hat: &Vec3, p_hat: &Vec3) -> Self {
        Self::from_sp(dot_real(field, s_hat), dot_real(field, p_hat))
    }

    /// `S₀`, the power this vector describes.
    #[must_use]
    pub fn power(&self) -> f64 {
        self.s0
    }

    /// `√(S₁² + S₂² + S₃²)/S₀`, in `[0, 1]`: 0 for unpolarized light, 1 for a
    /// fully polarized state. Zero power is reported as 0.
    #[must_use]
    pub fn degree_of_polarization(&self) -> f64 {
        if self.s0 <= f64::MIN_POSITIVE {
            return 0.0;
        }
        (self.s1 * self.s1 + self.s2 * self.s2 + self.s3 * self.s3).sqrt() / self.s0
    }

    /// Adds another (incoherent) part in the same basis.
    pub fn add(&mut self, other: &Self) {
        self.s0 += other.s0;
        self.s1 += other.s1;
        self.s2 += other.s2;
        self.s3 += other.s3;
    }
}

/// A real 3-vector as a complex one, the identity between [`Vec3`] and
/// [`ComplexField`].
#[must_use]
pub fn as_complex(v: &Vec3) -> ComplexField {
    v.map(|c| Index::new(c, 0.0))
}

/// The complex dot product with a real vector, `Σ E_i·v_i`.
#[must_use]
pub fn dot_real(field: &ComplexField, v: &Vec3) -> Index {
    field.iter().zip(v.iter()).map(|(z, c)| z * *c).sum()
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
        Self::new(
            Index::new(1.0, 0.0),
            Index::new(0.0, 0.0),
            Index::new(0.0, 0.0),
            Index::new(1.0, 0.0),
        )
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
        match side {
            Side::Reflect => {
                let (rs, rp, _, _) = amplitudes;
                Self::from_amplitudes(rs, rp)
            }
            Side::Transmit => match field_cosines(cos_i, n1, n2) {
                Some(_) => {
                    let field = crate::polarization::field_amplitudes(amplitudes, cos_i, n1, n2);
                    Self::from_amplitudes(field.ts, field.tp)
                }
                // An evanescent exit carries no flux: the operator that acts
                // on propagating fields is the zero one.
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

    /// `J·J†`, the Hermitian matrix whose eigenvalues are the two principal
    /// transmittances.
    #[must_use]
    pub fn mul_adjoint(&self) -> Self {
        Self::new(
            self.a * self.a.conj() + self.b * self.b.conj(),
            self.a * self.c.conj() + self.b * self.d.conj(),
            self.c * self.a.conj() + self.d * self.b.conj(),
            self.c * self.c.conj() + self.d * self.d.conj(),
        )
    }

    /// The two principal transmittances `(T_max, T_min)`, with
    /// `T_max ≥ T_min ≥ 0`: the eigenvalues of `J†J`, i.e. the largest and the
    /// smallest power the operator can deliver to a unit-intensity input.
    ///
    /// They are the eigenvalues of [`Self::mul_adjoint`] (whose non-zero
    /// spectrum is the same as `J†J`), so a diagonal operator's pair is its two
    /// `|a|²`s and a perfect polarizer's is `(1, 0)`.
    #[must_use]
    pub fn transmittances(&self) -> (f64, f64) {
        let g = self.mul_adjoint();
        let trace = (g.a + g.d).re;
        let det = (g.a * g.d - g.b * g.c).re;
        let half = 0.5 * trace;
        let disc = (half * half - det).max(0.0).sqrt();
        let big = (half + disc).max(0.0);
        let small = (half - disc).max(0.0);
        (big, small)
    }

    /// Chipman's **diattenuation**: `(T_max − T_min)/(T_max + T_min)` on the
    /// principal transmittances of [`Self::transmittances`], in `[0, 1]`.
    ///
    /// Zero for an operator that delivers the same power whatever the input
    /// state (a bare interface's normal incidence, a waveplate), one for a
    /// perfect polarizer. A zero operator has no diattenuation and reports 0.
    #[must_use]
    pub fn diattenuation(&self) -> f64 {
        let (big, small) = self.transmittances();
        let sum = big + small;
        if sum <= f64::MIN_POSITIVE {
            0.0
        } else {
            (big - small) / sum
        }
    }

    /// Chipman's **retardance** in radians, in `[0, π]`: the phase split between
    /// the two eigenpolarizations of the retarder part of the polar
    /// decomposition `J = J_D·J_R`.
    ///
    /// `J_R = (J·J†)^{-1/2}·J` is unitary, and its two eigenvalues are
    /// `e^{iδ₁}`, `e^{iδ₂}`; the retardance is `|δ₁ − δ₂|`, read off the trace as
    /// `2·acos(|tr J_R|/2)` because `tr J_R = e^{iδ₁} + e^{iδ₂}`. It is a
    /// *magnitude*: which eigenpolarization leads is a sign that no ordering of
    /// a 2×2's eigenvalues can settle. [`Self::signed_retardance`] is the same
    /// number with the sign an axis names.
    ///
    /// `None` where there is no retardance to speak of: a zero operator, and a
    /// `J` of rank one — a perfect polarizer — whose second eigenvalue has no
    /// phase. Numerical rank is `T_min ≤ 1e-15·T_max`.
    #[must_use]
    pub fn retardance(&self) -> Option<f64> {
        let r = self.retarder_part()?;
        let half_trace = (r.a + r.d).norm() / 2.0;
        Some(2.0 * half_trace.clamp(0.0, 1.0).acos())
    }

    /// The **signed** retardance about a named linear axis, in `(−π, π]`.
    ///
    /// `axis_rad` is a linear polarization azimuth in the basis `self` is
    /// written in — `0` is the first axis (`ŝ`, or the fast axis of a
    /// [`Self::waveplate`] at `0`), `π/2` the second. With `u` the unit Jones
    /// vector along that axis, `v` the orthogonal one, and `J_R` the retarder
    /// part [`Self::retardance`] works from, the reported value is
    ///
    /// ```text
    /// δ(θ) = arg(v†·J_R·v) − arg(u†·J_R·u),   wrapped to (−π, π]
    /// ```
    ///
    /// # Sign convention
    ///
    /// Positive when the axis **orthogonal** to `axis_rad` carries its phase
    /// farther than the axis itself — i.e. when `axis_rad` is the *fast* axis.
    /// Concretely:
    ///
    /// - `waveplate(δ, θ).signed_retardance(θ)` is `+δ`, and
    ///   `…signed_retardance(θ + π/2)` is `−δ`;
    /// - a diagonal operator `diag(a_s, a_p)` reports `arg(a_p) − arg(a_s)` at
    ///   `axis_rad = 0`, which is the `arg(r_p/r_s)` phase split the
    ///   [module convention](crate::polarization) writes the amplitudes in, and
    ///   its negative at `π/2`;
    /// - `|δ(θ)|` equals [`Self::retardance`] only where `axis_rad` is an
    ///   eigenaxis of `J_R`; away from it, `δ(θ)` is the phase excess along the
    ///   named axis over its orthogonal, which falls smoothly to `0` at `45°`
    ///   between the two eigenaxes (a retarder seen from `45°` is a rotator).
    ///
    /// An exact `π` is reported as `+π`, the interval being half-open at `−π`.
    /// `None` in the cases [`Self::retardance`] refuses.
    #[must_use]
    pub fn signed_retardance(&self, axis_rad: f64) -> Option<f64> {
        let r = self.retarder_part()?;
        let (sin, cos) = axis_rad.sin_cos();
        let along = JonesVector::new(Index::new(cos, 0.0), Index::new(sin, 0.0));
        let across = JonesVector::new(Index::new(-sin, 0.0), Index::new(cos, 0.0));
        // φ(x) = arg(x†·J_R·x), the phase the axis's own component carries.
        let phase = |state: &JonesVector| -> f64 {
            let out = state.apply(&r);
            (state.ex.conj() * out.ex + state.ey.conj() * out.ey).arg()
        };
        let delta = phase(&across) - phase(&along);
        let wrapped = delta.rem_euclid(core::f64::consts::TAU);
        Some(if wrapped > core::f64::consts::PI {
            wrapped - core::f64::consts::TAU
        } else {
            wrapped
        })
    }

    /// `J_R = (J·J†)^{-1/2}·J`, the unitary part of the polar decomposition, or
    /// `None` where there is no second polarization to speak of.
    ///
    /// A zero operator, and one of rank one (a perfect polarizer, whose second
    /// eigenvalue has no phase), have no retarder part to report. The spectral
    /// square root of `J·J†` is taken from its two eigenvalues `u ≥ v > 0`;
    /// when they coincide (a pure retarder) the interpolation is replaced by
    /// `1/√u`, which is where the two-eigenvalue form would divide by zero.
    fn retarder_part(&self) -> Option<Self> {
        let (big, small) = self.transmittances();
        if big <= f64::MIN_POSITIVE || small <= big * 1e-15 {
            return None;
        }
        let g = self.mul_adjoint();
        let trace = (g.a + g.d).re;
        let det = (g.a * g.d - g.b * g.c).re;
        let half = 0.5 * trace;
        let u = (half + (half * half - det).max(0.0).sqrt()).max(f64::MIN_POSITIVE);
        let v = (half - (half * half - det).max(0.0).sqrt()).max(f64::MIN_POSITIVE);
        // (J·J†)^{-1/2} = α·(J·J†) + β·I, the spectral form of the two
        // eigenvalues u and v of the Hermitian matrix.
        let (su, sv) = (u.sqrt(), v.sqrt());
        // A scalar J·J† (a pure retarder, a multiple of the identity) has no
        // spectral gap to divide by: its inverse square root is just 1/√u.
        let (alpha, beta) = if u - v > u * 1e-12 {
            let alpha = (1.0 / su - 1.0 / sv) / (u - v);
            (alpha, 1.0 / sv - alpha * v)
        } else {
            (0.0, 1.0 / su)
        };
        let d = Self::new(
            g.a * alpha + Index::new(beta, 0.0),
            g.b * alpha,
            g.c * alpha,
            g.d * alpha + Index::new(beta, 0.0),
        );
        Some(d.mul_matrix(self))
    }

    /// The 2×2 Jones matrix of a 3×3 polarization ray-tracing matrix, in the
    /// transverse bases it was chained between:
    /// `J_ij = out_i · P · in_j`.
    ///
    /// An accumulated `P` is a world-frame operator, and the two bases it started
    /// and ended in are the only way back to the 2×2 whose diattenuation and
    /// retardance a report asks for. For one surface that is the surface's own
    /// `(ŝ, p̂_in)` and `(ŝ, p̂_out)`, which gives back the diagonal operator the
    /// hit applied.
    #[must_use]
    pub fn from_prt(prt: &Matrix3<Index>, input: (Vec3, Vec3), output: (Vec3, Vec3)) -> Self {
        let column = |v: &Vec3| *prt * as_complex(v);
        let (in_s, in_p) = (column(&input.0), column(&input.1));
        Self::new(
            dot_real(&in_s, &output.0),
            dot_real(&in_p, &output.0),
            dot_real(&in_s, &output.1),
            dot_real(&in_p, &output.1),
        )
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
        self.prt_matrix_with(&s_hat, &p_in, &p_out)
    }

    /// [`Self::prt_matrix`] from the three axes a tracer already holds: the
    /// hit's own `(ŝ, p̂_in)` and the branch's outgoing `p̂`.
    ///
    /// A tracer computes all three anyway — `(ŝ, p̂_in)` is
    /// [`sp_basis`](crate::polarization::sp_basis) of the incoming ray,
    /// `p̂_out` is [`p_out`](crate::polarization::p_out) of the branch, and the
    /// carried [`BeamFrame`](crate::polarization::BeamFrame) needs both — so
    /// asking for them here would be two basis rebuilds per hit for nothing.
    #[must_use]
    pub fn prt_matrix_with(&self, s_hat: &Vec3, p_in: &Vec3, p_out: &Vec3) -> Matrix3<Index> {
        // The four outer products are formed entry by entry rather than into
        // four 3×3 buffers of their own: the sum below is the only thing they
        // are for, and the arithmetic is the same expression in the same order,
        // so the result is bit for bit what the buffers produced. The two extra
        // products are what the off-diagonal entries of a diagonal operator cost
        // here — see [`Self::prt_diagonal_with`] for the door that skips them.
        let mut p = Matrix3::zeros();
        for i in 0..3 {
            for j in 0..3 {
                p[(i, j)] = self.a * (s_hat[i] * s_hat[j])
                    + self.b * (s_hat[i] * p_in[j])
                    + self.c * (p_out[i] * s_hat[j])
                    + self.d * (p_out[i] * p_in[j]);
            }
        }
        p
    }

    /// [`Self::prt_diagonal_with`] applied to a field, as the matrix itself would
    /// apply it: `(P·E)` without ever forming `P`.
    ///
    /// `P = a·ŝ⊗ŝ + b·ŝ⊗p̂_in + c·p̂_out⊗ŝ + d·p̂_out⊗p̂_in` acts on a field `E`
    /// transverse to `k_in` as
    ///
    /// ```text
    /// P·E = ŝ·(a(ŝ·E) + b(p̂_in·E)) + p̂_out·(c(ŝ·E) + d(p̂_in·E))
    /// ```
    ///
    /// which is two projections of `E` onto real axes and four complex scalings —
    /// a fraction of the 3×3 product's arithmetic, and no 3×3 to store.
    ///
    /// It is **not** bit for bit `P·E` with `P` from [`Self::prt_matrix_with`]:
    /// the matrix route multiplies out `ŝ⊗ŝ` entry by entry and the sum then
    /// projects the field onto it, so the two group the same terms differently.
    /// The results agree to round-off (1e-16 relative), which is what a tracer
    /// that is not pinning bits wants.
    #[must_use]
    pub fn apply_prt_with(&self, s_hat: &Vec3, p_in: &Vec3, p_out: &Vec3, e: &ComplexField) -> ComplexField {
        let x = project_axis(s_hat, e);
        let y = project_axis(p_in, e);
        // Every branch's operator is diagonal ([`Self::from_amplitudes`]), and
        // its two off-diagonal channels are therefore known zeros — the same
        // shortcut [`Self::prt_diagonal_with`] takes for the matrix. Two of the
        // four complex products per hit drop out; an operator that really has
        // off-diagonal channels takes the expression below, signed zeros and all.
        if self.b.re == 0.0 && self.b.im == 0.0 && self.c.re == 0.0 && self.c.im == 0.0 {
            return scale_axis(s_hat, self.a * x) + scale_axis(p_out, self.d * y);
        }
        scale_axis(s_hat, self.a * x + self.b * y) + scale_axis(p_out, self.c * x + self.d * y)
    }

    /// [`Self::prt_matrix_with`] for a **diagonal** operator, whose `ŝ → p̂` and
    /// `p̂ → ŝ` entries are zero: `P = a·ŝ⊗ŝ + d·p̂_out⊗p̂_in`.
    ///
    /// [`Self::from_amplitudes`] — the operator of every diagonal hit, and of
    /// every coating an isotropic stack answers with — is exactly that case, so
    /// the two off-diagonal terms are known zeros: `b·x = ±0` and `c·x = ±0`,
    /// which an addition cannot see except in the *sign* of a zero. A caller that
    /// has nowhere for that sign to matter (a matrix entry that is itself exactly
    /// zero) therefore skips two of the four products per entry, about a third of
    /// the arithmetic. A caller whose bits are pinned uses
    /// [`Self::prt_matrix_with`], which keeps the zeros.
    ///
    /// The two terms are skipped only when `b` and `c` really are zero; on any
    /// other operator this is the wrong matrix.
    #[must_use]
    pub fn prt_diagonal_with(&self, s_hat: &Vec3, p_in: &Vec3, p_out: &Vec3) -> Matrix3<Index> {
        debug_assert!(
            self.b.re == 0.0 && self.b.im == 0.0 && self.c.re == 0.0 && self.c.im == 0.0,
            "prt_diagonal_with on an operator with off-diagonal entries"
        );
        let mut p = Matrix3::zeros();
        for i in 0..3 {
            for j in 0..3 {
                p[(i, j)] = self.a * (s_hat[i] * s_hat[j]) + self.d * (p_out[i] * p_in[j]);
            }
        }
        p
    }
}

/// The two cosines of a coating hit, `(cosθ₁, cosθ₂)`, when the exit has a
/// **propagating** cosine to divide by.
///
/// `None` where it has not: for a lossless exit medium `1 − sin²θ₂` is real and
/// `≤ 0` exactly at and beyond the critical angle, which is where
/// [`JonesMatrix::from_coating_amplitudes`] and
/// [`crate::polarization::field_amplitudes`] take the transmission to be the
/// limit zero. An absorbing exit medium gives that difference a nonzero
/// imaginary part, so the wave does enter and the ratio is well defined; a
/// vanishing cosine is refused in both cases rather than divided by.
pub(crate) fn field_cosines(cos_i: f64, n1: Index, n2: Index) -> Option<(Index, Index)> {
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

/// `v·E` for a real axis `v` and a complex field `E`.
fn project_axis(v: &Vec3, e: &ComplexField) -> Index {
    v[0] * e[0] + v[1] * e[1] + v[2] * e[2]
}

/// `v` scaled by the complex `z`.
fn scale_axis(v: &Vec3, z: Index) -> ComplexField {
    ComplexField::new(v[0] * z, v[1] * z, v[2] * z)
}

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
        assert!(
            (out.ex.norm() - out.ey.norm()).abs() < TOL,
            "|ex|={} |ey|={}",
            out.ex.norm(),
            out.ey.norm()
        );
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
        assert!(
            (a.rp.re - a.rs.re).abs() < TOL,
            "r_p = {} must be +r_s = {}",
            a.rp.re,
            a.rs.re
        );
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
            assert!(
                approx(reflect.a, field.rs, TOL) && approx(reflect.d, field.rp, TOL),
                "reflection at {deg}"
            );
            assert!(approx(transmit.a, field.ts, TOL), "t_s at {deg}");
            assert!(
                approx(transmit.d, field.tp, TOL),
                "t_p at {deg}: {:?} vs {:?}",
                transmit.d,
                field.tp
            );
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
        assert!(
            !approx(transmit.d, amplitudes.3, 1e-6),
            "{:?} must not be the raw t_p",
            transmit.d
        );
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
            assert!(
                transmit.a.norm().is_finite() && transmit.d.norm().is_finite(),
                "cos = {cos_i}"
            );
        }
        // An absorbing exit medium has no critical angle to take a limit at:
        // the wave does enter the metal, so the cosine conversion stays in
        // force even where an evanescent exit would have stopped it.
        let transmit =
            JonesMatrix::from_coating_amplitudes(amplitudes, 0.6, re(1.0), Index::new(0.96, 6.69), Side::Transmit);
        assert!(
            transmit.d.norm() > 0.0 && transmit.d.norm().is_finite(),
            "{:?}",
            transmit.d
        );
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
        for (k_out, side) in [
            (crate::snell::reflect(&k_in, &normal), Side::Reflect),
            (transmitted, Side::Transmit),
        ] {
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
    #[test]
    fn diattenuation_is_chipmans_ratio_of_the_principal_transmittances() {
        // A diagonal operator with amplitudes 1 and 0.5 has transmittances 1 and
        // 0.25, so D = (1 − 0.25)/(1 + 0.25) = 0.6 — Chipman's definition on
        // *intensities*, not on the amplitudes.
        let j = JonesMatrix::from_amplitudes(re(1.0), re(0.5));
        let (big, small) = j.transmittances();
        assert!((big - 1.0).abs() < TOL && (small - 0.25).abs() < TOL);
        assert!((j.diattenuation() - 0.6).abs() < TOL);
        // A perfect polarizer and an equal split are the extremes.
        assert!((JonesMatrix::polarizer(0.3).diattenuation() - 1.0).abs() < TOL);
        assert!(JonesMatrix::identity().diattenuation().abs() < TOL);
        assert!(JonesMatrix::quarter_wave(0.2).diattenuation().abs() < TOL);
        // A zero operator delivers nothing: no ratio, reported as zero.
        let zero = JonesMatrix::from_amplitudes(Index::new(0.0, 0.0), Index::new(0.0, 0.0));
        assert!(zero.diattenuation().abs() < TOL);
        assert!(zero.retardance().is_none());
    }

    #[test]
    fn retardance_is_the_phase_split_of_the_retarder_part() {
        // A waveplate of δ: and it is the *amplitude* phases that matter, so a
        // diattenuated diagonal operator keeps them separate from its
        // diattenuation.
        for delta in [0.3_f64, 0.7, core::f64::consts::PI / 2.0, 2.5] {
            let j = JonesMatrix::waveplate(delta, 0.4);
            let got = j.retardance().unwrap_or_else(|| panic!("δ = {delta}: no retardance"));
            assert!((got - delta).abs() < 1e-12, "δ = {delta}: got {got}");
        }
        let j = JonesMatrix::new(
            re(1.0),
            Index::new(0.0, 0.0),
            Index::new(0.0, 0.0),
            Index::new(0.5, 0.0) * Index::new(0.0, 0.4).exp(),
        );
        assert!((j.diattenuation() - 0.6).abs() < 1e-12);
        assert!((j.retardance().unwrap_or_default() - 0.4).abs() < 1e-12);
        // A mode-preserving operator has no phase split at all.
        assert!(JonesMatrix::identity().retardance().unwrap_or_default().abs() < TOL);
        // A polarizer's second eigenvalue has no phase to split: `None`.
        assert!(JonesMatrix::polarizer(0.0).retardance().is_none());
    }

    #[test]
    fn signed_retardance_is_the_phase_split_about_a_named_axis() {
        // The sign convention, stated where a reader looks for it: at the fast
        // axis it is `+δ`, a quarter turn away it is `−δ`, and the magnitude of
        // either is the plain retardance.
        let pi = core::f64::consts::PI;
        for delta in [0.3_f64, 1.1, pi / 2.0, 2.5] {
            for theta in [0.0_f64, 0.4, -1.2, pi / 4.0] {
                let j = JonesMatrix::waveplate(delta, theta);
                let fast = j
                    .signed_retardance(theta)
                    .unwrap_or_else(|| panic!("δ = {delta}: none"));
                let slow = j.signed_retardance(theta + pi / 2.0).unwrap_or_default();
                assert!((fast - delta).abs() < 1e-12, "θ = {theta}: {fast} vs {delta}");
                assert!((slow + delta).abs() < 1e-12, "θ = {theta}: {slow} vs −{delta}");
                assert!((fast.abs() - j.retardance().unwrap_or_default()).abs() < 1e-12);
            }
        }
        // Halfway between the two eigenaxes a retarder is a rotator: no phase
        // excess along either axis, and the magnitude is still δ.
        let j = JonesMatrix::waveplate(1.0, 0.0);
        assert!(j.signed_retardance(pi / 4.0).unwrap_or_default().abs() < 1e-12);
        assert!((j.retardance().unwrap_or_default() - 1.0).abs() < 1e-12);
        // A diagonal operator reports `arg(a_p) − arg(a_s)` at the first axis:
        // the `arg(r_p/r_s)` phase split the amplitude convention writes, and
        // its negative a quarter turn away.
        let diattenuated = JonesMatrix::from_amplitudes(re(1.0), Index::new(0.5, 0.0) * Index::new(0.0, 0.4).exp());
        assert!((diattenuated.signed_retardance(0.0).unwrap_or_default() - 0.4).abs() < 1e-12);
        assert!((diattenuated.signed_retardance(pi / 2.0).unwrap_or_default() + 0.4).abs() < 1e-12);
        // A half wave is `+π` from either axis: the interval is half-open at
        // `−π`, so the slow axis's `−π` wraps onto the same number.
        let half = JonesMatrix::from_amplitudes(re(1.0), re(-1.0));
        for axis in [0.0, pi / 2.0] {
            assert!((half.signed_retardance(axis).unwrap_or_default() - pi).abs() < 1e-12);
        }
        // A mode-preserving operator has a retarder part with no split at all;
        // a polarizer has no retarder part, so no signed retardance either.
        assert!(JonesMatrix::identity().signed_retardance(0.3).unwrap_or_default().abs() < TOL);
        assert!(JonesMatrix::polarizer(0.3).signed_retardance(0.3).is_none());
    }

    #[test]
    fn the_stokes_vector_follows_the_ieee_sign_convention() {
        let horizontal = JonesVector::linear_horizontal().stokes();
        assert!((horizontal.s1 - 1.0).abs() < TOL && horizontal.s2.abs() < TOL && horizontal.s3.abs() < TOL);
        let vertical = JonesVector::linear_vertical().stokes();
        assert!((vertical.s1 + 1.0).abs() < TOL);
        let diagonal = JonesVector::linear_45().stokes();
        assert!((diagonal.s2 - 1.0).abs() < TOL, "S₂ = {}", diagonal.s2);
        let anti = JonesVector::linear_135().stokes();
        assert!((anti.s2 + 1.0).abs() < TOL);
        // The module's own convention: right circular is S₃ < 0.
        let right = JonesVector::circular_right().stokes();
        assert!((right.s3 + 1.0).abs() < TOL, "S₃ = {}", right.s3);
        let left = JonesVector::circular_left().stokes();
        assert!((left.s3 - 1.0).abs() < TOL);
        for state in [JonesVector::linear_45(), JonesVector::circular_right()] {
            assert!((state.stokes().degree_of_polarization() - 1.0).abs() < TOL);
        }
        // Two orthogonal states of an unpolarized input add up to an unpolarized
        // one: the linear terms cancel and the power doubles.
        let mut mixed = JonesVector::linear_horizontal().stokes();
        mixed.add(&JonesVector::linear_vertical().stokes());
        assert!((mixed.s0 - 2.0).abs() < TOL && mixed.s1.abs() < TOL);
        assert!(mixed.degree_of_polarization().abs() < TOL);
    }

    #[test]
    fn a_state_and_its_world_field_agree() {
        let k = Vec3::new(0.2, -0.1, -1.0);
        let (s_hat, p_in) = crate::polarization::sp_basis(&k, &Vec3::z());
        for state in [JonesVector::linear_45(), JonesVector::circular_right()] {
            let field = state.to_field(&s_hat, &p_in);
            let back = Stokes::from_field(&field, &s_hat, &p_in);
            let direct = state.stokes();
            assert!((back.s0 - direct.s0).abs() < TOL, "power");
            assert!((back.s1 - direct.s1).abs() < TOL);
            assert!((back.s2 - direct.s2).abs() < TOL);
            assert!((back.s3 - direct.s3).abs() < TOL);
        }
    }

    #[test]
    fn a_prt_matrix_projects_back_to_the_jones_matrix_it_was_built_from() {
        // The 3×3 of one hit, read back in the basis it was built in, is the
        // 2×2 the hit applied — which is what every accumulated-matrix report
        // starts from.
        let j = JonesMatrix::from_amplitudes(Index::new(0.4, 0.3), Index::new(-0.4, -0.1));
        let k_in = Vec3::new(0.3, 0.1, -1.0).normalize();
        let normal = Vec3::z();
        let (s_hat, p_in) = crate::polarization::sp_basis(&k_in, &normal);
        for (k_out, side) in [
            (crate::snell::reflect(&k_in, &normal), Side::Reflect),
            (
                crate::snell::refract(&k_in, &normal, 1.0, 1.5).unwrap_or_else(|| panic!("refracts")),
                Side::Transmit,
            ),
        ] {
            let prt = j.prt_matrix(&k_in, &normal, &k_out, side);
            let p_out = crate::polarization::p_out(&s_hat, &k_out, side);
            let back = JonesMatrix::from_prt(&prt, (s_hat, p_in), (s_hat, p_out));
            for (got, want) in [(back.a, j.a), (back.b, j.b), (back.c, j.c), (back.d, j.d)] {
                assert!((got - want).norm() < 1e-12, "{got:?} vs {want:?}");
            }
        }
    }
}
