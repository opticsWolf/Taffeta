// Follows Optiland, optiland/coatings.py (`BaseCoating`, `SimpleCoating`,
// `FresnelCoating`): translated, not copied.
//! Surface coatings: how much power is reflected and transmitted.
//!
//! A coating answers for one interface at one angle and wavelength. The
//! multilayer coatings in `taffeta-coatings` implement [`Coating`] over
//! navette; [`FresnelCoating`] is the bare interface. The tracer uses the
//! power split alone, averaged over s and p where it needs one number; the
//! polarization-resolved (Jones) form of the same hit is
//! [`Coating::amplitudes`].
//!
//! # Three doors, and the one a hit uses
//!
//! [`Coating::response`] answers with a [`Power`] and cannot fail, so a
//! coating that cannot serve a query has to decide by itself how to degrade.
//! Two further doors make that visible instead of implicit:
//!
//! - [`Coating::amplitudes`] answers with the four complex amplitudes
//!   [`fresnel::Amplitudes`] carries — what a Jones or polarization
//!   ray-tracing calculation needs — or `None` for a coating that has no
//!   amplitudes to give (an idealized model, a bare split).
//! - [`Coating::try_response`] answers with the same [`Power`] as
//!   [`Coating::response`], but a coating that cannot answer says why
//!   ([`CoatingError`]) rather than falling back quietly.
//!
//! Both have defaults: `amplitudes` is `None`, and `try_response` wraps
//! `response` in `Ok`. A coating that can fail overrides the second; a coating
//! that knows its amplitudes overrides the first.
//!
//! # One answer per hit
//!
//! A hit needs the powers *and*, if a polarization trace is following it, the
//! amplitudes: the powers are the branch weights, the amplitudes the field.
//! Asking the two doors separately made the coating answer the same interface
//! twice. [`Coating::answer`] is the fused door — one evaluation that returns
//! the powers and writes the amplitudes into a slot the caller holds — and it is
//! what an interaction calls.
//!
//! Its default calls `response` and `amplitudes`, so a coating written against
//! the older doors keeps working unchanged: same numbers. A coating that can
//! produce both at once overrides it, and the hit then evaluates the interface
//! once ([`FresnelCoating`] does: its powers *are* the flux arithmetic on its
//! amplitudes).
//!
//! ## Who chooses the door
//!
//! Whether the amplitudes are wanted is a property of the *trace*, not of the
//! hit: a scalar trace reads only the branch weights, so asking a coating with
//! an expensive amplitude model — `taffeta-coatings`' `CoatingLut` blends a
//! second grid — would make it pay for a field nobody reads. So a scalar trace
//! keeps asking [`Coating::response`], the door that returns a [`Power`] and
//! nothing else, and only a trace that will read the field asks
//! [`Coating::answer`]. Through a trait object that distinction is worth real
//! time: the fused answer is 120 bytes against `Power`'s 32, and the extra
//! memory traffic costs more than the second Fresnel evaluation it saves.
//!
//! The trace chooses once, when it starts, and copies the choice into every
//! [`Context`](crate::interaction::Context) it builds as its
//! [`Answer`](crate::interaction::Answer). Wrappers —
//! [`Coated`](crate::interaction::Coated), a regional interaction, a grating —
//! build their inner context as `Context { coating, ..*ctx }`, so the choice
//! reaches the interaction with no forwarding code. A context built with
//! [`Context::new`](crate::interaction::Context::new) asks for the powers only,
//! which is what happened before this door existed: a cost, never a wrong
//! number. The polarization tracer's
//! [`branch_amplitudes`](crate::polarization::branch_amplitudes) reads the same
//! field to know that an answer carrying no amplitudes means the coating had
//! none, rather than that nobody asked.

use crate::fresnel::{self, Amplitudes, Index, Power};

/// A coating that could not answer a query, from [`Coating::try_response`].
///
/// [`Coating::response`] has no `Result` in its signature, so this is the type
/// of the door that does. It is deliberately coarse: it says whether the
/// coating was asked for something outside its domain or whether the model
/// behind it refused, and leaves the detail to the coating's own error type
/// (`taffeta_coatings::CoatingError`, for instance, still reports the refusal
/// in full).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum CoatingError {
    /// The coating has no answer for this angle, wavelength or pair of media.
    #[error("the coating does not cover this query: {what}")]
    OutOfRange {
        /// What was asked for and why it is not covered.
        what: String,
    },
    /// The model behind the coating refused or failed to solve.
    #[error("the coating could not be solved: {what}")]
    SolveFailed {
        /// The refusal, as the model reported it.
        what: String,
    },
}

impl CoatingError {
    /// A query outside the coating's domain, with `what` describing it.
    #[must_use]
    pub fn out_of_range(what: impl Into<String>) -> Self {
        Self::OutOfRange { what: what.into() }
    }

    /// A failed solve, with `what` describing the refusal.
    #[must_use]
    pub fn solve_failed(what: impl Into<String>) -> Self {
        Self::SolveFailed { what: what.into() }
    }
}

/// One coating's answer for one hit: the powers, and the amplitudes behind them.
/// Power reflectance and transmittance of a surface.
pub trait Coating: Send + Sync + core::fmt::Debug {
    /// Whether this coating gives exactly the built-in bare-interface Fresnel
    /// answer for every query, including the field amplitudes.
    fn is_bare_fresnel(&self) -> bool {
        false
    }

    /// Display name, defaulting to the short name of the implementation type.
    fn name(&self) -> &str {
        let name = std::any::type_name::<Self>();
        name.rsplit("::").next().unwrap_or(name)
    }

    /// Response for light arriving from `n1` onto `n2` with incidence cosine
    /// `cos_i`, at vacuum wavelength `wavelength_nm`.
    ///
    /// `front` is true when the ray arrives from the surface's front (local
    /// −z) side. A layer stack is listed from the front, so a ray from the
    /// back sees the layers in reverse order.
    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Power;

    /// The four complex amplitudes of the same ray, `(r_s, r_p, t_s, t_p)`, in
    /// the convention of [`crate::polarization`]: `r_p = +r_s` at normal
    /// incidence, and `t_p` the **full-field** ratio.
    ///
    /// `None` (the default) for a coating that has no amplitudes to give —
    /// [`IdealCoating`] is a power split with no phase behind it, and a bare
    /// [`response`](Self::response)-only model has none either. `Some` is a
    /// promise that all four entries are finite and that `|r|²` and the flux
    /// factor give back [`Self::response`]'s powers.
    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Amplitudes> {
        let _ = (cos_i, wavelength_nm, n1, n2, front);
        None
    }

    /// [`Self::response`], but a coating that cannot answer says why instead
    /// of falling back.
    ///
    /// The default wraps `response` in `Ok`: a coating that cannot fail — or
    /// that has already chosen how to degrade — needs no override. A coating
    /// with a solver or a tabulated domain behind it overrides this so that
    /// the caller can tell an answer from a stand-in.
    fn try_response(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<Power, CoatingError> {
        Ok(self.response(cos_i, wavelength_nm, n1, n2, front))
    }

    /// The powers **and** the amplitudes of one hit, from one evaluation of the
    /// interface — the door a polarization trace's interaction calls.
    ///
    /// The amplitudes are written into `amplitudes`, which is left alone by a
    /// coating that has none to give; the powers come back as the return value.
    /// That split is not an aesthetic choice: a coating is reached through a
    /// trait object, and a returned `Amplitudes`-sized struct costs more than
    /// the second evaluation it saves, while 32 bytes come back in registers.
    /// Measured on the bare interface, the fused door is 13 ns against the 24 ns
    /// of [`Self::response`] followed by [`Self::amplitudes`].
    ///
    /// The default asks the two older doors, one after the other, so a coating
    /// that overrides neither still answers, with the numbers each door would
    /// have given. A coating whose amplitudes come out of the same evaluation as
    /// its powers overrides this and answers once: that is the whole point of
    /// the door, and the reason a coated hit costs one coating evaluation
    /// instead of two.
    ///
    /// The returned powers must agree with [`Self::response`]. Callers may use
    /// this door for the powers alone, as in a sequential packet trace.
    /// A single-ray scalar trace calls [`Self::response`], as selected by the
    /// context's [`Answer`](crate::interaction::Answer).
    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
        amplitudes: &mut Option<Amplitudes>,
    ) -> Power {
        let power = self.response(cos_i, wavelength_nm, n1, n2, front);
        *amplitudes = self.amplitudes(cos_i, wavelength_nm, n1, n2, front);
        power
    }
}

/// The uncoated interface: Fresnel equations with complex indices.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FresnelCoating;

impl Coating for FresnelCoating {
    fn is_bare_fresnel(&self) -> bool {
        true
    }

    #[inline]
    fn response(&self, cos_i: f64, _wavelength_nm: f64, n1: Index, n2: Index, _front: bool) -> Power {
        fresnel::power(n1.re, n2, cos_i)
    }

    fn amplitudes(&self, cos_i: f64, _wavelength_nm: f64, n1: Index, n2: Index, _front: bool) -> Option<Amplitudes> {
        Some(fresnel::amplitudes(n1, n2, cos_i))
    }

    /// One [`fresnel::amplitudes_and_power`]: the bare interface's powers *are*
    /// the flux arithmetic on its amplitudes, so the fused door costs what
    /// [`Self::response`] costs and the amplitudes come with it.
    ///
    /// The powers are `response`'s bit for bit — the same function the same way
    /// round — for a real incident index, which is every medium the crate
    /// models (an absorbing body is a coating's business, not a medium's). See
    /// [`fresnel::amplitudes_and_power`].
    #[inline]
    fn answer(
        &self,
        cos_i: f64,
        _wavelength_nm: f64,
        n1: Index,
        n2: Index,
        _front: bool,
        out: &mut Option<Amplitudes>,
    ) -> Power {
        let (amplitudes, power) = fresnel::amplitudes_and_power(n1, n2, cos_i);
        *out = Some(amplitudes);
        power
    }
}

/// Fixed reflectance and transmittance, independent of angle, wavelength
/// and polarization (Optiland's `SimpleCoating`). `R + T < 1` models loss.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IdealCoating {
    /// Power reflectance.
    pub reflectance: f64,
    /// Power transmittance.
    pub transmittance: f64,
}

impl IdealCoating {
    /// A lossless split with reflectance `r`.
    #[must_use]
    pub fn splitter(r: f64) -> Self {
        Self {
            reflectance: r,
            transmittance: 1.0 - r,
        }
    }
}

impl Coating for IdealCoating {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        let (r, t) = (self.reflectance, self.transmittance);
        Power {
            rs: r,
            rp: r,
            ts: t,
            tp: t,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn re(n: f64) -> Index {
        Index::new(n, 0.0)
    }

    #[test]
    fn the_default_amplitude_door_is_none_and_the_fallible_one_wraps_response() {
        // An ideal split has no phase behind it: no amplitudes, and nothing to
        // fail about.
        let ideal = IdealCoating::splitter(0.3);
        assert!(ideal.amplitudes(0.9, 550.0, re(1.0), re(1.5), true).is_none());
        let power = ideal.response(0.9, 550.0, re(1.0), re(1.5), true);
        assert_eq!(ideal.try_response(0.9, 550.0, re(1.0), re(1.5), true), Ok(power));
    }

    #[test]
    fn fresnel_coating_answers_with_the_fresnel_amplitudes() {
        let (n1, n2) = (re(1.0), re(1.52));
        for deg in [0.0_f64, 30.0, 60.0, 80.0] {
            let cos_i = deg.to_radians().cos();
            let want = fresnel::amplitudes(n1, n2, cos_i);
            let got = FresnelCoating
                .amplitudes(cos_i, 550.0, n1, n2, true)
                .unwrap_or_else(|| panic!("the bare interface has amplitudes"));
            assert!((got.rs - want.rs).norm() < 1e-15, "r_s at {deg}");
            assert!((got.rp - want.rp).norm() < 1e-15, "r_p at {deg}");
            assert!((got.ts - want.ts).norm() < 1e-15, "t_s at {deg}");
            assert!((got.tp - want.tp).norm() < 1e-15, "t_p at {deg}");
            assert!((got.cos_t - want.cos_t).norm() < 1e-15, "cos θ₂ at {deg}");
            // The powers follow from the amplitudes through the flux factor,
            // which is what makes `Some` mean the same ray as `response`.
            let power = FresnelCoating.response(cos_i, 550.0, n1, n2, true);
            assert!((got.rs.norm_sqr() - power.rs).abs() < 1e-15);
            assert!((got.rp.norm_sqr() - power.rp).abs() < 1e-15);
            assert!((got.ts.norm_sqr() * ((n2 * got.cos_t).re / (n1.re * cos_i)) - power.ts).abs() < 1e-12);
            // `front` does not change the bare interface: it is the same
            // physics seen from either side of the same pair.
            let flipped = FresnelCoating
                .amplitudes(cos_i, 550.0, n1, n2, false)
                .unwrap_or_else(|| panic!("the bare interface has amplitudes"));
            assert!((flipped.rs - got.rs).norm() < 1e-15);
        }
    }

    #[test]
    fn coating_errors_carry_their_description() {
        let e = CoatingError::out_of_range("λ = 1500 nm is outside 400–700 nm");
        assert!(e.to_string().contains("1500"));
        assert!(
            CoatingError::solve_failed("absorbing incident medium")
                .to_string()
                .contains("absorbing")
        );
        assert_eq!(
            CoatingError::solve_failed("x"),
            CoatingError::SolveFailed { what: "x".to_string() }
        );
    }
}
