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
//! # Two doors and a stricter one
//!
//! [`Coating::response`] answers with a [`Power`] and cannot fail, so a
//! coating that cannot serve a query has to decide by itself how to degrade.
//! Two doors make that visible instead of implicit:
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
//! that knows its amplitudes overrides the first. The three doors answer the
//! same ray, so a caller can use `response` for throughput, `amplitudes` for
//! polarization and `try_response` where a silent fallback would be a bug.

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

/// Power reflectance and transmittance of a surface.
pub trait Coating: Send + Sync + core::fmt::Debug {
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
    fn amplitudes(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Option<Amplitudes> {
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
}

/// The uncoated interface: Fresnel equations with complex indices.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FresnelCoating;

impl Coating for FresnelCoating {
    #[inline]
    fn response(&self, cos_i: f64, _wavelength_nm: f64, n1: Index, n2: Index, _front: bool) -> Power {
        fresnel::power(n1.re, n2, cos_i)
    }

    fn amplitudes(&self, cos_i: f64, _wavelength_nm: f64, n1: Index, n2: Index, _front: bool) -> Option<Amplitudes> {
        Some(fresnel::amplitudes(n1, n2, cos_i))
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
        Self { reflectance: r, transmittance: 1.0 - r }
    }
}

impl Coating for IdealCoating {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        let (r, t) = (self.reflectance, self.transmittance);
        Power { rs: r, rp: r, ts: t, tp: t }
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
        assert!(CoatingError::solve_failed("absorbing incident medium").to_string().contains("absorbing"));
        assert_eq!(CoatingError::solve_failed("x"), CoatingError::SolveFailed { what: "x".to_string() });
    }
}
