//! Per-branch polarization operators: from an [`Interaction`](crate::Interaction)'s
//! [`Context`] and one of its [`Branch`]es to the operator that carries a field
//! through it.
//!
//! A tracer follows a branch by its *power* weight, which is all a scalar trace
//! needs: the interaction computed `R` and `T`, the branch carries one of them,
//! and the ray's energy is multiplied by it. A polarization trace needs the
//! complex operator behind that weight, in world coordinates, for every branch
//! it follows — and the weight alone does not determine it, because the two
//! polarization channels of the same branch generally differ in both modulus and
//! phase.
//!
//! [`branch_amplitudes`] is that operator in the `(ŝ, p̂)` basis of the hit, and
//! [`BranchAmplitudes::prt`] is the same thing as a 3×3 matrix in whatever frame
//! the caller's directions are in.
//!
//! # Which branches have amplitudes
//!
//! The three-way rule, in the order it is applied:
//!
//! 1. **An interface event** — a branch of a `Refract` or `Reflect` interaction
//!    that is a [`BranchKind::Refracted`], [`BranchKind::Reflected`] or
//!    [`BranchKind::TotalInternalReflection`] — takes its amplitudes from the
//!    coating in the [`Context`], and, when the surface has no coating, from the
//!    bare interface ([`crate::fresnel::amplitudes`] of the two media). This is
//!    the branch that carries a real thin-film or Fresnel phase, total internal
//!    reflection included: at a lossless TIR the Fresnel answer has `|r_s| =
//!    |r_p| = 1` and the phases are the TIR ones.
//! 2. **A coating that has no amplitudes** — [`Coating::amplitudes`] returning
//!    `None` — leaves the branch non-polarizing: the field is multiplied by
//!    `√weight` and the `(ŝ, p̂)` frame is carried through
//!    [`p_out`](crate::polarization::p_out), with no relative phase between the
//!    channels. An [`IdealCoating`](crate::coating::IdealCoating) is exactly this.
//! 3. **A branch with no interface behind it** — a `Transmitted` branch (a thin
//!    lens, a pass-through, a phase element), a `Diffracted` order, or anything
//!    an `Absorb` interaction produced — is the same non-polarizing `√weight` of
//!    clause 2. A diffraction order's efficiency is a power with no polarization
//!    model behind it, and an ideal redirect has no interface to have phases at.
//!
//! # Once per hit, not once per branch
//!
//! The interaction that produced a branch had to evaluate the interface to have a
//! weight at all, because the weight *is* the two channel powers averaged. What it
//! computed rides on the [`Branch`] as an
//! [`InterfaceAnswer`](crate::interaction::InterfaceAnswer) — the powers always,
//! and the amplitudes too on a bare interface, where they came free with the
//! powers, **and on a coating when the trace said it would read them**
//! ([`Context::answer`](crate::interaction::Context::answer)).
//! [`branch_amplitudes`] reads that first, so a hit evaluates its interface once:
//! before the fused door a two-branch coated hit cost three coating evaluations
//! and a sequential one cost two.
//!
//! What the trace reads is what is asked for. A scalar trace never wants the
//! field, so its interaction asks a coating for the powers alone and pays nothing
//! for amplitudes it will not read; the same context field tells this door that
//! an answer carrying no pair means the coating had none (clause 2) rather than
//! that nobody asked — and with a powers-only context, the coating is asked
//! here, which is what a caller holding its own [`Context`] gets.
//!
//! There is one more way into clause 2, and it is a guard rather than a rule: an
//! amplitudes answer that carries *no* power while the branch carries some — the
//! Fresnel answer of a reflection between two media of equal index, which is how
//! an ideal mirror or an index-matched face looks — is not the physics of that
//! branch either. The field is carried at the scalar weight instead of being
//! annihilated. A thin lens between two different media lands here for the same
//! reason: its interaction gives the branch full weight, so a Fresnel
//! transmission would contradict the tracer's own bookkeeping.
//!
//! # Field normalization: the one thing an amplitude does not say
//!
//! A complex amplitude answers *which way* the field points and *how its phase
//! moved*; how much **power** the branch carries is the pair of reflectance or
//! transmittance values of [`Coating::response`](crate::coating::Coating::response).
//! The two are consistent by the [`Coating::amplitudes`] contract (`|r|²` and the
//! flux factor must give back `response`'s powers), but they are not the *same*
//! number: `|r_s|²` is a reflectance only after the flux factor, and a table that
//! blends `r_s` and its modulus separately may disagree in the last digits.
//!
//! [`branch_amplitudes`] therefore **renormalizes each channel to the modulus its
//! power asks for** and keeps the *phase* the amplitudes reported:
//!
//! ```text
//! a_s = r_s/|r_s| · √R_s          a_p = r_p/|r_p| · √R_p
//! ```
//!
//! so that `|P·ŝ|² = R_s`, `|P·p̂|² = R_p`, and — because `response` is the same
//! number the scalar tracer multiplies its rays by — an **unpolarized** input, the
//! incoherent average of two orthogonal states, carries exactly the branch weight
//! `½(R_s + R_p)` of the scalar trace. That identity is what makes a polarized
//! trace agree with a scalar one wherever the scalar one is physical, and it is
//! pinned by the tests below.
//!
//! # What the 3x3 operator is not
//!
//! [`BranchAmplitudes::prt`] returns the *field* operator of
//! [`JonesMatrix::prt_matrix`]: it maps a field transverse to `k̂_in` to a field
//! transverse to `k̂_out`, so `P·k̂_in = 0` and `(P·E)·k̂_out = 0` for any `E`.
//! It does not send `k̂_in` to `k̂_out`; the direction change belongs to the ray's
//! geometry, not to its polarization. Both identities are tested below.

use nalgebra::Matrix3;

use crate::frame::Frame;
use crate::fresnel::{self, Index};
use crate::interaction::{Branch, BranchKind, Context, InteractionKind, InterfaceAnswer};
use crate::snell::Side;
use crate::types::Vec3;

use super::{ComplexField, JonesMatrix, JonesVector};

/// Where a branch's complex amplitudes came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AmplitudeSource {
    /// The surface's coating answered
    /// [`Coating::amplitudes`](crate::coating::Coating::amplitudes).
    Coating,
    /// The bare interface of the two media, from [`crate::fresnel::amplitudes`].
    Fresnel,
    /// The branch has no amplitudes of its own: `√weight` with the s/p frame
    /// carried.
    Scalar,
}

/// The two complex field amplitudes one branch applies, in the `(ŝ, p̂)` basis
/// of the hit, and how they were found.
///
/// See the module documentation above for the rule and for the
/// normalization.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BranchAmplitudes {
    /// Amplitude along `ŝ` (shared by both sides of the hit).
    pub s: Index,
    /// Amplitude along `p̂` — `p̂_in` on the way in, `p̂_out` on the way out.
    pub p: Index,
    /// Which door answered.
    pub source: AmplitudeSource,
    /// The side of the hit the branch leaves on.
    pub side: Side,
    /// The branch's scalar power weight, as the interaction reported it.
    pub weight: f64,
}

impl BranchAmplitudes {
    /// The 3×3 polarization ray-tracing matrix of the branch in the frame the
    /// three directions are given in.
    ///
    /// `k_in` is the incident direction and `normal` the surface normal at the
    /// hit (either orientation, [`sp_basis`](crate::polarization::sp_basis)
    /// fixes it); `k_out` is the branch's own direction. Passing all three in
    /// **world** coordinates gives the operator a tracer chains from surface to
    /// surface, which is what both engines do.
    #[must_use]
    pub fn prt(&self, k_in: &Vec3, normal: &Vec3, k_out: &Vec3) -> Matrix3<Index> {
        JonesMatrix::from_amplitudes(self.s, self.p).prt_matrix(k_in, normal, k_out, self.side)
    }

    /// [`Self::prt_with`] from the axes the caller already holds: the hit's own
    /// `(ŝ, p̂_in)` and the branch's outgoing `p̂`.
    ///
    /// A tracer computes both anyway — `p̂_out` is
    /// [`p_out`](crate::polarization::p_out) of the branch and the carried
    /// [`BeamFrame`](crate::polarization::BeamFrame) is transported by the same
    /// pair — so the two basis rebuilds [`Self::prt`] would do are pure cost
    /// there. Which is why this is the door both tracers use.
    #[must_use]
    #[inline]
    pub fn prt_with(&self, pair_in: &(Vec3, Vec3), p_out: &Vec3) -> Matrix3<Index> {
        JonesMatrix::from_amplitudes(self.s, self.p).prt_matrix_with(&pair_in.0, &pair_in.1, p_out)
    }

    /// [`Self::prt_with`] with the two off-diagonal products of a diagonal
    /// operator skipped, for a tracer whose numbers are not pinned bit for bit.
    ///
    /// The branch's operator is always diagonal — one amplitude per channel — so
    /// the third of the arithmetic that its two zero channels would spend is
    /// known to be wasted; see
    /// [`JonesMatrix::prt_diagonal_with`](crate::polarization::JonesMatrix::prt_diagonal_with)
    /// for what that costs in the sign of a vanishing entry.
    #[must_use]
    #[inline]
    pub fn prt_diagonal_with(&self, pair_in: &(Vec3, Vec3), p_out: &Vec3) -> Matrix3<Index> {
        JonesMatrix::from_amplitudes(self.s, self.p).prt_diagonal_with(&pair_in.0, &pair_in.1, p_out)
    }

    /// The field the branch makes of `e`, from the axes the caller already
    /// holds: `P·e` without building `P`.
    ///
    /// This is the same operator [`Self::prt_with`] returns, applied to the field
    /// instead of returned: two projections onto real axes and four complex
    /// scalings. It agrees with `Self::prt_with(...) * e` to round-off, not bit
    /// for bit — see [`JonesMatrix::apply_prt_with`](crate::polarization::JonesMatrix::apply_prt_with).
    #[must_use]
    #[inline]
    pub fn apply_with(&self, pair_in: &(Vec3, Vec3), p_out: &Vec3, e: &ComplexField) -> ComplexField {
        JonesMatrix::from_amplitudes(self.s, self.p).apply_prt_with(&pair_in.0, &pair_in.1, p_out, e)
    }

    /// Whether the branch has a polarization model behind it, i.e. whether the
    /// amplitudes came from a coating or a bare interface.
    #[must_use]
    pub fn is_polarizing(&self) -> bool {
        self.source != AmplitudeSource::Scalar
    }

    /// The power the branch carries for an input state given in the hit's own
    /// `(ŝ, p̂_in)` basis: `|a_s|²|E_s|² + |a_p|²|E_p|²`.
    ///
    /// A state that is s or p alone gives the channel's reflectance or
    /// transmittance, and the two orthogonal states together give `½(a_s² +
    /// a_p²)` — the branch weight, for an interface branch.
    #[must_use]
    pub fn power_of(&self, state: &JonesVector) -> f64 {
        self.s.norm_sqr() * state.ex.norm_sqr() + self.p.norm_sqr() * state.ey.norm_sqr()
    }
}

/// The side of the hit a branch left on, from its kind.
///
/// `Refracted` and `Transmitted` cross into the far medium; `Reflected` and
/// `TotalInternalReflection` stay in the incident one; a `Diffracted` order says
/// which side it leaves on.
#[must_use]
pub fn branch_side(branch: &Branch) -> Side {
    match branch.kind {
        BranchKind::Refracted | BranchKind::Transmitted => Side::Transmit,
        BranchKind::Reflected | BranchKind::TotalInternalReflection => Side::Reflect,
        BranchKind::Diffracted { side, .. } => side,
    }
}

/// The branch's weight as a non-negative finite number.
fn finite_weight(weight: f64) -> f64 {
    if weight.is_finite() { weight.max(0.0) } else { 0.0 }
}

/// `|z|`: the number [`Index::norm`] gives, without its `hypot` on a real
/// amplitude.
///
/// A transparent interface, and a real coating answer, give amplitudes with an
/// imaginary part of exactly zero; `hypot(x, 0)` is `|x|` by the standard, and
/// so is `|x|`, but one of them is a library call and the other is one
/// instruction. An absorbing exit medium or a total internal reflection gives a
/// complex amplitude, where the `hypot` is the number wanted and is kept.
#[inline]
fn modulus(amplitude: Index) -> f64 {
    if amplitude.im == 0.0 {
        amplitude.re.abs()
    } else {
        amplitude.norm()
    }
}

/// `amplitude` with the phase it carries and the modulus `power` asks for.
///
/// A vanishing or non-finite amplitude carries no phase to keep, so the channel
/// is zero — or, when the power is what vanished, zero too. This cannot divide by
/// zero, which is what keeps a grazing or exactly-critical hit finite.
fn normalize(amplitude: Index, power: f64) -> Index {
    let modulus = modulus(amplitude);
    if !modulus.is_finite() {
        return Index::new(0.0, 0.0);
    }
    let target = if power.is_finite() { power.max(0.0).sqrt() } else { 0.0 };
    if modulus <= f64::MIN_POSITIVE || target == 0.0 {
        Index::new(target, 0.0)
    } else {
        amplitude * (target / modulus)
    }
}

/// Whether a branch has an interface behind it, and so can have amplitudes.
///
/// A `Transmitted` or `Diffracted` branch never does, and neither does anything
/// a diffractive or absorbing interaction produced — the order's efficiency is a
/// power with no polarization model, and an order that rides the interface by
/// total internal reflection carries the efficiency too, not the reflectivity of
/// the face it rides.
fn is_interface_branch(branch: &Branch, interaction: InteractionKind) -> bool {
    !matches!(interaction, InteractionKind::Diffract | InteractionKind::Absorb)
        && matches!(
            branch.kind,
            BranchKind::Refracted | BranchKind::Reflected | BranchKind::TotalInternalReflection
        )
}

/// The bare interface's `(s, p)` amplitudes, for a branch on `side`, and the
/// powers behind them — from one [`fresnel::amplitudes_and_power`] evaluation.
fn bare_channels(ctx: &Context<'_>, cos_i: f64, side: Side) -> ((Index, Index), fresnel::Power) {
    let (amplitudes, power) = fresnel::amplitudes_and_power(ctx.n1, ctx.n2, cos_i);
    let raw = match side {
        Side::Reflect => (amplitudes.rs, amplitudes.rp),
        Side::Transmit => (amplitudes.ts, amplitudes.tp),
    };
    (raw, power)
}

/// The field a branch applies, from the coating in `ctx` (or the bare interface),
/// with the non-polarizing fallback the module documentation describes.
///
/// `interaction` is the kind of the interaction that produced `branch` — the
/// [`Context`] does not carry it, and a diffraction order that rides the
/// interface by total internal reflection is a `TotalInternalReflection` branch
/// whose weight is an efficiency, not a reflectivity.
#[must_use]
#[inline]
pub fn branch_amplitudes(ctx: &Context<'_>, branch: &Branch, interaction: InteractionKind) -> BranchAmplitudes {
    let weight = finite_weight(branch.weight);
    let side = branch_side(branch);
    // The non-polarizing answer, `√weight` on both channels. It is built by the
    // one door that needs it rather than up front: it costs a `hypot`, and every
    // branch of a real interface returns the other thing.
    let scalar = || {
        let root = normalize(Index::new(1.0, 0.0), weight);
        BranchAmplitudes {
            s: root,
            p: root,
            source: AmplitudeSource::Scalar,
            side,
            weight,
        }
    };
    if !is_interface_branch(branch, interaction) {
        return scalar();
    }
    // An ideal reflector's branch is its own weight and no interface's phase:
    // `Reflective` answers `1` on both channels whatever the media are, so the
    // bare interface's Fresnel amplitude is *not* its amplitude — that is a
    // window's, and two different media do not make the mirror a window. The
    // same medium both sides only looked right before because Fresnel then says
    // `r = 0` and the zero-power guard below caught it; a mirror between glass
    // and air is where the two answers part, and the weight is the one the
    // interaction gave. A mirror that *has* a coating is answered by it above,
    // which is where a partial mirror's non-unit reflectivity comes from.
    if ctx.coating.is_none() && matches!(interaction, InteractionKind::Reflect) {
        return scalar();
    }

    let cos_i = ctx.cos_i();
    // The interaction that made the branch has usually answered the interface
    // already — it had to, to have a weight at all — so a carrier on the branch
    // is the first door, and when the context asks for amplitudes it carries
    // the coating's amplitudes too: one coating evaluation per hit, in total.
    let (source, raw, p_s, p_p) = match ctx.coating {
        Some(coating) => {
            let channel_powers = |power: &fresnel::Power| match side {
                Side::Reflect => (power.rs, power.rp),
                Side::Transmit => (power.ts, power.tp),
            };
            let carried = branch.interface.as_ref();
            match carried.map(|answer| (answer.amplitudes, answer.power)) {
                // What the interaction was given rides on the branch: the
                // coating's own pair, for this side of the hit.
                Some((Some(raw), power)) => {
                    let (p_s, p_p) = channel_powers(&power);
                    (AmplitudeSource::Coating, raw, p_s, p_p)
                }
                // An answer with no pair on it. When the context asked for one, that
                // is the coating's own `None` — a bare power split, clause 2 —
                // and asking again would buy a second evaluation of an answer
                // that has already been given.
                Some((None, _)) if ctx.wants_amplitudes() => return scalar(),
                // Otherwise the interaction was never asked for the field: ask
                // now, by the fused door, so this is still one evaluation.
                _ => {
                    let mut given = None;
                    let power =
                        coating.answer(cos_i, ctx.wavelength_nm, ctx.n1, ctx.n2, ctx.hit.front_face, &mut given);
                    let Some(amplitudes) = given else {
                        // A coating with no amplitudes is a bare power split
                        // (clause 2).
                        return scalar();
                    };
                    let (p_s, p_p) = channel_powers(&carried.map_or(power, |answer| answer.power));
                    (
                        AmplitudeSource::Coating,
                        InterfaceAnswer::pair(&amplitudes, side),
                        p_s,
                        p_p,
                    )
                }
            }
        }
        None => {
            // The carrier is read rather than copied: it is the biggest thing on
            // a branch, and both halves are taken by reference.
            let (raw, power) = match &branch.interface {
                Some(InterfaceAnswer {
                    amplitudes: Some(raw),
                    power,
                }) => (*raw, *power),
                _ => bare_channels(ctx, cos_i, side),
            };
            let (p_s, p_p) = match side {
                Side::Reflect => (power.rs, power.rp),
                Side::Transmit => (power.ts, power.tp),
            };
            (AmplitudeSource::Fresnel, raw, p_s, p_p)
        }
    };
    // Clause 3's guard: an answer that carries no power where the branch does
    // is not this branch's physics. The reflection between two media of equal
    // index is how an ideal mirror looks to Fresnel (`r = 0`), and its weight
    // is the full one; the relative threshold keeps a rounding-sized `r` out.
    if weight > 0.0 && p_s.max(p_p) <= weight * 1e-12 {
        return scalar();
    }
    BranchAmplitudes {
        s: normalize(raw.0, p_s),
        p: normalize(raw.1, p_p),
        source,
        side,
        weight,
    }
}

/// The 3×3 operator of one branch, in the frame of `ctx` — the surface's local
/// frame, since that is where a [`Context`]'s directions live.
///
/// See [`branch_amplitudes`] for the rule and the module documentation for its
/// limits.
#[must_use]
pub fn branch_prt(ctx: &Context<'_>, branch: &Branch, interaction: InteractionKind) -> Matrix3<Index> {
    branch_amplitudes(ctx, branch, interaction).prt(&ctx.direction, &ctx.hit.normal, &branch.direction)
}

/// `P` moved into another frame by the rotation a [`Frame`] carries:
/// `R·P·Rᵀ`.
///
/// A [`Context`]'s directions are in the surface's local frame, so a tracer that
/// chains operators from surface to surface has to move each one into world
/// coordinates first. The rotation is orthonormal, so this is a similarity
/// transform and it leaves every power and every angle alone.
#[must_use]
pub fn prt_in_frame(prt: &Matrix3<Index>, frame: &Frame) -> Matrix3<Index> {
    let r = frame.rotation_matrix().map(|v| Index::new(v, 0.0));
    r * prt * r.transpose()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coating::{Coating, FresnelCoating, IdealCoating};
    use crate::geometry::{Conic, Geometry};
    use crate::interaction::{Interaction, Reflective, Refractive, ThinLens};
    use crate::polarization::{ComplexField, JonesVector, sp_basis};
    use crate::types::{Hit, Ray};

    fn re(n: f64) -> Index {
        Index::new(n, 0.0)
    }

    /// A hit at the origin of a plane face normal to z, on the side the ray
    /// comes from, so the angle of incidence is the ray's own tilt from the axis.
    fn hit_axis(direction: Vec3) -> Hit {
        let from_front = direction.z <= 0.0;
        Hit {
            t: 0.0,
            point: Vec3::zeros(),
            normal: if from_front { Vec3::z() } else { -Vec3::z() },
            front_face: from_front,
        }
    }

    fn context<'a>(
        direction: Vec3,
        hit: &'a Hit,
        n1: Index,
        n2: Index,
        coating: Option<&'a dyn Coating>,
    ) -> Context<'a> {
        Context::new(direction, hit, n1, n2, 550.0, coating)
    }

    /// The branches an interaction produces for a context.
    fn branches(interaction: &dyn Interaction, context: &Context<'_>) -> Vec<Branch> {
        let mut out = Vec::new();
        interaction.interact(context, &mut out);
        out
    }

    /// `|P·E|²` for a field built from a Jones state in the hit's basis.
    fn power_out(a: &BranchAmplitudes, context: &Context<'_>, branch: &Branch, state: JonesVector) -> f64 {
        let (s_hat, p_in) = sp_basis(&context.direction, &context.hit.normal);
        let e_in = state.to_field(&s_hat, &p_in);
        let e_out = a.prt(&context.direction, &context.hit.normal, &branch.direction) * e_in;
        e_out.iter().map(|z| z.norm_sqr()).sum()
    }

    /// Air onto glass at 50°: the Fresnel powers of the two channels.
    fn fresnel_at_50() -> (f64, f64, crate::fresnel::Power) {
        (
            50.0_f64.to_radians(),
            1.5,
            fresnel::power(1.0, re(1.5), 50.0_f64.to_radians().cos()),
        )
    }

    /// A coating that counts the questions put to it, so a test can say how many
    /// times a hit's interface was evaluated.
    #[derive(Debug, Default)]
    struct CountingCoating {
        response_calls: core::sync::atomic::AtomicUsize,
        amplitudes_calls: core::sync::atomic::AtomicUsize,
    }

    impl Coating for CountingCoating {
        fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> fresnel::Power {
            self.response_calls.fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            fresnel::Power {
                rs: 0.04,
                rp: 0.02,
                ts: 0.96,
                tp: 0.98,
            }
        }

        fn amplitudes(
            &self,
            _cos_i: f64,
            _wavelength_nm: f64,
            _n1: Index,
            _n2: Index,
            _front: bool,
        ) -> Option<fresnel::Amplitudes> {
            self.amplitudes_calls
                .fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            Some(fresnel::Amplitudes {
                rs: Index::new(0.2, 0.0),
                rp: phased(0.141_421_356_237_309_5, 0.4),
                ts: Index::new(0.979_795_918_482_902_6, 0.0),
                tp: phased(0.989_949_493_711_180_2, -0.2),
                cos_t: Index::new(1.0, 0.0),
            })
        }
    }

    /// An amplitude `mag·e^{i·phase}`.
    fn phased(mag: f64, phase: f64) -> Index {
        Index::new(mag, 0.0) * Index::new(0.0, phase).exp()
    }

    #[test]
    fn one_interface_evaluation_per_hit_answers_every_branch_of_it() {
        // With a context that asks for amplitudes the interaction asks the coating once, for
        // the powers *and* the amplitudes, and each branch reads its own side of
        // that one answer: the hit costs one `response` call and one
        // `amplitudes` call (the default door, which is what this coating has),
        // however many branches it emits. Before the fused door it cost three
        // `response` calls and two `amplitudes` calls.
        let counting = CountingCoating::default();
        let direction = Vec3::new(0.3, 0.0, -1.0).normalize();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.5), Some(&counting)).with_amplitudes();
        let out = branches(&Refractive { branching: true }, &c);
        assert_eq!(out.len(), 2, "a branching refraction emits the reflection too");
        assert_eq!(counting.response_calls.load(core::sync::atomic::Ordering::Relaxed), 1);
        assert_eq!(counting.amplitudes_calls.load(core::sync::atomic::Ordering::Relaxed), 1);
        for branch in &out {
            let a = branch_amplitudes(&c, branch, InteractionKind::Refract);
            assert_eq!(a.source, AmplitudeSource::Coating);
            // The weight came from the same response: its two channels average to
            // the branch's own power.
            let (want_s, want_p) = match a.side {
                Side::Reflect => (0.04, 0.02),
                Side::Transmit => (0.96, 0.98),
            };
            assert!(
                (a.s.norm_sqr() - want_s).abs() < 1e-15,
                "s {} vs {want_s}",
                a.s.norm_sqr()
            );
            assert!(
                (a.p.norm_sqr() - want_p).abs() < 1e-15,
                "p {} vs {want_p}",
                a.p.norm_sqr()
            );
        }
        // Reading the branches asked nothing else of the coating.
        assert_eq!(counting.response_calls.load(core::sync::atomic::Ordering::Relaxed), 1);
        assert_eq!(counting.amplitudes_calls.load(core::sync::atomic::Ordering::Relaxed), 1);
    }

    #[test]
    fn a_scalar_trace_asks_a_coating_for_its_powers_alone() {
        // A powers-only context wants no field, so the fused door must not
        // compute it: one `response`, no `amplitudes` call. This is the whole
        // reason the request travels on the context — a scalar trace must not pay for
        // an amplitude model it will never read.
        let counting = CountingCoating::default();
        let direction = Vec3::new(0.3, 0.0, -1.0).normalize();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.5), Some(&counting));
        assert!(!c.wants_amplitudes(), "a new context asks for the powers only");
        let out = branches(&Refractive { branching: true }, &c);
        assert_eq!(out.len(), 2);
        assert_eq!(counting.response_calls.load(core::sync::atomic::Ordering::Relaxed), 1);
        assert_eq!(counting.amplitudes_calls.load(core::sync::atomic::Ordering::Relaxed), 0);
        // And the branches say so: a powers-only answer carries no pair.
        for branch in &out {
            let carried = branch.interface.unwrap_or_else(|| panic!("no carrier"));
            assert!(carried.amplitudes.is_none());
        }
    }

    /// A coating whose amplitudes come out of the same evaluation as its powers,
    /// which is what `FresnelCoating`, `NavetteCoating` and `CoatingLut` all do.
    /// It counts every door it is asked through, so a test can see which one a
    /// hit used and how many times.
    #[derive(Debug, Default)]
    struct FusedCoating {
        power_asks: core::sync::atomic::AtomicUsize,
        evaluations: core::sync::atomic::AtomicUsize,
        amplitudes_asked: core::sync::atomic::AtomicUsize,
    }

    impl FusedCoating {
        fn count(counter: &core::sync::atomic::AtomicUsize) -> usize {
            counter.load(core::sync::atomic::Ordering::Relaxed)
        }

        fn amplitudes() -> fresnel::Amplitudes {
            fresnel::Amplitudes {
                rs: Index::new(0.2, 0.0),
                rp: phased(0.141_421_356_237_309_5, 0.4),
                ts: Index::new(0.979_795_918_482_902_6, 0.0),
                tp: phased(0.989_949_493_711_180_2, -0.2),
                cos_t: Index::new(1.0, 0.0),
            }
        }

        fn power() -> fresnel::Power {
            fresnel::Power {
                rs: 0.04,
                rp: 0.02,
                ts: 0.96,
                tp: 0.98,
            }
        }
    }

    impl Coating for FusedCoating {
        fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> fresnel::Power {
            self.power_asks.fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            FusedCoating::power()
        }

        fn answer(
            &self,
            _cos_i: f64,
            _wavelength_nm: f64,
            _n1: Index,
            _n2: Index,
            _front: bool,
            amplitudes: &mut Option<fresnel::Amplitudes>,
        ) -> fresnel::Power {
            self.evaluations.fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            self.amplitudes_asked
                .fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            *amplitudes = Some(FusedCoating::amplitudes());
            FusedCoating::power()
        }
    }

    #[test]
    fn a_fused_coating_is_evaluated_once_per_hit_in_both_modes() {
        // Which door a hit uses, and how often. With a powers-only context the
        // trace is scalar: one `response`, and the fused door is not asked at
        // all — its 120-byte answer would cost more than the powers it carries.
        // With amplitudes asked for, the hit asks the fused door once, and every branch
        // reads its pair out of that one answer.
        for polarized in [false, true] {
            let fused = FusedCoating::default();
            let direction = Vec3::new(0.3, 0.0, -1.0).normalize();
            let h = hit_axis(direction);
            let scalar = context(direction, &h, re(1.0), re(1.5), Some(&fused));
            let c = if polarized { scalar.with_amplitudes() } else { scalar };
            let out = branches(&Refractive { branching: true }, &c);
            assert_eq!(
                FusedCoating::count(&fused.evaluations),
                usize::from(polarized),
                "polarized {polarized}: one fused evaluation per hit"
            );
            assert_eq!(
                FusedCoating::count(&fused.power_asks),
                usize::from(!polarized),
                "polarized {polarized}: the scalar door asks for the powers alone"
            );
            for branch in &out {
                let a = branch_amplitudes(&c, branch, InteractionKind::Refract);
                assert_eq!(a.source, AmplitudeSource::Coating, "polarized {polarized}");
            }
            if polarized {
                // Every branch read its side of the one answer: nothing more was
                // asked of the coating.
                assert_eq!(
                    FusedCoating::count(&fused.evaluations),
                    1,
                    "polarized: still one evaluation"
                );
                assert_eq!(
                    FusedCoating::count(&fused.power_asks),
                    0,
                    "polarized: response untouched"
                );
                assert_eq!(FusedCoating::count(&fused.amplitudes_asked), 1, "polarized: one field");
            } else {
                // With a powers-only context the door that reads the branches cannot know
                // that the hit already answered: it asks again, once per branch.
                // A scalar trace never reads the branches, which is why it does
                // not pay this.
                assert_eq!(
                    FusedCoating::count(&fused.evaluations),
                    out.len(),
                    "scalar: one evaluation per branch"
                );
            }
        }
    }

    #[test]
    fn a_bare_interface_carries_the_split_it_computed() {
        // With no coating the interaction evaluates the Fresnel answer to have
        // weights at all, and every branch carries its side of it. Reading the
        // carrier must give exactly what evaluating the interface again gives:
        // same amplitudes, same powers, same `BranchAmplitudes` bit for bit.
        for deg in [0.0_f64, 30.0, 50.0, 80.0] {
            let theta = deg.to_radians();
            let direction = Vec3::new(theta.sin(), 0.0, -theta.cos());
            let h = hit_axis(direction);
            let c = context(direction, &h, re(1.0), re(1.5), None);
            let out = branches(&Refractive { branching: true }, &c);
            assert_eq!(out.len(), 2);
            let (amplitudes, power) = fresnel::amplitudes_and_power(c.n1, c.n2, c.cos_i());
            for branch in &out {
                let carried = branch.interface.unwrap_or_else(|| panic!("{deg}°: no carrier"));
                assert_eq!(carried.power, power, "{deg}°");
                let want = match branch_side(branch) {
                    Side::Reflect => (Some((amplitudes.rs, amplitudes.rp)), (power.rs, power.rp)),
                    Side::Transmit => (Some((amplitudes.ts, amplitudes.tp)), (power.ts, power.tp)),
                };
                assert_eq!(carried.amplitudes, want.0, "{deg}°: amplitudes");
                assert_eq!(carried.channel_powers(branch_side(branch)), want.1, "{deg}°: powers");
                // And the door that reads it agrees with the door that computes.
                let mut stripped = *branch;
                stripped.interface = None;
                let computed = branch_amplitudes(&c, &stripped, InteractionKind::Refract);
                let read = branch_amplitudes(&c, branch, InteractionKind::Refract);
                assert_eq!(read, computed, "{deg}°: the carrier changed the answer");
                assert_eq!(read.source, AmplitudeSource::Fresnel);
            }
        }
    }

    #[test]
    fn a_fresnel_coating_carries_the_fresnel_power_in_each_channel() {
        // Air onto glass at 50°, with the bare interface attached as the
        // surface's coating: each channel carries the Fresnel power of its own
        // polarization, the two branches split the incident power, and the
        // incoherent average of the two states carries the branch weight the
        // scalar trace multiplies its rays by.
        let (theta, _, power) = fresnel_at_50();
        let direction = Vec3::new(theta.sin(), 0.0, -theta.cos());
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.5), Some(&FresnelCoating));
        let out = branches(&Refractive { branching: true }, &c);
        assert_eq!(out.len(), 2, "a branching refraction emits the reflection too");
        for (i, branch) in out.iter().enumerate() {
            let a = branch_amplitudes(&c, branch, InteractionKind::Refract);
            assert_eq!(a.source, AmplitudeSource::Coating);
            assert!(a.is_polarizing());
            let (want_s, want_p) = if i == 0 {
                (power.ts, power.tp)
            } else {
                (power.rs, power.rp)
            };
            let s = power_out(&a, &c, branch, JonesVector::from_sp(re(1.0), re(0.0)));
            let p = power_out(&a, &c, branch, JonesVector::from_sp(re(0.0), re(1.0)));
            assert!((s - want_s).abs() < 1e-12, "channel {i}: s {s} vs {want_s}");
            assert!((p - want_p).abs() < 1e-12, "channel {i}: p {p} vs {want_p}");
            assert!((0.5 * (s + p) - branch.weight).abs() < 1e-12, "channel {i}: weight");
        }
    }

    #[test]
    fn an_uncoated_interface_is_the_bare_fresnel_interface_in_both_modes() {
        // With no coating the scalar weight is the unpolarized Fresnel
        // transmittance, and the polarization gives the Fresnel amplitudes
        // whose s/p average is that same weight.
        let (theta, _, power) = fresnel_at_50();
        let direction = Vec3::new(theta.sin(), 0.0, -theta.cos());
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.5), None);
        let out = branches(&Refractive::default(), &c);
        assert_eq!(out.len(), 1);
        let t = 0.5 * (power.ts + power.tp);
        assert!(
            (out[0].weight - t).abs() < 1e-15,
            "weight {} vs Fresnel {t}",
            out[0].weight
        );
        let a = branch_amplitudes(&c, &out[0], InteractionKind::Refract);
        assert_eq!(a.source, AmplitudeSource::Fresnel);
        let s = power_out(&a, &c, &out[0], JonesVector::from_sp(re(1.0), re(0.0)));
        let p = power_out(&a, &c, &out[0], JonesVector::from_sp(re(0.0), re(1.0)));
        assert!((s - power.ts).abs() < 1e-12, "s {s} vs {}", power.ts);
        assert!((p - power.tp).abs() < 1e-12, "p {p} vs {}", power.tp);
    }

    #[test]
    fn the_prt_maps_transverse_fields_to_transverse_fields() {
        // The field operator sends k̂_in to zero and never produces a component
        // along k̂_out, for any input state.
        let direction = Vec3::new(0.3, -0.2, -1.0).normalize();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.5), Some(&FresnelCoating));
        let out = branches(&Refractive { branching: true }, &c);
        for branch in &out {
            let a = branch_amplitudes(&c, branch, InteractionKind::Refract);
            let prt = a.prt(&c.direction, &c.hit.normal, &branch.direction);
            let dead = prt * crate::polarization::as_complex(&direction.normalize());
            assert!(dead.norm() < 1e-12, "P·k̂_in = {dead:?}");
            let (s_hat, p_in) = sp_basis(&c.direction, &c.hit.normal);
            for state in [JonesVector::linear_45(), JonesVector::circular_left()] {
                let e_out = prt * state.to_field(&s_hat, &p_in);
                let projected = crate::polarization::dot_real(&e_out, &branch.direction.normalize());
                assert!(projected.norm() < 1e-12, "P·E is not transverse: {projected:?}");
                // And it is not the zero operator.
                assert!(e_out.iter().map(|z| z.norm_sqr()).sum::<f64>() > 1e-6);
            }
        }
    }

    #[test]
    fn an_ideal_mirror_carries_the_frame_at_its_full_weight() {
        // A reflective interaction with no coating and the same medium on both
        // sides: Fresnel has nothing to say (r = 0), so the branch is the ideal
        // one — √weight with the frame, not an annihilated field.
        let direction = Vec3::new(0.4, 0.0, -1.0).normalize();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.0), None);
        let out = branches(&Reflective::default(), &c);
        assert_eq!(out.len(), 1);
        let a = branch_amplitudes(&c, &out[0], InteractionKind::Reflect);
        assert_eq!(a.source, AmplitudeSource::Scalar);
        assert!(!a.is_polarizing());
        for state in [
            JonesVector::from_sp(re(1.0), re(0.0)),
            JonesVector::from_sp(re(0.0), re(1.0)),
        ] {
            let power = power_out(&a, &c, &out[0], state);
            assert!((power - 1.0).abs() < 1e-12, "power {power}");
        }
    }

    #[test]
    fn an_ideal_mirror_between_two_media_is_an_ideal_mirror() {
        // The case the equal-index one cannot see: a mirror wall on the *back* of a
        // glass face, so the two media differ. `Reflective` still answers weight 1 —
        // it has no media to ask — and Fresnel's `r = 0.14` there is the answer for a
        // *window*, which is not what a mirror is. While the interface's amplitudes
        // were read before the mirror's own weight, a polarized trace through a
        // pentaprism's reflected wall delivered 2 % of the beam's power.
        let direction = Vec3::new(0.4, 0.0, -1.0).normalize();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.5168), re(1.0), None);
        let out = branches(&Reflective::default(), &c);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].weight, 1.0);
        assert_eq!(out[0].kind, BranchKind::Reflected);
        let a = branch_amplitudes(&c, &out[0], InteractionKind::Reflect);
        assert_eq!(a.source, AmplitudeSource::Scalar);
        assert!(!a.is_polarizing());
        for state in [
            JonesVector::from_sp(re(1.0), re(0.0)),
            JonesVector::from_sp(re(0.0), re(1.0)),
            JonesVector::linear_45(),
            JonesVector::circular_right(),
        ] {
            let power = power_out(&a, &c, &out[0], state);
            assert!((power - 1.0).abs() < 1e-12, "the mirror delivered {power} of 1");
        }
        // A *coated* mirror between the same two media is not this case: its
        // amplitudes are the coating's, which is where a partial mirror's
        // reflectivity comes from.
        let partial = IdealCoating::splitter(0.25);
        let coated = context(direction, &h, re(1.5168), re(1.0), Some(&partial));
        let out = branches(&Reflective::default(), &coated);
        let a = branch_amplitudes(&coated, &out[0], InteractionKind::Reflect);
        assert!((power_out(&a, &coated, &out[0], JonesVector::linear_45()) - out[0].weight).abs() < 1e-12);
    }

    #[test]
    fn a_coating_without_amplitudes_is_scalar() {
        // An ideal splitter has a power and no phase behind it: its branches
        // carry √weight with the frame, so both channels get the same modulus
        // and there is no relative phase.
        let direction = Vec3::new(0.2, 0.0, -1.0).normalize();
        let h = hit_axis(direction);
        let splitter = IdealCoating::splitter(0.25);
        let c = context(direction, &h, re(1.0), re(1.5), Some(&splitter));
        let out = branches(&Refractive { branching: true }, &c);
        assert_eq!(out.len(), 2);
        for branch in &out {
            let a = branch_amplitudes(&c, branch, InteractionKind::Refract);
            assert_eq!(a.source, AmplitudeSource::Scalar);
            assert!((a.s.norm_sqr() - branch.weight).abs() < 1e-12);
            assert!((a.s - a.p).norm() < 1e-15, "no relative phase between the channels");
            assert!((power_out(&a, &c, branch, JonesVector::linear_45()) - branch.weight).abs() < 1e-12);
        }
    }

    #[test]
    fn a_guided_diffraction_order_is_scalar_but_an_interface_tir_is_not() {
        // The guided order 0 of a grating is a TotalInternalReflection branch
        // whose weight is an efficiency: it must not pick up the face's Fresnel
        // phases, while the same branch from a refractive interaction is exactly
        // the face's total internal reflection.
        let direction = Vec3::new(0.9, 0.0, 0.435_89).normalize();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.8), re(1.0), Some(&FresnelCoating));
        let branch = Branch::new(
            Vec3::new(0.9, 0.0, -0.435_89).normalize(),
            0.6,
            BranchKind::TotalInternalReflection,
        );
        let a = branch_amplitudes(&c, &branch, InteractionKind::Diffract);
        assert_eq!(a.source, AmplitudeSource::Scalar);
        assert!((a.s.norm_sqr() - 0.6).abs() < 1e-12 && (a.p.norm_sqr() - 0.6).abs() < 1e-12);
        let a = branch_amplitudes(&c, &branch, InteractionKind::Refract);
        assert!(a.is_polarizing());
        assert!((a.s.norm_sqr() - 1.0).abs() < 1e-12 && (a.p.norm_sqr() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_thin_lens_keeps_its_weight_between_two_media() {
        // A thin lens gives its branch full weight, so a Fresnel transmission
        // would contradict the tracer's own bookkeeping.
        let direction = Vec3::z();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.5), None);
        let out = branches(&ThinLens { focal_length_mm: 50.0 }, &c);
        assert_eq!(out.len(), 1);
        let a = branch_amplitudes(&c, &out[0], InteractionKind::ThinLens);
        assert_eq!(a.source, AmplitudeSource::Scalar);
        assert!((a.s.norm_sqr() - 1.0).abs() < 1e-15);
    }

    #[test]
    fn total_internal_reflection_keeps_the_power_and_the_fresnel_phases() {
        // Glass onto air past the critical angle: unit power, and a relative
        // phase that is the analytic TIR one in this crate's convention (p̂
        // unflipped).
        let theta = 50.0_f64.to_radians();
        let direction = Vec3::new(theta.sin(), 0.0, -theta.cos());
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.5), re(1.0), None);
        let out = branches(&Refractive::default(), &c);
        assert_eq!(out[0].kind, BranchKind::TotalInternalReflection);
        let a = branch_amplitudes(&c, &out[0], InteractionKind::Refract);
        assert!((a.s.norm_sqr() - 1.0).abs() < 1e-12 && (a.p.norm_sqr() - 1.0).abs() < 1e-12);
        // cos θ₂ = iκ, r_s = (n₁cosθ₁ − i n₂κ)/(n₁cosθ₁ + i n₂κ) and
        // r_p = (i n₁κ − n₂cosθ₁)/(i n₁κ + n₂cosθ₁), with
        // κ = √(n₁²sin²θ₁/n₂² − 1).
        let (n1, n2) = (1.5_f64, 1.0_f64);
        let cos_1 = theta.cos();
        let kappa = (n1 * n1 * theta.sin().powi(2) / (n2 * n2) - 1.0).sqrt();
        let piece = |x: f64, y: f64| -> Index { Index::new(x, y) };
        let rs = piece(n1 * cos_1, -n2 * kappa) / piece(n1 * cos_1, n2 * kappa);
        let rp = piece(-n2 * cos_1, n1 * kappa) / piece(n2 * cos_1, n1 * kappa);
        let want = (rp.arg() - rs.arg()).rem_euclid(core::f64::consts::TAU);
        let got = (a.p.arg() - a.s.arg()).rem_euclid(core::f64::consts::TAU);
        assert!((got - want).abs() < 1e-12, "s−p phase {got} vs {want}");
        // The signed ratio, which is what an accumulated matrix carries.
        assert!(((a.p / a.s).arg() - (rp / rs).arg()).abs() < 1e-12);
    }

    #[test]
    fn every_degenerate_hit_stays_finite() {
        // Normal incidence (the s/p basis is a choice, not physics), grazing,
        // exactly the critical angle and its immediate neighbourhood, and a
        // metal: no NaN, no infinity, and a well-behaved power.
        let critical = fresnel::critical_angle(1.5, 1.0).unwrap_or(0.0).to_degrees();
        let cases = [
            (0.0_f64, re(1.0), re(1.5)),
            (0.0, re(1.5), re(1.0)),
            (89.999_99, re(1.0), re(1.5)),
            (90.0, re(1.0), re(1.5)),
            (critical, re(1.5), re(1.0)),
            (critical + 1e-9, re(1.5), re(1.0)),
            (critical - 1e-9, re(1.5), re(1.0)),
            (45.0, re(1.0), Index::new(0.96, 6.69)),
            (89.999_99, re(1.0), Index::new(0.96, 6.69)),
        ];
        for (deg, n1, n2) in cases {
            let theta = deg.to_radians();
            let direction = Vec3::new(theta.sin(), 0.0, -theta.cos());
            let h = hit_axis(direction);
            let c = context(direction, &h, n1, n2, Some(&FresnelCoating));
            for branch in branches(&Refractive { branching: true }, &c) {
                let a = branch_amplitudes(&c, &branch, InteractionKind::Refract);
                assert!(a.s.re.is_finite() && a.s.im.is_finite(), "{deg}°: s = {:?}", a.s);
                assert!(a.p.re.is_finite() && a.p.im.is_finite(), "{deg}°: p = {:?}", a.p);
                let prt = a.prt(&c.direction, &c.hit.normal, &branch.direction);
                assert!(
                    prt.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
                    "{deg}°: P is not finite"
                );
                for state in [JonesVector::linear_45(), JonesVector::circular_right()] {
                    let power = power_out(&a, &c, &branch, state);
                    assert!(power.is_finite() && power >= 0.0, "{deg}°: power {power}");
                }
            }
        }
    }

    #[test]
    fn the_diagonal_and_fused_doors_are_the_general_one_to_round_off() {
        // A branch's operator is diagonal, so the two doors that skip its zero
        // channels — the 3×3 without them, and the 3×3 never built at all —
        // have to give what the general door gives: a matrix entry for entry, a
        // field component for component, to round-off.
        let direction = Vec3::new(0.3, -0.2, -1.0).normalize();
        let h = hit_axis(direction);
        let c = context(direction, &h, re(1.0), re(1.5), Some(&FresnelCoating));
        let probe = Index::new(0.4, -0.7);
        let field = crate::polarization::as_complex(&Vec3::new(0.3, -0.5, 0.2))
            + crate::polarization::as_complex(&direction) * probe;
        for branch in branches(&Refractive { branching: true }, &c) {
            let a = branch_amplitudes(&c, &branch, InteractionKind::Refract);
            let (s_hat, p_in) = sp_basis(&c.direction, &c.hit.normal);
            let p_leave = crate::polarization::p_out(&s_hat, &branch.direction, a.side);
            let general = a.prt_with(&(s_hat, p_in), &p_leave);
            let diagonal = a.prt_diagonal_with(&(s_hat, p_in), &p_leave);
            for i in 0..3 {
                for j in 0..3 {
                    let (x, y) = (general[(i, j)], diagonal[(i, j)]);
                    assert!(
                        (x - y).norm() <= 1e-15 * x.norm().max(1.0),
                        "entry ({i}, {j}): {x:?} vs {y:?}"
                    );
                }
            }
            // The fused field is the matrix's own product, to round-off, and it
            // is transverse to the outgoing direction.
            let applied = a.apply_with(&(s_hat, p_in), &p_leave, &field);
            let by_matrix = general * field;
            for i in 0..3 {
                assert!(
                    (applied[i] - by_matrix[i]).norm() <= 1e-15 * by_matrix[i].norm().max(1.0),
                    "component {i}: {:?} vs {:?}",
                    applied[i],
                    by_matrix[i]
                );
            }
            let along = crate::polarization::dot_real(&applied, &branch.direction.normalize());
            assert!(along.norm() < 1e-12, "P·E is not transverse: {along:?}");
            assert!(applied.iter().map(|z| z.norm_sqr()).sum::<f64>() > 1e-6);
        }
    }

    #[test]
    fn prt_in_frame_is_a_similarity_transform() {
        // Moving the local operator into world coordinates rotates it, so
        // rotating the input with it gives the rotated output — and the power
        // cannot change.
        let frame =
            Frame::from_tilts_deg(Vec3::new(1.0, 2.0, 3.0), 12.0, -20.0, 35.0).unwrap_or_else(|e| panic!("frame: {e}"));
        let rotation = frame.rotation_matrix().map(|v| Index::new(v, 0.0));
        let j = JonesMatrix::from_amplitudes(Index::new(0.3, 0.2), Index::new(-0.3, -0.2));
        let k_in = Vec3::new(0.3, 0.0, -1.0).normalize();
        let normal = Vec3::z();
        let k_out = crate::snell::reflect(&k_in, &normal);
        let local = j.prt_matrix(&k_in, &normal, &k_out, Side::Reflect);
        let world = prt_in_frame(&local, &frame);
        let probe = crate::polarization::as_complex(&Vec3::new(0.2, -0.7, 0.3));
        let local_out = local * probe;
        let world_out = world * (rotation * probe);
        let rotated = rotation * local_out;
        assert!((world_out - rotated).norm() < 1e-12, "similarity transform");
        let power = |e: &ComplexField| e.iter().map(|z| z.norm_sqr()).sum::<f64>();
        assert!((power(&local_out) - power(&world_out)).abs() < 1e-12);
    }

    #[test]
    fn a_plane_intersects_a_ray_the_way_the_helpers_assume() {
        // The hits above are synthetic; this pins the geometry they stand for so
        // a broken `Conic` cannot make them meaningless.
        let plane = Conic::plane();
        let ray = Ray::new(Vec3::new(0.1, 0.0, -1.0), Vec3::z(), 550.0, 1.0).unwrap_or_else(|e| panic!("ray: {e}"));
        let hit = plane.intersect(&ray, 0.0, None).map(|h| h.point);
        assert!(hit.is_some_and(|p| (p - Vec3::new(0.1, 0.0, 0.0)).norm() < 1e-15));
    }
}
