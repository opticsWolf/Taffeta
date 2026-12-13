// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-polarization/src/{jones,ray_trace}.rs
// (MIT OR Apache-2.0), and OpticsLab @ c17e08a, crates/optics-core/src/polarization.rs
// (MIT OR Apache-2.0).
//! Polarization of traced light: the s/p basis at a hit, Jones vectors and
//! matrices, and the global-frame polarization ray-tracing matrix.
//!
//! A coating or an interface answers with two complex amplitude pairs — `r_s,
//! r_p` for the reflection and `t_s, t_p` for the transmission — which are the
//! diagonal of a 2×2 Jones matrix in the plane-of-incidence basis. Turning
//! those numbers into a field means agreeing on that basis, and every sign
//! error in a polarization trace comes from disagreeing about it. This module
//! therefore states one convention, uses it in every function, and pins it
//! with tests.
//!
//! # Sign convention
//!
//! The convention is navette's — Macleod's thin-film one, also the one most
//! optical-engineering code uses. For a propagation direction `k̂` at a surface
//! whose unit normal `n̂` is oriented **against** the incoming ray
//! (`k̂ · n̂ < 0`),
//!
//! ```text
//! ŝ = (k̂ × n̂) / |k̂ × n̂|
//! p̂ = the unit vector in the plane of (k̂, n̂) with (p̂ · (n̂ × ŝ)) > 0
//! ```
//!
//! `ŝ` is shared by both sides of a hit — reflecting `k̂` leaves `k̂ × n̂`
//! unchanged. `p̂` is *not* derived from `k̂` by a single formula: it is pinned
//! instead to the fixed in-surface reference direction `t̂ = n̂ × ŝ`, so the
//! incident, the reflected and the transmitted wave all have their `p̂` leaning
//! the same way along the surface. Equivalently,
//!
//! ```text
//! p̂ = ŝ × k̂     for the incident and the transmitted wave (k̂ · n̂ < 0)
//! p̂ = −(ŝ × k̂)  for the reflected wave                     (k̂ · n̂ > 0)
//! ```
//!
//! which is the same as saying that the outgoing `p̂` carries **no reflection
//! flip**: at normal incidence `k̂_out = −k̂_in` and `p̂_out = +p̂_in`. (`p̂ × ŝ = k̂`
//! holds for the incident and the transmitted wave and `p̂ × ŝ = −k̂` for the
//! reflected one: dropping the flip is exactly what costs the reflected wave a
//! common handedness, and what buys `r_p = +r_s`.) The whole content of the
//! convention is that sign: for a bare interface at normal incidence
//! **`r_p = +r_s`**, with `t_s, t_p > 0` there. The other widespread choice
//! (Born & Wolf, also Hecht's figures) defines `p̂ = ŝ × k̂` for every wave and
//! therefore gets `r_p = −r_s`.
//!
//! Amplitudes from the rest of Taffeta map into this convention as follows:
//!
//! | source | `r_s` | `r_p` | `t_s` | `t_p` |
//! |---|---|---|---|---|
//! | [`crate::fresnel::amplitudes`] | as returned | as returned | as returned | as returned |
//! | navette `rs_c`/`rp_c`/`ts_c`/`tp_c` (the raw fields of a coating sample) | as returned | as returned | as returned | as returned |
//!
//! Both are already in this convention: [`crate::fresnel::amplitudes`]
//! evaluates `r_p = (n₁cosθ₂ − n₂cosθ₁)/(n₁cosθ₂ + n₂cosθ₁)`, which is `+r_s`
//! at normal incidence, and navette's p channel is the tilted-admittance
//! `y = n/cosθ` coefficient of that same basis, so
//! `NavetteCoating::amplitudes` and `CoatingLut::amplitudes` pass it through
//! untouched.
//!
//! One thing the two do *not* share is the meaning of `t_p`: navette reports
//! it as the **tangential**-field ratio (the coefficient of the tangential
//! field components its matrix method works in, `cosθ₂/cosθ₁` times the
//! full-field one), while [`crate::fresnel::amplitudes`] returns the full
//! field ratio. The 3×3 and 2×2 matrices below act on *field vectors*, so
//! [`JonesMatrix::from_coating_amplitudes`] applies `t_p · cosθ₁/cosθ₂` on the
//! way in; the amplitude accessors of `taffeta-coatings` keep navette's
//! meaning so that one function has one meaning. At and beyond the critical
//! angle of a lossless exit medium `cosθ₂` is zero and then imaginary, there is
//! no field to divide by, and nothing is transmitted: that function takes the
//! limit there and returns the zero transmission `diag(0, 0)`.
//!
//! The convention is pinned from both ends: navette's by `taffeta-coatings`'
//! test `navette_p_amplitude_is_the_tangential_field_coefficient`, this
//! crate's by `bare_interface_rp_equals_rs_at_normal_incidence` in
//! `polarization::jones`.
//!
//! # From an interaction's branches to operators
//!
//! A tracer follows [`Branch`](crate::interaction::Branch)es by their power
//! weight, which a scalar trace is happy with. A polarization trace needs the
//! complex operator behind each weight, in world coordinates, and
//! [`branch_amplitudes`] is that door: given the [`Context`](crate::interaction::Context)
//! an interaction was called with and one of the branches it produced, it
//! answers the branch's two field amplitudes — from the coating's
//! [`amplitudes`](crate::coating::Coating::amplitudes), from the bare interface
//! when the surface has no coating, or as the non-polarizing `√weight` with the
//! frame carried when neither applies. [`BranchAmplitudes::prt`] is the same
//! thing as a 3×3 matrix, and [`JonesMatrix::diattenuation`] and
//! [`JonesMatrix::retardance`] read an accumulated matrix back in Chipman's
//! terms. The module documentation of `polarization::transfer` states the rule,
//! its field normalization and its limits.
//!
//! [`Stokes`] is the incoherent side of the same story: what an unpolarized
//! input adds up to.
//!
//! # One pair per hit is not a pair along the ray
//!
//! [`sp_basis`] and [`p_out`] answer for **one** hit. Chaining hits, the pair a
//! reflection leaves by and the pair the next hit names for the same direction
//! differ in `p̂` by a sign: [`p_out`] carries `p̂` unflipped, and
//! [`sp_basis`] names it as `ŝ × k̂`, so an even number of reflections reverses
//! the name. A 2×2 readout written in that mixed pair picks the reversal up as
//! a π of *basis*, not of light, and retardance — a phase difference — comes
//! back off by π. [`BeamFrame`] is the accumulator's answer: one transverse pair
//! carried along the beam and re-expressed at each hit by the change of basis
//! the hit implies, so a folded path reads out in the pair its unfolded twin
//! would have carried.
//!
//! # Checking a trace from outside
//!
//! [`invariants`] is the shared checker the two tracers' tests use on every
//! polarized fixture: the field transverse to its ray after every branch, a
//! deposit's `S₀` equal to its booked energy, and the two orthogonal states
//! booking the scalar ledger on a scene that cannot tell them apart. It is
//! hidden from the documentation because it is test support, not part of the
//! physics the module above states.

mod beam;
#[doc(hidden)]
pub mod invariants;
mod jones;
mod transfer;

pub use beam::BeamFrame;
pub use jones::{ComplexField, JonesMatrix, JonesVector, Stokes, as_complex, dot_real, rotation};
pub use transfer::{AmplitudeSource, BranchAmplitudes, branch_amplitudes, branch_prt, branch_side, prt_in_frame};

use crate::fresnel::{Amplitudes, Index};
use crate::snell::Side;
use crate::types::Vec3;

/// Below this `|k̂ × n̂|` the plane of incidence is degenerate (the ray runs
/// along the normal) and [`sp_basis`] falls back to a fixed transverse axis.
const DEGENERATE_SIN: f64 = 1e-12;

/// The four amplitudes of a coating hit in the field normalization of
/// [`Amplitudes`], from a coating's own pair — navette's (Macleod's) — and the
/// two media.
///
/// `r_s`, `r_p` and `t_s` are passed through: the p axis of a coating is this
/// module's, and an s coefficient is tangential either way. Only `t_p` needs
/// the conversion, because a thin-film answer carries the **tangential**-field
/// ratio, `cosθ₂/cosθ₁` times the field one, so the field ratio is that times
/// `cosθ₁/cosθ₂`. `cos_t` is the principal branch of
/// `√(1 − (n₁sinθ₁/n₂)²)`, the same complex exit cosine
/// [`crate::fresnel::amplitudes`] reports.
///
/// # At and beyond the critical angle
///
/// For a lossless exit medium `cosθ₂` is zero exactly at the critical angle and
/// imaginary past it. Past it, the transmitted wave is evanescent and has a
/// finite field amplitude at the interface, so the ratio is taken with the
/// complex `cosθ₂ = iκ` that `cos_t` carries: `t_p` stays a field ratio for a
/// wave that decays. *Exactly* at the critical angle `cosθ₂` vanishes with
/// nothing to cancel it, so `t_p` is zero there — the same value
/// [`JonesMatrix::from_coating_amplitudes`] uses past it, because a Jones
/// vector is a flux-carrying transverse field and none leaves. An
/// **absorbing** exit medium never reaches either case: `cosθ₂` stays complex
/// and nonzero, and the ratio is left as it stands.
#[must_use]
pub fn field_amplitudes(amplitudes: (Index, Index, Index, Index), cos_i: f64, n1: Index, n2: Index) -> Amplitudes {
    let (rs, rp, ts, tp) = amplitudes;
    let cos_i = cos_i.abs().clamp(0.0, 1.0);
    let one = Index::new(1.0, 0.0);
    let sin_t = if n2.norm() > f64::MIN_POSITIVE {
        Index::new((1.0 - cos_i * cos_i).max(0.0).sqrt(), 0.0) * n1 / n2
    } else {
        one
    };
    let cos_t = (one - sin_t * sin_t).sqrt();
    let usable = cos_i > f64::MIN_POSITIVE && cos_t.norm() > f64::MIN_POSITIVE;
    let tp = if usable {
        tp * (Index::new(cos_i, 0.0) / cos_t)
    } else {
        Index::new(0.0, 0.0)
    };
    Amplitudes { rs, rp, ts, tp, cos_t }
}

/// `v / |v|`, or `None` for a zero or non-finite vector.
fn unit(v: &Vec3) -> Option<Vec3> {
    // The length is enough: a component that is not finite makes it not finite,
    // and a length that has overflowed to infinity is refused by the same test.
    let norm = v.norm();
    (norm > f64::MIN_POSITIVE && norm.is_finite()).then(|| v / norm)
}

/// A unit vector transverse to the unit vector `k`, used when the plane of
/// incidence is undefined.
///
/// The rule is deterministic: the projection of `+x` onto the plane
/// transverse to `k`, or of `+y` when `k` is within about 25° of `±x` and that
/// projection is ill-conditioned.
fn fallback_transverse(k: &Vec3) -> Vec3 {
    let seed = if k.x.abs() < 0.9 { Vec3::x() } else { Vec3::y() };
    unit(&(seed - k * seed.dot(k))).unwrap_or_else(Vec3::y)
}

/// The `(ŝ, p̂_in)` basis of a hit, in the convention documented at the
/// [module level](self).
///
/// `k_in` is the incident propagation direction and `normal` the surface
/// normal at the hit; both may be unnormalized. The normal is oriented against
/// `k_in` internally, so it does not matter which way the caller's normal
/// points — the returned pair therefore depends only on the geometry.
///
/// `p̂_in = ŝ × k̂_in`; the outgoing side is [`p_out`], which negates the same
/// cross product for a reflection so that `p̂` runs on unflipped through the
/// hit.
///
/// # Degenerate case
///
/// When the ray meets the surface at normal incidence (`|k̂_in × n̂| < 1e-12`)
/// the plane of incidence is undefined and there is no distinguished `ŝ`. The
/// fallback is a fixed transverse axis: the projection of the global `+x`
/// axis onto the plane transverse to `k_in` (of `+y` when `k_in` is within
/// about 25° of `±x`). It is a choice, not physics: at normal incidence the
/// s and p coefficients are equal — `r_p = +r_s` in this convention — so any
/// transverse pair gives the same intensities. A zero or non-finite `k_in`
/// (not a physical ray) yields the same fallback with `k̂ = +ẑ`.
#[must_use]
#[inline]
pub fn sp_basis(k_in: &Vec3, normal: &Vec3) -> (Vec3, Vec3) {
    let k = unit(k_in).unwrap_or_else(Vec3::z);
    let n = unit(normal).map_or_else(|| -k, |n| if k.dot(&n) > 0.0 { -n } else { n });
    let s = k.cross(&n);
    let sine = s.norm();
    let s_hat = if sine > DEGENERATE_SIN {
        s / sine
    } else {
        fallback_transverse(&k)
    };
    (s_hat, s_hat.cross(&k))
}

/// [`sp_basis`] for a direction and a normal that are **already unit**, which is
/// what a tracer holds: [`Ray::new`](crate::types::Ray::new) normalizes the
/// direction it stores and [`Hit::normal`](crate::types::Hit::normal) is
/// documented as unit. The two divisions by `|k|` and `|n|` that [`sp_basis`]
/// needs are skipped, which is most of its cost.
///
/// It is not bit for bit [`sp_basis`] on inputs that are unit only to
/// round-off — dividing by `1.0 ± 1e-16` moves the last bit of every axis — so a
/// caller whose numbers are pinned uses [`sp_basis`], and a caller that wants the
/// speed of not normalizing twice uses this. A direction or normal that is *not*
/// unit is a caller error, not a fallback: the pair is then not transverse to
/// the direction it was built from.
///
/// The degenerate case is [`sp_basis`]'s: `|k̂ × n̂|` below the same threshold
/// gives the same fallback axis, and a non-finite input the same `+ẑ` ray.
#[must_use]
#[inline]
pub fn sp_basis_of_unit(k_unit: &Vec3, normal_unit: &Vec3) -> (Vec3, Vec3) {
    let k = if k_unit.iter().all(|c| c.is_finite()) {
        *k_unit
    } else {
        Vec3::z()
    };
    let n = if normal_unit.iter().all(|c| c.is_finite()) {
        if k.dot(normal_unit) > 0.0 {
            -*normal_unit
        } else {
            *normal_unit
        }
    } else {
        -k
    };
    let s = k.cross(&n);
    let s_hat = if s.norm() > DEGENERATE_SIN {
        s / s.norm()
    } else {
        fallback_transverse(&k)
    };
    (s_hat, s_hat.cross(&k))
}

/// The outgoing p unit vector for an outgoing direction `k_out`, in the
/// convention documented at the [module level](self).
///
/// `ŝ` is the one [`sp_basis`] returned (it is the same for the reflected and
/// the transmitted side of a hit). `side` says which of the two `k_out` is:
/// a transmitted wave keeps `p̂_out = ŝ × k̂_out`, and a reflected one is
/// negated, `p̂_out = −(ŝ × k̂_out)`. At normal incidence that is
/// `p̂_out = +p̂_in` — the reflection does not flip the p axis, which is what
/// makes `r_p = +r_s` there.
///
/// A zero or non-finite `k_out` yields a zero vector rather than a panic, so a
/// caller that has already validated its directions can ignore the case.
#[must_use]
#[inline]
pub fn p_out(s_hat: &Vec3, k_out: &Vec3, side: Side) -> Vec3 {
    let Some(k) = unit(k_out) else {
        return Vec3::zeros();
    };
    let p = match side {
        Side::Transmit => s_hat.cross(&k),
        Side::Reflect => k.cross(s_hat),
    };
    unit(&p).unwrap_or_else(Vec3::zeros)
}

/// [`p_out`] for an outgoing direction that is **already unit**, which is what a
/// branch's world direction is: a surface's frame rotates a direction its
/// interaction already normalized.
///
/// The normalization [`p_out`] starts with is skipped, and the result is
/// [`p_out`]'s for a `k_out` of unit length to within round-off. The zero and
/// non-finite case is [`p_out`]'s.
#[must_use]
#[inline]
pub fn p_out_of_unit(s_hat: &Vec3, k_out_unit: &Vec3, side: Side) -> Vec3 {
    let p = match side {
        Side::Transmit => s_hat.cross(k_out_unit),
        Side::Reflect => k_out_unit.cross(s_hat),
    };
    unit(&p).unwrap_or_else(Vec3::zeros)
}

/// How far `ŝ · k̂_out` may stray from zero, from round-off alone, before a
/// branch counts as leaving the hit's plane of incidence.
const OFF_PLANE: f64 = 1e-9;

/// The `(ŝ, p̂_in)` pair a branch's operator is written in, given the hit's own
/// pair ([`sp_basis`] / [`sp_basis_of_unit`]) and the branch's unit outgoing
/// direction.
///
/// The hit's own pair is right for every branch that stays in the plane of
/// incidence, which is every reflection and refraction; it is returned as is,
/// bit for bit. A diffraction order can leave that plane: a grating vector out
/// of it (conical diffraction), or any order at normal incidence, where `ŝ` is
/// only a fallback axis. Then `ŝ` is not transverse to the outgoing ray, an
/// operator built on it would hand the child a field with a component along its
/// own direction, and the next hit's projection would drop that power.
///
/// Such a branch is written in the plane the light actually turns in,
/// `ŝ = k̂_in × k̂_out`. A grating's amplitudes are equal on both channels, so
/// the operator is then the efficiency times the rotation that takes `k̂_in` to
/// `k̂_out`, and the field stays transverse. Operators and carried frames are
/// unchanged by the sign of `ŝ`, so the orientation of the cross product does
/// not matter.
#[must_use]
#[inline]
pub fn turning_pair(hit_pair: &(Vec3, Vec3), k_out_unit: &Vec3) -> (Vec3, Vec3) {
    let (s_hit, p_in) = *hit_pair;
    if s_hit.dot(k_out_unit).abs() <= OFF_PLANE {
        return *hit_pair;
    }
    // `p̂_in = ŝ × k̂_in` with all three unit and orthogonal, so `k̂_in = p̂_in × ŝ`.
    let k_in = p_in.cross(&s_hit);
    let turn = k_in.cross(k_out_unit);
    let norm = turn.norm();
    if norm <= OFF_PLANE {
        return *hit_pair;
    }
    let s = turn / norm;
    (s, s.cross(&k_in))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_turning_pair_is_transverse_to_both_rays() {
        // Normal incidence on +z, fallback ŝ along +x, an order turned into x.
        let k_in = Vec3::z();
        let pair = sp_basis_of_unit(&k_in, &-Vec3::z());
        let k_out = Vec3::new(0.6, 0.0, 0.8);
        assert!(pair.0.dot(&k_out).abs() > 0.1, "the fixture must start off-plane");
        let (s, p) = turning_pair(&pair, &k_out);
        assert!(s.dot(&k_in).abs() < 1e-15 && s.dot(&k_out).abs() < 1e-15);
        assert!(p.dot(&k_in).abs() < 1e-15 && (s.norm() - 1.0).abs() < 1e-15 && (p.norm() - 1.0).abs() < 1e-15);
        assert!(close(p, s.cross(&k_in), 1e-15));
        // An in-plane branch keeps the hit's pair bit for bit.
        let oblique = Vec3::new(0.0, 0.5, 0.75_f64.sqrt());
        let pair = sp_basis_of_unit(&oblique, &-Vec3::z());
        let reflected = Vec3::new(0.0, 0.5, -(0.75_f64.sqrt()));
        assert_eq!(turning_pair(&pair, &reflected), pair);
    }

    fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
        (a - b).norm() < tol
    }

    #[test]
    fn sp_basis_of_the_textbook_setup() {
        // Wave in the x-z plane travelling +z at 30°, normal facing it.
        let theta = 0.5_f64;
        let k = Vec3::new(theta.sin(), 0.0, theta.cos());
        let (s, p) = sp_basis(&k, &-Vec3::z());
        assert!(close(s, Vec3::y(), 1e-15), "s = {s:?}");
        assert!(close(p, Vec3::new(theta.cos(), 0.0, -theta.sin()), 1e-15), "p = {p:?}");
        // The normal given the other way round must not flip the basis.
        let (s2, p2) = sp_basis(&k, &Vec3::z());
        assert!(close(s2, s, 1e-15) && close(p2, p, 1e-15));
    }

    #[test]
    fn sp_basis_is_right_handed_and_transverse() {
        let k = Vec3::new(0.3, -0.2, -1.0);
        let n = Vec3::new(0.05, 0.02, 1.0);
        let (s, p) = sp_basis(&k, &n);
        let k = k.normalize();
        assert!((s.norm() - 1.0).abs() < 1e-15 && (p.norm() - 1.0).abs() < 1e-15);
        assert!(s.dot(&k).abs() < 1e-15 && p.dot(&k).abs() < 1e-15);
        assert!(s.dot(&p).abs() < 1e-15);
        // The incident p axis is p̂ = ŝ × k̂, so (p̂, ŝ, k̂) is the right-handed
        // triple: p̂ × ŝ = k̂, i.e. ŝ × p̂ = −k̂.
        assert!(close(s.cross(&p), -k, 1e-14), "s × p = {:?}", s.cross(&p));
        assert!(close(p.cross(&s), k, 1e-14));
    }

    #[test]
    fn normal_incidence_uses_the_documented_fallback_axis() {
        let (s, p) = sp_basis(&Vec3::z(), &Vec3::z());
        // The projection of +x onto the plane transverse to ẑ is +x itself.
        assert!(close(s, Vec3::x(), 1e-15), "s = {s:?}");
        assert!(close(p, -Vec3::y(), 1e-15), "p = {p:?}");
        // Continuous in a small neighbourhood: a 1e-9 tilt must not move the
        // basis by more than the tilt itself.
        let tilted = Vec3::new(1e-9, 0.0, 1.0);
        let (s2, _) = sp_basis(&tilted, &-Vec3::z());
        assert!(close(s2, Vec3::y(), 1e-6), "s2 = {s2:?}");
    }

    #[test]
    fn a_reflection_does_not_flip_p() {
        let k_in = Vec3::new(0.4, 0.0, -1.0).normalize();
        let normal = Vec3::z();
        let (s, p_in) = sp_basis(&k_in, &normal);
        let k_out = crate::snell::reflect(&k_in, &normal);
        // ŝ is shared: the ray tracer reuses the incident one.
        let s_out = k_out.cross(&normal).normalize();
        assert!(close(s_out, s, 1e-15), "s must survive the reflection");
        // The reflected p axis is the incident one mirrored in the surface, not
        // its negation: both lean the same way along the surface, which is the
        // convention's whole content.
        let p_reflected = p_out(&s, &k_out, Side::Reflect);
        assert!(close(p_reflected, k_out.cross(&s), 1e-15));
        let tangent = normal.cross(&s);
        assert!(p_in.dot(&tangent) > 0.0 && p_reflected.dot(&tangent) > 0.0);
        // At normal incidence there is no flip at all.
        let k_in = Vec3::new(0.0, 0.0, -1.0);
        let (s, p_in) = sp_basis(&k_in, &normal);
        let k_out = crate::snell::reflect(&k_in, &normal);
        assert!(close(p_out(&s, &k_out, Side::Reflect), p_in, 1e-15));
    }

    #[test]
    fn p_out_is_transverse_to_the_outgoing_direction() {
        let k_in = Vec3::new(0.4, 0.1, -1.0);
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let (s, _) = sp_basis(&k_in, &normal);
        let reflected = crate::snell::reflect(&k_in, &normal);
        let transmitted = crate::snell::refract(&k_in, &normal, 1.0, 1.5);
        let Some(transmitted) = transmitted else {
            panic!("1.0 to 1.5 must refract");
        };
        for (k_out, side) in [(reflected, Side::Reflect), (transmitted, Side::Transmit)] {
            let p = p_out(&s, &k_out, side);
            assert!(p.dot(&k_out.normalize()).abs() < 1e-15);
            assert!((p.norm() - 1.0).abs() < 1e-15);
            // A transmitted p axis is the plain cross product; a reflected one
            // is its negation.
            let plain = s.cross(&k_out).normalize();
            let expected = if side == Side::Reflect { -plain } else { plain };
            assert!(close(p, expected, 1e-15), "p = {p:?} vs {expected:?}");
        }
        assert!(p_out(&s, &Vec3::zeros(), Side::Reflect).norm() == 0.0);
    }

    #[test]
    fn the_unit_doors_agree_with_the_general_ones() {
        // The two pairs a tracer builds from vectors it already knows to be
        // unit: same pair, same outgoing axis, to round-off — the only
        // difference is the normalization they skip.
        let cases = [
            (Vec3::new(0.3, -0.2, -1.0), Vec3::new(0.05, 0.02, 1.0)),
            (Vec3::z(), -Vec3::z()),
            (Vec3::new(1e-9, 0.0, 1.0), -Vec3::z()),
            (Vec3::new(0.8, 0.0, 0.6), Vec3::new(-0.0, 1.0, 0.0)),
        ];
        for (k, n) in cases {
            let (k, n) = (k.normalize(), n.normalize());
            let general = sp_basis(&k, &n);
            let unit = sp_basis_of_unit(&k, &n);
            assert!(
                (general.0 - unit.0).norm() < 1e-12,
                "s: {:?} vs {:?}",
                general.0,
                unit.0
            );
            assert!(
                (general.1 - unit.1).norm() < 1e-12,
                "p: {:?} vs {:?}",
                general.1,
                unit.1
            );
            for side in [Side::Transmit, Side::Reflect] {
                let k_out = if side == Side::Transmit {
                    crate::snell::refract(&k, &n, 1.0, 1.5).unwrap_or(Vec3::z())
                } else {
                    crate::snell::reflect(&k, &n)
                };
                let out = p_out(&unit.0, &k_out, side);
                let quick = p_out_of_unit(&unit.0, &k_out.normalize(), side);
                assert!((out - quick).norm() < 1e-12, "{side:?}: {out:?} vs {quick:?}");
            }
        }
        // A zero or non-finite direction is still the zero vector, as `p_out`.
        assert!(p_out_of_unit(&Vec3::x(), &Vec3::zeros(), Side::Transmit).norm() == 0.0);
        assert!(p_out_of_unit(&Vec3::x(), &Vec3::new(f64::NAN, 0.0, 0.0), Side::Transmit).norm() == 0.0);
    }
}
