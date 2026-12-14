// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The Amici roof's polarization: the 3-D field carried through the faces a beam
//! meets, against an independent Jones oracle.
//!
//! A field is a 3-vector, so "what does the roof do to the polarization?" has an
//! answer that needs no pair of axes: the field that leaves the last face. This
//! file computes that field twice — once with the tracer, once with an oracle
//! built from the faces' closed-form geometry and Fresnel's amplitudes — and
//! asserts the two agree component by component, with no phase left free.
//!
//! **The oracle's rule.** At each hit, the plane of incidence fixes the pair:
//! `ŝ = normalize(k̂₁ × n̂)` (with the documented fallback axis where the ray runs
//! along the normal and no plane exists), `p̂_in = ŝ × k̂₁`, and the outgoing side
//! fixes `p̂_out` — `ŝ × k̂₂` for a transmission, `k̂₂ × ŝ` for a reflection, the
//! sign that keeps `p̂` running unflipped through a fold, which is what makes
//! `r_p = +r_s` at normal incidence. The field then goes to
//!
//! ```text
//! E' = r_s (E·ŝ) ŝ + r_p (E·p̂_in) p̂_out
//! ```
//!
//! with the closed-form amplitudes of that face: `(n₁c₁ − n₂c₂)/(n₁c₁ + n₂c₂)`
//! and `(n₁c₂ − n₂c₁)/(n₁c₂ + n₂c₁)` for a reflection, `2n₁c₁/(n₁c₁ + n₂c₂)` and
//! `2n₁c₁/(n₂c₁ + n₁c₂)` for a transmission, times `√(n₂cosθ₂/n₁cosθ₁)` on a
//! transmission so that `|E|²` is the flux the branch carries, and the complex
//! `cosθ₂ = iκ` past the critical angle. It is the same rule the per-face closed
//! forms below state, said in vectors instead of in a pair — which is why the
//! composite *is* a closed form, and why it can be asserted exactly.
//!
//! The oracle walks the solid itself ([`support::oracle::walk`]: vector Snell and
//! Householder reflections over the planes the documentation states), so the
//! directions, the incidences and the media at each hit are its own.
//!
//! What comes out is why a roof that has to keep its image gets P-coatings: two
//! reflections at 60° put a real retardance between s and p, so a linear image
//! goes in and an elliptical one comes out — `72.761227°` of net retardance and
//! `S₃/S₀ = 0.352472` for a `+45°` input, both exact.
//!
//! Ridge-edge diffraction is out of scope: the ridge is a line, and what light
//! that diffracts off it does is not what a plane-facet solid models.

mod support;

use std::sync::Arc;

use support::oracle::{Face, Optic, refract, walk};
use support::planes;
use support::{LAMBDA_NM, air, n_glass};

use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Refractive;
use taffeta_core::material::Material;
use taffeta_core::polarization::{ComplexField, JonesMatrix, JonesVector, Stokes, dot_real, sp_basis};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    PathRecord, RoofedFace, Scene, SceneSurface, TraceConfig, Tracer, amici_roof,
    roof_pentaprism as roof_pentaprism_solid,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The index these tests hold the glass at: N-BK7 at the d line, real.
const N: f64 = planes::N_GLASS;

/// A ray inside N-BK7 meets the roof at 60°: `cos 60° = cos 45°·cos 45°`, the
/// hypotenuse's own 45° incidence carried by the roof's fold out of the section.
const COS_INCIDENCE: f64 = 0.5;

/// The amplitudes of one total internal reflection, written out. `cos θ₂ = iκ` is the
/// decaying branch outside, so each amplitude is a unit modulus and a phase.
fn tir_amplitudes(n1: f64, n2: f64, cos_1: f64) -> (Index, Index) {
    let sin_1 = (1.0 - cos_1 * cos_1).max(0.0).sqrt();
    let kappa = (n1 * n1 * sin_1 * sin_1 / (n2 * n2) - 1.0).sqrt();
    let rs = Index::new(n1 * cos_1, -n2 * kappa) / Index::new(n1 * cos_1, n2 * kappa);
    let rp = Index::new(-n2 * cos_1, n1 * kappa) / Index::new(n2 * cos_1, n1 * kappa);
    assert!((rs.norm() - 1.0).abs() <= 1e-12, "a TIR is lossless in |r_s|");
    assert!((rp.norm() - 1.0).abs() <= 1e-12, "a TIR is lossless in |r_p|");
    (rs, rp)
}

/// One bare interface's four amplitudes, from Fresnel's equations alone.
struct Fresnel {
    /// `r_s`, `(n₁c₁ − n₂c₂)/(n₁c₁ + n₂c₂)`.
    rs: Index,
    /// `r_p`, `(n₁c₂ − n₂c₁)/(n₁c₂ + n₂c₁)`.
    rp: Index,
    /// `t_s`, `2n₁c₁/(n₁c₁ + n₂c₂)`.
    ts: Index,
    /// `t_p`, `2n₁c₁/(n₂c₁ + n₁c₂)`.
    tp: Index,
    /// `cos θ₂`, complex past the critical angle: `iκ`, the decaying branch.
    cos_t: Index,
}

/// Fresnel's amplitudes between two media at an incidence cosine `cos_1`.
fn fresnel_at(n1: f64, n2: f64, cos_1: f64) -> Fresnel {
    let c1 = cos_1.abs().min(1.0);
    let sin_1 = (1.0 - c1 * c1).max(0.0).sqrt();
    // Snell: `n₁sin θ₁ = n₂ sin θ₂`, and `cos θ₂ = √(1 − sin²θ₂)` on the branch that
    // decays outside — a positive imaginary part — where the radicand is negative.
    let sin_2 = sin_1 * n1 / n2;
    let radicand = 1.0 - sin_2 * sin_2;
    let cos_t = if radicand >= 0.0 {
        Index::new(radicand.sqrt(), 0.0)
    } else {
        Index::new(0.0, (-radicand).sqrt())
    };
    let one = Index::new(1.0, 0.0);
    let a = one * (n1 * c1);
    let b = cos_t * n2;
    let n1c2 = cos_t * n1;
    let n2c1 = one * (n2 * c1);
    Fresnel {
        rs: (a - b) / (a + b),
        rp: (n1c2 - n2c1) / (n1c2 + n2c1),
        ts: (a * 2.0) / (a + b),
        tp: (a * 2.0) / (n2c1 + n1c2),
        cos_t,
    }
}

/// The field amplitude a normal-incidence face passes: `√T = 2√(n₁n₂)/(n₁ + n₂)`,
/// the square root of the power transmittance because a field's power is `|E|²`.
fn face_amplitude(n1: f64, n2: f64) -> f64 {
    2.0 * (n1 * n2).sqrt() / (n1 + n2)
}

/// The direction a ray leaves a reflector in: `d − 2(d·n̂)n̂`.
fn reflected(k: Vec3, normal: Vec3) -> Vec3 {
    let n = normal.normalize();
    (k - n * (2.0 * k.dot(&n))).normalize()
}

/// The `(ŝ, p̂_in)` pair of a hit, from the ray's direction and the face's normal
/// alone.
///
/// The normal is oriented against the incoming ray, `ŝ = normalize(k̂ × n̂)` and
/// `p̂_in = ŝ × k̂`. Where the ray runs along the normal the plane of incidence is
/// undefined and the pair is the documented fallback axis — the projection of `+x`
/// onto the plane transverse to `k̂`, of `+y` where `k̂` is within about 25° of
/// `±x` — which is a choice and not physics: there `r_p = +r_s` and every
/// transverse pair gives the same field, as the chain tests show for a window met
/// at normal incidence.
fn hit_pair(k: Vec3, normal: Vec3) -> (Vec3, Vec3) {
    let n = if k.dot(&normal) > 0.0 { -normal } else { normal };
    let s = k.cross(&n);
    let s_hat = if s.norm() > 1e-12 {
        s.normalize()
    } else if k.x.abs() < 0.9 {
        (Vec3::x() - k * k.x).normalize()
    } else {
        (Vec3::y() - k * k.y).normalize()
    };
    (s_hat, s_hat.cross(&k))
}

/// The outgoing `p̂` of a branch: `ŝ × k̂_out` on the transmitted side, and
/// `k̂_out × ŝ` on the reflected one.
///
/// The reflection's sign is the one that keeps the p axis running *unflipped*
/// through the hit: at normal incidence it gives `p̂_out = +p̂_in`, which is what
/// makes a mirror's `r_p = +r_s` there and what a `r_s`, `r_p` pair is written
/// against. The physical mirror's field is `−ŝŝᵀ − p̂_out p̂ᵀ_in`, i.e. `r_s = r_p
/// = −1`, so the wall model's ideal reflector — documented as `√weight` on both
/// channels, i.e. `+1` here — is that operator times the global phase `−1`; see
/// [`face_operator`].
fn p_leave(s_hat: Vec3, k_out: Vec3, transmitted: bool) -> Vec3 {
    let p = if transmitted {
        s_hat.cross(&k_out)
    } else {
        k_out.cross(&s_hat)
    };
    p.normalize()
}

/// One face's operator on the field: the two axes it is diagonal in and the two
/// amplitudes between them.
struct Operator {
    /// `ŝ`.
    s: Vec3,
    /// `p̂_in`.
    p_in: Vec3,
    /// `p̂_out`.
    p_out: Vec3,
    /// `r_s`, `t_s` — whichever side the branch leaves on.
    a_s: Index,
    /// `r_p`, `t_p`.
    a_p: Index,
}

impl Operator {
    /// `a_s (E·ŝ) ŝ + a_p (E·p̂_in) p̂_out`, which is this face's `3×3` applied to `e`.
    fn apply(&self, e: &ComplexField) -> ComplexField {
        let s = dot_real(e, &self.s) * self.a_s;
        let p = dot_real(e, &self.p_in) * self.a_p;
        ComplexField::new(
            self.s[0] * s + self.p_out[0] * p,
            self.s[1] * s + self.p_out[1] * p,
            self.s[2] * s + self.p_out[2] * p,
        )
    }
}

/// What one face does to the field that reaches it, from the face and the two
/// directions alone.
///
/// A `Refractive` face is a transmission when Snell's law has a solution and a
/// total internal reflection when it has none, which is the same question
/// [`refract`] answers for the walk that produced `k_out`; the media are taken in
/// the order the ray meets them, so an exit face's incidence is measured inside
/// the glass.
///
/// A `Mirror` face's amplitudes are the wall model's own, `+1` on both channels.
/// An ideal reflector's field is `−ŝŝᵀ − p̂_out p̂ᵀ_in` — both amplitudes `−1` in
/// this convention — so the model's `+1` is that operator times `e^{iπ}`: a
/// global phase of the whole field, which no Stokes parameter, transmittance,
/// retardance or diattenuation can see, and which is why the tests here compare
/// against `+1` and leave no phase freedom in the assertion. (An odd number of
/// ideal reflections is where the two conventions differ at all, and only by that
/// same phase.)
fn face_operator(face: &Face, k_in: Vec3, k_out: Vec3) -> Operator {
    let (s, p_in) = hit_pair(k_in, face.normal);
    match face.optic {
        Optic::Stop => panic!("a walk's last face must not be a stop: {face:?}"),
        Optic::Mirror => Operator {
            s,
            p_in,
            p_out: p_leave(s, k_out, false),
            a_s: Index::new(1.0, 0.0),
            a_p: Index::new(1.0, 0.0),
        },
        Optic::Refractive { n_inside, n_outside } => {
            let leaving = k_in.dot(&face.normal) > 0.0;
            let (n_from, n_to) = if leaving {
                (n_inside, n_outside)
            } else {
                (n_outside, n_inside)
            };
            let oriented = if leaving { -face.normal } else { face.normal };
            let cos_1 = (-k_in.dot(&oriented)).clamp(-1.0, 1.0);
            let amplitudes = fresnel_at(n_from, n_to, cos_1);
            match refract(k_in, oriented, n_from, n_to) {
                Some(_) => {
                    // A transmission carries the flux, so the field amplitude is the
                    // Fresnel one times `√(n₂cosθ₂/n₁cosθ₁)`.
                    let flux = n_to * amplitudes.cos_t.re / (n_from * cos_1);
                    let root = flux.max(0.0).sqrt();
                    Operator {
                        s,
                        p_in,
                        p_out: p_leave(s, k_out, true),
                        a_s: amplitudes.ts * root,
                        a_p: amplitudes.tp * root,
                    }
                }
                None => Operator {
                    s,
                    p_in,
                    p_out: p_leave(s, k_out, false),
                    a_s: amplitudes.rs,
                    a_p: amplitudes.rp,
                },
            }
        }
    }
}

/// A field the oracle delivered, and the pair the last face left it in.
struct Delivered {
    /// The 3-D field after the last face, world coordinates.
    field: ComplexField,
    /// The direction it travels in.
    direction: Vec3,
    /// The last face's `(ŝ, p̂_out)`, the pair a Stokes vector is read in.
    pair: (Vec3, Vec3),
}

/// The field `faces` deliver from `origin` along `direction`, carried as a 3-vector
/// through every hit.
///
/// `input` is a world field, transverse to `direction`; the walk decides where the
/// ray goes and which faces it meets, so the chain of operators is the geometry's,
/// not the caller's.
fn jones_walk(faces: &[Face], origin: Vec3, direction: Vec3, input: &ComplexField) -> Delivered {
    let step = walk(faces, origin, direction);
    assert!(!step.faces.is_empty(), "the oracle's ray met no face");
    let mut field = *input;
    let mut k_in = direction.normalize();
    let mut pair = None;
    for (index, k_out) in step.faces.iter().zip(step.directions.iter()) {
        let operator = face_operator(&faces[*index], k_in, *k_out);
        field = operator.apply(&field);
        pair = Some((operator.s, operator.p_out));
        k_in = *k_out;
    }
    Delivered {
        field,
        direction: k_in,
        pair: pair.expect("a hit"),
    }
}

/// The composite 2×2 the oracle's chain makes of the two axes of its first face.
///
/// Row `i` is the image of the pair's `i`-th axis, read in the last face's own
/// pair: `[[ŝ₀→ŝ, p̂₀→ŝ], [ŝ₀→p̂, p̂₀→p̂]]`. Its retardance is the composite
/// retardance, which is what "the roof retards the image" means as one number.
fn jones_chain(faces: &[Face], origin: Vec3, direction: Vec3) -> JonesMatrix {
    let (s_0, p_0) = hit_pair(direction.normalize(), faces[0].normal);
    let complex = |v: Vec3| ComplexField::new(Index::new(v.x, 0.0), Index::new(v.y, 0.0), Index::new(v.z, 0.0));
    let along_s = jones_walk(faces, origin, direction, &complex(s_0));
    let along_p = jones_walk(faces, origin, direction, &complex(p_0));
    let (s_out, p_out) = along_s.pair;
    JonesMatrix::new(
        dot_real(&along_s.field, &s_out),
        dot_real(&along_p.field, &s_out),
        dot_real(&along_s.field, &p_out),
        dot_real(&along_p.field, &p_out),
    )
}

/// The states every per-face test drives a fixture with, written in the hit's own
/// `(ŝ, p̂_in)` pair.
fn states() -> [(JonesVector, &'static str); 5] {
    [
        (JonesVector::from_sp(Index::new(1.0, 0.0), Index::new(0.0, 0.0)), "s"),
        (JonesVector::from_sp(Index::new(0.0, 0.0), Index::new(1.0, 0.0)), "p"),
        (JonesVector::linear_45(), "+45°"),
        (JonesVector::circular_right(), "circular right"),
        (JonesVector::circular_left(), "circular left"),
    ]
}

/// The same five states as **world** fields for a beam launched along `+y`.
///
/// The axial beam meets the Amici's entrance at normal incidence, where no plane of
/// incidence exists and the tracer's first-hit pair is the documented fallback: `ŝ`
/// is `+x` and `p̂ = ŝ × k̂` is `+ẑ`. Writing the five states as world vectors rather
/// than as Jones vectors makes what was launched a fact about the light — `+x` is s,
/// `+z` is p, `(x + z)/√2` is +45°, `(x ∓ iz)/√2` are the circulars — instead of a
/// fact about which fallback axis an implementation happens to pick.
fn world_states() -> [(ComplexField, &'static str); 5] {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let real = |x: f64, z: f64| ComplexField::new(Index::new(x, 0.0), Index::new(0.0, 0.0), Index::new(z, 0.0));
    let complex = |x: (f64, f64), z: (f64, f64)| {
        ComplexField::new(Index::new(x.0, x.1), Index::new(0.0, 0.0), Index::new(z.0, z.1))
    };
    [
        (real(1.0, 0.0), "s"),
        (real(0.0, 1.0), "p"),
        (real(h, h), "+45°"),
        (complex((h, 0.0), (0.0, -h)), "circular right"),
        (complex((h, 0.0), (0.0, h)), "circular left"),
    ]
}

/// A plane, faced so that a ray travelling along its `normal` crosses from `before`
/// into `after`.
fn face(point: Vec3, normal: Vec3, before: Arc<dyn Material>, after: Arc<dyn Material>) -> SceneSurface {
    SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_frame(Frame::looking_along(point, normal).expect("a face frame"))
            .with_aperture(Aperture::circular(30.0)),
        before,
        after,
    )
}

/// One TIR interface behind a normal-incidence entrance: the entrance's own
/// transmission is a real scalar, so what the beam leaves with is the reflector's
/// doing alone.
fn tir_fixture(normal: Vec3) -> Scene {
    let mut scene = Scene::new();
    let glass = n_glass(N);
    scene.push(face(Vec3::zeros(), Vec3::y(), Arc::clone(&air()), Arc::clone(&glass)));
    scene.push(face(Vec3::new(0.0, 6.0, 0.0), normal, glass, Arc::clone(&air())));
    scene
}

/// A detector facing back along `axis` at `point`.
fn detector(scene: &mut Scene, point: Vec3, axis: Vec3) -> usize {
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(taffeta_core::interaction::Absorbing))
                .with_frame(Frame::looking_along(point, axis).expect("a detector frame"))
                .with_aperture(Aperture::circular(40.0)),
            Arc::clone(&air()),
            Arc::clone(&air()),
        )
        .detector()
        .named("detector"),
    )
}

/// A path whose steps are exactly these surfaces, in this order.
fn the_path_through<'a>(paths: &'a [PathRecord], sequence: &[usize]) -> &'a PathRecord {
    let found: Vec<&PathRecord> = paths
        .iter()
        .filter(|path| {
            path.steps.len() == sequence.len()
                && path.steps.iter().map(|step| step.surface).eq(sequence.iter().copied())
        })
        .collect();
    assert_eq!(
        found.len(),
        1,
        "expected one path through {sequence:?}, found {}",
        found.len()
    );
    found[0]
}

/// Chipman's retardance of a 2×2, written out: the phase split of its eigenvalues,
/// `2·arccos(|tr|/2√|det|)`.
///
/// This is the form that a change of the readout pair cannot move: the trace and the
/// determinant are similarity invariants, so a matrix and the same matrix in another
/// transverse basis give the same number. (Read off the diagonal instead, `arg r_p −
/// arg r_s` only answers for the pair the amplitudes were written in.)
fn retardance_of(m: &JonesMatrix) -> f64 {
    let trace = m.a + m.d;
    let determinant = m.a * m.d - m.b * m.c;
    let ratio = trace.norm() / (2.0 * determinant.norm().sqrt());
    2.0 * ratio.clamp(0.0, 1.0).acos()
}

/// One reflection's closed form: `t` times the retarder `(r_s, r_p)` — the matrix
/// the trace has to agree with, in the pair those amplitudes are diagonal in.
fn closed_form(rs: Index, rp: Index, t: f64) -> JonesMatrix {
    let scale = Index::new(t, 0.0);
    JonesMatrix::from_amplitudes(rs * scale, rp * scale)
}

/// The three numbers a Jones matrix has whatever pair it is written in.
fn invariants(m: &JonesMatrix) -> (f64, f64, (f64, f64)) {
    (retardance_of(m), m.diattenuation(), m.transmittances())
}

fn assert_same_operator(got: &JonesMatrix, want: &JonesMatrix, what: &str) {
    let (got_retardance, got_diattenuation, got_transmittances) = invariants(got);
    let (want_retardance, want_diattenuation, want_transmittances) = invariants(want);
    assert!(
        (got_retardance - want_retardance).abs() <= 1e-12,
        "{what}: the trace retards by {got_retardance}, the closed forms by {want_retardance}"
    );
    assert!(
        (got_diattenuation - want_diattenuation).abs() <= 1e-12,
        "{what}: the trace diattenuates by {got_diattenuation}, the closed forms by {want_diattenuation}"
    );
    for (got, want, channel) in [
        (got_transmittances.0, want_transmittances.0, "fast"),
        (got_transmittances.1, want_transmittances.1, "slow"),
    ] {
        assert!(
            (got - want).abs() <= 1e-12,
            "{what}: the {channel} transmittance is {got}, the closed forms say {want}"
        );
    }
}

/// Assert two fields agree component by component, and return the worst difference.
fn assert_same_field(got: &ComplexField, want: &ComplexField, what: &str) -> f64 {
    let mut worst: f64 = 0.0;
    for (index, (got, want)) in got.iter().zip(want.iter()).enumerate() {
        let delta = (got - want).norm();
        assert!(
            delta <= 1e-12,
            "{what}: component {index} of the traced field is {got:?}, the oracle's {want:?}, |Δ| = {delta:e}"
        );
        worst = worst.max(delta);
    }
    worst
}

/// Assert two Stokes vectors agree in every parameter.
fn assert_same_stokes(got: &Stokes, want: &Stokes, what: &str) -> f64 {
    let mut worst: f64 = 0.0;
    for (got, want, name) in [
        (got.s0, want.s0, "S₀"),
        (got.s1, want.s1, "S₁"),
        (got.s2, want.s2, "S₂"),
        (got.s3, want.s3, "S₃"),
    ] {
        assert!(
            (got - want).abs() <= 1e-12,
            "{what}: {name} is {got}, the oracle says {want}"
        );
        worst = worst.max((got - want).abs());
    }
    worst
}

#[test]
fn a_roof_face_is_the_fresnel_retarder_it_is_made_of() -> TestResult {
    // The roof's two halves are tilted out of the section by ±45°, so the axial
    // beam's 45° incidence on the hypotenuse becomes `cos 60°` on each half. What each
    // one does is the TIR amplitude pair at that angle: unit modulus on both channels,
    // s and p out of phase by one Fresnel number.
    let amici = amici_roof(30.0, 20.0)?;
    let config = TraceConfig::deterministic();
    let (rs, rp) = tir_amplitudes(N, 1.0, COS_INCIDENCE);
    let retardance = (rp.arg() - rs.arg()).abs();
    // 139°: not a small correction. One reflection at 60° is a strong retarder, which
    // is why a roof's two of them corrupt the image unless the roof is coated.
    assert!(
        (retardance - 2.425_153_8).abs() <= 1e-6,
        "one 60° reflection in N-BK7 retards by {retardance} rad"
    );
    // The two ways of writing one reflection's retardance agree: the diagonal phases
    // and Chipman's eigenvalue split.
    let diagonal = JonesMatrix::from_amplitudes(rs, rp);
    assert!(
        (retardance_of(&diagonal) - retardance).abs() <= 1e-12,
        "the eigenvalue split {} and the diagonal phases {retardance} disagree",
        retardance_of(&diagonal)
    );
    let direction = Vec3::y();
    // The input state is written in the first surface's own pair, which for a
    // normal-incidence entrance is the degenerate fallback pair.
    let t = face_amplitude(1.0, N);
    for role in [RoofedFace::RoofA, RoofedFace::RoofB] {
        let id = amici.surface(role).expect("a roof face");
        let normal = amici.scene().surface(id).expect("a roof face").surface.frame.axis();
        // The axial beam's own 60°, read off the face's direction alone.
        let incidence = (-direction.dot(&normal)).abs().clamp(-1.0, 1.0).acos();
        assert!(
            (incidence.cos() - COS_INCIDENCE).abs() <= 1e-12,
            "{role:?} is met at {:.9}°",
            incidence.to_degrees()
        );
        let scene = tir_fixture(normal);
        for (state, name) in states() {
            let ray = Ray::new(Vec3::new(0.0, -4.0, 0.0), direction, LAMBDA_NM, 1.0)?;
            let traced = Tracer::new(&scene, &config).trace_one_polarized(&ray, &state, 1)?;
            assert!(
                traced.trace.escaped > 0.0,
                "{role:?}/{name}: the beam left the fixture, not the TIR"
            );
            let jones = traced.jones().expect("a matrix");
            assert_same_operator(&jones, &closed_form(rs, rp, t), &format!("{role:?} at {name}"));
            // One reflection is one retardance and no loss: the matrix is `t` times a
            // unitary one, so each column carries the entrance's own power.
            let column = jones.a.norm_sqr() + jones.c.norm_sqr();
            assert!(
                (column - t * t).abs() <= 1e-12,
                "{role:?}/{name}: a column carries {column}, the entrance passes {}",
                t * t
            );
            // And the state it carries out is as polarized as the state that went in.
            let carried = state.apply(&jones);
            let stokes = carried.stokes();
            assert!(
                (stokes.degree_of_polarization() - 1.0).abs() <= 1e-12,
                "{role:?}/{name}: a TIR depolarizes"
            );
        }
    }
    Ok(())
}

#[test]
fn the_amici_roof_is_the_four_face_jones_chain_the_oracle_walks() -> TestResult {
    // The composite, as a 3-D field: the beam's own field carried through the two
    // windows and the two roof halves, exactly. Both roof orders, all five states: the
    // roof's two halves have antiparallel s axes, which turns the *pair* the beam
    // carries inside out — but the field is a vector, and the vector does not care.
    let mut solid = amici_roof(30.0, 20.0)?;
    let faces = planes::amici(30.0, 20.0, 90.0);
    let entrance = solid.surface(RoofedFace::Entrance).expect("the entrance");
    let roof_a = solid.surface(RoofedFace::RoofA).expect("roof A");
    let roof_b = solid.surface(RoofedFace::RoofB).expect("roof B");
    let exit = solid.surface(RoofedFace::Exit).expect("the exit");
    let mut config = TraceConfig::deterministic();
    config.max_paths = 32;
    let direction = Vec3::y();
    let mut worst_field = 0.0_f64;
    let mut worst_stokes = 0.0_f64;
    let mut worst_direction = 0.0_f64;
    let mut worst_retardance = 0.0_f64;
    for (order, offset, sequence, plane_order) in [
        ("+z", 4.0, [entrance, roof_a, roof_b, exit], [0_usize, 2, 3, 1]),
        ("−z", -4.0, [entrance, roof_b, roof_a, exit], [0, 3, 2, 1]),
    ] {
        let entry = Vec3::new(13.0, 0.0, offset);
        let origin = entry - direction * 8.0;
        let expected = walk(&faces, origin, direction);
        assert_eq!(
            expected.faces, plane_order,
            "{order}: the oracle's beam meets {plane_order:?}, it met {:?}",
            expected.faces
        );
        detector(
            solid.scene_mut(),
            expected.exit_point + expected.exit_direction * 20.0,
            -expected.exit_direction,
        );
        for (input, name) in world_states() {
            let oracle = jones_walk(&faces, origin, direction, &input);
            let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0)?;
            let traced = Tracer::new(solid.scene(), &config).trace_one_polarized_field(&ray, &input, 1)?;
            let path = the_path_through(&traced.trace.paths, &sequence);
            let field = *path.final_field().expect("a polarized path carries a field");
            // The beam the trace delivered, and the oracle's, are the same vector.
            worst_field = worst_field.max(assert_same_field(
                &field,
                &oracle.field,
                &format!("{order}/{name}: the exit field"),
            ));
            // It is the oracle's direction, and the oracle's field is transverse to it.
            let delivered = path.steps.last().expect("a step").direction;
            worst_direction = worst_direction.max((delivered - oracle.direction).norm());
            assert!(
                (delivered - oracle.direction).norm() <= 1e-12,
                "{order}/{name}: the beam left along {delivered:?}, the oracle says {:?}",
                oracle.direction
            );
            let along = dot_real(&oracle.field, &oracle.direction);
            assert!(
                along.norm() <= 1e-12,
                "{order}/{name}: the oracle's own field is not transverse: E·k = {along:?}"
            );
            // The state, in the pair the exit face leaves the field in: the trace's
            // field and the oracle's give the same four Stokes parameters.
            let want = Stokes::from_field(&oracle.field, &oracle.pair.0, &oracle.pair.1);
            let got = Stokes::from_field(&field, &oracle.pair.0, &oracle.pair.1);
            worst_stokes = worst_stokes.max(assert_same_stokes(
                &got,
                &want,
                &format!("{order}/{name}: the exit Stokes vector"),
            ));
            // A quarter of the image's power is not where a linear input left it: an
            // uncoated roof is a strong retarder, and this is the number a P-coating
            // has to remove.
            assert!(
                (want.s0 - face_amplitude(1.0, N).powi(4)).abs() <= 1e-12,
                "{order}/{name}: the four windows pass {}, the image carries {}",
                face_amplitude(1.0, N).powi(4),
                want.s0
            );
            assert!(
                (want.degree_of_polarization() - 1.0).abs() <= 1e-12,
                "{order}/{name}: a lossless roof depolarizes the beam"
            );
        }
        // The composite operator, as a retardance: the trace's accumulated 3×3 and the
        // oracle's chain are the same operator, and it is a retarder of 73° between s
        // and p rather than a window the image passes unchanged.
        let chain = jones_chain(&faces, origin, direction);
        let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0)?;
        let state = JonesVector::linear_45();
        let traced = Tracer::new(solid.scene(), &config).trace_one_polarized(&ray, &state, 1)?;
        let got = retardance_of(&traced.jones().expect("a matrix"));
        let want = retardance_of(&chain);
        assert!(
            (got - want).abs() <= 1e-12,
            "{order}: the trace's composite retardance is {got}, the oracle's chain says {want}"
        );
        worst_retardance = worst_retardance.max((got - want).abs());
        assert!(
            want > 1.0,
            "{order}: the composite retardance is {want} rad — a window, not a roof"
        );
        eprintln!(
            "{order}: composite retardance {:.6}° (retardance {want}), diattenuation {:e}",
            want.to_degrees(),
            chain.diattenuation()
        );
    }
    eprintln!(
        "the Amici chain, ten traces (five states, both roof orders): worst field component          {worst_field:e}, worst Stokes parameter {worst_stokes:e}, worst exit direction          {worst_direction:e}, worst composite retardance {worst_retardance:e}"
    );
    assert!(worst_field <= 1e-12, "worst field component {worst_field:e}");
    assert!(worst_stokes <= 1e-12, "worst Stokes parameter {worst_stokes:e}");
    assert!(worst_direction <= 1e-12, "worst exit direction {worst_direction:e}");
    assert!(worst_retardance <= 1e-12, "worst retardance {worst_retardance:e}");
    Ok(())
}

#[test]
fn the_roof_pentaprisms_roof_pair_is_the_same_jones_chain() -> TestResult {
    // The roof pair of the roof pentaprism is two total internal reflections at 49.2°
    // (the built part is polished there: 8° inside the critical angle is enough), and
    // the same 3-D rule carries the field through them: the roof's half turn erects
    // the image, its `p̂` axes are carried unflipped through four folds, and the field
    // that leaves the exit face is the oracle's vector — both roof orders, all five
    // states.
    let mut solid = roof_pentaprism_solid(25.0)?;
    let faces = planes::roof_pentaprism(25.0, 20.0);
    let entrance = solid.surface(RoofedFace::Entrance).expect("the entrance");
    let reflecting = solid.surface(RoofedFace::Reflecting).expect("the reflector");
    let roof_a = solid.surface(RoofedFace::RoofA).expect("roof A");
    let roof_b = solid.surface(RoofedFace::RoofB).expect("roof B");
    let exit = solid.surface(RoofedFace::Exit).expect("the exit");
    let mut config = TraceConfig::deterministic();
    config.max_paths = 32;
    let direction = Vec3::y();
    let mut worst_field = 0.0_f64;
    let mut worst_stokes = 0.0_f64;
    for (order, offset, sequence, plane_order) in [
        (
            "+z",
            4.0,
            [entrance, reflecting, roof_a, roof_b, exit],
            [0_usize, 3, 4, 5, 1],
        ),
        (
            "−z",
            -4.0,
            [entrance, reflecting, roof_b, roof_a, exit],
            [0, 3, 5, 4, 1],
        ),
    ] {
        let entry = Vec3::new(11.0, 0.0, offset);
        let origin = entry - direction * 8.0;
        let expected = walk(&faces, origin, direction);
        assert_eq!(
            expected.faces, plane_order,
            "{order}: the oracle's beam meets {plane_order:?}, it met {:?}",
            expected.faces
        );
        detector(
            solid.scene_mut(),
            expected.exit_point + expected.exit_direction * 15.0,
            -expected.exit_direction,
        );
        for (input, name) in world_states() {
            let oracle = jones_walk(&faces, origin, direction, &input);
            let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0)?;
            let traced = Tracer::new(solid.scene(), &config).trace_one_polarized_field(&ray, &input, 1)?;
            let path = the_path_through(&traced.trace.paths, &sequence);
            let field = *path.final_field().expect("a polarized path carries a field");
            worst_field = worst_field.max(assert_same_field(
                &field,
                &oracle.field,
                &format!("{order}/{name}: the exit field"),
            ));
            let want = Stokes::from_field(&oracle.field, &oracle.pair.0, &oracle.pair.1);
            let got = Stokes::from_field(&field, &oracle.pair.0, &oracle.pair.1);
            worst_stokes = worst_stokes.max(assert_same_stokes(
                &got,
                &want,
                &format!("{order}/{name}: the exit Stokes vector"),
            ));
            // One ideal mirror, two total internal reflections and two windows: the
            // state is as polarized as it started, and none of the three reflections
            // costs any of it.
            assert!(
                (want.degree_of_polarization() - 1.0).abs() <= 1e-12,
                "{order}/{name}: three reflections depolarize the beam"
            );
            assert!(
                (want.s0 - face_amplitude(1.0, N).powi(4)).abs() <= 1e-12,
                "{order}/{name}: the two windows pass {}, the image carries {}",
                face_amplitude(1.0, N).powi(4),
                want.s0
            );
        }
    }
    eprintln!(
        "the roof pentaprism's chain, ten traces: worst field component {worst_field:e}, worst Stokes          parameter {worst_stokes:e}"
    );
    assert!(worst_field <= 1e-12, "worst field component {worst_field:e}");
    assert!(worst_stokes <= 1e-12, "worst Stokes parameter {worst_stokes:e}");
    Ok(())
}

#[test]
fn the_amici_roof_is_two_roof_reflections_and_two_windows() -> TestResult {
    // Per face the closed forms are unambiguous, and those are what the trace has to
    // reproduce: each roof half is a 139° retarder that costs nothing, and each end
    // face is a normal-incidence window that costs `1 − T`. The composite is asserted
    // as the field it delivers, in
    // `the_amici_roof_is_the_four_face_jones_chain_the_oracle_walks`; here the ledger
    // and the path are.
    let mut amici = amici_roof(30.0, 20.0)?;
    let entrance = amici.surface(RoofedFace::Entrance).expect("the entrance");
    let roof_a = amici.surface(RoofedFace::RoofA).expect("roof A");
    let roof_b = amici.surface(RoofedFace::RoofB).expect("roof B");
    let exit = amici.surface(RoofedFace::Exit).expect("the exit");
    let normal_of = |id: usize| amici.scene().surface(id).expect("a face").surface.frame.axis();
    let (a, b) = (normal_of(roof_a), normal_of(roof_b));
    let direction = Vec3::y();
    let d2 = reflected(direction, a);
    let ridge = amici.ridge();
    let along = (ridge[1] - ridge[0]).normalize();
    let half_turn = taffeta_core::nalgebra::Rotation3::from_axis_angle(
        &taffeta_core::nalgebra::Unit::new_normalize(along),
        core::f64::consts::PI,
    );
    let out = (half_turn * direction).normalize();
    // A detector where the beam leaves, so the beam's path is a delivered one.
    let exit_frame = amici.scene().surface(exit).expect("the exit").surface.frame;
    let exit_normal = exit_frame.axis();
    detector(amici.scene_mut(), exit_frame.origin() + out * 20.0, -out);
    let mut config = TraceConfig::deterministic();
    config.max_paths = 32;
    let sequence = [entrance, roof_a, roof_b, exit];
    let window = face_amplitude(1.0, N);
    let through = window * window * window * window;
    for (state, name) in states() {
        let ray = Ray::new(Vec3::new(13.0, 0.0, 4.0) - direction * 8.0, direction, LAMBDA_NM, 1.0)?;
        let traced = Tracer::new(amici.scene(), &config).trace_one_polarized(&ray, &state, 1)?;
        let path = the_path_through(&traced.trace.paths, &sequence);
        assert_eq!(path.steps.len(), 4, "{name}: the beam's four faces");
        for step in &path.steps[1..3] {
            assert_eq!(
                step.kind,
                taffeta_core::BranchKind::TotalInternalReflection,
                "{name}: a roof face refracts"
            );
        }
        for step in [&path.steps[0], &path.steps[3]] {
            assert_eq!(
                step.kind,
                taffeta_core::BranchKind::Refracted,
                "{name}: an end face reflects"
            );
        }
        // The path the beam took is the cascade's: the fold after roof A points at
        // roof B, and the beam leaves along the half turn.
        let after_a = (path.steps[1].direction).normalize();
        assert!(
            (after_a - reflected(direction, a)).norm() <= 1e-12,
            "{name}: roof A reflected the beam along {after_a:?}"
        );
        assert!(
            (path.steps[2].direction - reflected(d2, b)).norm() <= 1e-12,
            "{name}: roof B reflected the beam along {:?}",
            path.steps[2].direction
        );
        assert!(
            (path.steps[3].direction - out).norm() <= 1e-12,
            "{name}: the beam left along {:?}, not {out:?}",
            path.steps[3].direction
        );
        // The four faces pass the same power whatever the state: the two windows at
        // `T` each, the two TIRs at one, because a TIR's `|r_s|` and `|r_p|` are both
        // one. That is a closed form, and it is the whole ledger.
        let step_energy = path.steps[3].energy;
        assert!(
            (step_energy - through).abs() <= 1e-12,
            "{name}: the beam carries {step_energy} out of {}, want {through}",
            state.intensity()
        );
        let field = path.steps[3].field.expect("a polarized step carries a field");
        let (s, p) = sp_basis(&path.steps[3].direction, &exit_normal);
        let stokes = Stokes::from_field(&field, &s, &p);
        assert!(
            (stokes.s0 - step_energy).abs() <= 1e-12,
            "{name}: the field's power is not the step's"
        );
        assert!(
            (stokes.degree_of_polarization() - 1.0).abs() <= 1e-12,
            "{name}: a lossless roof depolarizes the beam"
        );
    }
    Ok(())
}

#[test]
fn an_uncoated_roof_leaves_the_image_elliptical() -> TestResult {
    // Why roofs get P-coatings: two reflections at 60° put a real retardance between s
    // and p, so a linear image goes in and an elliptical one comes out — the state is
    // as bright as it was, and no longer linear. The number is the oracle's, exactly:
    // the input's linear axis is carried by the two roof halves in opposite senses, and
    // the field that leaves is the oracle's to the last digit.
    let mut amici = amici_roof(30.0, 20.0)?;
    let faces = planes::amici(30.0, 20.0, 90.0);
    let roof_a = amici.surface(RoofedFace::RoofA).expect("roof A");
    let roof_b = amici.surface(RoofedFace::RoofB).expect("roof B");
    let entrance = amici.surface(RoofedFace::Entrance).expect("the entrance");
    let exit = amici.surface(RoofedFace::Exit).expect("the exit");
    let normal_of = |id: usize| amici.scene().surface(id).expect("a face").surface.frame.axis();
    let direction = Vec3::y();
    let d3 = reflected(reflected(direction, normal_of(roof_a)), normal_of(roof_b));
    let exit_frame = amici.scene().surface(exit).expect("the exit").surface.frame;
    detector(amici.scene_mut(), exit_frame.origin() + d3 * 20.0, -d3);
    let mut config = TraceConfig::deterministic();
    config.max_paths = 32;
    let origin = Vec3::new(13.0, 0.0, 4.0) - direction * 8.0;
    let (input, name) = world_states()[2];
    assert_eq!(name, "+45°");
    let oracle = jones_walk(&faces, origin, direction, &input);
    let ray = Ray::new(origin, direction, LAMBDA_NM, 1.0)?;
    let traced = Tracer::new(amici.scene(), &config).trace_one_polarized_field(&ray, &input, 1)?;
    let path = the_path_through(&traced.trace.paths, &[entrance, roof_a, roof_b, exit]);
    let field = *path.final_field().expect("a polarized path carries a field");
    let (s, p) = oracle.pair;
    let carried = Stokes::from_field(&field, &s, &p);
    let want = Stokes::from_field(&oracle.field, &s, &p);
    // The exact value the oracle gives, pinned: a third of the image's power has
    // swung out of the plane the input was linear in, which is what a coating has to
    // stop.
    let ellipticity = want.s3 / want.s0;
    assert!(
        (carried.s3 / carried.s0 - ellipticity).abs() <= 1e-12,
        "the trace's ellipticity is {}, the oracle's {ellipticity}",
        carried.s3 / carried.s0
    );
    assert!(
        (ellipticity - 0.352_472_1).abs() <= 1e-6,
        "an uncoated roof left the image at S₃/S₀ = {ellipticity}"
    );
    eprintln!(
        "the uncoated Amici roof leaves a +45° input at S₃/S₀ = {ellipticity:.12}, S₁/S₀ = {:.12}, \
         S₂/S₀ = {:.12}",
        want.s1 / want.s0,
        want.s2 / want.s0
    );
    // The linear part that is left is not along the input either: the roof turned the
    // image, which `|S₁|/S₀` below one says outright.
    assert!(
        carried.s1.abs() / carried.s0 <= 1.0 - 1e-3,
        "the image came back linear along the same axis: S₁/S₀ = {}",
        carried.s1 / carried.s0
    );
    // Fully polarized, and as bright as the two windows pass.
    assert!(
        (carried.degree_of_polarization() - 1.0).abs() <= 1e-12,
        "the image depolarized"
    );
    let window = face_amplitude(1.0, N);
    assert!(
        (carried.s0 - window.powi(4)).abs() <= 1e-12,
        "the image carries {}, the four windows {}",
        carried.s0,
        window.powi(4)
    );
    Ok(())
}
