// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Polarization ray tracing against analytic references.
//!
//! Every expectation in this file is computed from Fresnel's equations written
//! out again, by hand, at the angles the trace reports — never read back from
//! the engine's own coating code. The one number taken from the trace is the
//! *angle of incidence* at each surface, because that is the geometry a
//! polarization test is not about; the s/p bookkeeping, the phases and the
//! products are.
//!
//! Most surfaces carry an explicit [`FresnelCoating`]. An *uncoated* refracting
//! surface is the same bare interface in both sequential modes, which
//! `an_uncoated_surface_is_the_bare_fresnel_interface_in_both_modes` pins.

mod common;

use std::sync::Arc;

use taffeta_core::coating::{Coating, FresnelCoating};
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Interaction, Reflective, Refractive};
use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::polarization::JonesVector;
use taffeta_core::types::Ray;
use taffeta_core::{CoordinateBreak, Frame, Surface, Vec3};
use taffeta_seq::aiming::AimingMode;
use taffeta_seq::analysis::{PolarizedPupilMap, PupilPattern};
use taffeta_seq::field::Field;
use taffeta_seq::presets;
use taffeta_seq::system::{Conjugate, ResolvedSystem, SeqSurface, SequentialSystem};
use taffeta_seq::{trace, trace_polarized};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;
/// A resolved fixture, with the engine error a fixture can hit.
type Resolved = core::result::Result<ResolvedSystem, taffeta_seq::SeqError>;

/// The helium d line, the reference wavelength of the collected prescriptions.
const LAMBDA_NM: f64 = 587.5618;

fn air() -> Arc<dyn Material> {
    Arc::new(Vacuum)
}

fn glass(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real("glass", n))
}

/// Aluminium near the d line, `n + ik`.
fn aluminium() -> Arc<dyn Material> {
    Arc::new(Constant {
        name: "Al".to_string(),
        index: Index::new(0.96, 6.69),
    })
}

fn re(n: f64) -> Index {
    Index::new(n, 0.0)
}

fn s_state() -> JonesVector {
    JonesVector::from_sp(re(1.0), re(0.0))
}

fn p_state() -> JonesVector {
    JonesVector::from_sp(re(0.0), re(1.0))
}

/// The complex exit cosine of a bare interface, `√(1 − (n₁sinθ₁/n₂)²)`.
fn cos_out(n1: f64, n2: Index, cos_1: f64) -> Index {
    let sin_1 = (1.0 - cos_1 * cos_1).max(0.0).sqrt();
    let sin_2 = re(n1 * sin_1) / n2;
    (re(1.0) - sin_2 * sin_2).sqrt()
}

/// Fresnel s transmittance as a power flux, `(n₂cosθ₂)/(n₁cosθ₁)·|t_s|²`.
fn ts_flux(n1: f64, n2: f64, cos_1: f64) -> f64 {
    let cos_2 = cos_out(n1, re(n2), cos_1);
    let t = 2.0 * n1 * cos_1 / (n1 * cos_1 + n2 * cos_2.re);
    t * t * (n2 * cos_2.re) / (n1 * cos_1)
}

/// Fresnel p transmittance as a power flux, `(n₂cosθ₂)/(n₁cosθ₁)·|t_p|²` with
/// `t_p` the full-field ratio.
fn tp_flux(n1: f64, n2: f64, cos_1: f64) -> f64 {
    let cos_2 = cos_out(n1, re(n2), cos_1);
    let t = 2.0 * n1 * cos_1 / (n2 * cos_1 + n1 * cos_2.re);
    t * t * (n2 * cos_2.re) / (n1 * cos_1)
}

/// The two reflection amplitudes of a bare interface onto a complex index.
fn reflect_amplitudes(n1: f64, n2: Index, cos_1: f64) -> (Index, Index) {
    let c1 = re(cos_1);
    let c2 = cos_out(n1, n2, cos_1);
    let rs = (re(n1) * c1 - n2 * c2) / (re(n1) * c1 + n2 * c2);
    let rp = (re(n1) * c2 - n2 * c1) / (re(n1) * c2 + n2 * c1);
    (rs, rp)
}

/// A plane face at `z` on the axis, optionally reflective and optionally coated.
fn plane_surface(z: f64, reflective: bool, coating: bool) -> core::result::Result<Surface, taffeta_core::Error> {
    let interaction: Arc<dyn Interaction> = if reflective {
        Arc::new(Reflective::default())
    } else {
        Arc::new(Refractive::default())
    };
    let mut surface =
        Surface::new(Arc::new(Conic::plane()), interaction).with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?);
    if coating {
        surface = surface.with_coating(Arc::new(FresnelCoating));
    }
    Ok(surface)
}

/// An amplitude `mag·e^{i·phase}`: the phases of a coating stack, written out.
fn phased(mag: f64, phase: f64) -> Index {
    Index::new(mag, 0.0) * Index::new(0.0, phase).exp()
}

/// A coating with its four amplitudes given outright — the coated stack these
/// folded-path tests need, where the s/p phase split *is* the physics.
///
/// A bare interface only splits phases through an absorbing exit medium, and
/// `taffeta-seq` does not depend on `taffeta-coatings`; a coating that answers
/// exactly the amplitudes a stack design produced is the same thing without the
/// stack. Its response is the modulus squared of each amplitude, which is the
/// pairing [`Coating::amplitudes`] promises.
#[derive(Debug, Clone, Copy)]
struct FixedAmplitudes {
    rs: Index,
    rp: Index,
    ts: Index,
    tp: Index,
}

impl FixedAmplitudes {
    /// A mirror with reflection amplitudes `r_s`, `r_p`.
    fn mirror(rs: Index, rp: Index) -> Self {
        Self {
            rs,
            rp,
            ts: re(0.0),
            tp: re(0.0),
        }
    }

    /// A transmitting plate with `t_s`, `t_p`.
    fn transmitter(ts: Index, tp: Index) -> Self {
        Self {
            rs: re(0.0),
            rp: re(0.0),
            ts,
            tp,
        }
    }
}

impl Coating for FixedAmplitudes {
    fn response(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Power {
        Power {
            rs: self.rs.norm_sqr(),
            rp: self.rp.norm_sqr(),
            ts: self.ts.norm_sqr(),
            tp: self.tp.norm_sqr(),
        }
    }

    fn amplitudes(&self, _cos_i: f64, _wavelength_nm: f64, _n1: Index, _n2: Index, _front: bool) -> Option<Amplitudes> {
        Some(Amplitudes {
            rs: self.rs,
            rp: self.rp,
            ts: self.ts,
            tp: self.tp,
            cos_t: re(1.0),
        })
    }
}

/// A plane face carrying `coating`, reflective or refracting.
fn coated_face(reflective: bool, coating: Arc<dyn Coating>) -> core::result::Result<Surface, taffeta_core::Error> {
    let interaction: Arc<dyn Interaction> = if reflective {
        Arc::new(Reflective::default())
    } else {
        Arc::new(Refractive::default())
    };
    Ok(Surface::new(Arc::new(Conic::plane()), interaction)
        .with_frame(Frame::translation(Vec3::zeros())?)
        .with_coating(coating))
}

/// `count` 45° fold mirrors in a row, every one tilted about x so the axis
/// zig-zags `+z → +y → +z → …`, all carrying `coating`. Gaps are positive: this
/// is the folded spelling, where the axis follows the reflected light.
fn folded_mirrors(count: usize, coating: Arc<dyn Coating>) -> Resolved {
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    for index in 0..count {
        let tilt_deg = if index % 2 == 0 { 45.0 } else { -45.0 };
        let break_at = CoordinateBreak::new(Vec3::zeros(), Vec3::new(tilt_deg, 0.0, 0.0));
        system.push(SeqSurface::new(coated_face(true, Arc::clone(&coating))?, air(), 10.0).with_break(break_at));
    }
    system.resolve()
}

/// The unfolded twin of [`folded_mirrors`]: the same amplitudes applied as
/// transmissions down a straight stack, which is what unfolding a mirror is.
fn unfolded_twin(count: usize, coating: Arc<dyn Coating>) -> Resolved {
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    for _ in 0..count {
        system.push(SeqSurface::new(coated_face(false, Arc::clone(&coating))?, air(), 10.0));
    }
    system.resolve()
}

/// A parallel plate of index `n`, `thickness_mm` thick, coated on both faces so
/// the scalar and the polarized trace describe the same physics.
fn coated_plate(n: f64, thickness_mm: f64) -> Resolved {
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    system.push(SeqSurface::new(plane_surface(0.0, false, true)?, glass(n), 0.0));
    system.push(SeqSurface::new(plane_surface(thickness_mm, false, true)?, air(), 10.0));
    system.resolve()
}

/// One plane face inside the glass, tilted by `tilt_deg`: the ray arrives along
/// the axis and meets that face at exactly that incidence angle, so the first hit
/// is the one under test and the basis of the accumulated matrix is the face's
/// own.
fn tir_face(n: f64, tilt_deg: f64) -> Resolved {
    let break_at = CoordinateBreak::new(Vec3::zeros(), Vec3::new(0.0, tilt_deg, 0.0));
    let mut system = SequentialSystem::new(glass(n), Conjugate::Infinite);
    system.push(SeqSurface::new(plane_surface(0.0, false, true)?, air(), 10.0).with_break(break_at));
    system.resolve()
}

/// The plano-convex singlet with a bare interface on every surface.
fn coated_singlet() -> Resolved {
    let catalogue = common::catalogue();
    let mut system = presets::plano_convex(&catalogue, 51.68, 12.5, 4.0, "N-BK7", 95.0)?;
    for row in &mut system.surfaces {
        // The image plane is a pass-through; coating it changes nothing.
        row.surface.coating = Some(Arc::new(FresnelCoating));
    }
    system.resolve()
}

/// A ray launched from `z = -5` mm at `angle_deg` from the axis in the x–z
/// plane.
fn tilted_ray(angle_deg: f64) -> core::result::Result<Ray, taffeta_core::Error> {
    let theta = angle_deg.to_radians();
    Ray::new(
        Vec3::new(0.0, 0.0, -5.0),
        Vec3::new(theta.sin(), 0.0, theta.cos()),
        LAMBDA_NM,
        1.0,
    )
}

#[test]
fn a_plate_at_brewsters_angle_transmits_p_without_loss_and_s_with_the_fresnel_product() -> TestResult {
    // Brewster's angle is where p does not reflect at all, and it is the same
    // angle from either side of the interface: p must come through *both* faces
    // with unit power while s pays the product of the two Fresnel losses.
    let n = 1.5_f64;
    let theta_b = n.atan().to_degrees();
    let system = coated_plate(n, 5.0)?;
    let ray = tilted_ray(theta_b)?;
    let p = trace_polarized(&system, &ray, &p_state())?;
    let s = trace_polarized(&system, &ray, &s_state())?;
    assert_eq!(p.steps.len(), 2, "two faces");
    assert!(p.steps.iter().all(|step| step.power_after.is_finite()));
    // The two faces, at the external and the internal angle.
    let cos_1 = theta_b.to_radians().cos();
    let cos_2 = cos_out(1.0, re(n), cos_1).re;
    let want_s = ts_flux(1.0, n, cos_1) * ts_flux(n, 1.0, cos_2);
    assert!((p.power() - 1.0).abs() < 1e-12, "p transmits fully: {}", p.power());
    assert!((s.power() - want_s).abs() < 1e-12, "s {} vs {want_s}", s.power());
    // The scalar trace of the same ray is the product of the per-face s/p
    // averages, which is what a ray weight is.
    let scalar = trace::trace(&system, &ray)?;
    let want_scalar = 0.5
        * (tp_flux(1.0, n, cos_1) + ts_flux(1.0, n, cos_1))
        * 0.5
        * (tp_flux(n, 1.0, cos_2) + ts_flux(n, 1.0, cos_2));
    assert!(
        (scalar.throughput - want_scalar).abs() < 1e-12,
        "{} vs {want_scalar}",
        scalar.throughput
    );
    Ok(())
}

#[test]
fn an_uncoated_surface_is_the_bare_fresnel_interface_in_both_modes() -> TestResult {
    // A lens face without a coating still reflects: the scalar trace charges the
    // unpolarized Fresnel transmittance per face, and the polarized trace gives
    // the same field as with an explicit FresnelCoating.
    let n = 1.5_f64;
    let mut uncoated = SequentialSystem::new(air(), Conjugate::Infinite);
    uncoated.push(SeqSurface::new(plane_surface(0.0, false, false)?, glass(n), 0.0));
    uncoated.push(SeqSurface::new(plane_surface(5.0, false, false)?, air(), 10.0));
    let uncoated = uncoated.resolve()?;
    let coated = coated_plate(n, 5.0)?;
    for angle in [0.0, 20.0, 50.0] {
        let ray = tilted_ray(angle)?;
        let bare = trace::trace(&uncoated, &ray)?;
        let with = trace::trace(&coated, &ray)?;
        let cos_1 = f64::to_radians(angle).cos();
        let cos_2 = cos_out(1.0, re(n), cos_1).re;
        let want = 0.5
            * (tp_flux(1.0, n, cos_1) + ts_flux(1.0, n, cos_1))
            * 0.5
            * (tp_flux(n, 1.0, cos_2) + ts_flux(n, 1.0, cos_2));
        assert!(
            (bare.throughput - want).abs() < 1e-12,
            "{angle}°: {} vs {want}",
            bare.throughput
        );
        assert!((bare.throughput - with.throughput).abs() < 1e-15);
        assert!((bare.exit.energy - with.exit.energy).abs() < 1e-15);
        for state in [s_state(), p_state()] {
            let a = trace_polarized(&uncoated, &ray, &state)?;
            let b = trace_polarized(&coated, &ray, &state)?;
            assert!(
                (a.power() - b.power()).abs() < 1e-15,
                "{angle}°: {} vs {}",
                a.power(),
                b.power()
            );
            assert!((a.scalar_power() - bare.throughput).abs() < 1e-15);
        }
    }
    Ok(())
}

#[test]
fn a_singlet_carries_the_product_of_the_fresnel_transmissions_of_every_face() -> TestResult {
    // On axis at normal incidence and off axis at a real angle: in both cases
    // the s and the p power are the products of the hand-written Fresnel
    // transmittances at the faces the trace reports.
    let system = coated_singlet()?;
    let on_axis = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    for ray in [on_axis, tilted_ray(6.0)?] {
        let scalar = trace::trace(&system, &ray)?;
        let s = trace_polarized(&system, &ray, &s_state())?;
        let p = trace_polarized(&system, &ray, &p_state())?;
        let mut want_s = 1.0;
        let mut want_p = 1.0;
        for record in &scalar.records {
            let cos_1 = record.incident_angle_deg.to_radians().cos();
            want_s *= ts_flux(record.n_before, record.n_after, cos_1);
            want_p *= tp_flux(record.n_before, record.n_after, cos_1);
        }
        assert!((s.power() - want_s).abs() < 1e-12, "s {} vs {want_s}", s.power());
        assert!((p.power() - want_p).abs() < 1e-12, "p {} vs {want_p}", p.power());
        if ray.direction == Vec3::z() {
            // On axis the two channels are equal at every face, so the scalar
            // trace's throughput — the s/p average *at each surface* — is the
            // same number as either channel's product.
            assert!((want_s - want_p).abs() < 1e-12, "no diattenuation on axis");
            assert!(
                (scalar.throughput - want_s).abs() < 1e-12,
                "{} vs {want_s}",
                scalar.throughput
            );
            assert!((s.power() - scalar.throughput).abs() < 1e-12);
        } else {
            // Off axis the scalar trace is the product of the averages, which is
            // not the average of the products: it sits between the two channels.
            let lo = s.power().min(p.power());
            let hi = s.power().max(p.power());
            assert!(
                scalar.throughput >= lo - 1e-12 && scalar.throughput <= hi + 1e-12,
                "scalar {} not between {lo} and {hi}",
                scalar.throughput
            );
            assert!(hi - lo > 1e-4, "a tilted singlet really does diattenuate: {lo} vs {hi}");
        }
    }
    Ok(())
}

#[test]
fn a_metal_fold_mirror_at_45_degrees_reports_the_analytic_retardance() -> TestResult {
    // A plane mirror tilted 45° in a 90° fold, with aluminium behind it: the
    // accumulated matrix must carry the metal's own reflectance ratio and its
    // own phase split, `arg(r_p/r_s)`, in this crate's convention.
    let break_at = CoordinateBreak::new(Vec3::zeros(), Vec3::new(0.0, 45.0, 0.0));
    let mirror = plane_surface(0.0, true, true)?;
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    system.push(SeqSurface::new(mirror, aluminium(), 10.0).with_break(break_at));
    let resolved = system.resolve()?;
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let traced = trace_polarized(&resolved, &ray, &JonesVector::linear_45())?;
    assert_eq!(traced.steps.len(), 1);
    assert!(
        (traced.trace.records[0].incident_angle_deg - 45.0).abs() < 1e-9,
        "the fold is 45°"
    );
    // The analytic reflection of air onto aluminium at 45°.
    let (rs, rp) = reflect_amplitudes(1.0, Index::new(0.96, 6.69), 45.0_f64.to_radians().cos());
    let want_retardance = (rp.arg() - rs.arg()).abs();
    let got = traced
        .retardance()
        .unwrap_or_else(|| panic!("a metal mirror has retardance"));
    assert!(
        (got - want_retardance).abs() < 1e-9,
        "retardance {got} vs {want_retardance}"
    );
    // The diattenuation is the reflectance ratio, and the matrix's own channels
    // are the analytic amplitudes.
    let want_d = (rs.norm_sqr() - rp.norm_sqr()).abs() / (rs.norm_sqr() + rp.norm_sqr());
    assert!((traced.diattenuation().unwrap_or_default() - want_d).abs() < 1e-12);
    let jones = traced.jones().unwrap_or_else(|| panic!("a matrix"));
    assert!((jones.a.norm_sqr() - rs.norm_sqr()).abs() < 1e-12);
    assert!((jones.d.norm_sqr() - rp.norm_sqr()).abs() < 1e-12);
    assert!(
        (jones.a.arg() - rs.arg()).abs() < 1e-12,
        "the s phase is the metal's own"
    );
    assert!(
        (jones.d.arg() - rp.arg()).abs() < 1e-12,
        "the p phase is the metal's own"
    );
    // A 45° linear state comes back with the two channels' powers averaged:
    // that is the retardance turning linear into elliptical, and none of it NaN.
    assert!((traced.power() - (rs.norm_sqr() + rp.norm_sqr()) / 2.0).abs() < 1e-12);
    Ok(())
}

#[test]
fn total_internal_reflection_inside_glass_keeps_the_power_and_the_phase() -> TestResult {
    // Two faces: the ray refracts into the glass and then meets the tilted face
    // past its critical angle, where it reflects without loss but with the
    // analytic s−p phase difference. The power stays; the *phase* moved, which is
    // exactly what a scalar trace cannot see.
    let n = 1.5_f64;
    let tilt = 45.0_f64;
    let system = tir_face(n, tilt)?;
    let ray = tilted_ray(0.0)?;
    let traced = trace_polarized(&system, &ray, &s_state())?;
    assert_eq!(traced.steps.len(), 1);
    assert_eq!(traced.trace.total_internal_reflections, 1);
    assert!((traced.trace.records[0].incident_angle_deg - tilt).abs() < 1e-9);
    // cos θ₂ = iκ with κ = √(n²sin²θ − 1); r_s and r_p as the module convention
    // writes them, p̂ unflipped.
    let cos_1 = traced.trace.records[0].incident_angle_deg.to_radians().cos();
    let kappa = (n * n * (1.0 - cos_1 * cos_1) - 1.0).sqrt();
    let rs = (re(n * cos_1) - Index::new(0.0, kappa)) / (re(n * cos_1) + Index::new(0.0, kappa));
    let rp = (Index::new(0.0, n * kappa) - re(cos_1)) / (Index::new(0.0, n * kappa) + re(cos_1));
    assert!((rs.norm() - 1.0).abs() < 1e-12 && (rp.norm() - 1.0).abs() < 1e-12);
    let want = (rp.arg() - rs.arg()).abs();
    let got = traced.retardance().unwrap_or_else(|| panic!("TIR has retardance"));
    assert!((got - want).abs() < 1e-12, "retardance {got} vs {want}");
    // Nothing is lost at a TIR at all.
    assert!((traced.power() - 1.0).abs() < 1e-12, "power {}", traced.power());
    let scalar = trace::trace(&system, &ray)?;
    assert!(
        (scalar.throughput - 1.0).abs() < 1e-12,
        "the scalar trace sees no loss either"
    );
    Ok(())
}

#[test]
fn every_degenerate_angle_stays_finite() -> TestResult {
    // Normal incidence (the s/p basis is a choice), grazing, and exactly the
    // critical angle from both sides: no NaN, no infinity, a power inside
    // [0, 1] and a retardance inside [0, π].
    let n = 1.5_f64;
    let critical = (1.0 / n).asin().to_degrees();
    let mut cases: Vec<(ResolvedSystem, Ray)> = Vec::new();
    for angle in [0.0_f64, 89.999_99, 90.0, critical, critical + 1e-9, critical - 1e-9] {
        cases.push((coated_plate(n, 5.0)?, tilted_ray(angle)?));
    }
    for tilt in [critical, critical + 1e-9, critical - 1e-9, 89.999_99, 45.0] {
        cases.push((tir_face(n, tilt)?, tilted_ray(0.0)?));
    }
    for (system, ray) in cases {
        for state in [
            s_state(),
            p_state(),
            JonesVector::linear_45(),
            JonesVector::circular_right(),
        ] {
            let traced = trace_polarized(&system, &ray, &state)?;
            for (i, value) in traced.field.iter().enumerate() {
                assert!(value.re.is_finite() && value.im.is_finite(), "field[{i}] = {value:?}");
            }
            let power = traced.power();
            assert!(
                power.is_finite() && (0.0..=1.0 + 1e-12).contains(&power),
                "power {power}"
            );
            assert!(traced.prt.iter().all(|z| z.re.is_finite() && z.im.is_finite()), "PRT");
            if let Some(retardance) = traced.retardance() {
                assert!(retardance.is_finite(), "retardance {retardance}");
                assert!((0.0..=core::f64::consts::PI + 1e-12).contains(&retardance));
            }
            assert!(traced.diattenuation().unwrap_or_default().is_finite());
        }
    }
    Ok(())
}

#[test]
fn an_unpolarized_beam_through_one_face_carries_the_scalar_weight() -> TestResult {
    // One face, so "the average of the products" and "the product of the
    // averages" are the same thing and the identity is exact: an unpolarized
    // beam — the incoherent sum of two orthogonal states — gets through with
    // exactly the weight the scalar trace multiplied its ray by, while either
    // state alone does not.
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    system.push(SeqSurface::new(
        plane_surface(0.0, false, true)?.with_aperture(taffeta_core::Aperture::circular(15.0)),
        glass(1.5),
        10.0,
    ));
    let resolved = system.with_stop(0)?.resolve()?;
    let ray = tilted_ray(50.0)?;
    let s = trace_polarized(&resolved, &ray, &s_state())?;
    let p = trace_polarized(&resolved, &ray, &p_state())?;
    let scalar = trace::trace(&resolved, &ray)?;
    assert!(
        (0.5 * (s.power() + p.power()) - scalar.throughput).abs() < 1e-12,
        "{} vs {}",
        0.5 * (s.power() + p.power()),
        scalar.throughput
    );
    // 50° is far from normal: the interface really does polarize, so the average
    // is doing work rather than hiding an accident.
    assert!((s.power() - p.power()).abs() > 0.1, "s {} p {}", s.power(), p.power());
    assert!((s.scalar_power() - scalar.throughput).abs() < 1e-12);
    assert!((p.scalar_power() - scalar.throughput).abs() < 1e-12);
    // The pupil map of the same system agrees at the chief ray, and a dielectric
    // face has no retardance to report.
    let map = PolarizedPupilMap::compute(
        &resolved,
        Field::angle_y(50.0),
        LAMBDA_NM,
        PupilPattern::hexapolar(1),
        AimingMode::Paraxial,
        s_state(),
    )?;
    assert_eq!(map.used(), map.points.len());
    let chief = map.chief_power().unwrap_or_default();
    assert!((chief - s.power()).abs() < 1e-9, "chief {chief} vs {}", s.power());
    assert!(
        map.mean_retardance().abs() < 1e-9,
        "a dielectric face has no retardance"
    );
    Ok(())
}

#[test]
fn a_double_pass_through_a_quarter_wave_retarder_is_a_half_wave() -> TestResult {
    // Plate, mirror, plate again: the retarder is met twice, in the same
    // physical orientation, and the return leg doubles its quarter wave into a
    // half wave — the textbook double pass. The readout pair used to be rebuilt
    // per hit (§4 of the step report), which reversed the p̂ *name* on the return
    // leg and cancelled the two quarters to nothing; the trace now carries one
    // pair along the beam, and the two add.
    let retarder: Arc<dyn Coating> = Arc::new(FixedAmplitudes::transmitter(re(1.0), Index::new(0.0, 1.0)));
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    system.push(SeqSurface::new(coated_face(false, Arc::clone(&retarder))?, air(), 10.0));
    // An ideal mirror between two equal media: no coating, so it is the
    // non-polarizing √weight fallback of the core's amplitude rule.
    system.push(SeqSurface::new(plane_surface(0.0, true, false)?, air(), 10.0));
    system.push(SeqSurface::new(coated_face(false, retarder)?, air(), 10.0));
    let resolved = system.resolve()?;

    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let traced = trace_polarized(&resolved, &ray, &JonesVector::linear_45())?;
    assert_eq!(traced.steps.len(), 3, "two transits and the mirror");
    assert!(traced.trace.blocked.is_none());
    // The light is turned around: the third surface is met travelling −z.
    assert!((traced.trace.records[2].incoming.z + 1.0).abs() < 1e-12);
    let pi = core::f64::consts::PI;
    let retardance = traced
        .retardance()
        .unwrap_or_else(|| panic!("a half wave has a retardance"));
    assert!(
        (retardance - pi).abs() < 1e-12,
        "a double pass is a half wave, not {retardance}"
    );
    // The slow axis is the p̂ one on both transits, so the sign is the frame's
    // own: `+π`, and the magnitude is the same number.
    let signed = traced.signed_retardance().unwrap_or_default();
    assert!((signed - pi).abs() < 1e-12, "signed {signed}");
    // A lossless quarter wave twice is lossless, and a retarder is not a
    // diattenuator.
    assert!(traced.diattenuation().unwrap_or_default() < 1e-12);
    assert!((traced.power() - 1.0).abs() < 1e-12, "power {}", traced.power());
    // And the carried pair comes back to the one it started in: the fold is
    // unfolded, not left in the readout.
    let (input, output) = (
        traced.input_basis.unwrap_or_else(|| panic!("an input pair")),
        traced.output_basis.unwrap_or_else(|| panic!("an output pair")),
    );
    assert!(
        (output.0 - input.0).norm() < 1e-12 && (output.1 - input.1).norm() < 1e-12,
        "{output:?} vs {input:?}"
    );
    Ok(())
}

#[test]
fn a_folded_path_matches_its_unfolded_twin_in_retardance_and_diattenuation() -> TestResult {
    // Every fold mirror is a coating whose r_s and r_p differ in both modulus
    // and phase; unfolding the fold turns it into a transmission of the same
    // amplitudes. For an odd and for an even number of folds the two paths must
    // report the same retardance, the same diattenuation and the same power —
    // the even case is the one a per-hit readout pair gets wrong by a π of
    // basis (§4/§7 of the step report), and the odd case is where it happens to
    // agree, so both are checked.
    let (rs, rp) = (phased(0.9, 0.3), phased(0.5, 1.1));
    let per_fold = rp.arg() - rs.arg();
    let mirror: Arc<dyn Coating> = Arc::new(FixedAmplitudes::mirror(rs, rp));
    let twin: Arc<dyn Coating> = Arc::new(FixedAmplitudes::transmitter(rs, rp));
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;

    for folds in 1..=3_usize {
        let folded = trace_polarized(
            &folded_mirrors(folds, Arc::clone(&mirror))?,
            &ray,
            &JonesVector::linear_45(),
        )?;
        let unfolded = trace_polarized(
            &unfolded_twin(folds, Arc::clone(&twin))?,
            &ray,
            &JonesVector::linear_45(),
        )?;
        assert_eq!(folded.steps.len(), folds);
        assert!(folded.trace.blocked.is_none());
        for record in &folded.trace.records {
            assert!(
                (record.incident_angle_deg - 45.0).abs() < 1e-12,
                "{folds} folds: surface {} is met at {}°",
                record.index,
                record.incident_angle_deg
            );
        }
        let (got, want) = (
            folded
                .retardance()
                .unwrap_or_else(|| panic!("{folds} folds: no retardance")),
            unfolded
                .retardance()
                .unwrap_or_else(|| panic!("{folds} folds: no twin retardance")),
        );
        assert!(
            (got - want).abs() < 1e-12,
            "{folds} folds: retardance {got} vs twin {want}"
        );
        let (got_d, want_d) = (
            folded.diattenuation().unwrap_or_default(),
            unfolded.diattenuation().unwrap_or_default(),
        );
        assert!(
            (got_d - want_d).abs() < 1e-12,
            "{folds} folds: diattenuation {got_d} vs {want_d}"
        );
        assert!(
            (folded.power() - unfolded.power()).abs() < 1e-12,
            "{folds} folds: power"
        );
        // Both report the coating's own split, added once per fold: the folded
        // readout is the unfolded one, not one π away from it.
        let expected = (folds as f64 * per_fold).min(core::f64::consts::PI);
        assert!((got - expected).abs() < 1e-12, "{folds} folds: {got} vs {expected}");
        let signed = folded.signed_retardance().unwrap_or_default();
        assert!((signed - expected).abs() < 1e-12, "{folds} folds: signed {signed}");
    }
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_cost_of_a_polarized_trace_against_a_scalar_one() -> TestResult {
    // Rays per second, scalar against polarized, on the same Cooke triplet and
    // the same pupil samples: the number the step report quotes.
    use std::time::Instant;

    // The bare interface on every surface, so the two modes describe the same
    // physics and the sums below are comparable.
    let catalogue = common::catalogue();
    let mut system = presets::cooke_triplet_50mm(&catalogue)?.with_image_plane(43.5928, Some(20.0))?;
    for row in &mut system.surfaces {
        row.surface.coating = Some(Arc::new(FresnelCoating));
    }
    let system = system.resolve()?;
    let pattern = PupilPattern::hexapolar(6);
    let launcher = taffeta_seq::aiming::Launcher::new(&system, LAMBDA_NM)?.with_pupil_radius(5.0);
    let rays: Vec<Ray> = pattern
        .points()
        .iter()
        .map(|p| launcher.launch(Field::on_axis(), *p))
        .collect::<core::result::Result<Vec<_>, _>>()?;
    let rounds = 200_u32;
    let state = JonesVector::linear_45();

    let start = Instant::now();
    let mut scalar_sum = 0.0;
    for _ in 0..rounds {
        for ray in &rays {
            scalar_sum += trace::trace(&system, ray)?.throughput;
        }
    }
    let scalar = start.elapsed();

    let start = Instant::now();
    let mut polarized_sum = 0.0;
    for _ in 0..rounds {
        for ray in &rays {
            polarized_sum += trace_polarized(&system, ray, &state)?.power();
        }
    }
    let polarized = start.elapsed();

    let count = f64::from(rounds) * rays.len() as f64;
    println!(
        "seq Cooke spot: {} rays per round, {rounds} rounds\n\
         scalar    {:>8.1} ms  {:>10.0} rays/s  (Σ {scalar_sum:.6})\n\
         polarized {:>8.1} ms  {:>10.0} rays/s  (Σ {polarized_sum:.6})\n\
         ratio     {:.2}x",
        rays.len(),
        scalar.as_secs_f64() * 1e3,
        count / scalar.as_secs_f64(),
        polarized.as_secs_f64() * 1e3,
        count / polarized.as_secs_f64(),
        polarized.as_secs_f64() / scalar.as_secs_f64(),
    );
    Ok(())
}
