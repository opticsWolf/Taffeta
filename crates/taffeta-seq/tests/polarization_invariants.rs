// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The polarization invariants of `taffeta-core`, swept over every polarized
//! sequential fixture in the workspace.
//!
//! The three invariants are stated in
//! [`taffeta_core::polarization::invariants`], which also holds the checker this
//! file drives. What is checked here, per fixture, is:
//!
//! - **(a) transversality**, after every surface: the field the trace recorded
//!   in [`PolarizedTrace::fields`] is perpendicular to the direction the same
//!   step's [`SurfaceRecord`] reports, to `1e-12` relative.
//! - **(b) `S₀` is the energy**, in the sequential spelling: `|E|²` after every
//!   surface is the power the step booked for it, and the field the trace returns
//!   is the one the last step booked. A sequential system has no detector surface
//!   to deposit into, so the waveguide's detector form of (b) — deposit `S₀`
//!   against booked deposit energy — is checked there, in
//!   `crates/taffeta-waveguide/tests/polarization_invariants.rs`. (b) also comes
//!   with a second half here that only a sequential trace can check: the field
//!   the trace *recorded* is the field the chain of amplitudes it *recorded*
//!   applies to the input state, so the step table and the field agree.
//! - **(c) the scalar ledger in both states** on a system whose surfaces have no
//!   s/p power model. A `DGRATING`/`LinearGrating` order and a bare total
//!   internal reflection are the sequential cases; every Fresnel-coated surface
//!   makes (c) *not applicable*, and the fixtures that use one say so.
//!
//! Which fixture is which is stated next to each test, with the reason the
//! invariant applies or does not.

mod common;

use std::sync::Arc;

use taffeta_core::coating::{Coating, FresnelCoating};
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Diffractive, Interaction, PassThrough, Reflective, Refractive};
use taffeta_core::material::{Constant, Material, Vacuum};
use taffeta_core::phase::LinearGrating;
use taffeta_core::polarization::JonesVector;
use taffeta_core::polarization::invariants::{Checker, field_power};
use taffeta_core::snell::Side;
use taffeta_core::types::Ray;
use taffeta_core::{Aperture, CoordinateBreak, Frame, Surface, Vec3};
use taffeta_seq::aiming::Launcher;
use taffeta_seq::analysis::PupilPattern;
use taffeta_seq::field::{Field, FieldGroup};
use taffeta_seq::polarized::{PolarizedTrace, trace_polarized_recording};
use taffeta_seq::presets;
use taffeta_seq::system::{Conjugate, ResolvedSystem, SeqSurface, SequentialSystem};
use taffeta_seq::{trace, trace_polarized};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;
type Resolved = core::result::Result<ResolvedSystem, taffeta_seq::SeqError>;

/// The helium d line, the wavelength every pinned sequential number uses.
const LAMBDA_NM: f64 = 587.5618;

fn air() -> Arc<dyn Material> {
    Arc::new(Vacuum)
}

fn glass(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real("glass", n))
}

fn re(n: f64) -> Index {
    Index::new(n, 0.0)
}

/// An amplitude `mag·e^{i·phase}`.
fn phased(mag: f64, phase: f64) -> Index {
    Index::new(mag, 0.0) * Index::new(0.0, phase).exp()
}

/// A coating with its four amplitudes given outright; see `tests/polarized.rs`,
/// which uses the same fixture to compare a fold against its unfolded twin.
#[derive(Debug, Clone, Copy)]
struct FixedAmplitudes {
    rs: Index,
    rp: Index,
    ts: Index,
    tp: Index,
}

impl FixedAmplitudes {
    fn mirror(rs: Index, rp: Index) -> Self {
        Self {
            rs,
            rp,
            ts: re(0.0),
            tp: re(0.0),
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

/// A plane face at `z`, optionally reflective and optionally coated.
fn plane_surface(
    z: f64,
    reflective: bool,
    coating: Option<Arc<dyn Coating>>,
) -> core::result::Result<Surface, taffeta_core::Error> {
    let interaction: Arc<dyn Interaction> = if reflective {
        Arc::new(Reflective::default())
    } else {
        Arc::new(Refractive::default())
    };
    let mut surface =
        Surface::new(Arc::new(Conic::plane()), interaction).with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?);
    if let Some(coating) = coating {
        surface = surface.with_coating(coating);
    }
    Ok(surface)
}

/// The polarized Cooke triplet every pinned sequential number uses: the d-line
/// glass catalogue, the bare Fresnel interface on every surface.
fn cooke() -> Resolved {
    let catalogue = common::catalogue();
    let mut system = presets::cooke_triplet_50mm(&catalogue)?.with_image_plane(43.5928, Some(20.0))?;
    for row in &mut system.surfaces {
        row.surface.coating = Some(Arc::new(FresnelCoating));
    }
    system.resolve()
}

/// `count` 45° fold mirrors in a row, the folded spelling of a straight stack.
fn folded_mirrors(count: usize, coating: Arc<dyn Coating>) -> Resolved {
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    for index in 0..count {
        let tilt_deg = if index % 2 == 0 { 45.0 } else { -45.0 };
        let break_at = CoordinateBreak::new(Vec3::zeros(), Vec3::new(tilt_deg, 0.0, 0.0));
        system.push(
            SeqSurface::new(plane_surface(0.0, true, Some(Arc::clone(&coating)))?, air(), 10.0).with_break(break_at),
        );
    }
    system.resolve()
}

/// The unfolded twin of [`folded_mirrors`]: the same amplitudes applied as
/// transmissions down a straight stack.
fn unfolded_twin(count: usize, coating: Arc<dyn Coating>) -> Resolved {
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    for _ in 0..count {
        system.push(SeqSurface::new(
            plane_surface(0.0, false, Some(Arc::clone(&coating)))?,
            air(),
            10.0,
        ));
    }
    system.resolve()
}

/// One plane face inside glass, tilted by `tilt_deg`, met past the critical
/// angle: a total internal reflection with a real phase split.
fn tir_face(n: f64, tilt_deg: f64) -> Resolved {
    let break_at = CoordinateBreak::new(Vec3::zeros(), Vec3::new(0.0, tilt_deg, 0.0));
    let mut system = SequentialSystem::new(glass(n), Conjugate::Infinite);
    system.push(
        SeqSurface::new(plane_surface(0.0, false, Some(Arc::new(FresnelCoating)))?, air(), 10.0).with_break(break_at),
    );
    system.resolve()
}

/// A parallel plate of index `n`, coated on both faces.
fn coated_plate(n: f64, thickness_mm: f64) -> Resolved {
    let mut system = SequentialSystem::new(air(), Conjugate::Infinite);
    system.push(SeqSurface::new(
        plane_surface(0.0, false, Some(Arc::new(FresnelCoating)))?,
        glass(n),
        0.0,
    ));
    system.push(SeqSurface::new(
        plane_surface(thickness_mm, false, Some(Arc::new(FresnelCoating)))?,
        air(),
        10.0,
    ));
    system.resolve()
}

/// A transmission grating at `z`, the shape a `.zmx` `DGRATING` imports: a line
/// density, an order, and an efficiency table with no polarization model behind
/// it. `off_axis` tilts the ray in y so a grating vector along x makes the order
/// leave the plane of incidence (conical diffraction).
fn grating_system(order: i32) -> Resolved {
    let grating = Arc::new(LinearGrating::along_x(2.0e-3));
    let mut system = SequentialSystem::vacuum();
    let surface = Surface::new(
        Arc::new(Conic::plane()),
        Arc::new(Diffractive::ideal(
            Arc::clone(&grating) as Arc<dyn taffeta_core::PhaseProfile>,
            Side::Transmit,
            order,
        )),
    )
    .with_aperture(Aperture::circular(10.0));
    system.push(SeqSurface::new(surface, Arc::new(Vacuum), 10.0));
    // A pass-through behind it, so the order the grating produced has to survive
    // one more projection onto a transverse pair.
    system.push(SeqSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(PassThrough)),
        Arc::new(Vacuum),
        0.0,
    ));
    system.resolve()
}

/// **Invariant (a) and the sequential half of (b)**, on one recorded trace.
///
/// (a): the field after each surface, against the direction the same step's
/// record reports. A step that produced no branch has no outgoing direction, so
/// it is checked against the direction the light arrived in — the field there is
/// the incident one.
///
/// (b): `|E|²` against the power the step booked, and the field the chain of
/// recorded amplitudes rebuilds from the input state against the field the trace
/// recorded. The second is the one that says the step table is not just
/// plausible next to the field but is the operator the field went through.
fn sweep(checker: &mut Checker, name: &str, trace: &PolarizedTrace, state: &JonesVector) {
    assert_eq!(
        trace.fields.len(),
        trace.steps.len(),
        "{name}: one recorded field per step"
    );
    assert_eq!(
        trace.trace.records.len(),
        trace.steps.len(),
        "{name}: one surface record per step"
    );
    // The chain the recorded amplitudes describe, rebuilt from the input state in
    // the first hit's basis: `E ← a_s(ŝ·E)ŝ + a_p(p̂_out·E)p̂_out`.
    let mut rebuilt = trace.input_basis.map(|pair| state.to_field(&pair.0, &pair.1));
    for ((step, record), field) in trace.steps.iter().zip(&trace.trace.records).zip(&trace.fields) {
        let what = format!("{name}, surface {} ({:?})", step.surface, step.kind);
        // (a), against the direction this step left in (or arrived in, when
        // nothing left the surface).
        let direction = if step.kind.is_some() {
            record.direction
        } else {
            record.incoming
        };
        checker.transverse(&what, field, &direction);
        // (b): the field's power is the power the step booked.
        checker.deposit(&what, field, step.power_after);
        // ... and the recorded amplitudes are the operator behind that field.
        if let (Some(e), Some((s, p))) = (rebuilt.as_mut(), step.amplitudes) {
            let basis_in = taffeta_core::polarization::turning_pair(
                &taffeta_core::polarization::sp_basis_of_unit(&record.incoming, &record.normal),
                &record.direction,
            );
            let p_out = taffeta_core::polarization::p_out_of_unit(&basis_in.0, &record.direction, side_of(step));
            let x = taffeta_core::polarization::dot_real(e, &basis_in.0);
            let y = taffeta_core::polarization::dot_real(e, &basis_in.1);
            *e = taffeta_core::polarization::as_complex(&basis_in.0) * (s * x)
                + taffeta_core::polarization::as_complex(&p_out) * (p * y);
            let rebuilt_power = field_power(e);
            checker.s0(&format!("{what}, rebuilt"), rebuilt_power, step.power_after);
        }
    }
    // The trace's own exit field is the last step's.
    if let Some(last) = trace.fields.last() {
        checker.s0(&format!("{name}, the exit field"), trace.power(), field_power(last));
    }
}

/// The side a step left on, from the branch kind it recorded.
fn side_of(step: &taffeta_seq::PolarizedStep) -> Side {
    match step.kind {
        Some(taffeta_core::BranchKind::Diffracted { side, .. }) => side,
        Some(taffeta_core::BranchKind::Refracted | taffeta_core::BranchKind::Transmitted) => Side::Transmit,
        _ => Side::Reflect,
    }
}

/// **Fixture 1: the polarized Cooke triplet, on axis and at full field.**
///
/// (a) and (b) apply. (c) does **not**: every surface carries a `FresnelCoating`,
/// whose `R_s` and `R_p` differ at every hit off the axis, so the two states are
/// supposed to book different ledgers.
#[test]
fn the_cooke_carries_a_transverse_field_through_every_surface() -> TestResult {
    let system = cooke()?;
    let launcher = Launcher::new(&system, LAMBDA_NM)?.with_pupil_radius(5.0);
    let pattern = PupilPattern::hexapolar(3);
    let fields = [Field::on_axis(), Field::angle_y(-14.0), Field::angle_y(20.0)];
    let mut checker = Checker::new("the Cooke triplet");
    let mut rays = 0;
    let mut steps = 0;
    for field in fields {
        for point in pattern.points() {
            let ray = launcher.launch(field, point)?;
            for state in JonesVector::orthogonal_pair() {
                let traced = trace_polarized_recording(&system, &ray, &state)?;
                sweep(&mut checker, &format!("the Cooke at {field:?}"), &traced, &state);
                rays += 1;
                steps += traced.steps.len();
            }
        }
    }
    checker.assert_clean();
    assert!(rays > 200, "the sweep has to cover the pupil: {rays} traces");
    assert!(steps > 1000, "{steps} surfaces");
    Ok(())
}

/// **Fixture 2: the fold/TIR twins.** A chain of 45° fold mirrors carrying a
/// coating with an s/p phase split, the unfolded twin of the same chain, and a
/// bare total internal reflection inside glass.
///
/// (a) and (b) apply to all three — the fold is what the two-pair transport is
/// for, and a π of basis rather than of light would show up as a retardance, not
/// as a longitudinal field, so the transversality of a *folded* chain is the
/// interesting case. (c) does not apply to the coated chains (their coating has
/// an s/p power split by construction) and does apply to the bare TIR face, which
/// is checked in `a_bare_total_internal_reflection_books_the_scalar_ledger`.
#[test]
fn the_fold_and_tir_twins_stay_transverse() -> TestResult {
    let coating: Arc<dyn Coating> = Arc::new(FixedAmplitudes::mirror(phased(0.98, 0.4), phased(0.97, -0.9)));
    let mut checker = Checker::new("the fold/TIR twins");
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    for folds in 1..=3 {
        for traced in [
            trace_polarized_recording(
                &folded_mirrors(folds, Arc::clone(&coating))?,
                &ray,
                &JonesVector::linear_45(),
            )?,
            trace_polarized_recording(
                &unfolded_twin(folds, Arc::clone(&coating))?,
                &ray,
                &JonesVector::linear_45(),
            )?,
        ] {
            sweep(
                &mut checker,
                &format!("{folds} folds"),
                &traced,
                &JonesVector::linear_45(),
            );
        }
    }
    // A tilted ray through the bare TIR face, both states: the phase split of a
    // total internal reflection is real physics and the power is not split.
    for tilt in [42.0, 50.0, 70.0] {
        let system = tir_face(1.8, tilt)?;
        for state in JonesVector::orthogonal_pair() {
            let traced = trace_polarized_recording(&system, &ray, &state)?;
            sweep(&mut checker, &format!("the TIR face at {tilt}°"), &traced, &state);
        }
    }
    checker.assert_clean();
    Ok(())
}

/// **Fixture 3: the coated pipes and plates**, i.e. a refracting chain with a
/// coating on both faces, met at a range of tilts including the near-critical
/// band where the amplitudes are complex and the p channel's phase runs.
///
/// (a) and (b) apply; (c) does not (a Fresnel face off the axis is exactly the s/p
/// power model (c) excludes).
#[test]
fn the_coated_plates_stay_transverse_at_every_tilt() -> TestResult {
    let mut checker = Checker::new("the coated plates");
    for angle_deg in [-60.0_f64, -30.0, -5.0, 0.0, 12.0, 45.0, 70.0] {
        let theta = angle_deg.to_radians();
        let ray = Ray::new(
            Vec3::new(0.0, 0.0, -5.0),
            Vec3::new(theta.sin(), 0.0, theta.cos()),
            LAMBDA_NM,
            1.0,
        )?;
        for system in [coated_plate(1.52, 4.0)?, coated_plate(1.8, 2.0)?] {
            for state in JonesVector::orthogonal_pair() {
                let traced = trace_polarized_recording(&system, &ray, &state)?;
                sweep(&mut checker, &format!("a plate at {angle_deg}°"), &traced, &state);
            }
        }
    }
    checker.assert_clean();
    Ok(())
}

/// **Fixture 4: a diffraction order that leaves the plane of incidence**, which
/// is the F review's defect (`milestone-2-report.md` §14) in its sequential
/// form, over a fan of skew rays and three orders.
///
/// (a) and (b) apply. (c) applies too: a grating's efficiency has no s/p power
/// model, so both states must book the scalar ledger — see
/// `a_grating_books_the_scalar_ledger_in_both_states`, which asserts that per
/// ray.
#[test]
fn a_conical_grating_order_stays_transverse() -> TestResult {
    let mut checker = Checker::new("the flat transmission grating");
    let mut conical = 0;
    for order in [0_i32, 1, -1] {
        let system = grating_system(order)?;
        for y in [-0.6_f64, -0.2, 0.0, 0.2, 0.6] {
            let direction = Vec3::new(0.0, y, (1.0 - y * y).sqrt());
            let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), direction, LAMBDA_NM, 1.0)?;
            for state in JonesVector::orthogonal_pair() {
                let traced = trace_polarized_recording(&system, &ray, &state)?;
                let what = format!("order {order} at y = {y}");
                everywhere_every_step(&mut checker, &what, &traced, &state);
                let leaves_plane = traced
                    .trace
                    .records
                    .first()
                    .is_some_and(|r| r.direction.x.abs() > 0.01 && r.direction.y.abs() > 0.01);
                conical += usize::from(leaves_plane);
            }
        }
    }
    checker.assert_clean();
    assert!(conical >= 6, "a conical order has to be in the sweep: {conical}");
    Ok(())
}

/// [`sweep`] plus (c) for a fixture that has to book the scalar ledger.
fn everywhere_every_step(checker: &mut Checker, name: &str, trace: &PolarizedTrace, state: &JonesVector) {
    sweep(checker, name, trace, state);
    // (c): the two orthogonal states each book the scalar ledger, per ray. A
    // sequential ray's ledger is one throughput — the product of the branch
    // weights — so the deposit is the field's power against it.
    let scalar = trace.scalar_power();
    let power = trace.power();
    checker.ledger(
        name,
        &[("throughput", power)],
        &[("throughput", scalar)],
        trace.power_in(),
    );
}

/// **Invariant (c) on the two sequential scenes that have no s/p power model.**
///
/// A grating order and a bare total internal reflection both split power equally
/// between the two channels — the order's efficiency is a power with no
/// polarization behind it, and at a lossless TIR `|r_s| = |r_p| = 1` — so each
/// orthogonal input state must deliver exactly the scalar throughput, per ray.
#[test]
fn a_grating_and_a_tir_book_the_scalar_ledger_in_both_states() -> TestResult {
    let mut checker = Checker::new("the scalar-ledger scenes");
    // The grating: five skew rays, three orders, two states.
    for order in [0_i32, 1, -1] {
        let system = grating_system(order)?;
        for y in [-0.6_f64, -0.2, 0.0, 0.2, 0.6] {
            let direction = Vec3::new(0.0, y, (1.0 - y * y).sqrt());
            let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), direction, LAMBDA_NM, 1.0)?;
            let scalar = trace::trace(&system, &ray)?;
            for state in JonesVector::orthogonal_pair() {
                let traced = trace_polarized(&system, &ray, &state)?;
                let what = format!("the grating, order {order} at y = {y}, {state:?}");
                checker.ledger(
                    &what,
                    &[("delivered", traced.power() / traced.power_in())],
                    &[("delivered", scalar.throughput)],
                    1.0,
                );
            }
        }
    }
    // The TIR face: a bare interface inside glass, both states, five tilts.
    let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    for tilt in [42.0, 45.0, 50.0, 60.0, 75.0] {
        let system = tir_face(1.8, tilt)?;
        let scalar = trace::trace(&system, &ray)?;
        for state in JonesVector::orthogonal_pair() {
            let traced = trace_polarized(&system, &ray, &state)?;
            checker.ledger(
                &format!("the TIR face at {tilt}°"),
                &[("delivered", traced.power() / traced.power_in())],
                &[("delivered", scalar.throughput)],
                1.0,
            );
        }
    }
    checker.assert_clean();
    Ok(())
}

/// The whole pupil of a fan of fields through the singlet of `presets`, which is
/// the fixture with both steep and grazing hits on curved surfaces — the case a
/// planar fixture cannot reach: a spherical surface's normal is not an axis, so
/// `(ŝ, p̂)` is built from two arbitrary-looking vectors at every hit.
///
/// (a) and (b) apply; (c) does not.
#[test]
fn the_singlet_stays_transverse_across_the_pupil() -> TestResult {
    let catalogue = common::catalogue();
    let mut system = presets::plano_convex(&catalogue, 51.68, 12.5, 4.0, "N-BK7", 95.0)?;
    for row in &mut system.surfaces {
        row.surface.coating = Some(Arc::new(FresnelCoating));
    }
    let system = system.resolve()?;
    let launcher = Launcher::new(&system, LAMBDA_NM)?.with_pupil_radius(4.0);
    let mut checker = Checker::new("the plano-convex singlet");
    let mut traces = 0;
    for field in FieldGroup::fan(12.0, 5).fields().to_vec() {
        for point in PupilPattern::hexapolar(2).points() {
            let ray = launcher.launch(field, point)?;
            for state in JonesVector::orthogonal_pair() {
                let traced = trace_polarized_recording(&system, &ray, &state)?;
                sweep(&mut checker, "the singlet", &traced, &state);
                traces += 1;
            }
        }
    }
    checker.assert_clean();
    assert!(traces >= 90, "{traces} traces");
    Ok(())
}
