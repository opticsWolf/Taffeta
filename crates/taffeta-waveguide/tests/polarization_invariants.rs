// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! The polarization invariants of `taffeta-core`, swept over every polarized
//! waveguide fixture in the workspace.
//!
//! The three invariants are stated in
//! [`taffeta_core::polarization::invariants`], which holds the checker this file
//! drives. Per fixture:
//!
//! - **(a) transversality**, after every branch the trace followed: the field a
//!   recorded [`PathStep`] carries is perpendicular to the direction the same
//!   step left in, to `1e-12` relative. Recording is what makes this checkable
//!   from outside — [`TraceConfig::recording`] keeps each step's field — and it
//!   is off by default, so the check costs the tracer nothing.
//! - **(b) `S₀` is the energy**: every [`DetectorHit`]'s field power equals the
//!   energy the ledger booked for that deposit, and so does the `S₀` the hit
//!   reports in its Stokes vector.
//! - **(c) the scalar ledger in both states**, on the fixtures whose surfaces
//!   have no s/p *power* model: the expansion plate (gratings plus bare TIR plus
//!   an absorbing detector) and the F3 expander (the same plus a fold grating).
//!   Each of the two orthogonal input states must book exactly what the scalar
//!   trace books, bucket by bucket, per ray. This is the invariant the F review's
//!   diffraction-order defect broke (`docs/milestone-2-report.md` §14).
//!
//! The coated pipes and the fold/TIR twins are the fixtures where (c) does *not*
//! apply — their coatings split power between the channels by construction — and
//! the tests that use them say so.

mod support;

use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass, table};

use taffeta_core::coating::Coating;
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, OrderEfficiency, Refractive, TableEfficiency};
use taffeta_core::polarization::JonesVector;
use taffeta_core::polarization::invariants::{Bucket, Checker, field_power};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    EdgeWalls, Error, Face, GradedEfficiency, GratingSpec, LinearRamp, Plate, PupilGrid, Scene, SceneSurface,
    SlabBuilder, SourceGrid, TraceConfig, TraceMode, Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// **Invariants (a) and (b) over one polarized trace.**
///
/// (a): every recorded step's field against the direction that step left in.
/// (b): every detector hit's `|E|²` and Stokes `S₀` against the energy the
/// ledger booked for that deposit.
fn sweep(checker: &mut Checker, name: &str, result: &taffeta_waveguide::PolarizedTraceResult) {
    for (index, record) in result.trace.paths.iter().enumerate() {
        for (step, path_step) in record.steps.iter().enumerate() {
            let Some(field) = &path_step.field else {
                panic!("{name}: path {index} step {step} recorded no field in a polarized trace");
            };
            checker.transverse(
                &format!("{name}, path {index} step {step} on surface {}", path_step.surface),
                field,
                &path_step.direction,
            );
            // A step booked an energy; the field it carries is that energy.
            checker.deposit(
                &format!("{name}, path {index} step {step} on surface {}", path_step.surface),
                field,
                path_step.energy,
            );
        }
    }
    for (index, hit) in result.trace.detector_hits.iter().enumerate() {
        let Some(field) = &hit.field else {
            panic!("{name}: detector hit {index} carries no field in a polarized trace");
        };
        let what = format!("{name}, detector hit {index} on surface {}", hit.surface);
        checker.deposit(&what, field, hit.energy);
        if let Some(stokes) = hit.stokes {
            checker.s0(&format!("{what}, the Stokes S0"), stokes.s0, hit.energy);
        }
    }
}

/// The five buckets of a waveguide ledger, under their own names.
fn ledger(result: &taffeta_waveguide::TraceResult) -> Vec<Bucket<'static>> {
    vec![
        ("delivered", result.delivered),
        ("absorbed", result.absorbed),
        ("edge", result.edge),
        ("cutoff", result.cutoff),
        ("escaped", result.escaped),
    ]
}

/// **(c)**: each orthogonal state books the scalar ledger, per ray.
fn sweep_ledger(
    checker: &mut Checker,
    name: &str,
    scalar: &[taffeta_waveguide::TraceResult],
    state: &[taffeta_waveguide::PolarizedTraceResult],
) {
    assert_eq!(scalar.len(), state.len(), "{name}: one result per ray");
    for (index, (scalar, state)) in scalar.iter().zip(state).enumerate() {
        checker.ledger(
            &format!("{name}, ray {index}"),
            &ledger(&state.trace),
            &ledger(scalar),
            scalar.input.abs(),
        );
    }
}

/// A glass slab with no gratings at all: every face met from inside is a total
/// internal reflection, and the rim is open so the guided beam leaves through
/// the edge.
fn pipe(n: f64, thickness: f64, half_width: f64) -> core::result::Result<Plate, Error> {
    SlabBuilder::new(n_glass(n), air(), thickness)?
        .size(half_width, 5.0)?
        .walls(EdgeWalls::open())
        .build()
}

/// The same slab with a detector across the far end, so the trace has a deposit
/// to check (b) on.
fn pipe_with_detector(n: f64) -> core::result::Result<(Plate, usize), Error> {
    let mut plate = pipe(n, 1.0, 20.5)?;
    let detector = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                // Ry(90°) puts the plane's local +z along global +x: the far end.
                .with_frame(Frame::from_tilts_deg(Vec3::new(20.5, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(5.0, 5.0)),
            air(),
            air(),
        )
        .detector()
        .named("far_end"),
    );
    Ok((plate, detector))
}

/// An amplitude `mag·e^{i·phase}`.
fn phased(mag: f64, phase: f64) -> Index {
    Index::new(mag, 0.0) * Index::new(0.0, phase).exp()
}

/// A coating with its four amplitudes given outright — the "this interface
/// applies this 2×2" fixture the folded-path comparison needs.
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
            ts: Index::new(0.0, 0.0),
            tp: Index::new(0.0, 0.0),
        }
    }

    fn transmitter(ts: Index, tp: Index) -> Self {
        Self {
            rs: Index::new(0.0, 0.0),
            rp: Index::new(0.0, 0.0),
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
            cos_t: Index::new(1.0, 0.0),
        })
    }
}

/// The slab of [`pipe`] with both faces carrying `coating`.
fn coated_pipe(
    n: f64,
    thickness: f64,
    half_width: f64,
    coating: Arc<dyn Coating>,
) -> core::result::Result<Plate, Error> {
    SlabBuilder::new(n_glass(n), air(), thickness)?
        .size(half_width, 5.0)?
        .walls(EdgeWalls::open())
        .coat_faces(coating)
        .build()
}

/// `count` parallel faces normal to the axis, each transmitting with `coating`'s
/// amplitudes: the straight path a chain of reflections unfolds to.
fn unfolded_twin(count: usize, coating: Arc<dyn Coating>) -> core::result::Result<Scene, Error> {
    let mut scene = Scene::new();
    for index in 0..count {
        let z = 10.0 * index as f64;
        let face = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_coating(Arc::clone(&coating))
            .with_aperture(Aperture::circular(20.0))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?);
        scene.push(SceneSurface::new(face, air(), air()));
    }
    Ok(scene)
}

/// Recording on, everything else at the defaults, so (a) can see every step.
fn recording() -> TraceConfig {
    TraceConfig::deterministic().recording(4096)
}

/// **Fixture 1: the expansion plate** — the in-coupler and out-coupler gratings
/// on one slab, the eye 5 mm above it.
///
/// (a) and (b) apply, and (c) applies in its strongest form: the plate's only
/// surfaces are gratings (no polarization model), bare faces met by total
/// internal reflection (where `|r_s| = |r_p| = 1`), the open rim and an absorbing
/// detector — nothing on it can tell s from p in power, so each state must book
/// the scalar ledger. That is the fixture the §14 defect lost 60 % of one state
/// on.
#[test]
fn the_expansion_plate_keeps_every_invariant() -> TestResult {
    let (plate, _eye) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(1.0, 1.0, 3, 3)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|ray| ray.ray).collect();

    let config = recording();
    let tracer = Tracer::new(&plate.scene, &config);
    let scalar = tracer.trace(&rays)?;
    let mut checker = Checker::new("the expansion plate");
    let mut hit_count = 0;
    for state in JonesVector::orthogonal_pair() {
        let traced = tracer.trace_polarized(&rays, &state)?;
        for (index, result) in traced.iter().enumerate() {
            sweep(&mut checker, &format!("the expansion plate, ray {index}"), result);
            hit_count += result.trace.detector_hits.len();
        }
        sweep_ledger(
            &mut checker,
            &format!("the expansion plate, {state:?}"),
            &scalar,
            &traced,
        );
    }
    checker.assert_clean();
    assert!(hit_count > 20, "the sweep has to see deposits: {hit_count}");
    Ok(())
}

/// **Fixture 2: the light pipe** — a bare slab, no gratings, no coating, light
/// launched above the critical angle so every face hit is a total internal
/// reflection and the beam leaves through the far end onto a detector.
///
/// (a) and (b) apply. (c) applies: a lossless TIR has `|r_s| = |r_p| = 1`, so the
/// pipe cannot tell the states apart in power, and both must book the scalar
/// ledger.
///
/// The launch is above the critical angle on purpose. Below it the face is a
/// *transmitting* bare interface, whose `T_s` and `T_p` differ: the two states
/// then explore different trees (a real s/p power model, so (c) is not
/// applicable), and the two ledgers only agree to the round-off of a branching
/// tree — about 1e-10 on a 30-interaction path, a hundred times the invariant's
/// tolerance.
#[test]
fn the_light_pipe_keeps_every_invariant() -> TestResult {
    for (n, sines) in [(1.5_f64, [0.8_f64, 0.95]), (1.8, [0.7, 0.9])] {
        let (plate, _detector) = pipe_with_detector(n)?;
        let config = recording();
        let tracer = Tracer::new(&plate.scene, &config);
        let rays: Vec<Ray> = sines
            .iter()
            .map(|sin| {
                Ray::new(
                    Vec3::new(0.0, 0.0, 0.5),
                    Vec3::new(*sin, 0.0, (1.0 - sin * sin).sqrt()),
                    LAMBDA_NM,
                    1.0,
                )
                .expect("the ray")
            })
            .collect();
        let scalar = tracer.trace(&rays)?;
        let mut checker = Checker::new("the light pipe");
        for state in JonesVector::orthogonal_pair() {
            let traced = tracer.trace_polarized(&rays, &state)?;
            for (index, result) in traced.iter().enumerate() {
                sweep(&mut checker, &format!("the light pipe at n = {n}, ray {index}"), result);
            }
            sweep_ledger(&mut checker, &format!("the light pipe at n = {n}"), &scalar, &traced);
        }
        checker.assert_clean();
        assert!(
            scalar.iter().all(|r| r.delivered > 0.5),
            "the pipe has to deliver, or the sweep is checking an empty ledger"
        );
    }
    Ok(())
}

/// **Fixture 3: the coated pipes and the fold/TIR twins** — a slab whose faces
/// carry a coating with an s/p *power* split, and the straight chain the two
/// faces unfold to.
///
/// (a) and (b) apply, and they are the interesting case here: a coated pipe is a
/// chain of reflections whose carried pair the transport has to keep, and a
/// pair rebuilt per hit instead of carried flips by π per even bounce — a π of
/// basis, not of light, which (a) does not see but the retardance comparison in
/// `tests/polarized.rs` does. (c) does **not** apply: the coating splits power
/// between the channels on purpose, so the two states are supposed to differ.
#[test]
fn the_coated_pipes_and_their_unfolded_twins_stay_transverse() -> TestResult {
    let coating: Arc<dyn Coating> = Arc::new(FixedAmplitudes::mirror(phased(0.98, 0.4), phased(0.97, -0.9)));
    let config = recording();
    let mut checker = Checker::new("the coated pipes");
    for bounces in 1..=4 {
        let plate = coated_pipe(1.8, 1.0, 3.0, Arc::clone(&coating))?;
        let tracer = Tracer::new(&plate.scene, &config);
        // A ray steep enough to bounce `bounces` times before the rim.
        let sin = 0.85_f64;
        let ray = Ray::new(
            Vec3::new(-2.9, 0.0, 0.5),
            Vec3::new(sin, 0.0, (1.0 - sin * sin).sqrt()),
            LAMBDA_NM,
            1.0,
        )?;
        for state in JonesVector::orthogonal_pair() {
            let traced = tracer.trace_polarized(std::slice::from_ref(&ray), &state)?;
            for result in &traced {
                sweep(&mut checker, &format!("a coated pipe at {bounces}"), result);
            }
        }
        // The unfolded twin: the same amplitudes as transmissions down a straight
        // stack, met on axis.
        let scene = unfolded_twin(
            bounces,
            Arc::new(FixedAmplitudes::transmitter(phased(0.98, 0.4), phased(0.97, -0.9))),
        )?;
        let tracer = Tracer::new(&scene, &config);
        let ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
        for state in JonesVector::orthogonal_pair() {
            let traced = tracer.trace_polarized(std::slice::from_ref(&ray), &state)?;
            for result in &traced {
                sweep(&mut checker, &format!("its unfolded twin at {bounces}"), result);
            }
        }
    }
    checker.assert_clean();
    Ok(())
}

// The F3 expander's constants, copied from `tests/roulette_expander.rs` so this
// sweep does not depend on that file's internals: a 1.0 mm, n = 1.8 plate with an
// in-coupler, a fold grating that turns the guided beam two ways and an
// out-coupler that both delivers and keeps a ghost order.
const F3_N: f64 = 1.8;
const F3_THICKNESS: f64 = 1.0;
const F3_HALF_WIDTH: f64 = 45.0;
const F3_HALF_HEIGHT: f64 = 15.0;
const F3_IN_X: f64 = -42.0;
const F3_PERIOD_IN_MM: f64 = 380e-6;
const F3_PERIOD_FOLD_MM: f64 = 665e-6;
const F3_FOLD_ETA: f64 = 0.005;
const F3_FOLD_FROM: f64 = -41.0;
const F3_FOLD_TO: f64 = -22.0;
const F3_OUT_FROM: f64 = -21.0;
const F3_OUT_TO: f64 = 42.0;
const F3_ETA_NEAR: f64 = 0.08;
const F3_ETA_FAR: f64 = 0.02;
const F3_GHOST: f64 = 0.02;

/// **Fixture 4: the F3 expander** — the 2-D fold-grating plate whose tree
/// multiplies at every grating hit.
///
/// (a) and (b) apply. (c) applies: the plate is gratings, bare TIR and an
/// absorbing eye, exactly as the expansion plate is, so both states must book
/// the scalar ledger — this is where the §14 defect showed up as a 1.4e-4 error
/// of the Stokes map.
///
/// The tree is cut down here rather than traced to the plate's own benches: the
/// invariant is about a branch's field, not about how many branches there are, so
/// a small pupil with a finite cutoff exercises every shape of hit the full run
/// does. The cutoff is applied to both modes, so the two runs follow the same
/// branches.
#[test]
fn the_f3_expander_keeps_every_invariant() -> TestResult {
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 3.0).decentered(F3_IN_X, 0.0),
        F3_PERIOD_IN_MM,
        0.0,
        vec![(1, 1.0)],
    )?;
    let fold = GratingSpec::with_table(
        Aperture::rectangular((F3_FOLD_TO - F3_FOLD_FROM) / 2.0, F3_HALF_HEIGHT)
            .decentered((F3_FOLD_TO + F3_FOLD_FROM) / 2.0, 0.0),
        F3_PERIOD_FOLD_MM,
        core::f64::consts::FRAC_PI_2,
        vec![(1, F3_FOLD_ETA), (-1, F3_FOLD_ETA)],
    )?;
    let base: Arc<dyn OrderEfficiency> = Arc::new(TableEfficiency {
        orders: vec![(-1, 1.0), (-2, F3_GHOST)],
    });
    let grade = Arc::new(LinearRamp::new((F3_OUT_FROM, F3_ETA_NEAR), (F3_OUT_TO, F3_ETA_FAR))?);
    let out_coupler = GratingSpec::new(
        Aperture::rectangular((F3_OUT_TO - F3_OUT_FROM) / 2.0, F3_HALF_HEIGHT)
            .decentered((F3_OUT_TO + F3_OUT_FROM) / 2.0, 0.0),
        F3_PERIOD_IN_MM,
        0.0,
        vec![-1, -2],
        Arc::new(GradedEfficiency::scaling(grade, -1, base)),
    )?;
    let mut plate = SlabBuilder::new(n_glass(F3_N), air(), F3_THICKNESS)?
        .size(F3_HALF_WIDTH, F3_HALF_HEIGHT)?
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, fold)
        .region(Face::Top, out_coupler)
        .walls(EdgeWalls::absorbing())
        .build()?;
    let eye = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
                .with_aperture(
                    Aperture::rectangular((F3_OUT_TO - F3_OUT_FROM) / 2.0, F3_HALF_HEIGHT)
                        .decentered((F3_OUT_TO + F3_OUT_FROM) / 2.0, 0.0),
                ),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    assert!(eye > 0, "the eye is a scene surface");
    let source = SourceGrid::new(Vec3::new(F3_IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.2, 0.2, 2, 1)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|ray| ray.ray).collect();

    let config = TraceConfig {
        energy_cutoff: 1e-6,
        max_depth: 40,
        ..TraceConfig::deterministic().recording(4096)
    };
    let tracer = Tracer::new(&plate.scene, &config);
    let scalar = tracer.trace(&rays)?;
    let mut checker = Checker::new("the F3 expander");
    let mut hits = 0;
    for state in JonesVector::orthogonal_pair() {
        let traced = tracer.trace_polarized(&rays, &state)?;
        for (index, result) in traced.iter().enumerate() {
            sweep(&mut checker, &format!("the F3 expander, ray {index}"), result);
            hits += result.trace.detector_hits.len();
        }
        sweep_ledger(&mut checker, &format!("the F3 expander, {state:?}"), &scalar, &traced);
    }
    checker.assert_clean();
    assert!(hits > 20, "the sweep has to see deposits: {hits}");
    Ok(())
}

/// **The checker itself, on the fixture the F review's defect was found on.**
///
/// The expansion plate's in-coupler diffracts at normal incidence, where the
/// hit's own `ŝ` is only the fallback axis and is not transverse to the order it
/// produces. A trace written in that pair loses the longitudinal part at the next
/// projection and books it as `absorbed`, which is precisely a (c) violation, and
/// a pair that is not transverse is precisely an (a) violation. Both halves of
/// the sweep above fail on the pre-fix tree; this one states the failure that the
/// budgets are about, so a later regression names the invariant instead of a
/// number.
#[test]
fn a_state_whose_power_is_lost_shows_up_as_a_ledger_violation() -> TestResult {
    // Not a trace check: a checker check. A ledger that lost 60 % of one state —
    // the size the defect cost — must be a violation, and a ledger that did not
    // must not be.
    let mut checker = Checker::new("the expansion plate");
    let scalar: Vec<Bucket<'static>> = vec![("delivered", 0.76), ("absorbed", 0.0), ("edge", 0.24)];
    checker.ledger("a faithful state", &scalar, &scalar, 1.0);
    assert!(checker.is_clean());
    let damaged: Vec<Bucket<'static>> = vec![("delivered", 0.30), ("absorbed", 0.46), ("edge", 0.24)];
    assert!(!checker.ledger("the defect", &damaged, &scalar, 1.0));
    assert_eq!(checker.violations().len(), 2, "the deposit and the loss both moved");
    // The field power is reported the way the sweep asks for it.
    let field = taffeta_core::polarization::as_complex(&Vec3::x()) * Index::new(0.5, 0.0);
    assert!((field_power(&field) - 0.25).abs() < 1e-15);
    Ok(())
}

/// The roulette mode is a different loop over the same `Handed::of`, so its
/// carried fields get the same two checks — a draw that renormalizes a chosen
/// branch's field must keep it transverse to the branch's own ray.
#[test]
fn a_polarized_draw_keeps_its_fields_transverse() -> TestResult {
    let (plate, eye) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?.with_pupil(PupilGrid::square(1.0, 1.0, 2, 2)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|ray| ray.ray).collect();
    let config = TraceConfig {
        mode: TraceMode::RussianRoulette,
        eyebox: Some(eye),
        ..recording()
    };
    let tracer = Tracer::new(&plate.scene, &config);
    let mut checker = Checker::new("the expansion plate, drawn");
    let mut deposits = 0;
    for state in JonesVector::orthogonal_pair() {
        let traced = tracer.trace_polarized(&rays, &state)?;
        for (index, result) in traced.iter().enumerate() {
            sweep(&mut checker, &format!("the draw, ray {index}"), result);
            deposits += result.trace.detector_hits.len();
        }
    }
    checker.assert_clean();
    assert!(deposits > 0, "the draw has to deliver something");
    Ok(())
}
