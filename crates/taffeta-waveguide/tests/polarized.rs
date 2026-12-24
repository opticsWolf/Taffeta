// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! Polarized waveguide tracing: the TIR phase, the energy ledger, the Stokes side
//! of the eyebox.
//!
//! The TIR expectation is analytic and written out here: a ray bouncing between
//! the two faces of an uncoated slab meets each of them at the same angle, so the
//! s−p phase difference per bounce is one Fresnel number and `N` bounces
//! accumulate `N` times it. The ledger checks compare the polarized mode with
//! itself and, at a single splitting surface, with the scalar mode.

mod support;

use std::sync::Arc;

use support::fingerprint::Fingerprint;
use support::{LAMBDA_NM, air, n_glass, table};

use taffeta_core::coating::Coating;
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::polarization::{ComplexField, JonesMatrix, JonesVector, dot_real, sp_basis};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    EdgeWalls, Error, Eyebox, Plate, PolarizedTraceResult, Scene, SceneSurface, SlabBuilder, SourceGrid, TraceConfig,
    Tracer,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// An uncoated slab with no gratings at all: every face met from inside is a TIR,
/// exactly as in `tests/light_pipe.rs`.
fn pipe(n: f64, thickness: f64, half_width: f64) -> core::result::Result<Plate, Error> {
    SlabBuilder::new(n_glass(n), air(), thickness)?
        .size(half_width, 5.0)?
        .walls(EdgeWalls::open())
        .build()
}

/// The analytic s−p phase difference of one total internal reflection, in this
/// crate's convention (`p̂` does not flip on reflection).
///
/// With `cos θ₂ = iκ`, `κ = √(n₁²sin²θ₁/n₂² − 1)`:
/// `r_s = (n₁cosθ₁ − i n₂κ)/(n₁cosθ₁ + i n₂κ)` and
/// `r_p = (i n₁κ − n₂cosθ₁)/(i n₁κ + n₂cosθ₁)`.
fn tir_phase_difference(n1: f64, n2: f64, cos_1: f64) -> f64 {
    let sin_1 = (1.0 - cos_1 * cos_1).max(0.0).sqrt();
    let kappa = (n1 * n1 * sin_1 * sin_1 / (n2 * n2) - 1.0).sqrt();
    let c1 = cos_1;
    let rs = Index::new(n1 * c1, -n2 * kappa) / Index::new(n1 * c1, n2 * kappa);
    let rp = Index::new(-n2 * c1, n1 * kappa) / Index::new(n2 * c1, n1 * kappa);
    assert!((rs.norm() - 1.0).abs() < 1e-12 && (rp.norm() - 1.0).abs() < 1e-12);
    rp.arg() - rs.arg()
}

/// `φ` folded into `[0, π]`, which is the range a retardance is reported in.
fn fold_retardance(phase: f64) -> f64 {
    let folded = phase.abs().rem_euclid(core::f64::consts::TAU);
    if folded > core::f64::consts::PI {
        core::f64::consts::TAU - folded
    } else {
        folded
    }
}

#[test]
fn a_slab_accumulates_the_tir_phase_once_per_bounce() -> TestResult {
    // 0.8/0.6 is 53.13° inside the glass, well past the 41.8° critical angle, so
    // every face hit is a TIR at the same angle: nothing is lost, and the only
    // thing that moves is the phase between the two channels — one Fresnel number
    // per bounce, `N` times over `N` bounces.
    let n = 1.5_f64;
    let thickness = 1.0;
    let (sin, cos) = (0.8_f64, 0.6_f64);
    let delta = tir_phase_difference(n, 1.0, cos);
    let config = TraceConfig::deterministic();
    // Half-widths that give 1, 2, 3, ... face hits, from the geometry alone.
    for half_width in [1.5_f64, 3.0, 4.0, 5.5, 7.0, 8.5, 20.5] {
        let plate = pipe(n, thickness, half_width)?;
        let ray = Ray::new(
            Vec3::new(0.0, 0.0, thickness / 2.0),
            Vec3::new(sin, 0.0, cos),
            LAMBDA_NM,
            1.0,
        )?;
        let traced =
            Tracer::new(&plate.scene, &config).trace_one_polarized(&ray, &JonesVector::orthogonal_pair()[0], 1)?;
        let bounces = traced.trace.tir_count as usize;
        let (hits, _exit) = support::light_pipe(thickness, half_width, thickness / 2.0, sin, cos);
        assert_eq!(bounces, hits.len(), "one TIR per face hit at {half_width} mm");
        assert!(bounces >= 1);
        // Nothing is lost at a TIR, however many of them there are.
        assert!(
            (traced.power() - 1.0).abs() < 1e-12,
            "{bounces}: power {}",
            traced.power()
        );
        assert!(traced.closes(1e-12), "{bounces}: {:?}", traced.trace);
        assert!(traced.field.iter().all(|z| z.re.is_finite() && z.im.is_finite()));
        // The accumulated phase. `N` identical bounces add `N` times the
        // analytic s−p difference, and nothing else. Before the readout pair was
        // carried along the beam the projection picked up one π of *basis* per
        // even bounce — a pair rebuilt from the last hit's own names comes back
        // with its p̂ axis reversed after an even number of reflections. That was
        // the pair's turnaround, not the light's, and `BeamFrame` removed it.
        let want = fold_retardance(bounces as f64 * delta);
        let got = traced
            .retardance()
            .unwrap_or_else(|| panic!("{bounces}: no retardance"));
        assert!(
            (got - want).abs() < 1e-9,
            "{bounces} bounces: retardance {got} vs {want} (δ = {delta})"
        );
        if bounces == 1 {
            // The per-bounce number itself, straight from the analytic formula.
            assert!((got - delta.abs()).abs() < 1e-12, "one bounce: {got} vs {delta}");
            assert!(
                (traced.diattenuation().unwrap_or_default()).abs() < 1e-9,
                "a TIR is not a diattenuator"
            );
        }
    }
    Ok(())
}

/// An amplitude `mag·e^{i·phase}`: the phases of a coating stack, written out.
fn phased(mag: f64, phase: f64) -> Index {
    Index::new(mag, 0.0) * Index::new(0.0, phase).exp()
}

/// A coating with its four amplitudes given outright — the "this interface
/// applies this 2×2" fixture a folded-path comparison needs, since a bare
/// interface splits phases only through an absorbing exit medium or a TIR at one
/// fixed angle.
///
/// Its response is the modulus squared of each amplitude, which is the pairing
/// [`Coating::amplitudes`] promises.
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
            ts: Index::new(0.0, 0.0),
            tp: Index::new(0.0, 0.0),
        }
    }

    /// A transmitting interface with `t_s`, `t_p` — what unfolding a reflection
    /// turns it into.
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

/// The slab of [`pipe`], with both faces carrying `coating`.
///
/// The faces stay `Refractive`: a ray inside meets them past the critical angle,
/// so each hit is a total internal reflection and each one applies the coating's
/// amplitudes — a fold with a known 2×2, which is what the unfolded comparison
/// below needs.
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
/// amplitudes: the straight path a chain of `count` reflections unfolds to.
fn unfolded_twin(count: usize, coating: Arc<dyn Coating>) -> core::result::Result<taffeta_waveguide::Scene, Error> {
    let mut scene = taffeta_waveguide::Scene::new();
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

#[test]
fn a_folded_waveguide_path_reads_out_like_its_unfolded_twin() -> TestResult {
    // One reflection is a retarder and a diattenuator at once here: `r_s` and
    // `r_p` differ in modulus *and* in phase. Unfolding a reflection turns it into
    // a transmission of the same amplitudes, so a beam zig-zagging inside a coated
    // slab must report the same retardance, the same diattenuation and the same
    // power as a straight chain of the same number of interfaces — and that
    // number of times the coating's own s−p phase.
    //
    // The even counts are the ones a per-hit readout pair gets wrong: a pair
    // rebuilt from each hit's own names comes back with its p̂ axis reversed after
    // an even number of reflections, which shows up as one π of basis in the
    // retardance. The carried frame is what removes it.
    let (rs, rp) = (phased(0.9, 0.3), phased(0.5, 1.1));
    let per_fold = rp.arg() - rs.arg();
    let mirror: Arc<dyn Coating> = Arc::new(FixedAmplitudes::mirror(rs, rp));
    let twin: Arc<dyn Coating> = Arc::new(FixedAmplitudes::transmitter(rs, rp));
    let config = TraceConfig::deterministic();
    let state = JonesVector::orthogonal_pair()[0];
    let (sin, cos) = (0.8_f64, 0.6_f64);
    let thickness = 1.0;

    let mut seen: Vec<usize> = Vec::new();
    for half_width in [1.5_f64, 3.0, 4.0, 5.5, 7.0] {
        let plate = coated_pipe(1.5, thickness, half_width, Arc::clone(&mirror))?;
        let ray = Ray::new(
            Vec3::new(0.0, 0.0, thickness / 2.0),
            Vec3::new(sin, 0.0, cos),
            LAMBDA_NM,
            1.0,
        )?;
        let folded = Tracer::new(&plate.scene, &config).trace_one_polarized(&ray, &state, 1)?;
        let bounces = folded.trace.tir_count as usize;
        assert!(bounces >= 1, "{half_width} mm: no fold at all");
        seen.push(bounces);

        let straight = unfolded_twin(bounces, Arc::clone(&twin))?;
        let unfolded_ray = Ray::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM, 1.0)?;
        let unfolded = Tracer::new(&straight, &config).trace_one_polarized(&unfolded_ray, &state, 1)?;
        assert_eq!(unfolded.trace.interactions as usize, bounces, "one interface per fold");

        let (got, want) = (
            folded
                .retardance()
                .unwrap_or_else(|| panic!("{bounces}: no retardance")),
            unfolded
                .retardance()
                .unwrap_or_else(|| panic!("{bounces}: no twin retardance")),
        );
        assert!(
            (got - want).abs() < 1e-12,
            "{bounces} folds: retardance {got} vs twin {want}"
        );
        let (got_d, want_d) = (
            folded.diattenuation().unwrap_or_default(),
            unfolded.diattenuation().unwrap_or_default(),
        );
        assert!(
            (got_d - want_d).abs() < 1e-12,
            "{bounces} folds: diattenuation {got_d} vs {want_d}"
        );
        assert!(
            (folded.power() - unfolded.power()).abs() < 1e-12,
            "{bounces} folds: power {} vs {}",
            folded.power(),
            unfolded.power()
        );
        // And both report the coating's split, added once per interface: the
        // folded readout is the unfolded one, not one π away from it.
        let expected = fold_retardance(bounces as f64 * per_fold);
        assert!((got - expected).abs() < 1e-12, "{bounces} folds: {got} vs {expected}");
        // The carried pair stays a unit orthogonal pair in the plane of
        // incidence the whole zig-zag lives in, and it is still the first hit's
        // ŝ: the transport moves p̂ around the folds, not ŝ.
        let (input, output) = (
            folded.input_basis.unwrap_or_else(|| panic!("{bounces}: an input pair")),
            folded.basis.unwrap_or_else(|| panic!("{bounces}: a readout pair")),
        );
        assert!((output.0.norm() - 1.0).abs() < 1e-12 && (output.1.norm() - 1.0).abs() < 1e-12);
        assert!(output.0.dot(&output.1).abs() < 1e-12, "{bounces} folds: {output:?}");
        assert!((output.0 - input.0).norm() < 1e-12, "{bounces} folds: ŝ moved");
        assert!(
            output.1.y.abs() < 1e-12,
            "{bounces} folds: p̂ left the plane of incidence"
        );
    }
    // The fixtures really do produce odd and even fold counts.
    assert!(
        seen.iter().any(|n| n % 2 == 1) && seen.iter().any(|n| n % 2 == 0),
        "counts {seen:?}"
    );
    Ok(())
}

/// A single Fresnel-coated face that splits the beam, plus a detector behind it.
fn one_split_scene() -> core::result::Result<(taffeta_waveguide::Scene, usize), Error> {
    use taffeta_core::coating::FresnelCoating;
    let mut scene = taffeta_waveguide::Scene::new();
    let face = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_coating(Arc::new(FresnelCoating))
        .with_aperture(Aperture::circular(20.0))
        .with_frame(Frame::translation(Vec3::zeros())?);
    scene.push(SceneSurface::new(face, air(), n_glass(1.5)));
    let detector_surface = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 3.0))?);
    let detector = scene.push(SceneSurface::new(detector_surface, air(), air()).detector());
    Ok((scene, detector))
}

#[test]
fn an_unpolarized_beam_at_one_split_carries_the_scalar_ledger() -> TestResult {
    // One splitting surface, at 30° where s and p really do differ: the scalar
    // trace multiplies its ray by the s/p average, so the *average* of the two
    // orthogonal states has to reproduce it branch for branch — while each state
    // gets its own answer and its own ledger that closes.
    let (scene, detector) = one_split_scene()?;
    let theta = 30.0_f64.to_radians();
    let ray = Ray::new(
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(theta.sin(), 0.0, theta.cos()),
        LAMBDA_NM,
        1.0,
    )?;
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config);
    let scalar = tracer.trace_one(&ray, 0)?;
    let [s, p] = tracer.trace_one_polarized_unpolarized(&ray, 0)?;
    // Each state closes its own books.
    assert!(s.closes(1e-12), "s: {:?}", s.trace);
    assert!(p.closes(1e-12), "p: {:?}", p.trace);
    assert!(scalar.closes(1e-12), "scalar: {scalar:?}");
    // The two states differ at 30°, and their average is the scalar answer.
    assert!(
        (s.trace.delivered - p.trace.delivered).abs() > 1e-3,
        "s and p must part at 30°"
    );
    assert!(
        (0.5 * (s.trace.delivered + p.trace.delivered) - scalar.delivered).abs() < 1e-12,
        "{} vs {}",
        0.5 * (s.trace.delivered + p.trace.delivered),
        scalar.delivered
    );
    assert!(
        (0.5 * (s.trace.escaped + p.trace.escaped) - scalar.escaped).abs() < 1e-12,
        "the reflected share averages the same way"
    );
    // The detector is what caught the transmitted light.
    assert_eq!(s.trace.detector_hits.len(), 1);
    assert_eq!(s.trace.detector_hits[0].surface, detector);
    // Each detector hit carries its field and its Stokes vector.
    let hit = &s.trace.detector_hits[0];
    let field = hit.field.ok_or("a polarized hit carries a field")?;
    let stokes = hit.stokes.ok_or("a polarized hit carries a Stokes vector")?;
    assert!((field.iter().map(|z| z.norm_sqr()).sum::<f64>() - hit.energy).abs() < 1e-12);
    assert!((stokes.s0 - hit.energy).abs() < 1e-12);
    assert!(
        (stokes.degree_of_polarization() - 1.0).abs() < 1e-12,
        "one state is fully polarized"
    );
    Ok(())
}

#[test]
fn a_polarized_path_records_its_fields() -> TestResult {
    // `max_paths` turns recording on, and a polarized trace then writes the field
    // the branch carried at every step — which is the only way a stray-light
    // report can tell two equally bright paths apart.
    let (scene, _detector) = one_split_scene()?;
    let ray = Ray::new(Vec3::new(0.0, 0.0, -1.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    let config = TraceConfig::deterministic().recording(4);
    let tracer = Tracer::new(&scene, &config);
    let traced = tracer.trace_one_polarized(&ray, &JonesVector::orthogonal_pair()[1], 1)?;
    let path = traced.trace.paths.first().ok_or("a path was recorded")?;
    assert_eq!(path.polarized_steps(), path.len());
    let field = path.final_field().ok_or("the last step carries a field")?;
    assert!((field.iter().map(|z| z.norm_sqr()).sum::<f64>() - path.final_energy()).abs() < 1e-12);
    // A scalar trace writes `None` and keeps its own numbers.
    let scalar = tracer.trace_one(&ray, 1)?;
    let scalar_path = scalar.paths.first().ok_or("a path was recorded")?;
    assert_eq!(scalar_path.polarized_steps(), 0);
    assert!(scalar_path.final_field().is_none());
    assert!(
        scalar
            .detector_hits
            .iter()
            .all(|h| h.field.is_none() && h.stokes.is_none())
    );
    Ok(())
}

/// The two amplitudes of one total internal reflection, in this crate's
/// convention: unit modulus on both channels, s and p out of phase by one
/// Fresnel number (`cos θ₂ = iκ`).
fn tir_amplitudes(n1: f64, n2: f64, cos_1: f64) -> (Index, Index) {
    let sin_1 = (1.0 - cos_1 * cos_1).max(0.0).sqrt();
    let kappa = (n1 * n1 * sin_1 * sin_1 / (n2 * n2) - 1.0).sqrt();
    let c1 = cos_1;
    (
        Index::new(n1 * c1, -n2 * kappa) / Index::new(n1 * c1, n2 * kappa),
        Index::new(-n2 * c1, n1 * kappa) / Index::new(n2 * c1, n1 * kappa),
    )
}

/// A real axis scaled by a complex amplitude, i.e. a field along that axis.
fn along(axis: Vec3, z: Index) -> ComplexField {
    ComplexField::new(axis.x * z, axis.y * z, axis.z * z)
}

#[test]
fn a_total_internal_reflection_reports_the_reflected_field() -> TestResult {
    // What `PolarizedTraceResult::field` is when the last face a beam met is a total
    // internal reflection: the **reflected** field. A TIR has no transmitted state to
    // report — the wave outside decays and carries no flux — so the branch the tracer
    // resolves past that face is the reflected one, and the field it reports is
    // transverse to the reflected direction and equal to `r_s`, `r_p` times the field
    // that reached the face, to the last digit. One TIR face and a detector is the
    // whole scene.
    let n = 1.5168;
    let direction = Vec3::y();
    // `cos 60° = 0.5`: the incidence the roof's own halves are met at.
    let normal = Vec3::new(0.0, 0.5, 3.0_f64.sqrt() / 2.0).normalize();
    let reflected = (direction - normal * (2.0 * direction.dot(&normal))).normalize();
    let hit = Vec3::new(0.0, 6.0, 0.0);
    let mut scene = Scene::new();
    scene.push(SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_frame(Frame::looking_along(Vec3::zeros(), normal).expect("a TIR face"))
            .with_aperture(Aperture::circular(30.0)),
        n_glass(n),
        Arc::clone(&air()),
    ));
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(hit + reflected * 10.0, -reflected).expect("a detector"))
                .with_aperture(Aperture::circular(30.0)),
            Arc::clone(&air()),
            Arc::clone(&air()),
        )
        .detector()
        .named("detector"),
    );
    let config = TraceConfig::deterministic();
    // A field in world coordinates, so what the trace is given is a fact about the
    // light rather than about a pair of axes: `+x` and `+z` are the two transverse
    // directions of a beam along `+y`.
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let input = ComplexField::new(Index::new(h, 0.0), Index::new(0.0, 0.0), Index::new(0.0, h));
    let ray = Ray::new(Vec3::new(0.0, -4.0, 0.0), direction, LAMBDA_NM, 1.0)?;
    let traced = Tracer::new(&scene, &config).trace_one_polarized_field(&ray, &input, 1)?;
    // The oracle: the hit's own pair, the closed-form amplitudes at that angle.
    let (s_hat, p_in) = sp_basis(&direction, &normal);
    let p_out = reflected.cross(&s_hat).normalize();
    let (rs, rp) = tir_amplitudes(n, 1.0, 0.5);
    let oracle = along(s_hat, rs * dot_real(&input, &s_hat)) + along(p_out, rp * dot_real(&input, &p_in));
    // The reported field is transverse to the reflected direction, not to the
    // incident one and not to nothing.
    let along = dot_real(&traced.field, &reflected);
    assert!(
        along.norm() <= 1e-12,
        "the reported field is not transverse to the reflected direction: E·k' = {along:?}"
    );
    for (index, (got, want)) in traced.field.iter().zip(oracle.iter()).enumerate() {
        assert!(
            (got - want).norm() <= 1e-12,
            "component {index} is {got:?}, the closed forms say {want:?}"
        );
    }
    // It is the delivered field, and a TIR costs nothing: the flux is the input's.
    let delivered = traced
        .trace
        .detector_hits
        .first()
        .ok_or("the beam reached the detector")?;
    let carried = delivered.field.ok_or("a detector hit carries its field")?;
    for (got, want) in carried.iter().zip(traced.field.iter()) {
        assert!(
            (got - want).norm() <= 1e-15,
            "the detector's field and the result's differ"
        );
    }
    assert!(
        (traced.power() - 1.0).abs() <= 1e-12,
        "a TIR lost {}",
        1.0 - traced.power()
    );
    // And the pair the result reads out in is transverse too.
    let (s_read, p_read) = traced.basis.ok_or("a state that met a surface has a basis")?;
    for (axis, name) in [(s_read, "ŝ"), (p_read, "p̂")] {
        assert!(
            axis.dot(&reflected).abs() <= 1e-12,
            "{name} is not transverse to the reflected direction"
        );
    }
    Ok(())
}

#[test]
fn the_eyebox_can_accumulate_the_stokes_vector_of_what_it_bins() -> TestResult {
    // The pupil-expansion fixture, followed with one state at a time: the Stokes
    // map's `S₀` is the energy map, the light is fully polarized (one coherent
    // state), and the two orthogonal states show opposite `S₁` — which is what
    // "incoherent sum of two states" means in a Stokes map.
    let eta = 0.3;
    let (plate, eye) = support::expansion_plate(table(vec![(-1, eta)]))?;
    let source: SourceGrid = support::expansion_source()?;
    let rays: Vec<Ray> = source.rays()?.iter().map(|r| r.ray).collect();
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&plate.scene, &config);
    let pair = JonesVector::orthogonal_pair();
    let mut totals = Vec::new();
    for state in &pair {
        let traced = tracer.trace_polarized(&rays, state)?;
        let mut eyebox = Eyebox::new(eye, 12, 3, (0.0, 12.0), (-3.0, 3.0), 1, 1)?.with_stokes();
        for result in &traced {
            eyebox.accumulate(&plate.scene, &result.trace, 0, 0)?;
        }
        // The Stokes map's S₀ is the energy map, cell for cell.
        let stokes = eyebox
            .stokes_map(0, 0)?
            .ok_or("the accumulator was built with a Stokes map")?;
        let map = eyebox.map(0, 0)?;
        assert_eq!(stokes.len(), map.len());
        for (cell, energy) in stokes.iter().zip(map) {
            assert!((cell.s0 - energy).abs() < 1e-12, "S₀ {} vs energy {energy}", cell.s0);
        }
        let total = eyebox.stokes_total(0, 0)?.ok_or("a total")?;
        assert!((total.s0 - map.iter().sum::<f64>()).abs() < 1e-12);
        assert!(
            (total.degree_of_polarization() - 1.0).abs() < 1e-9,
            "one state is fully polarized"
        );
        let degree = eyebox.polarization_degree(0, 0)?.ok_or("a degree")?;
        assert!((degree - 1.0).abs() < 1e-9, "one coherent state: {degree}");
        // The trace and the bins agree on how much arrived.
        let reported: f64 = traced.iter().map(|r| r.trace.delivered).sum();
        assert!(eyebox.closes(1e-12, reported), "bins and traces disagree");
        totals.push(total);
    }
    // Orthogonal states: their `S₁` is opposite in sign, which is what makes the
    // pair an unpolarized decomposition rather than two samples of one state.
    assert!(
        totals[0].s1 * totals[1].s1 < 0.0,
        "S₁ of the two states: {} and {}",
        totals[0].s1,
        totals[1].s1
    );
    let mut both = totals[0];
    both.add(&totals[1]);
    assert!((both.s0 - (totals[0].s0 + totals[1].s0)).abs() < 1e-12);
    assert!((both.s1 - (totals[0].s1 + totals[1].s1)).abs() < 1e-12);
    // A single coherent state is fully polarized whatever the plate did to it.
    assert!((both.degree_of_polarization() - 1.0).abs() < 1.0);
    Ok(())
}

#[test]
fn detector_stokes_aligns_y_polarized_normal_and_oblique_hits() -> TestResult {
    let mut scene = Scene::new();
    let entrance = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: false }))
        .with_frame(Frame::looking_along(Vec3::zeros(), Vec3::new(0.4, 0.0, 1.0))?)
        .with_aperture(Aperture::rectangular(3.0, 3.0));
    scene.push(SceneSurface::new(entrance, air(), air()));
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::z())?)
        .with_aperture(Aperture::rectangular(3.0, 3.0));
    let id = scene.push(SceneSurface::new(detector, air(), air()).detector());
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config);
    let mut box_map = Eyebox::new(id, 1, 1, (-3.0, 3.0), (-3.0, 3.0), 1, 1)?.with_stokes();
    for (direction, local_s1) in [(Vec3::z(), -0.5), (Vec3::new(0.8, 0.0, 0.6), 0.5)] {
        let ray = Ray::new(-direction, direction, LAMBDA_NM, 0.5)?;
        let result = tracer.trace_one_polarized(&ray, &JonesVector::linear_horizontal(), 1)?;
        assert_eq!(result.trace.detector_hits.len(), 1);
        let hit = &result.trace.detector_hits[0];
        let stokes = hit.stokes.ok_or("missing incidence Stokes")?;
        assert!((stokes.s0 - 0.5).abs() < 1e-14);
        assert!((stokes.s1 - local_s1).abs() < 1e-14);
        box_map.accumulate(&scene, &result.trace, 0, 0)?;
    }
    let total = box_map.stokes_total(0, 0)?.ok_or("missing detector Stokes")?;
    println!("audit detector probe: {:?}", [total.s0, total.s1, total.s2, total.s3]);
    assert!((total.s0 - 1.0).abs() < 1e-14);
    assert!((total.s1 + 1.0).abs() < 1e-14);
    assert!(total.s2.abs() < 1e-14 && total.s3.abs() < 1e-14);
    assert!((total.s0 - box_map.map(0, 0)?[0]).abs() < 1e-14);
    Ok(())
}

#[test]
fn detector_stokes_obeys_malus_law_and_preserves_unpolarized_light_at_wide_angles() -> TestResult {
    let mut scene = Scene::new();
    let frame = Frame::from_tilts_deg(Vec3::zeros(), 20.0, -30.0, 15.0)?;
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(frame)
        .with_aperture(Aperture::rectangular(3.0, 3.0));
    let id = scene.push(SceneSurface::new(detector, air(), air()).detector());
    let config = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &config);
    let empty = Eyebox::new(id, 1, 1, (-3.0, 3.0), (-3.0, 3.0), 1, 1)?.with_stokes();
    // Tilt the incident frame about detector y. To the detector this rotation
    // leaves y fixed while x and +z tilt into the ray's transverse frame.
    for tilt in [0.0_f64, 15.0, 70.0, 125.0, 180.0] {
        let (sin, cos) = tilt.to_radians().sin_cos();
        let direction = frame.to_global_direction(Vec3::new(sin, 0.0, cos));
        let (x, y) = if tilt < 180.0 {
            (Vec3::new(cos, 0.0, -sin), Vec3::y())
        } else {
            // The antiparallel normal uses the half-turn about detector x.
            (Vec3::x(), -Vec3::y())
        };
        let (x, y) = (frame.to_global_direction(x), frame.to_global_direction(y));
        for angle in [0.0_f64, 15.0, 30.0, 45.0, 60.0, 75.0] {
            let theta = angle.to_radians();
            let state = JonesVector::linear_horizontal().apply(&JonesMatrix::polarizer(theta));
            let power = theta.cos().powi(2);
            let ray = Ray::new(-direction, direction, LAMBDA_NM, power)?;
            let result = tracer.trace_one_polarized_field(&ray, &state.to_field(&x, &y), 1)?;
            let mut box_map = empty.clone();
            box_map.accumulate(&scene, &result.trace, 0, 0)?;
            let total = box_map.stokes_total(0, 0)?.ok_or("missing detector Stokes")?;
            let (s2, s1) = (2.0 * theta).sin_cos();
            assert!((total.s0 - power).abs() < 1e-14, "{tilt}, {angle}: {total:?}");
            assert!((total.s1 - power * s1).abs() < 1e-14, "{tilt}, {angle}: {total:?}");
            assert!((total.s2 - power * s2).abs() < 1e-14, "{tilt}, {angle}: {total:?}");
            assert!(total.s3.abs() < 1e-14, "{tilt}, {angle}: {total:?}");
        }

        let mut box_map = empty.clone();
        // An equal incoherent pair remains unpolarized at the same angles.
        let ray = Ray::new(-direction, direction, LAMBDA_NM, 0.5)?;
        for state in JonesVector::orthogonal_pair() {
            let field = state.to_field(&x, &y) * Index::new(0.5_f64.sqrt(), 0.0);
            let result = tracer.trace_one_polarized_field(&ray, &field, 1)?;
            box_map.accumulate(&scene, &result.trace, 0, 0)?;
        }
        let total = box_map.stokes_total(0, 0)?.ok_or("missing detector Stokes")?;
        assert!((total.s0 - 1.0).abs() < 1e-14, "{tilt}: {total:?}");
        assert!(
            total.s1.abs() < 1e-14 && total.s2.abs() < 1e-14 && total.s3.abs() < 1e-14,
            "{tilt}: {total:?}"
        );
    }
    Ok(())
}

#[test]
fn a_scalar_eyebox_has_no_stokes_map_and_changes_nothing() -> TestResult {
    let eta = 0.3;
    let (plate, eye) = support::expansion_plate(table(vec![(-1, eta)]))?;
    let source = support::expansion_source()?;
    let rays: Vec<Ray> = source.rays()?.iter().map(|r| r.ray).collect();
    let traced = Tracer::new(&plate.scene, &TraceConfig::deterministic()).trace(&rays)?;
    let mut eyebox = Eyebox::new(eye, 12, 3, (0.0, 12.0), (-3.0, 3.0), 1, 1)?;
    for result in &traced {
        eyebox.accumulate(&plate.scene, result, 0, 0)?;
    }
    assert!(!eyebox.polarized);
    assert!(eyebox.stokes_map(0, 0)?.is_none());
    assert!(eyebox.stokes_total(0, 0)?.is_none());
    assert!(eyebox.polarization_degree(0, 0)?.is_none());
    assert_eq!(eyebox.outside(), 0.0);
    assert!(
        (eyebox.efficiency(0, 0)? - support::geometric_total(eta, support::out_couple_positions().len())).abs() < 1e-12
    );
    Ok(())
}

/// A digest of what a polarized trace resolved: the five ledger buckets, the
/// field, the operator behind it and the pairs it was read in.
///
/// The digest is a fingerprint of the *plain* roulette draw — weight-proportional,
/// no eyebox — which the eyebox look-ahead must leave bit for bit alone. It is
/// not a proof: it fails loudly if a bit of a field, a matrix entry or an energy
/// moves, and says nothing about which one did.
fn polarized_digest(results: &[PolarizedTraceResult]) -> Fingerprint<4> {
    let mut acc = Fingerprint::new();
    let mut mix = |word: usize, value: f64| acc.mix(word, value);
    for result in results {
        for value in [
            result.trace.delivered,
            result.trace.absorbed,
            result.trace.edge,
            result.trace.escaped,
            result.trace.cutoff,
        ] {
            mix(0, value);
        }
        for z in result.field.iter() {
            mix(1, z.re);
            mix(1, z.im);
        }
        for z in result.prt.iter() {
            mix(2, z.re);
            mix(2, z.im);
        }
        for pair in [result.input_basis, result.basis].into_iter().flatten() {
            for axis in [pair.0, pair.1] {
                for component in axis.iter() {
                    mix(3, *component);
                }
            }
        }
        mix(3, f64::from(result.trace.tir_count));
        mix(3, f64::from(result.trace.interactions));
    }
    acc
}

#[test]
fn the_plain_polarized_draw_is_the_one_the_look_ahead_had_to_leave_alone() -> TestResult {
    // Two states, one branching grating plate, the default limits: weight
    // proportional drawing, no eyebox. The digest is what the tracer produced
    // at `4b848a5` plus the grating-amplitude fix alone — the same numbers,
    // word for word, from a copy of the tree with the eyebox look-ahead absent
    // — so any change to the plain path, including a look-ahead leaking into it,
    // shows up here. It moved once, by that fix: the plate's guided order 0 was
    // being given Fresnel amplitudes (see `tests/ledger.rs`). It moved again in
    // the Phase F review: an order leaving the hit's plane of incidence is now
    // written in the plane it turns in (`tests/ledger.rs` again). The s state
    // stopped losing power, so all its words moved; the p state's ledger and
    // field (words 0 and 1) are bit-identical, and only its operator and frame
    // (words 2 and 3) moved.
    let (plate, _eye) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let source = support::expansion_source()?.with_pupil(taffeta_waveguide::PupilGrid::square(0.6, 0.6, 3, 3)?)?;
    let rays: Vec<Ray> = source.rays()?.iter().map(|r| r.ray).collect();
    let mut digests = Vec::new();
    for (index, state) in JonesVector::orthogonal_pair().iter().enumerate() {
        let config = TraceConfig::roulette(11 + index as u64);
        assert_eq!(config.eyebox, None, "the plain draw is the one with no eyebox");
        let traced = Tracer::new(&plate.scene, &config).trace_polarized(&rays, state)?;
        digests.push(polarized_digest(&traced));
    }
    digests[0].check(
        [
            397807469908599483,
            2351125882242803655,
            11921362545073340028,
            13691666049596752180,
        ],
        [
            0.9393691008311618,
            2.1290664246576343,
            3.7369466074484756,
            88.92130289284478,
        ],
        "s state",
    );
    digests[1].check(
        [
            12931514566542838473,
            10063136089798989706,
            9243975751215411093,
            12862603627251054805,
        ],
        [
            0.8282579897200506,
            0.1600281341967906,
            3.386101088750895,
            99.63736926496227,
        ],
        "p state",
    );
    Ok(())
}

#[test]
#[ignore = "cost measurement; run with --release --ignored --nocapture"]
fn the_cost_of_a_polarized_waveguide_trace_against_a_scalar_one() -> TestResult {
    use std::time::Instant;

    let eta = 0.3;
    let (plate, _eye) = support::expansion_plate(table(vec![(-1, eta)]))?;
    let source = support::expansion_source()?.with_pupil(taffeta_waveguide::PupilGrid::square(1.0, 1.0, 8, 8)?)?;
    let source_rays = source.rays()?;
    let rays: Vec<Ray> = source_rays.iter().map(|r| r.ray).collect();
    // With the cutoff at zero both modes follow the same tree: off axis the
    // scalar weight (product of s/p averages) and the polarized field power
    // differ, so a non-zero cutoff could prune the two runs differently and
    // compare two different amounts of work.
    let mut config = TraceConfig::deterministic();
    config.energy_cutoff = 0.0;
    let tracer = Tracer::new(&plate.scene, &config);
    let state = JonesVector::orthogonal_pair()[0];
    let rounds = 400_u32;
    // The same tree in both modes, or the comparison means nothing.
    let scalar_steps: u32 = tracer.trace(&rays)?.iter().map(|r| r.interactions).sum();
    let polarized_steps: u32 = tracer
        .trace_polarized(&rays, &state)?
        .iter()
        .map(|r| r.trace.interactions)
        .sum();
    println!("interactions per round: scalar {scalar_steps}, polarized {polarized_steps}");

    let start = Instant::now();
    let mut scalar_sum = 0.0;
    for _ in 0..rounds {
        for result in tracer.trace(&rays)? {
            scalar_sum += result.delivered;
        }
    }
    let scalar = start.elapsed();

    let start = Instant::now();
    let mut polarized_sum = 0.0;
    for _ in 0..rounds {
        for result in tracer.trace_polarized(&rays, &state)? {
            polarized_sum += result.trace.delivered;
        }
    }
    let polarized = start.elapsed();

    let count = f64::from(rounds) * rays.len() as f64;
    println!(
        "waveguide expansion plate: {} rays per round, {rounds} rounds\n\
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
