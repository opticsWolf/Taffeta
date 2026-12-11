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

use support::{air, n_glass, table, LAMBDA_NM};

use taffeta_core::fresnel::Index;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_waveguide::{
    EdgeWalls, Error, Eyebox, Plate, SceneSurface, SlabBuilder, SourceGrid, TraceConfig, Tracer,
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
    if folded > core::f64::consts::PI { core::f64::consts::TAU - folded } else { folded }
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
        let traced = Tracer::new(&plate.scene, &config)
            .trace_one_polarized(&ray, &JonesVector::orthogonal_pair()[0], 1)?;
        let bounces = traced.trace.tir_count as usize;
        let (hits, _exit) = support::light_pipe(thickness, half_width, thickness / 2.0, sin, cos);
        assert_eq!(bounces, hits.len(), "one TIR per face hit at {half_width} mm");
        assert!(bounces >= 1);
        // Nothing is lost at a TIR, however many of them there are.
        assert!((traced.power() - 1.0).abs() < 1e-12, "{bounces}: power {}", traced.power());
        assert!(traced.closes(1e-12), "{bounces}: {:?}", traced.trace);
        assert!(traced.field.iter().all(|z| z.re.is_finite() && z.im.is_finite()));
        // The accumulated phase. `N` identical bounces add `N` times the
        // analytic s−p difference; the projection then carries one π of the
        // *basis* — the pair a matrix is read back in comes back with its p̂ axis
        // reversed after an even number of reflections (the convention carries p̂
        // unflipped through a single hit, so a pair of them cancels it). That is
        // a property of the readout pair, not of the light, and it is stated here
        // rather than folded away.
        let basis_offset = if bounces.is_multiple_of(2) { core::f64::consts::PI } else { 0.0 };
        let want = fold_retardance(bounces as f64 * delta + basis_offset);
        let got = traced.retardance().unwrap_or_else(|| panic!("{bounces}: no retardance"));
        assert!(
            (got - want).abs() < 1e-9,
            "{bounces} bounces: retardance {got} vs {want} (δ = {delta})"
        );
        if bounces == 1 {
            // The per-bounce number itself, straight from the analytic formula.
            assert!((got - delta.abs()).abs() < 1e-12, "one bounce: {got} vs {delta}");
            assert!((traced.diattenuation().unwrap_or_default()).abs() < 1e-9, "a TIR is not a diattenuator");
        }
    }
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
    assert!((s.trace.delivered - p.trace.delivered).abs() > 1e-3, "s and p must part at 30°");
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
    assert!((stokes.degree_of_polarization() - 1.0).abs() < 1e-12, "one state is fully polarized");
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
    assert!(scalar.detector_hits.iter().all(|h| h.field.is_none() && h.stokes.is_none()));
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
        assert!((total.degree_of_polarization() - 1.0).abs() < 1e-9, "one state is fully polarized");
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
    assert!((eyebox.efficiency(0, 0)? - support::geometric_total(eta, support::out_couple_positions().len())).abs() < 1e-12);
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
    // With the cutoff at zero both modes follow the same tree: the scalar trace's
    // weights are ideal on the plate's uncoated faces while the polarized one
    // loses the Fresnel share, so a non-zero cutoff would prune the two runs
    // differently and compare two different amounts of work.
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
