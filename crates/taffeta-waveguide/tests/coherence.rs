//! Focused acceptance tests for D2 coherent and partially coherent detection
//! in the M1 beam solver.
//!
//! Covers:
//! - default `CoherenceMode::Incoherent` bit-identical to `cell_map`;
//! - analytic two-beam visibility and energy conservation over a fringe;
//! - orthogonal polarization isolation and wavelength/source-point isolation;
//! - the short- and long-coherence limits of `PartiallyCoherent` against the
//!   Gaussian spectral degree-of-coherence closed form;
//! - laser against LED fringe contrast in a pupil-expander fixture.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::sync::Arc;

use support::{LAMBDA_NM, air, n_glass, table};

use taffeta_core::coating::IdealCoating;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Frame, Surface, Vec3};
use taffeta_waveguide::beam::eyebox::cell_map;
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamTracer, CoherenceDetector, CoherenceMode, EdgeWalls, Face, GratingSpec, MergePolicy,
    PhasedBeamResult, Plate, PupilGrid, Scene, SceneSurface, SlabBuilder, SourceGrid, gaussian_coherence_length_mm,
    gaussian_coherence_weight,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

fn m1_config() -> BeamConfig {
    BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
}

fn plane() -> Surface {
    Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
}

/// Two ideal 50/50 splitter interfaces at z = 1 and z = 2, glass n = 1.5 in
/// between, and an absorbing detector at z = 3. `max_depth = 4` keeps exactly
/// the direct path (depth 2) and the one-round-trip path (depth 4).
fn splitter_slab() -> TestResult2<SplitterSlab> {
    let mut scene = Scene::new();
    let glass = 1.5;
    for (z, front, back) in [(1.0, air(), n_glass(glass)), (2.0, n_glass(glass), air())] {
        scene.push(SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z))?)
                .with_aperture(Aperture::rectangular(20.0, 20.0))
                .with_coating(Arc::new(IdealCoating::splitter(0.5))),
            front,
            back,
        ));
    }
    let detector = scene.push(
        SceneSurface::new(
            plane()
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 3.0))?)
                .with_aperture(Aperture::rectangular(20.0, 20.0)),
            air(),
            air(),
        )
        .detector(),
    );
    Ok(SplitterSlab { scene, detector })
}

struct SplitterSlab {
    scene: Scene,
    detector: usize,
}

type TestResult2<T> = core::result::Result<T, Box<dyn std::error::Error>>;

fn slab_config() -> BeamConfig {
    m1_config().with_polarized(true).with_max_depth(4)
}

fn square_launch(z: f64, wavelength_nm: f64, power: f64, state: JonesVector) -> TestResult2<BeamLaunch> {
    let polygon = vec![
        Vec3::new(-1.0, -1.0, z),
        Vec3::new(1.0, -1.0, z),
        Vec3::new(1.0, 1.0, z),
        Vec3::new(-1.0, 1.0, z),
    ];
    Ok(BeamLaunch::new(polygon, Vec3::z(), wavelength_nm, power)?.with_jones(state))
}

/// Flat detector at z = 1 with an apertured aperture large enough to catch the
/// whole square launch at any launch plane z in [0, 1).
fn flat_detector_scene() -> TestResult2<(Scene, usize)> {
    let mut scene = Scene::new();
    let detector = scene.push(
        SceneSurface::new(
            plane()
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0))?)
                .with_aperture(Aperture::rectangular(10.0, 10.0)),
            air(),
            air(),
        )
        .detector(),
    );
    Ok((scene, detector))
}

#[allow(clippy::too_many_arguments)]
fn two_beam_energy(
    scene: &Scene,
    detector: usize,
    tracer: &BeamTracer<'_>,
    launch_a: &BeamLaunch,
    launch_b: &BeamLaunch,
    mode: CoherenceMode,
    source_a: usize,
    source_b: usize,
    pol_a: usize,
    pol_b: usize,
) -> TestResult2<f64> {
    let trace_a = tracer.trace_field_with_phase(launch_a)?;
    let trace_b = tracer.trace_field_with_phase(launch_b)?;
    let mut detector_acc = CoherenceDetector::new(detector, 1, 1, (-1.0, 1.0), (-1.0, 1.0), mode)?;
    detector_acc.accumulate(scene, &trace_a, source_a, pol_a)?;
    detector_acc.accumulate(scene, &trace_b, source_b, pol_b)?;
    Ok(detector_acc.total_energy())
}

#[test]
fn default_incoherent_mode_is_bit_identical_to_cell_map() -> TestResult {
    assert_eq!(CoherenceMode::default(), CoherenceMode::Incoherent);
    let (plate, detector) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
    let source = SourceGrid::new(Vec3::new(support::IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.6, 1.0, 4, 4)?)?;
    let launch = BeamLaunch::from_source_grid(&source, 0, 0)?.with_jones(JonesVector::linear_horizontal());
    let config = m1_config().with_polarized(true).with_energy_cutoff(1e-12);
    let tracer = BeamTracer::new(&plate.scene, &config)?;
    let trace = tracer.trace_field_with_phase(&launch)?;
    assert!(trace.detector_beams().len() > 1);

    let extent_x = (support::OUT_FROM, support::OUT_TO);
    let extent_y = (-3.0, 3.0);
    let reference = cell_map(&trace.result().detector_beams, extent_x, extent_y, 10, 2);
    let mut acc = CoherenceDetector::new(detector, 10, 2, extent_x, extent_y, CoherenceMode::Incoherent)?;
    acc.accumulate(&plate.scene, &trace, 0, 0)?;
    assert_eq!(acc.energy_map().len(), reference.len());
    for (idx, (&got, &want)) in acc.energy_map().iter().zip(&reference).enumerate() {
        assert_eq!(
            got.to_bits(),
            want.to_bits(),
            "cell {idx}: got {got:.17e}, cell_map {want:.17e}"
        );
    }
    Ok(())
}

#[test]
fn two_beam_fringe_visibility_matches_analytic_to_1e_12() -> TestResult {
    let SplitterSlab { scene, detector } = splitter_slab()?;
    let config = slab_config();
    let tracer = BeamTracer::new(&scene, &config)?;
    let delta_opl_mm = 2.0 * 1.5 * 1.0;
    let lambda_mm = LAMBDA_NM * 1e-6;
    #[allow(clippy::cast_possible_truncation)]
    let order = (delta_opl_mm / lambda_mm).round() as i64;
    let lambda_max_nm = delta_opl_mm / order as f64 * 1e6;
    let lambda_min_nm = 2.0 * delta_opl_mm / (2 * order + 1) as f64 * 1e6;

    let energy_at = |wavelength_nm: f64| -> TestResult2<(f64, f64, f64)> {
        let launch = square_launch(0.0, wavelength_nm, 1.0, JonesVector::linear_horizontal())?;
        let trace = tracer.trace_field_with_phase(&launch)?;
        assert_eq!(trace.detector_beams().len(), 2, "exactly two beams at max_depth 4");
        let mut powers = [0.0_f64; 2];
        let mut count = 0;
        for (beam, _) in trace.detector_beams() {
            if beam.surface == detector {
                powers[count] = beam.power;
                count += 1;
            }
        }
        assert_eq!(count, 2);
        let mut acc = CoherenceDetector::new(detector, 1, 1, (-1.0, 1.0), (-1.0, 1.0), CoherenceMode::Coherent)?;
        acc.accumulate(&scene, &trace, 0, 0)?;
        Ok((acc.total_energy(), powers[0], powers[1]))
    };

    let (max_energy, p1, p2) = energy_at(lambda_max_nm)?;
    let (min_energy, _, _) = energy_at(lambda_min_nm)?;
    // The 50/50 splitter path powers are 1/4 and 1/16 of the launch power.
    let (p_low, p_high) = if p1 < p2 { (p1, p2) } else { (p2, p1) };
    assert!((p_low - 0.0625).abs() < 1e-12, "round-trip power {p_low}");
    assert!((p_high - 0.25).abs() < 1e-12, "direct power {p_high}");
    let analytic_visibility = 2.0 * (p1 * p2).sqrt() / (p1 + p2);
    assert!((analytic_visibility - 0.8).abs() < 1e-12);
    let cross = 2.0 * (p1 * p2).sqrt();
    assert!(
        (max_energy - (p1 + p2 + cross)).abs() < 1e-12,
        "constructive energy {max_energy} vs {}",
        p1 + p2 + cross
    );
    assert!(
        (min_energy - (p1 + p2 - cross)).abs() < 1e-12,
        "destructive energy {min_energy} vs {}",
        p1 + p2 - cross
    );
    let visibility = (max_energy - min_energy) / (max_energy + min_energy);
    assert!(
        (visibility - analytic_visibility).abs() < 1e-12,
        "visibility {visibility} vs analytic {analytic_visibility}"
    );
    println!(
        "two-beam visibility: {visibility:.16}, analytic {analytic_visibility:.16}, \
         I_max {max_energy:.16}, I_min {min_energy:.16}, lambda {lambda_max_nm:.6}/{lambda_min_nm:.6} nm"
    );
    Ok(())
}

#[test]
fn coherent_energy_is_conserved_on_average_over_a_fringe() -> TestResult {
    let SplitterSlab { scene, detector } = splitter_slab()?;
    let config = slab_config();
    let tracer = BeamTracer::new(&scene, &config)?;
    let delta_opl_mm = 2.0 * 1.5 * 1.0;
    let lambda_mm = LAMBDA_NM * 1e-6;
    #[allow(clippy::cast_possible_truncation)]
    let order = (delta_opl_mm / lambda_mm).round() as i64;
    let samples = 16_usize;

    let mut sum = 0.0;
    let mut incoherent = 0.0;
    for k in 0..samples {
        #[allow(clippy::cast_precision_loss)]
        let phase_order = order as f64 + k as f64 / samples as f64;
        let wavelength_nm = delta_opl_mm / phase_order * 1e6;
        let launch = square_launch(0.0, wavelength_nm, 1.0, JonesVector::linear_horizontal())?;
        let trace = tracer.trace_field_with_phase(&launch)?;
        let mut acc = CoherenceDetector::new(detector, 1, 1, (-1.0, 1.0), (-1.0, 1.0), CoherenceMode::Coherent)?;
        acc.accumulate(&scene, &trace, 0, 0)?;
        sum += acc.total_energy();

        if k == 0 {
            let mut inc = CoherenceDetector::new(detector, 1, 1, (-1.0, 1.0), (-1.0, 1.0), CoherenceMode::Incoherent)?;
            inc.accumulate(&scene, &trace, 0, 0)?;
            incoherent = inc.total_energy();
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let average = sum / samples as f64;
    assert!(
        (average - incoherent).abs() < 1e-12,
        "fringe average {average:.16} vs incoherent {incoherent:.16}"
    );
    println!("fringe average energy: {average:.16}, incoherent delivered: {incoherent:.16}");
    Ok(())
}

#[test]
fn orthogonal_polarizations_have_zero_fringe_visibility() -> TestResult {
    let (scene, detector) = flat_detector_scene()?;
    let config = m1_config().with_polarized(true);
    let tracer = BeamTracer::new(&scene, &config)?;
    let lambda_nm = 532.0;
    let lambda_mm = lambda_nm * 1e-6;

    let mut ortho_energies = Vec::new();
    for k in 0..4 {
        #[allow(clippy::cast_precision_loss)]
        let z_b = 0.25 + k as f64 * lambda_mm / 4.0;
        let launch_a = square_launch(0.0, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
        let launch_b = square_launch(z_b, lambda_nm, 0.5, JonesVector::linear_vertical())?;
        ortho_energies.push(two_beam_energy(
            &scene,
            detector,
            &tracer,
            &launch_a,
            &launch_b,
            CoherenceMode::Coherent,
            0,
            0,
            0,
            0,
        )?);
    }
    let max_o = ortho_energies.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let min_o = ortho_energies.iter().copied().fold(f64::INFINITY, f64::min);
    let visibility_o = (max_o - min_o) / (max_o + min_o);
    assert!(
        visibility_o < 1e-14,
        "orthogonal polarization visibility {visibility_o:.3e}, energies {ortho_energies:?}"
    );
    for &energy in &ortho_energies {
        assert!((energy - 1.0).abs() < 1e-13, "orthogonal energy {energy}");
    }

    // Control: the same setup with parallel polarizations does interfere.
    let mut control_energies = Vec::new();
    for k in 0..4 {
        #[allow(clippy::cast_precision_loss)]
        let z_b = 0.25 + k as f64 * lambda_mm / 4.0;
        let launch_a = square_launch(0.0, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
        let launch_b = square_launch(z_b, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
        control_energies.push(two_beam_energy(
            &scene,
            detector,
            &tracer,
            &launch_a,
            &launch_b,
            CoherenceMode::Coherent,
            0,
            0,
            0,
            0,
        )?);
    }
    let max_c = control_energies.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let min_c = control_energies.iter().copied().fold(f64::INFINITY, f64::min);
    let visibility_c = (max_c - min_c) / (max_c + min_c);
    assert!(
        visibility_c > 0.5,
        "parallel-polarization control visibility {visibility_c}, energies {control_energies:?}"
    );
    println!("orthogonal visibility {visibility_o:.3e}, parallel control visibility {visibility_c:.6}");

    // Equal independent orthogonal states add to an unpolarized Stokes vector
    // in the common detector frame.
    let launch_h = square_launch(0.0, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
    let launch_v = square_launch(0.25 + lambda_mm / 4.0, lambda_nm, 0.5, JonesVector::linear_vertical())?;
    let trace_h = tracer.trace_field_with_phase(&launch_h)?;
    let trace_v = tracer.trace_field_with_phase(&launch_v)?;
    let mut acc = CoherenceDetector::new(detector, 1, 1, (-1.0, 1.0), (-1.0, 1.0), CoherenceMode::Coherent)?;
    acc.accumulate(&scene, &trace_h, 0, 0)?;
    acc.accumulate(&scene, &trace_v, 0, 1)?;
    let stokes = acc.stokes_map()[0];
    assert!((stokes.s0 - 1.0).abs() < 1e-13, "orthogonal S0 {}", stokes.s0);
    assert!(stokes.s1.abs() < 1e-14, "orthogonal S1 {}", stokes.s1);
    assert!(stokes.s2.abs() < 1e-14, "orthogonal S2 {}", stokes.s2);
    assert!(stokes.s3.abs() < 1e-14, "orthogonal S3 {}", stokes.s3);
    Ok(())
}

#[test]
fn wavelength_source_point_and_polarization_state_stay_isolated() -> TestResult {
    let (scene, detector) = flat_detector_scene()?;
    let config = m1_config().with_polarized(true);
    let tracer = BeamTracer::new(&scene, &config)?;
    let lambda_nm = 532.0;
    let lambda_mm = lambda_nm * 1e-6;
    // Half a fringe of optical path difference: interference is destructive.
    let z_half = (1000.5) * lambda_mm;
    let launch_a = square_launch(0.0, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
    let launch_b = square_launch(z_half, lambda_nm, 0.5, JonesVector::linear_horizontal())?;

    let same = two_beam_energy(
        &scene,
        detector,
        &tracer,
        &launch_a,
        &launch_b,
        CoherenceMode::Coherent,
        0,
        0,
        0,
        0,
    )?;
    assert!(same.abs() < 1e-9, "same-key control should be destructive: {same}");

    // Different source point.
    let different_source = two_beam_energy(
        &scene,
        detector,
        &tracer,
        &launch_a,
        &launch_b,
        CoherenceMode::Coherent,
        0,
        1,
        0,
        0,
    )?;
    assert!(
        (different_source - 1.0).abs() < 1e-12,
        "source-point isolation {different_source}"
    );

    // Independent polarization state (same Jones vector, distinct state tag).
    let different_polarization = two_beam_energy(
        &scene,
        detector,
        &tracer,
        &launch_a,
        &launch_b,
        CoherenceMode::Coherent,
        0,
        0,
        0,
        1,
    )?;
    assert!(
        (different_polarization - 1.0).abs() < 1e-12,
        "polarization-state isolation {different_polarization}"
    );

    // Different wavelengths: trace the second launch at 633 nm.
    let launch_b_other = square_launch(z_half, 633.0, 0.5, JonesVector::linear_horizontal())?;
    let different_wavelength = two_beam_energy(
        &scene,
        detector,
        &tracer,
        &launch_a,
        &launch_b_other,
        CoherenceMode::Coherent,
        0,
        0,
        0,
        0,
    )?;
    assert!(
        (different_wavelength - 1.0).abs() < 1e-12,
        "wavelength isolation {different_wavelength}"
    );
    println!(
        "isolation: same-key {same:.3e}, different source {different_source:.16}, \
         different pol {different_polarization:.16}, different lambda {different_wavelength:.16}"
    );
    Ok(())
}

#[test]
fn partial_coherence_matches_gaussian_spectral_limits() -> TestResult {
    let (scene, detector) = flat_detector_scene()?;
    let config = m1_config().with_polarized(true);
    let tracer = BeamTracer::new(&scene, &config)?;
    let lambda_nm = 532.0;
    let lambda_mm = lambda_nm * 1e-6;
    let width_nm = 1.0;

    // Closed form checks for the coherence helpers.
    let l_c = gaussian_coherence_length_mm(lambda_nm, width_nm);
    let expected_l_c = (2.0 * 2.0_f64.ln()).sqrt() / core::f64::consts::PI * lambda_mm * lambda_mm / (width_nm * 1e-6);
    assert!((l_c - expected_l_c).abs() < 1e-15);
    assert!(gaussian_coherence_weight(0.0, lambda_nm, width_nm) == 1.0);
    assert_eq!(gaussian_coherence_weight(0.0, lambda_nm, f64::MAX), 1.0);
    assert_eq!(gaussian_coherence_weight(0.0, lambda_nm, f64::INFINITY), 1.0);
    assert_eq!(gaussian_coherence_weight(l_c, lambda_nm, f64::INFINITY), 0.0);
    assert!(
        (gaussian_coherence_weight(l_c, lambda_nm, width_nm) - (-0.5_f64).exp()).abs() < 1e-15,
        "mu(L_c) = {:.17e}, exp(-0.5) = {:.17e}, L_c = {l_c:.17e}",
        gaussian_coherence_weight(l_c, lambda_nm, width_nm),
        (-0.5_f64).exp()
    );
    let sigma_wavenumber = (width_nm * 1e-6 / (lambda_mm * lambda_mm)) / (2.0 * (2.0 * 2.0_f64.ln()).sqrt());
    let dl = 0.07;
    let expected_mu = (-2.0 * core::f64::consts::PI.powi(2) * sigma_wavenumber * sigma_wavenumber * dl * dl).exp();
    assert!((gaussian_coherence_weight(dl, lambda_nm, width_nm) - expected_mu).abs() < 1e-15);

    // Michelson-like path-difference sweep: energy is 1 + mu(ΔL) cos(k ΔL)
    // for two equal 0.5-power parallel beams.
    let mode = CoherenceMode::PartiallyCoherent {
        spectral_width_nm: width_nm,
    };
    let mut max_analytic = 0.0_f64;
    for &dz in &[0.0, 0.05, l_c * 0.5, l_c, l_c * 2.0, 0.5] {
        let launch_a = square_launch(0.0, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
        let launch_b = square_launch(dz, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
        let energy = two_beam_energy(&scene, detector, &tracer, &launch_a, &launch_b, mode, 0, 0, 0, 0)?;
        let mu = gaussian_coherence_weight(dz, lambda_nm, width_nm);
        let expected = 1.0 + mu * (core::f64::consts::TAU * dz / lambda_mm).cos();
        let error = (energy - expected).abs();
        max_analytic = max_analytic.max(error);
        assert!(
            error < 1e-11,
            "dz {dz}: energy {energy:.16}, expected {expected:.16}, error {error:.3e}"
        );
    }

    // Short-coherence limit approaches the incoherent map.
    let launch_a = square_launch(0.0, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
    let launch_b = square_launch(0.2, lambda_nm, 0.5, JonesVector::linear_horizontal())?;
    let trace_a = tracer.trace_field_with_phase(&launch_a)?;
    let trace_b = tracer.trace_field_with_phase(&launch_b)?;
    let mut short = CoherenceDetector::new(
        detector,
        1,
        1,
        (-1.0, 1.0),
        (-1.0, 1.0),
        CoherenceMode::PartiallyCoherent {
            spectral_width_nm: 1.0e6,
        },
    )?;
    short.accumulate(&scene, &trace_a, 0, 0)?;
    short.accumulate(&scene, &trace_b, 0, 0)?;
    let mut inc = CoherenceDetector::new(detector, 1, 1, (-1.0, 1.0), (-1.0, 1.0), CoherenceMode::Incoherent)?;
    inc.accumulate(&scene, &trace_a, 0, 0)?;
    inc.accumulate(&scene, &trace_b, 0, 0)?;
    let short_diff = (short.total_energy() - inc.total_energy()).abs();
    assert!(short_diff < 1e-13, "short-coherence vs incoherent: {short_diff:.3e}");

    // Long-coherence limit approaches the coherent map.
    let mut long = CoherenceDetector::new(
        detector,
        1,
        1,
        (-1.0, 1.0),
        (-1.0, 1.0),
        CoherenceMode::PartiallyCoherent {
            spectral_width_nm: 1.0e-9,
        },
    )?;
    long.accumulate(&scene, &trace_a, 0, 0)?;
    long.accumulate(&scene, &trace_b, 0, 0)?;
    let mut coherent = CoherenceDetector::new(detector, 1, 1, (-1.0, 1.0), (-1.0, 1.0), CoherenceMode::Coherent)?;
    coherent.accumulate(&scene, &trace_a, 0, 0)?;
    coherent.accumulate(&scene, &trace_b, 0, 0)?;
    let long_diff = (long.total_energy() - coherent.total_energy()).abs();
    assert!(long_diff < 1e-13, "long-coherence vs coherent: {long_diff:.3e}");
    println!(
        "partial coherence: L_c {l_c:.6} mm, sweep max error {max_analytic:.3e}, \
         short-limit diff {short_diff:.3e}, long-limit diff {long_diff:.3e}"
    );
    Ok(())
}

/// A 1-D pupil-expander plate with a wide in-coupler and launch so adjacent
/// out-coupled replicas really overlap on the detector.
fn pupil_expander_fixture() -> TestResult2<(Plate, usize)> {
    let in_coupler = GratingSpec::with_table(Aperture::rectangular(2.5, 3.0), support::PERIOD_MM, 0.0, vec![(1, 1.0)])?;
    let out_coupler = GratingSpec::new(
        Aperture::rectangular(5.0, 3.0).decentered(7.0, 0.0),
        support::PERIOD_MM,
        0.0,
        vec![-1],
        table(vec![(-1, 0.3)]),
    )?;
    let mut plate = SlabBuilder::new(n_glass(support::N_PLATE), air(), support::THICKNESS)?
        .size(14.0, 3.0)?
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, out_coupler)
        .walls(EdgeWalls::absorbing())
        .build()?;
    let detector = plate.scene.push(
        SceneSurface::new(
            plane()
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, support::DETECTOR_Z))?)
                .with_aperture(Aperture::rectangular(8.0, 3.0).decentered(7.0, 0.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok((plate, detector))
}

fn map_contrast(map: &[f64]) -> f64 {
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for &value in map {
        if value > 1e-14 {
            min = min.min(value);
            max = max.max(value);
        }
    }
    if max > 0.0 { (max - min) / (max + min) } else { 0.0 }
}

/// Largest relative interference modulation of `map` against the incoherent
/// reference over cells carrying energy: `max |I - I_inc| / I_inc`.
fn fringe_contrast(map: &[f64], reference: &[f64]) -> f64 {
    let max_ref = reference.iter().copied().fold(0.0_f64, f64::max);
    let threshold = 1e-12 * max_ref;
    let mut worst = 0.0_f64;
    for (&value, &exact) in map.iter().zip(reference) {
        if exact > threshold {
            worst = worst.max((value - exact).abs() / exact);
        }
    }
    worst
}

#[test]
fn pupil_expander_compares_laser_and_led_fringe_contrast() -> TestResult {
    let (plate, detector) = pupil_expander_fixture()?;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(2.0, 1.0, 8, 4)?)?;
    let launch = BeamLaunch::from_source_grid(&source, 0, 0)?.with_jones(JonesVector::linear_horizontal());
    let config = m1_config()
        .with_polarized(true)
        .with_energy_cutoff(1e-12)
        .with_max_depth(64);
    let tracer = BeamTracer::new(&plate.scene, &config)?;
    let trace = tracer.trace_field_with_phase(&launch)?;
    let detector_beams = &trace.result().detector_beams;
    assert!(
        detector_beams.len() >= 3,
        "fixture should have several replicated out-coupled beams, got {}",
        detector_beams.len()
    );

    let extent_x = (0.0, 14.0);
    let extent_y = (-3.0, 3.0);
    let nx = 28;
    let ny = 6;
    let incoherent_ref = cell_map(detector_beams, extent_x, extent_y, nx, ny);
    let some_overlap = incoherent_ref.iter().filter(|&&value| value > 1e-14).count();
    assert!(some_overlap > 0);

    let mut incoherent = CoherenceDetector::new(detector, nx, ny, extent_x, extent_y, CoherenceMode::Incoherent)?;
    incoherent.accumulate(&plate.scene, &trace, 0, 0)?;
    let mut laser = CoherenceDetector::new(detector, nx, ny, extent_x, extent_y, CoherenceMode::Coherent)?;
    laser.accumulate(&plate.scene, &trace, 0, 0)?;
    let mut led = CoherenceDetector::new(
        detector,
        nx,
        ny,
        extent_x,
        extent_y,
        CoherenceMode::PartiallyCoherent {
            spectral_width_nm: 20.0,
        },
    )?;
    led.accumulate(&plate.scene, &trace, 0, 0)?;

    let incoherent_diff = incoherent
        .energy_map()
        .iter()
        .zip(&incoherent_ref)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    assert!(
        incoherent_diff == 0.0,
        "incoherent fixture map differs from cell_map: {incoherent_diff}"
    );

    let led_diff = led
        .energy_map()
        .iter()
        .zip(&incoherent_ref)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    assert!(
        led_diff < 1e-12,
        "LED map should be incoherent for this OPL spread: {led_diff}"
    );

    let laser_contrast = map_contrast(laser.energy_map());
    let incoherent_contrast = map_contrast(incoherent.energy_map());
    let led_contrast = map_contrast(led.energy_map());
    let laser_fringe = fringe_contrast(laser.energy_map(), &incoherent_ref);
    let led_fringe = fringe_contrast(led.energy_map(), &incoherent_ref);
    let rel_change = laser
        .energy_map()
        .iter()
        .zip(incoherent_ref.iter())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max)
        / incoherent_ref.iter().copied().fold(0.0, f64::max).max(1e-30);
    assert!(
        rel_change > 0.02,
        "laser coherent map must differ from the incoherent map (relative change {rel_change:.4})"
    );
    assert!(
        laser_fringe > 0.1,
        "laser fringe contrast {laser_fringe:.6} should be visible in the eyebox"
    );
    assert!(
        led_fringe < 1e-12,
        "LED fringe contrast {led_fringe:.3e} should vanish over the replica OPL spread"
    );
    assert!(
        laser_fringe > led_fringe,
        "laser fringe contrast {laser_fringe:.6} should exceed LED {led_fringe:.3e}"
    );
    println!(
        "pupil expander: {} detector beams, {} occupied cells; laser fringe contrast {laser_fringe:.6}, \
         LED fringe contrast {led_fringe:.3e}; spatial map contrast laser {laser_contrast:.6}, \
         LED {led_contrast:.6}, incoherent {incoherent_contrast:.6}; max relative laser change \
         {rel_change:.6}; LED vs incoherent max diff {led_diff:.3e}",
        detector_beams.len(),
        some_overlap
    );
    Ok(())
}

/// Energy and Stokes maps as bits, with the number of kept beams.
fn snapshot(acc: &CoherenceDetector) -> (Vec<u64>, Vec<[u64; 4]>, usize) {
    (
        acc.energy_map().iter().map(|e| e.to_bits()).collect(),
        acc.stokes_map()
            .iter()
            .map(|s| [s.s0, s.s1, s.s2, s.s3].map(f64::to_bits))
            .collect(),
        acc.kept_beams(),
    )
}

#[test]
fn a_later_call_with_an_earlier_key_still_interferes() -> TestResult {
    // A, B, A: half a wave apart, so the two A beams cancel and B stays.
    let (scene, detector) = flat_detector_scene()?;
    let config = m1_config().with_polarized(true);
    let tracer = BeamTracer::new(&scene, &config)?;
    let h = JonesVector::linear_horizontal();
    let first = tracer.trace_field_with_phase(&square_launch(0.0, LAMBDA_NM, 0.5, h)?)?;
    let second = tracer.trace_field_with_phase(&square_launch(1000.5 * LAMBDA_NM * 1e-6, LAMBDA_NM, 0.5, h)?)?;
    let mut acc = CoherenceDetector::new(detector, 3, 2, (-1.0, 1.0), (-1.0, 1.0), CoherenceMode::Coherent)?;
    acc.accumulate(&scene, &first, 0, 0)?;
    acc.accumulate(&scene, &first, 1, 0)?;
    assert!((acc.total_energy() - 1.0).abs() < 1e-12);
    acc.accumulate(&scene, &second, 0, 0)?;
    assert!((acc.total_energy() - 0.5).abs() < 1e-9, "{}", acc.total_energy());
    assert_eq!(acc.kept_beams(), 3);
    assert!(acc.kept_bytes() > 0);
    Ok(())
}

#[test]
fn completed_keys_are_refused_and_errors_leave_the_detector_unchanged() -> TestResult {
    let (scene, detector) = flat_detector_scene()?;
    let config = m1_config().with_polarized(true);
    let tracer = BeamTracer::new(&scene, &config)?;
    let h = JonesVector::linear_horizontal();
    let green = tracer.trace_field_with_phase(&square_launch(0.0, 532.0, 0.5, h)?)?;
    let red = tracer.trace_field_with_phase(&square_launch(0.0, 633.0, 0.5, h)?)?;
    let blue = tracer.trace_field_with_phase(&square_launch(0.0, 450.0, 0.5, h)?)?;
    let partial = CoherenceMode::partially_coherent(1.0)?;
    for mode in [CoherenceMode::Coherent, partial, CoherenceMode::Incoherent] {
        let mut acc = CoherenceDetector::new(detector, 3, 2, (-1.0, 1.0), (-1.0, 1.0), mode)?;
        // Owned traces work as well as borrowed ones, and wavelengths may mix.
        acc.accumulate_complete_group(&scene, vec![green.clone(), red.clone()], 0, 0)?;
        acc.accumulate(&scene, &green, 1, 0)?;
        let before = snapshot(&acc);

        // A completed key cannot be used again, by either call.
        assert!(acc.accumulate(&scene, &green, 0, 0).is_err());
        assert!(acc.accumulate_complete_group(&scene, [&green], 0, 0).is_err());
        // An open key cannot be completed.
        assert!(acc.accumulate_complete_group(&scene, [&green], 1, 0).is_err());
        // The second trace fails: the first must not have been added either.
        assert!(acc.accumulate_complete_group(&scene, [&blue, &red], 0, 0).is_err());
        // A scene without this detector.
        assert!(acc.accumulate(&Scene::new(), &blue, 0, 0).is_err());
        assert!(acc.accumulate_complete_group(&Scene::new(), [&blue], 0, 0).is_err());
        assert_eq!(snapshot(&acc), before, "{mode:?}");

        // None of the failed calls has used up a key.
        acc.accumulate_complete_group(&scene, [&blue], 0, 0)?;
        acc.accumulate_complete_group(&scene, core::iter::empty::<&PhasedBeamResult>(), 7, 7)?;
        acc.accumulate(&scene, &green, 7, 7)?;
        assert!((acc.total_energy() - 2.5).abs() < 1e-12, "{}", acc.total_energy());
    }
    Ok(())
}
