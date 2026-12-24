//! Validation and cost benchmarks for ray differentials (L4) in `taffeta-waveguide`:
//! 1. Planar plate: deterministic differential map vs exact M1 `BeamTracer` cell map.
//! 2. Roulette waveguide: differential batch CI (Student-t 95%) vs M1 exact reference,
//!    with multi-seed CI coverage check.
//! 3. Weighted hits: ADRRS weight windows (M3) + Sobol `StochasticSource` (K3)
//!    differential maps with batch CIs.
//! 4. `#[ignore]` release benchmark: 10^7-ray binned reference vs roulette differential
//!    map, 50-seed CI coverage report, and off-path A/B + differentials-on cost breakdown.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::sync::Arc;
use std::time::Instant;

use support::bench::{Variant, interleave, time_ms};
use support::{LAMBDA_NM, air, n_glass};

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::IdealCoating;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::irradiance::{DifferentialEstimator, MapGrid, RayTubes, SubBin};
use taffeta_core::material::Constant;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Coating, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::beam::eyebox::cell_map as beam_cell_map;
use taffeta_waveguide::{
    BeamAdjointImportance, BeamConfig, BeamLaunch, BeamTracer, CascadeBuilder, DetectorBeam, Edge, EdgeWalls, Eyebox,
    FacetArrayBuilder, FacetRow, GuidedBeam, IncouplingPrism, MergePolicy, MirrorSpec, PupilDomain, PupilGrid,
    RouletteSampling, Scene, SceneSurface, Sequence, SourceGrid, StochasticSource, TraceConfig, Tracer,
    WeightWindowConfig, equal_output_reflectances, out_coupling_facet,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Builds the 4-mirror partial-mirror cascade with a side detector (planar plate).
fn partial_mirror_scene() -> core::result::Result<(Scene, usize), taffeta_waveguide::Error> {
    let n = 4;
    let reflectances = equal_output_reflectances(n);
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), 20.0)?
        .size(20.0, 20.0)?
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)));
    for (k, &r) in reflectances.iter().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let z = 2.0 + 4.0 * k as f64;
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, z),
            2.0,
            8.0,
            (0.0, 45.0, 0.0),
            Arc::new(IdealCoating::splitter(r)),
        )?);
    }
    let mut cascade = builder.build()?;
    let detector = cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::from_tilts_deg(Vec3::new(-50.0, 0.0, 0.0), 0.0, 90.0, 0.0)?)
                .with_aperture(Aperture::rectangular(40.0, 40.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    Ok((cascade.scene, detector))
}

/// Curved-plate fixture: flat glass entry at z = 0, spherical exit at z = 4 mm
/// (radius `radius_mm`), and an absorbing detector plane at `detector_z`.
fn curved_plate_scene(
    radius_mm: f64,
    detector_z: f64,
) -> core::result::Result<(Scene, usize), taffeta_waveguide::Error> {
    let glass = n_glass(1.52);
    let mut scene = Scene::new();
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
                .with_frame(Frame::identity())
                .with_aperture(Aperture::rectangular(12.0, 12.0)),
            air(),
            glass.clone(),
        )
        .named("flat_entry"),
    );
    scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::sphere(radius_mm)?), Arc::new(Refractive::default()))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 4.0))?)
                .with_aperture(Aperture::rectangular(12.0, 12.0)),
            glass,
            air(),
        )
        .named("curved_outer_face"),
    );
    let det = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, detector_z))?)
                .with_aperture(Aperture::rectangular(20.0, 20.0)),
            air(),
            air(),
        )
        .detector()
        .named("curved_eye"),
    );
    Ok((scene, det))
}

fn m1_reference(
    scene: &Scene,
    detector: usize,
    source: &SourceGrid,
    grid: &MapGrid,
) -> Result<(Vec<f64>, BeamLaunch), Box<dyn std::error::Error>> {
    let beam_cfg = BeamConfig::default().with_merge(MergePolicy::None);
    let beam_launch = BeamLaunch::from_source_grid(source, 0, 0)?;
    let beam_res = BeamTracer::new(scene, &beam_cfg)?.trace_field(&beam_launch)?;
    let det_beams: Vec<DetectorBeam> = beam_res
        .detector_beams
        .into_iter()
        .filter(|b| b.surface == detector)
        .collect();
    let bins = beam_cell_map(&det_beams, grid.x_mm, grid.y_mm, grid.nx, grid.ny);
    Ok((bins, beam_launch))
}

#[test]
fn planar_plate_differentials_match_m1_beam_map() -> TestResult {
    let (scene, detector) = partial_mirror_scene()?;
    let half_w = 0.8;
    let half_h = 0.8;
    let nx_p = 16_usize;
    let ny_p = 16_usize;
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);
    let cell_area = pupil_area / (nx_p * ny_p) as f64;

    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(half_w, half_h, nx_p, ny_p)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let eye = Eyebox::new(detector, 160, 40, (-16.0, 0.0), (-2.0, 2.0), 1, 1)?;
    let grid: MapGrid = eye.grid();

    // 1. Exact M1 beam reference.
    let (m1_bins, _) = m1_reference(&scene, detector, &source, &grid)?;
    let m1_irrad: Vec<f64> = m1_bins.iter().map(|&e| e / grid.cell_area()).collect();

    // 2. Deterministic ray differentials via Eyebox::irradiance_map(&DifferentialEstimator).
    let cfg = TraceConfig::deterministic();
    let tracer = Tracer::new(&scene, &cfg).with_differential_cell_area(cell_area);
    let results = tracer.trace(&rays)?;
    let est = DifferentialEstimator::new();
    let diff_map = eye.irradiance_map(&est, &scene, &source, &results, 0, 0)?;

    assert!(!diff_map.folds.warn, "planar cascade has no caustic folds");
    let accounted = diff_map.energy() + diff_map.energy_report.outside_energy;
    let energy_rel = (accounted - diff_map.energy_report.hit_energy).abs() / diff_map.energy_report.hit_energy;
    assert!(energy_rel < 1e-12, "planar plate energy imbalance: {energy_rel:.3e}");

    // Total eyebox energy matches M1 exact energy.
    let m1_total: f64 = m1_bins.iter().sum();
    let total_rel = (diff_map.energy() - m1_total).abs() / m1_total;
    assert!(
        total_rel < 5e-3,
        "planar plate total energy diff={} vs M1={} (rel={:.3}%)",
        diff_map.energy(),
        m1_total,
        total_rel * 100.0
    );

    // Interior cells (at least 3 cells = 0.3 mm inside each beam plateau).
    let m1_peak = m1_irrad.iter().copied().fold(0.0_f64, f64::max);
    let mut sq_err = 0.0;
    let mut interior = 0_usize;
    for iy in 3..(grid.ny - 3) {
        for ix in 3..(grid.nx - 3) {
            let mut all_interior = true;
            for dy in -3_isize..=3 {
                for dx in -3_isize..=3 {
                    let j = ((iy as isize + dy) as usize) * grid.nx + (ix as isize + dx) as usize;
                    if m1_irrad[j] < 0.99 * m1_peak {
                        all_interior = false;
                        break;
                    }
                }
                if !all_interior {
                    break;
                }
            }
            if all_interior {
                let idx = iy * grid.nx + ix;
                let rel = (diff_map.values[idx] - m1_irrad[idx]).abs() / m1_irrad[idx];
                sq_err += rel * rel;
                interior += 1;
            }
        }
    }
    assert!(interior >= 10, "expected >= 10 interior cells, got {interior}");
    let rms_rel = (sq_err / interior as f64).sqrt();
    println!(
        "planar plate diff-vs-M1: interior={interior}, rms_rel={:.4}%, total_rel={:.4}%",
        rms_rel * 100.0,
        total_rel * 100.0
    );
    assert!(
        rms_rel < 0.01,
        "planar plate interior diff vs M1 RMS rel {:.4}% exceeds 1%",
        rms_rel * 100.0
    );
    Ok(())
}

#[test]
fn roulette_differentials_ci_and_coverage_over_seeds() -> TestResult {
    let (scene, detector) = partial_mirror_scene()?;
    let half_w = 0.8;
    let half_h = 0.8;
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);
    // Eyebox covers the first two mirrors (-8.0, 0.0) so each roulette ray
    // genuinely has a 50% chance of landing inside vs outside (non-zero variance).
    let eye = Eyebox::new(detector, 16, 8, (-8.0, 0.0), (-2.0, 2.0), 1, 1)?;
    let grid = eye.grid();

    let ref_grid_src = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(half_w, half_h, 4, 4)?)?;
    let (m1_bins, _) = m1_reference(&scene, detector, &ref_grid_src, &grid)?;
    let m1_total: f64 = m1_bins.iter().sum();

    let source = StochasticSource::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_w,
            half_y_mm: half_h,
        })?
        .with_sequence(Sequence::Sobol);

    let est = DifferentialEstimator::new();
    let n_batches = 30_usize;
    let batch_rays = 64_usize;
    let cell_area = pupil_area / batch_rays as f64;

    let n_seeds = 40_usize;
    let mut covered = 0_usize;
    for seed_idx in 0..n_seeds {
        let mut batch_results = Vec::with_capacity(n_batches);
        for b in 0..n_batches {
            let batch_seed = (seed_idx as u64) * 10_000 + (b as u64) + 1;
            let rays = source.sample_batch(batch_rays, batch_seed)?;
            let cfg = TraceConfig::roulette(batch_seed.wrapping_mul(0x9E37_79B9_7F4A_7C15))
                .with_roulette_sampling(RouletteSampling::Plain);
            let tracer = Tracer::new(&scene, &cfg).with_differential_cell_area(cell_area);
            batch_results.push(tracer.trace(&rays)?);
        }
        let ci = eye.irradiance_map_batches(&est, &scene, &batch_results)?;
        assert!(ci.energy_se > 0.0, "expected non-zero roulette variance");
        if (ci.mean.energy() - m1_total).abs() <= ci.energy_ci_half_width {
            covered += 1;
        }
    }
    let coverage = covered as f64 / n_seeds as f64;
    println!(
        "roulette differential 95% t-CI coverage over {n_seeds} seeds: {covered}/{n_seeds} ({:.1}%)",
        coverage * 100.0
    );
    assert!(
        coverage >= 0.80,
        "empirical 95% CI coverage {coverage:.2} unexpectedly low ({covered}/{n_seeds})"
    );
    Ok(())
}

#[test]
fn weight_window_and_sobol_differential_map() -> TestResult {
    let (scene, detector) = partial_mirror_scene()?;
    let half_w = 0.8;
    let half_h = 0.8;
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);
    let eye = Eyebox::new(detector, 16, 8, (-16.0, 0.0), (-2.0, 2.0), 1, 1)?;
    let grid = eye.grid();

    let ref_grid_src = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(half_w, half_h, 4, 4)?)?;
    let (m1_bins, launch) = m1_reference(&scene, detector, &ref_grid_src, &grid)?;
    let m1_total: f64 = m1_bins.iter().sum();

    let beam_cfg = BeamConfig::default().with_merge(MergePolicy::None);
    let importance = Arc::new(BeamAdjointImportance::from_launch(
        &scene, &beam_cfg, &launch, detector,
    )?);
    let ww = WeightWindowConfig::new(importance);

    let source = StochasticSource::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_w,
            half_y_mm: half_h,
        })?
        .with_sequence(Sequence::Sobol);

    let n_batches = 24_usize;
    let batch_rays = 64_usize;
    let cell_area = pupil_area / batch_rays as f64;
    let mut batches = Vec::with_capacity(n_batches);
    for b in 0..n_batches {
        let seed = 0xD1FF_0000 + b as u64;
        let rays = source.sample_batch(batch_rays, seed)?;
        let cfg = TraceConfig::roulette(seed ^ 0xA5A5_5A5A).with_eyebox(detector);
        let tracer = Tracer::new(&scene, &cfg)
            .with_weight_window(&ww)
            .with_differential_cell_area(cell_area);
        batches.push(tracer.trace(&rays)?);
    }

    let est = DifferentialEstimator::new();
    let ci = eye.irradiance_map_batches(&est, &scene, &batches)?;
    let diff = (ci.mean.energy() - m1_total).abs();
    println!(
        "M3+Sobol differential map: mean_energy={:.6} +/- {:.6} (95% t-CI, t={:.3}), M1={:.6}",
        ci.mean.energy(),
        ci.energy_ci_half_width,
        ci.t_critical,
        m1_total
    );
    assert!(
        diff <= 2.0 * ci.energy_ci_half_width + 1e-4,
        "M3+Sobol differential energy {} far from M1 {} (CI half-width {})",
        ci.mean.energy(),
        m1_total,
        ci.energy_ci_half_width
    );
    Ok(())
}

#[test]
fn polarized_and_scalar_differential_maps_agree_on_polarization_independent_scene() -> TestResult {
    let (scene, detector) = partial_mirror_scene()?;
    let half_w = 0.8;
    let half_h = 0.8;
    let nx_p = 12_usize;
    let ny_p = 12_usize;
    let cell_area = (2.0 * half_w) * (2.0 * half_h) / (nx_p * ny_p) as f64;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(half_w, half_h, nx_p, ny_p)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let eye = Eyebox::new(detector, 64, 16, (-16.0, 0.0), (-2.0, 2.0), 1, 1)?;
    let est = DifferentialEstimator::new();

    for (mode_name, cfg) in [
        ("deterministic", TraceConfig::deterministic()),
        (
            "roulette",
            TraceConfig::roulette(0xBEEF_1234).with_roulette_sampling(RouletteSampling::Plain),
        ),
    ] {
        let tracer = Tracer::new(&scene, &cfg).with_differential_cell_area(cell_area);
        let scalar_res = tracer.trace(&rays)?;
        let scalar_map = eye.irradiance_map_differentials(&est, &scene, &scalar_res)?;

        for (pol_name, jones) in [
            ("horizontal", JonesVector::linear_horizontal()),
            ("vertical", JonesVector::linear_vertical()),
            ("rcp", JonesVector::circular_right()),
        ] {
            let pol_res = tracer.trace_polarized(&rays, &jones)?;
            let pol_map = eye.irradiance_map_polarized_differentials(&est, &scene, &pol_res)?;
            let max_diff = scalar_map
                .values
                .iter()
                .zip(&pol_map.values)
                .map(|(&a, &b)| (a - b).abs())
                .fold(0.0_f64, f64::max);
            let peak = scalar_map.peak().max(1e-12);
            assert!(
                max_diff / peak < 1e-12,
                "{mode_name}/{pol_name}: polarized vs scalar differential map mismatch: max_diff={max_diff:.3e}, peak={peak:.3e}"
            );
            assert!((scalar_map.energy() - pol_map.energy()).abs() < 1e-12);
        }
    }
    Ok(())
}

type H2FixtureTuple = (Scene, usize, Vec3, f64, (f64, f64));

/// Builds the H2 reflective facet-array fixture with polarization-dependent
/// SiO2 thin-film coatings (`NavetteCoating`), matching `tests/control_variates.rs`.
fn h2_facet_fixture(
    facets: usize,
    half_width: f64,
    first_x: f64,
    film_near_nm: f64,
    film_far_nm: f64,
) -> Result<H2FixtureTuple, Box<dyn std::error::Error>> {
    const N_PLATE: f64 = 1.75;
    const N_PRISM: f64 = 1.70;
    const N_FILM: f64 = 1.46;
    const MOMENTUM: f64 = 1.40;
    const THICKNESS: f64 = 1.5;
    const HALF_HEIGHT: f64 = 8.0;
    const PITCH: f64 = 1.2;
    const EYE_RELIEF: f64 = 8.0;

    let plate: Arc<dyn Material> = Arc::new(Constant::real("plate", N_PLATE));
    let prism: Arc<dyn Material> = Arc::new(Constant::real("prism", N_PRISM));
    let low: Arc<dyn Material> = Arc::new(Constant::real("SiO2", N_FILM));
    let registry = Arc::new(MaterialRegistry::new().with(low).with(plate.clone()));

    let facet = out_coupling_facet(MOMENTUM / N_PLATE)?;
    let last = facets.saturating_sub(1).max(1);
    let coatings: Vec<Arc<dyn Coating>> = (0..facets)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let t = k as f64 / last as f64;
            let thick_nm = film_near_nm + (film_far_nm - film_near_nm) * t;
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("SiO2", thick_nm)]),
                registry.clone(),
            )) as Arc<dyn Coating>
        })
        .collect();
    let row = FacetRow::new(
        Vec3::new(first_x, 0.0, THICKNESS / 2.0),
        Vec3::x(),
        PITCH,
        facets,
        facet.normal,
        HALF_HEIGHT,
        coatings,
    )?;
    let mut array = FacetArrayBuilder::new(plate, air(), THICKNESS)?
        .size(half_width, HALF_HEIGHT)?
        .named("array")
        .row(row)?
        .walls(EdgeWalls::absorbing())
        .build()?;

    array.attach(IncouplingPrism::at_face(
        Edge::MinusX,
        prism,
        GuidedBeam::Momentum(MOMENTUM),
        0.0,
        LAMBDA_NM,
    ))?;
    let eye = array.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, THICKNESS + EYE_RELIEF))?)
                .with_aperture(Aperture::rectangular(half_width, HALF_HEIGHT)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let input_dir = array.input_direction.ok_or("missing input direction")?;
    #[allow(clippy::cast_precision_loss)]
    let span = PITCH * (facets.saturating_sub(1)) as f64;
    Ok((array.scene, eye, input_dir, half_width, (first_x, first_x + span)))
}

#[test]
fn curved_plate_differentials_match_ray_tubes_and_close_energy() -> TestResult {
    let (scene, det) = curved_plate_scene(-40.0, 12.0)?;
    let half_w = 1.5;
    let half_h = 1.5;
    let nx = 16_usize;
    let ny = 16_usize;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(half_w, half_h, nx, ny)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);
    let cell_area = pupil_area / rays.len() as f64;
    let eye = Eyebox::new(det, 32, 32, (-4.0, 4.0), (-4.0, 4.0), 1, 1)?;
    let grid = eye.grid();
    let cfg = TraceConfig::deterministic();

    // 1. L3 RayTubes reference and L4 differential map from the same rays.
    let results = Tracer::new(&scene, &cfg).trace(&rays)?;
    let tube_map = eye.irradiance_map(&RayTubes::new(), &scene, &source, &results, 0, 0)?;
    let diff_results = Tracer::new(&scene, &cfg)
        .with_differential_cell_area(cell_area)
        .trace(&rays)?;
    let est = DifferentialEstimator::new();
    let diff_map = eye.irradiance_map_differentials(&est, &scene, &diff_results)?;
    assert!(!diff_map.folds.warn, "curved plate far from focus has no fold warning");

    let hit_energy: f64 = diff_results
        .iter()
        .flat_map(|r| r.detector_hits.iter())
        .filter(|h| h.surface == det)
        .map(|h| h.energy)
        .sum();
    let accounted = diff_map.energy() + diff_map.energy_report.outside_energy;
    let energy_rel = (accounted - hit_energy).abs() / hit_energy;
    assert!(energy_rel < 1e-12, "curved plate energy imbalance: {energy_rel:.3e}");
    assert_eq!(diff_map.energy_report.invalid_rays, 0);

    // 2. Interior-cell agreement against the L3 RayTubes map.
    let tube_peak = tube_map.values.iter().copied().fold(0.0_f64, f64::max);
    let mut sq = 0.0;
    let mut max_rel = 0.0_f64;
    let mut interior = 0_usize;
    for iy in 2..(grid.ny - 2) {
        for ix in 2..(grid.nx - 2) {
            let idx = iy * grid.nx + ix;
            let vt = tube_map.values[idx];
            let vd = diff_map.values[idx];
            if vt < 0.2 * tube_peak {
                continue;
            }
            // Require the 3x3 neighbourhood to stay on the same smooth side.
            let mut smooth = true;
            for dy in -1_isize..=1 {
                for dx in -1_isize..=1 {
                    let j = ((iy as isize + dy) as usize) * grid.nx + (ix as isize + dx) as usize;
                    if (tube_map.values[j] - vt).abs() > 0.05 * vt {
                        smooth = false;
                        break;
                    }
                }
                if !smooth {
                    break;
                }
            }
            if !smooth {
                continue;
            }
            let rel = (vd - vt).abs() / vt;
            max_rel = max_rel.max(rel);
            sq += rel * rel;
            interior += 1;
        }
    }
    assert!(interior >= 20, "expected >= 20 smooth interior cells, got {interior}");
    let rms_rel = (sq / interior as f64).sqrt();
    println!(
        "curved plate diff-vs-tubes: interior={interior} rms_rel={:.4}% max_rel={:.4}% energy_rel={energy_rel:.2e}",
        rms_rel * 100.0,
        max_rel * 100.0
    );
    assert!(
        rms_rel < 0.01,
        "curved plate RMS rel {:.4}% exceeds 1%",
        rms_rel * 100.0
    );
    assert!(
        max_rel < 0.02,
        "curved plate max rel {:.4}% exceeds 2%",
        max_rel * 100.0
    );
    Ok(())
}

#[test]
fn polarized_h2_facet_array_differentials_match_roulette_ci() -> TestResult {
    let (scene, det, input_dir, half_width, extent_x) = h2_facet_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
    let eye = Eyebox::new(det, 24, 8, extent_x, (-2.0, 2.0), 1, 1)?;
    let launch_origin = Vec3::new(-half_width + 1.0, 0.0, 0.0);
    let half_w = 0.6;
    let half_h = 0.6;
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);

    let stoch = StochasticSource::new(launch_origin, input_dir, LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_w,
            half_y_mm: half_h,
        })?
        .with_backoff(1.0)?
        .with_sequence(Sequence::Sobol);
    let n_batches = 24_usize;
    let batch_rays = 64_usize;
    let cutoff_fraction = 6.4e-6;

    // Regular pupil grids align with sharp path cuts in the facet array.
    // Use fixed Sobol points for the deterministic branch reference.
    let ref_count = 16_384;
    let det_rays = stoch.sample_batch(ref_count, 9)?;
    let cfg_det = TraceConfig::deterministic()
        .with_energy_cutoff(cutoff_fraction / ref_count as f64)
        .with_max_depth(32);
    let est = DifferentialEstimator::new();
    let jones = JonesVector::linear_horizontal();
    let det_pol = Tracer::new(&scene, &cfg_det)
        .with_differential_cell_area(pupil_area / ref_count as f64)
        .trace_polarized(&det_rays, &jones)?;
    let det_map = eye.irradiance_map_polarized_differentials(&est, &scene, &det_pol)?;
    assert!(det_map.energy() > 0.0);

    // Roulette differential batches use independent pupil and branch seeds.
    let cell_area = pupil_area / batch_rays as f64;
    let mut batches = Vec::with_capacity(n_batches);
    for b in 0..n_batches {
        let seed = 0x701_0000 + b as u64;
        let rays = stoch.sample_batch(batch_rays, seed)?;
        let cfg = TraceConfig::roulette(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15))
            .with_eyebox(det)
            .with_energy_cutoff(cutoff_fraction / batch_rays as f64)
            .with_max_depth(32);
        let tracer = Tracer::new(&scene, &cfg).with_differential_cell_area(cell_area);
        batches.push(tracer.trace_polarized(&rays, &jones)?);
    }
    let ci = eye.irradiance_map_polarized_batches(&est, &scene, &batches)?;
    let rel_diff = (ci.mean.energy() - det_map.energy()).abs() / det_map.energy();
    println!(
        "polarized H2 (8-facet) diff: roulette={:.6} +/- {:.6} vs det={:.6} (rel={:.3}%)",
        ci.mean.energy(),
        ci.energy_ci_half_width,
        det_map.energy(),
        rel_diff * 100.0
    );
    assert!(
        (ci.mean.energy() - det_map.energy()).abs() <= 2.5 * ci.energy_ci_half_width + 1e-4,
        "polarized H2 roulette differential energy {} vs deterministic {} (CI {})",
        ci.mean.energy(),
        det_map.energy(),
        ci.energy_ci_half_width
    );
    Ok(())
}

#[test]
#[ignore = "release benchmark: polarized H2 8-facet 10^7-ray reference vs differential CI"]
fn bench_polarized_h2_10m_reference() -> TestResult {
    let (scene, det, input_dir, half_width, _extent_x) = h2_facet_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
    // Cover the full detector width (-9.0, 9.0) so no beam straddles the border.
    let padded_x = (-half_width, half_width);
    let eye = Eyebox::new(det, 36, 8, padded_x, (-2.0, 2.0), 1, 1)?;
    let grid = eye.grid();
    let launch_origin = Vec3::new(-half_width + 1.0, 0.0, 0.0);
    let half_w = 0.6;
    let half_h = 0.6;
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);
    let jones = JonesVector::linear_horizontal();

    // 10^7-ray polarized roulette binned reference (100 chunks x 100k rays).
    let ref_src = StochasticSource::new(launch_origin, input_dir, LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_w,
            half_y_mm: half_h,
        })?
        .with_backoff(1.0)?
        .with_sequence(Sequence::Pseudo);
    let mut ref_bins = vec![0.0_f64; grid.len()];
    let ref_chunks = 100_usize;
    let ref_chunk_rays = 100_000_usize;
    let t0 = Instant::now();
    for c in 0..ref_chunks {
        let seed = 0x20_000_000 + c as u64;
        let rays = ref_src.sample_batch(ref_chunk_rays, seed)?;
        let cfg = TraceConfig::roulette(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x5A5A_A5A5)
            .with_eyebox(det)
            .with_energy_cutoff(1e-7)
            .with_max_depth(32);
        let res = Tracer::new(&scene, &cfg).trace_polarized(&rays, &jones)?;
        let mut chunk_eye = Eyebox::new(det, 36, 8, padded_x, (-2.0, 2.0), 1, 1)?.with_sub_bin(SubBin::Nearest);
        for r in &res {
            chunk_eye.accumulate(&scene, &r.trace, 0, 0)?;
        }
        for (dst, &src) in ref_bins.iter_mut().zip(chunk_eye.bins()) {
            *dst += src / ref_chunks as f64;
        }
    }
    let ref_total: f64 = ref_bins.iter().sum();
    println!(
        "L4_POL_H2_10M_REF rays=10000000 total_energy={ref_total:.6} time={:.2}s",
        t0.elapsed().as_secs_f64()
    );

    // 30-seed CI coverage of polarized differential maps (100 batches x 128 Sobol rays) vs 10^7-ray reference.
    let sobol_src = StochasticSource::new(launch_origin, input_dir, LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_w,
            half_y_mm: half_h,
        })?
        .with_backoff(1.0)?
        .with_sequence(Sequence::Sobol);
    let est = DifferentialEstimator::new();
    let n_batches = 100_usize;
    let batch_rays = 128_usize;
    let cell_area = pupil_area / batch_rays as f64;
    let n_seeds = 30_usize;
    let mut covered_total = 0_usize;
    let mut mean_energy_sum = 0.0_f64;
    for s in 0..n_seeds {
        let mut batches = Vec::with_capacity(n_batches);
        for b in 0..n_batches {
            let seed = 0x9999_0000 + (s as u64) * 1000 + (b as u64);
            let rays = sobol_src.sample_batch(batch_rays, seed)?;
            let cfg = TraceConfig::roulette(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xA5A5_5A5A)
                .with_eyebox(det)
                .with_energy_cutoff(1e-7)
                .with_max_depth(32);
            let tracer = Tracer::new(&scene, &cfg).with_differential_cell_area(cell_area);
            batches.push(tracer.trace_polarized(&rays, &jones)?);
        }
        let ci = eye.irradiance_map_polarized_batches(&est, &scene, &batches)?;
        mean_energy_sum += ci.mean.energy();
        if (ci.mean.energy() - ref_total).abs() <= ci.energy_ci_half_width {
            covered_total += 1;
        }
    }
    println!(
        "L4_POL_H2_COVERAGE seeds={n_seeds} batches={n_batches} mean_energy={:.6} vs ref={ref_total:.6} total_energy_cov={covered_total}/{n_seeds} ({:.1}%)",
        mean_energy_sum / n_seeds as f64,
        covered_total as f64 / n_seeds as f64 * 100.0
    );
    Ok(())
}

#[test]
#[ignore = "release benchmark: 10^7-ray binned reference, 50-seed CI coverage, and off-path A/B"]
fn bench_waveguide_differentials_and_10m_reference() -> TestResult {
    let (scene, detector) = partial_mirror_scene()?;
    let half_w = 0.8;
    let half_h = 0.8;
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);
    // Eyebox covers the first two mirrors (-8.0, 0.0) so roulette has genuine variance.
    let eye = Eyebox::new(detector, 32, 16, (-8.0, 0.0), (-2.0, 2.0), 1, 1)?;
    let grid = eye.grid();

    // 1. 10^7-ray binned roulette reference (chunked in 100k batches).
    let ref_source = StochasticSource::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_w,
            half_y_mm: half_h,
        })?
        .with_sequence(Sequence::Pseudo);
    let mut ref_bins = vec![0.0_f64; grid.len()];
    let ref_chunks = 100_usize;
    let ref_chunk_rays = 100_000_usize; // 10^7 rays total
    let t_ref = Instant::now();
    for c in 0..ref_chunks {
        let seed = 0x10_000_000 + c as u64;
        let rays = ref_source.sample_batch(ref_chunk_rays, seed)?;
        let cfg = TraceConfig::roulette(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x5A5A_A5A5)
            .with_roulette_sampling(RouletteSampling::Plain);
        let tracer = Tracer::new(&scene, &cfg);
        let res = tracer.trace(&rays)?;
        let mut chunk_eye =
            Eyebox::new(detector, 32, 16, (-8.0, 0.0), (-2.0, 2.0), 1, 1)?.with_sub_bin(SubBin::Nearest);
        for r in &res {
            chunk_eye.accumulate(&scene, r, 0, 0)?;
        }
        for (dst, &src) in ref_bins.iter_mut().zip(chunk_eye.bins()) {
            *dst += src / ref_chunks as f64;
        }
    }
    let ref_total: f64 = ref_bins.iter().sum();
    let ref_irrad: Vec<f64> = ref_bins.iter().map(|&e| e / grid.cell_area()).collect();
    println!(
        "L4_WG_10M_REF rays=10000000 total_energy={ref_total:.6} time={:.2}s",
        t_ref.elapsed().as_secs_f64()
    );

    // 2. 50-seed CI coverage of roulette differential maps (100 batches x 256 rays) vs 10^7-ray reference.
    // With 256 rays over 1.6x1.6 mm, h = 0.10 mm and Gaussian 3.5*sigma = 0.245 mm,
    // so cells >= 0.375 mm inside each 1.6 mm beam plateau have negligible edge smoothing.
    let est = DifferentialEstimator::new();
    let sobol_src = StochasticSource::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: half_w,
            half_y_mm: half_h,
        })?
        .with_sequence(Sequence::Sobol);
    let n_batches = 100_usize;
    let batch_rays = 256_usize;
    let cell_area = pupil_area / batch_rays as f64;
    let n_seeds = 50_usize;
    let mut covered_total = 0_usize;
    let mut covered_cells = 0_usize;
    let mut interior_cells_total = 0_usize;
    // Select cells strictly inside the flat plateau (all 3x3 neighbours > 0.10).
    let mut interior_mask = Vec::new();
    for iy in 1..(grid.ny - 1) {
        for ix in 1..(grid.nx - 1) {
            let mut all_interior = true;
            for dy in -1_isize..=1 {
                for dx in -1_isize..=1 {
                    let j = ((iy as isize + dy) as usize) * grid.nx + (ix as isize + dx) as usize;
                    if (ref_irrad[j] - ref_irrad[iy * grid.nx + ix]).abs()
                        > 0.01 * ref_irrad[iy * grid.nx + ix].max(1e-9)
                        || ref_irrad[j] < 0.05
                    {
                        all_interior = false;
                        break;
                    }
                }
                if !all_interior {
                    break;
                }
            }
            if all_interior {
                interior_mask.push(iy * grid.nx + ix);
            }
        }
    }

    for s in 0..n_seeds {
        let mut batches = Vec::with_capacity(n_batches);
        for b in 0..n_batches {
            let seed = 0x5EED_0000 + (s as u64) * 1000 + (b as u64);
            let rays = sobol_src.sample_batch(batch_rays, seed)?;
            let cfg = TraceConfig::roulette(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15))
                .with_roulette_sampling(RouletteSampling::Plain);
            let tracer = Tracer::new(&scene, &cfg).with_differential_cell_area(cell_area);
            batches.push(tracer.trace(&rays)?);
        }
        let ci = eye.irradiance_map_batches(&est, &scene, &batches)?;
        if (ci.mean.energy() - ref_total).abs() <= ci.energy_ci_half_width {
            covered_total += 1;
        }
        if s == 0
            && let Some(&idx) = interior_mask.first()
        {
            println!(
                "  sample cell idx={idx}: diff_mean={:.6} +/- {:.6} vs ref={:.6}",
                ci.mean.values[idx], ci.ci_half_width[idx], ref_irrad[idx]
            );
        }
        for &idx in &interior_mask {
            interior_cells_total += 1;
            if (ci.mean.values[idx] - ref_irrad[idx]).abs() <= ci.ci_half_width[idx] {
                covered_cells += 1;
            }
        }
    }
    println!(
        "L4_WG_COVERAGE seeds={n_seeds} batches={n_batches} total_energy_cov={covered_total}/{n_seeds} ({:.1}%) interior_cell_cov={covered_cells}/{interior_cells_total} ({:.1}%)",
        covered_total as f64 / n_seeds as f64 * 100.0,
        covered_cells as f64 / interior_cells_total.max(1) as f64 * 100.0
    );

    // 3. Interleaved cost benchmark (10 runs): off-path vs differentials-on (trace & estimator separately).
    let (plate, plate_det) = support::expansion_plate(support::table(vec![(-1, 0.25)]))?;
    let plate_eye = Eyebox::new(plate_det, 16, 8, (1.0, 11.0), (-2.0, 2.0), 1, 1)?;
    let bench_src = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.8, 0.8, 64, 64)?)?;
    let bench_rays: Vec<Ray> = bench_src.rays()?.into_iter().map(|r| r.ray).collect();
    let bench_cell_area = (1.6 * 1.6) / bench_rays.len() as f64;
    let cfg_off = TraceConfig::deterministic();

    let mut off_ms = Vec::new();
    let mut on_trace_ms = Vec::new();
    let mut on_est_ms = Vec::new();

    for _ in 0..10 {
        let t0 = Instant::now();
        let res_off = Tracer::new(&plate.scene, &cfg_off).trace(&bench_rays)?;
        let dt_off = t0.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(&res_off);
        off_ms.push(dt_off);

        let t1 = Instant::now();
        let res_on = Tracer::new(&plate.scene, &cfg_off)
            .with_differential_cell_area(bench_cell_area)
            .trace(&bench_rays)?;
        let dt_on = t1.elapsed().as_secs_f64() * 1e3;
        on_trace_ms.push(dt_on);

        let t2 = Instant::now();
        let map = plate_eye.irradiance_map_differentials(&est, &plate.scene, &res_on)?;
        let dt_est = t2.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(&map);
        on_est_ms.push(dt_est);
    }

    let stats = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        (0.5 * (v[4] + v[5]), v[0], v[9])
    };
    let (om, o0, o1) = stats(off_ms);
    let (tm, t0, t1) = stats(on_trace_ms);
    let (em, e0, e1) = stats(on_est_ms);
    println!(
        "L4_WG_BENCH rays={}: trace_off={om:.3}ms [{o0:.3}..{o1:.3}] trace_on={tm:.3}ms [{t0:.3}..{t1:.3}] ({:.2}x) est={em:.3}ms [{e0:.3}..{e1:.3}]",
        bench_rays.len(),
        tm / om
    );
    Ok(())
}

/// Curved-plate L4 cost benchmark (median/range of 10 runs): trace off, trace
/// with per-ray differentials, and differential-estimator splat on a spherical
/// exit face (`R = -40 mm`).
#[test]
#[ignore = "release benchmark: curved-plate L4 differential trace/estimator cost"]
fn bench_curved_plate_differentials_cost() -> TestResult {
    let (scene, det) = curved_plate_scene(-40.0, 12.0)?;
    let half_w = 1.5;
    let half_h = 1.5;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(half_w, half_h, 64, 64)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let pupil_area = (2.0 * half_w) * (2.0 * half_h);
    let cell_area = pupil_area / rays.len() as f64;
    let eye = Eyebox::new(det, 32, 32, (-4.0, 4.0), (-4.0, 4.0), 1, 1)?;
    let grid = eye.grid();
    let cfg = TraceConfig::deterministic();
    let est = DifferentialEstimator::new();

    let mut off_ms = Vec::new();
    let mut on_trace_ms = Vec::new();
    let mut on_est_ms = Vec::new();
    for _ in 0..10 {
        let t0 = Instant::now();
        let res_off = Tracer::new(&scene, &cfg).trace(&rays)?;
        let dt_off = t0.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(&res_off);
        off_ms.push(dt_off);

        let t1 = Instant::now();
        let res_on = Tracer::new(&scene, &cfg)
            .with_differential_cell_area(cell_area)
            .trace(&rays)?;
        let dt_on = t1.elapsed().as_secs_f64() * 1e3;
        on_trace_ms.push(dt_on);

        let t2 = Instant::now();
        let map = eye.irradiance_map_differentials(&est, &scene, &res_on)?;
        let dt_est = t2.elapsed().as_secs_f64() * 1e3;
        std::hint::black_box(&map);
        on_est_ms.push(dt_est);
    }
    let stats = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        (0.5 * (v[4] + v[5]), v[0], v[9])
    };
    let (om, o0, o1) = stats(off_ms);
    let (tm, t0, t1) = stats(on_trace_ms);
    let (em, e0, e1) = stats(on_est_ms);
    println!(
        "L4_WG_CURVED_BENCH rays={} grid={}x{} R=-40: trace_off={om:.3}ms [{o0:.3}..{o1:.3}] trace_on={tm:.3}ms [{t0:.3}..{t1:.3}] ({:.2}x) est={em:.3}ms [{e0:.3}..{e1:.3}]",
        rays.len(),
        grid.nx,
        grid.ny,
        tm / om
    );
    Ok(())
}

/// Curved plate, differentials on against off, with the cost isolated.
///
/// The bench above runs `off` first in every round, straight after the
/// single-threaded estimator of the round before, on a parallel batch of a few
/// milliseconds. Its ratio depends on that order. Here the two variants swap
/// places every round, nothing else runs between them, the batch is sixteen
/// times larger, and one thread is measured as well as all of them.
#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_curved_plate_differentials_on_against_off() -> TestResult {
    let (scene, det) = curved_plate_scene(-40.0, 12.0)?;
    let half = 1.5;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(half, half, 256, 256)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let cell_area = 4.0 * half * half / rays.len() as f64;
    let cfg = TraceConfig::deterministic();
    let off = Tracer::new(&scene, &cfg);
    let on = Tracer::new(&scene, &cfg).with_differential_cell_area(cell_area);

    // Differentials ride along: the hits are the same bit for bit.
    let (plain, carried) = (off.trace(&rays)?, on.trace(&rays)?);
    let mut hits = 0;
    for (a, b) in plain.iter().zip(&carried) {
        assert_eq!(a.detector_hits, b.detector_hits);
        assert!(a.detector_footprints.is_none());
        let footprints = b.detector_footprints.as_ref().map_or(0, |f| f.len());
        assert_eq!(footprints, b.detector_hits.len());
        hits += footprints;
    }
    assert!(hits >= rays.len() / 2, "{hits} hits");
    drop(plain);

    for threads in [1, 0] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
        let count = pool.current_num_threads();
        pool.install(|| {
            let (off, on, rays) = (&off, &on, &rays);
            let variants: Vec<Variant<'_>> = vec![
                ("off".into(), Box::new(move || time_ms(|| off.trace(rays).unwrap()).0)),
                ("on".into(), Box::new(move || time_ms(|| on.trace(rays).unwrap()).0)),
            ];
            interleave(
                &format!("differentials_curved rays={} threads={count}", rays.len()),
                15,
                variants,
            );
        });
    }
    // The estimator splat, on its own so it does not disturb the pairs above.
    let eye = Eyebox::new(det, 32, 32, (-4.0, 4.0), (-4.0, 4.0), 1, 1)?;
    let est = DifferentialEstimator::new();
    let (eye, est, carried, scene) = (&eye, &est, &carried, &scene);
    let variants: Vec<Variant<'_>> = vec![(
        "estimator".into(),
        Box::new(move || time_ms(|| eye.irradiance_map_differentials(est, scene, carried).unwrap()).0),
    )];
    interleave(&format!("differentials_curved_splat rays={}", rays.len()), 7, variants);
    Ok(())
}
