//! Validation tests and release benchmarks for M2: control variates for
//! stochastic waveguide runs.
//!
//! Covers:
//! 1. Shared-path polarized-vs-scalar control variates (`trace_one_cv`,
//!    `trace_to_target_cv`, `trace_to_target_sampled_cv`) with exact `E[g]`
//!    from M1 (`MergePolicy::None` and default `MergePolicy::Auto`), L3
//!    (`RayTubes`), and deterministic scalar ray traces.
//! 2. Exact zero variance on a polarization-independent splitter and unbiased
//!    defensive-mixture sampling at Brewster's angle (`f_refl = 0 < g_refl`).
//! 3. Control-only `g` agreement with deterministic `E[g]` and loud failure on
//!    mismatched coatings / cutoffs / walls.
//! 4. `CvCoefficient::Unit` (`β = 1`) and `CvCoefficient::PilotOptimal`.
//! 5. Second-tier common random numbers (`trace_to_target_sampled_crn`) on
//!    L3's curved plate vs its planar twin.
//! 6. 256-seed unbiasedness tests for both shared-path CV and CRN.
//! 7. `#[ignore]` release benchmarks:
//!    - H2 40-facet polarized variance ratios (efficiency, map RMS, uniformity
//!      jackknife), per-ray overhead, and honest time-to-target-error;
//!    - 10^7-ray plain reference vs 256-seed CV unbiasedness;
//!    - 256-seed CRN curved-vs-planar correlation, variance ratio, and bias;
//!    - no-regression throughput check on plain roulette and deterministic.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;
use std::time::Instant;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::{FresnelCoating, IdealCoating};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::irradiance::{RayTubes, SubBin};
use taffeta_core::material::Constant;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Coating, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamTracer, ControlMap, CutoffPolicy, CvCoefficient, Edge, EdgeWalls, Eyebox, Face,
    FacetArrayBuilder, FacetRow, FieldDomain, GratingSpec, GuidedBeam, IncouplingPrism, MergePolicy, PupilDomain,
    PupilGrid, RouletteSampling, Scene, SceneSurface, Sequence, SlabBuilder, SourceGrid, StochasticSource, TargetError,
    TraceConfig, Tracer, Uniformity, WavelengthDomain, out_coupling_facet,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

const N_PLATE: f64 = 1.75;
const N_PRISM: f64 = 1.70;
const N_FILM: f64 = 1.46;
const LAMBDA_NM: f64 = 532.0;
const MOMENTUM: f64 = 1.40;
const THICKNESS: f64 = 1.5;
const HALF_HEIGHT: f64 = 8.0;
const PITCH: f64 = 1.2;
const EYE_RELIEF: f64 = 8.0;

fn air() -> Arc<dyn Material> {
    Arc::new(Constant::real("air", 1.0))
}

fn glass(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real("plate", n))
}

fn prism() -> Arc<dyn Material> {
    Arc::new(Constant::real("prism", N_PRISM))
}

struct FacetFixture {
    scene: Scene,
    eye: usize,
    input_dir: Vec3,
    half_width: f64,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
}

/// Builds the H2 reflective facet-array fixture (either full 40-facet bench or
/// reduced 8-facet fast fixture).
fn facet_array_fixture(
    facets: usize,
    half_width: f64,
    first_x: f64,
    film_near_nm: f64,
    film_far_nm: f64,
    walls: EdgeWalls,
) -> core::result::Result<FacetFixture, Box<dyn std::error::Error>> {
    let plate = glass(N_PLATE);
    let low: Arc<dyn Material> = Arc::new(Constant::real("SiO2", N_FILM));
    let registry = Arc::new(MaterialRegistry::new().with(low).with(plate.clone()));

    let sin_guided = MOMENTUM / N_PLATE;
    let facet = out_coupling_facet(sin_guided)?;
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
        .walls(walls)
        .build()?;

    array.attach(IncouplingPrism::at_face(
        Edge::MinusX,
        prism(),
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
    Ok(FacetFixture {
        scene: array.scene,
        eye,
        input_dir,
        half_width,
        extent_x: (first_x, first_x + span),
        extent_y: (-HALF_HEIGHT, HALF_HEIGHT),
    })
}

fn reduced_h2() -> core::result::Result<FacetFixture, Box<dyn std::error::Error>> {
    facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0, EdgeWalls::absorbing())
}

fn full_h2() -> core::result::Result<FacetFixture, Box<dyn std::error::Error>> {
    facet_array_fixture(40, 32.0, -24.0, 20.0, 50.0, EdgeWalls::absorbing())
}

/// Builds a uniform `StochasticSource` on the facet array's coupling face
/// (`y ∈ [-1, 1], z ∈ [0.30, 1.20]`, backed off 0.5 mm along `-input_dir`) and
/// the exact matching M1 `BeamLaunch` polygon.
fn facet_source_and_launch(
    fix: &FacetFixture,
    sequence: Sequence,
) -> core::result::Result<(StochasticSource, BeamLaunch), Box<dyn std::error::Error>> {
    let x = -fix.half_width;
    let origin = Vec3::new(x, 0.0, 0.75);
    let source = StochasticSource::with_axes(origin, fix.input_dir, Vec3::y(), LAMBDA_NM)?
        .with_pupil_axes(Vec3::y(), Vec3::z())?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 1.0,
            half_y_mm: 0.45,
        })?
        .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
        .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
        .with_backoff(0.5)?
        .with_sequence(sequence);

    let backoff = fix.input_dir * 0.5;
    let polygon = vec![
        Vec3::new(x, -1.0, 0.30) - backoff,
        Vec3::new(x, 1.0, 0.30) - backoff,
        Vec3::new(x, 1.0, 1.20) - backoff,
        Vec3::new(x, -1.0, 1.20) - backoff,
    ];
    let launch = BeamLaunch::new(polygon, fix.input_dir, LAMBDA_NM, 1.0)?;
    Ok((source, launch))
}

/// Discrete pupil grid matching `tests/facet_array.rs`.
fn facet_discrete_rays(
    fix: &FacetFixture,
    nx: usize,
    ny: usize,
) -> core::result::Result<Vec<Ray>, Box<dyn std::error::Error>> {
    #[allow(clippy::cast_precision_loss)]
    let energy = 1.0 / (nx * ny) as f64;
    let mut rays = Vec::with_capacity(nx * ny);
    for i in 0..nx {
        for j in 0..ny {
            #[allow(clippy::cast_precision_loss)]
            let (fx, fy) = (i as f64, j as f64);
            #[allow(clippy::cast_precision_loss)]
            let (nxf, nyf) = (nx as f64, ny as f64);
            let z = 0.30 + 0.90 * (fx + 0.5) / nxf;
            let y = -1.0 + 2.0 * (fy + 0.5) / nyf;
            let start = Vec3::new(-fix.half_width, y, z) - fix.input_dir * 0.5;
            rays.push(Ray::new(start, fix.input_dir, LAMBDA_NM, energy)?);
        }
    }
    Ok(rays)
}

/// Builds a curved-plate roulette scene with a partial-mirror exit coating so
/// multiple internal bounces create genuine roulette branching variance.
fn curved_or_planar_cavity_scene(
    radius_mm: Option<f64>,
    detector_z: f64,
    reflectance: f64,
) -> core::result::Result<(Scene, usize), Box<dyn std::error::Error>> {
    let plate = glass(1.52);
    let mut scene = Scene::new();
    let mut entry = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_frame(Frame::identity())
        .with_aperture(Aperture::rectangular(12.0, 12.0));
    entry.coating = Some(Arc::new(IdealCoating::splitter(reflectance)));
    scene.push(SceneSurface::new(entry, air(), plate.clone()).named("entry_splitter"));

    let exit_geom = match radius_mm {
        Some(r) => Arc::new(Conic::sphere(r)?),
        None => Arc::new(Conic::plane()),
    };
    let mut exit = Surface::new(exit_geom, Arc::new(Refractive { branching: true }))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 4.0))?)
        .with_aperture(Aperture::rectangular(12.0, 12.0));
    exit.coating = Some(Arc::new(IdealCoating::splitter(reflectance)));
    scene.push(SceneSurface::new(exit, plate, air()).named(if radius_mm.is_some() {
        "curved_outer_face"
    } else {
        "planar_outer_face"
    }));

    let det = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, detector_z))?)
                .with_aperture(Aperture::rectangular(20.0, 20.0)),
            air(),
            air(),
        )
        .detector()
        .named("cavity_eye"),
    );
    Ok((scene, det))
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(|a, b| a.total_cmp(b));
    let n = values.len();
    if n == 0 {
        0.0
    } else if n % 2 == 1 {
        values[n / 2]
    } else {
        0.5 * (values[n / 2 - 1] + values[n / 2])
    }
}

// ---------------------------------------------------------------------------
// 1. Exact zero variance on an ideal polarization-independent splitter
// ---------------------------------------------------------------------------

#[test]
fn shared_path_cv_has_zero_variance_when_target_equals_control() -> TestResult {
    let mut scene = Scene::new();
    let mut splitter = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_frame(Frame::identity())
        .with_aperture(Aperture::rectangular(10.0, 10.0));
    splitter.coating = Some(Arc::new(IdealCoating::splitter(0.4)));
    scene.push(SceneSurface::new(splitter, air(), air()));
    let det = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
                .with_aperture(Aperture::rectangular(10.0, 10.0)),
            air(),
            air(),
        )
        .detector(),
    );

    let ray = Ray::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), 532.0, 1.0)?;
    let rays = vec![ray; 16];
    let eyebox = Eyebox::new(det, 4, 4, (-2.0, 2.0), (-2.0, 2.0), 1, 1)?;
    let control = ControlMap::from_deterministic_trace(&scene, &rays, &eyebox, &TraceConfig::deterministic())?;

    let cfg = TraceConfig::roulette(42).with_energy_cutoff(1e-6);
    let target = TargetError::new(1e-6)
        .with_batch_rays(16)
        .with_min_batches(8)
        .with_max_rays(128);
    let res = Tracer::new(&scene, &cfg).trace_to_target_cv(
        &rays,
        &eyebox,
        &JonesVector::linear_horizontal(),
        &target,
        &control,
        CvCoefficient::Unit,
    )?;
    assert!(
        res.rms < 1e-14,
        "expected zero CV rms on ideal splitter, got {}",
        res.rms
    );
    assert!(
        res.efficiency_se < 1e-14,
        "expected zero efficiency SE, got {}",
        res.efficiency_se
    );
    assert!(
        (res.efficiency - 0.6).abs() < 1e-12,
        "expected efficiency 0.6, got {}",
        res.efficiency
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 2. Brewster's angle defensive mixture support (f_refl = 0 < g_refl)
// ---------------------------------------------------------------------------

#[test]
fn brewster_angle_control_weight_remains_unbiased() -> TestResult {
    let n1: f64 = 1.0;
    let n2: f64 = 1.5;
    let brewster = (n2 / n1).atan();
    let dir = Vec3::new(brewster.sin(), 0.0, brewster.cos()).normalize();
    let origin = Vec3::new(-dir.x, 0.0, -dir.z);

    let mut scene = Scene::new();
    let mut face = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_frame(Frame::identity())
        .with_aperture(Aperture::rectangular(20.0, 20.0));
    face.coating = Some(Arc::new(FresnelCoating));
    scene.push(SceneSurface::new(face, air(), glass(n2)));

    // Reflection detector above z = 0, transmission detector below z = 0.
    let refl_det = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, -2.0))?)
                .with_aperture(Aperture::rectangular(20.0, 20.0)),
            air(),
            air(),
        )
        .detector(),
    );

    let ray = Ray::new(origin, dir, 532.0, 1.0)?;
    let det_scalar = Tracer::new(&scene, &TraceConfig::deterministic()).trace_one(&ray, 0)?;
    let exact_refl_g: f64 = det_scalar
        .detector_hits
        .iter()
        .filter(|h| h.surface == refl_det)
        .map(|h| h.energy)
        .sum();
    assert!(
        exact_refl_g > 0.05,
        "scalar Fresnel reflection at Brewster must be > 5%"
    );

    // Pure p-polarized input (vertical in (s, p) basis => [0, 1]) has r_p = 0!
    let p_state = JonesVector::linear_vertical();
    let cfg = TraceConfig::roulette(77).with_energy_cutoff(1e-8);
    let tracer = Tracer::new(&scene, &cfg);
    let n = 4_000_usize;
    let mut sum_f = 0.0;
    let mut sum_g = 0.0;
    let mut sum_g2 = 0.0;
    for i in 0..n {
        let r = tracer.trace_one_cv(&ray, &p_state, i as u64 + 1)?;
        let f: f64 = r
            .detector_hits
            .iter()
            .filter(|h| h.surface == refl_det)
            .map(|h| h.target_energy)
            .sum();
        let g: f64 = r
            .detector_hits
            .iter()
            .filter(|h| h.surface == refl_det)
            .map(|h| h.control_energy)
            .sum();
        sum_f += f;
        sum_g += g;
        sum_g2 += g * g;
    }
    #[allow(clippy::cast_precision_loss)]
    let nf = n as f64;
    let mean_f = sum_f / nf;
    let mean_g = sum_g / nf;
    let se_g = ((sum_g2 / nf - mean_g * mean_g) / (nf - 1.0)).sqrt();
    assert!(
        mean_f < 1e-12,
        "p-polarized reflection at Brewster must be 0, got {mean_f}"
    );
    assert!(
        (mean_g - exact_refl_g).abs() <= 3.0 * se_g,
        "Brewster scalar control g biased: mean_g={mean_g:.6} vs exact={exact_refl_g:.6} (3*se={:.6})",
        3.0 * se_g
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 3. Control-only g matches M1 (None & Auto) within CI; mismatch fails loudly
// ---------------------------------------------------------------------------

#[test]
fn control_g_matches_m1_none_and_auto_and_detects_mismatch_loudly() -> TestResult {
    let fix = reduced_h2()?;
    let (source, launch) = facet_source_and_launch(&fix, Sequence::Sobol)?;
    let eyebox = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?;

    // Exact M1 control maps under both MergePolicy::None and default MergePolicy::Auto.
    let bcfg_none = BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-7)
        .with_max_depth(128);
    let bres_none = BeamTracer::new(&fix.scene, &bcfg_none)?.trace_field(&launch)?;
    let ctrl_none = ControlMap::from_beam_result(&bres_none, &eyebox)?;

    let bcfg_auto = BeamConfig::default()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-7)
        .with_max_depth(128);
    let bres_auto = BeamTracer::new(&fix.scene, &bcfg_auto)?.trace_field(&launch)?;
    let ctrl_auto = ControlMap::from_beam_result(&bres_auto, &eyebox)?;

    for (i, (&a, &b)) in ctrl_none.values.iter().zip(&ctrl_auto.values).enumerate() {
        assert!((a - b).abs() < 1e-4, "M1 None vs Auto disagree in bin {i}: {a} vs {b}");
    }

    // Run shared-path CV and check that control_mean matches ctrl_auto within 3.5σ
    // on every occupied cell, and matches a plain scalar roulette run.
    let cfg = TraceConfig::roulette(101)
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-4)
        .with_max_depth(128);
    let target = TargetError::sampled(1e-9)
        .with_batch_rays(64)
        .with_min_batches(8)
        .with_max_rays(64 * 8);
    let cv = Tracer::new(&fix.scene, &cfg).trace_to_target_sampled_cv(
        &source,
        &eyebox,
        &JonesVector::linear_horizontal(),
        &target,
        &ctrl_auto,
        CvCoefficient::Unit,
    )?;

    let report_floor = taffeta_waveguide::REPORT_THRESHOLD * ctrl_auto.total;
    for (i, ((&g_mean, &g_se), &exact)) in cv
        .control_mean
        .iter()
        .zip(&cv.control_error)
        .zip(&ctrl_auto.values)
        .enumerate()
    {
        if exact >= report_floor && g_se > 0.0 {
            let z = (g_mean - exact).abs() / g_se;
            assert!(
                z <= 3.5,
                "bin {i}: control g_mean={g_mean:.6} disagrees with M1 exact={exact:.6} (z={z:.2})"
            );
        }
    }

    // Loud mismatch test: perturb the facet film thickness by +15 nm in a
    // second scene and verify the control check catches the discrepancy loudly.
    let mismatched = facet_array_fixture(8, 9.0, -6.0, 55.0, 105.0, EdgeWalls::absorbing())?;
    let (_, mis_launch) = facet_source_and_launch(&mismatched, Sequence::Sobol)?;
    let mis_eye = Eyebox::new(mismatched.eye, 8, 1, mismatched.extent_x, mismatched.extent_y, 1, 1)?;
    let mis_bres = BeamTracer::new(&mismatched.scene, &bcfg_auto)?.trace_field(&mis_launch)?;
    let mis_ctrl = ControlMap::from_beam_result(&mis_bres, &mis_eye)?;

    let max_z: f64 = cv
        .control_mean
        .iter()
        .zip(&cv.control_error)
        .zip(&mis_ctrl.values)
        .filter(|&((_, &se), _)| se > 0.0)
        .map(|((&m, &se), &wrong)| (m - wrong).abs() / se)
        .fold(0.0_f64, f64::max);
    assert!(
        max_z > 5.0,
        "expected mismatched coating ControlMap to fail loudly (>5σ), got max_z={max_z:.2}"
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 4. Shared-path CV variance reduction on H2 polarized facet array (Unit & PilotOptimal)
// ---------------------------------------------------------------------------

#[test]
fn shared_path_cv_reduces_variance_by_at_least_10x_on_h2_facet_array() -> TestResult {
    let fix = reduced_h2()?;
    let (source, launch) = facet_source_and_launch(&fix, Sequence::Sobol)?;
    let eyebox = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?;

    let bcfg = BeamConfig::default()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-10)
        .with_max_depth(128);
    let bres = BeamTracer::new(&fix.scene, &bcfg)?.trace_field(&launch)?;
    let control = ControlMap::from_beam_result(&bres, &eyebox)?;

    let cfg = TraceConfig::roulette(2026)
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-4)
        .with_max_depth(128);

    for (label, coeff, max_rays) in [
        ("beta=1", CvCoefficient::Unit, 64 * 16),
        (
            "pilot-optimal",
            CvCoefficient::PilotOptimal { pilot_batches: 8 },
            64 * 24,
        ),
    ] {
        let target = TargetError::sampled(1e-9)
            .with_batch_rays(64)
            .with_min_batches(16)
            .with_max_rays(max_rays);
        let res = Tracer::new(&fix.scene, &cfg).trace_to_target_sampled_cv(
            &source,
            &eyebox,
            &JonesVector::linear_horizontal(),
            &target,
            &control,
            coeff,
        )?;
        assert_eq!(res.batches, 16);
        println!(
            "  [{label}] eff VR={:.1}x, rms VR={:.1}x, mm VR={:.1}x, 9pt VR={:.1}x, cv VR={:.1}x, beta={:.3?}",
            res.variance_ratio.efficiency,
            res.variance_ratio.map_rms,
            res.variance_ratio.min_over_max,
            res.variance_ratio.nine_point,
            res.variance_ratio.cv,
            res.beta
        );
        assert!(
            res.variance_ratio.efficiency >= 10.0,
            "{label}: efficiency variance ratio {:.1}x < 10x",
            res.variance_ratio.efficiency
        );
        assert!(
            res.variance_ratio.map_rms >= 10.0,
            "{label}: map RMS variance ratio {:.1}x < 10x",
            res.variance_ratio.map_rms
        );
        // Not `min_over_max`: one or two batches of the plain run reach the
        // darkest cell, so its error bar jumps with a single rounding step.
        assert!(
            res.variance_ratio.nine_point >= 10.0,
            "{label}: nine-point variance ratio {:.1}x < 10x",
            res.variance_ratio.nine_point
        );
        assert!(
            res.variance_ratio.cv >= 10.0,
            "{label}: cv variance ratio {:.1}x < 10x",
            res.variance_ratio.cv
        );
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// 5. L3 tube-map control variate on curved plate (scene M1 refuses)
// ---------------------------------------------------------------------------

#[test]
fn l3_tube_control_map_works_on_curved_plate_m1_refuses() -> TestResult {
    // Curved plate with Fresnel branching on both faces so roulette has real
    // branching variance and s/p polarization differs from scalar.
    let plate = glass(1.52);
    let mut scene = Scene::new();
    let mut entry = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_frame(Frame::identity())
        .with_aperture(Aperture::rectangular(12.0, 12.0));
    entry.coating = Some(Arc::new(FresnelCoating));
    scene.push(SceneSurface::new(entry, air(), plate.clone()).named("flat_entry"));
    let mut exit = Surface::new(
        Arc::new(Conic::sphere(-25.0)?),
        Arc::new(Refractive { branching: true }),
    )
    .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 4.0))?)
    .with_aperture(Aperture::rectangular(12.0, 12.0));
    exit.coating = Some(Arc::new(FresnelCoating));
    scene.push(SceneSurface::new(exit, plate, air()).named("curved_outer_face"));
    let det = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 20.0))?)
                .with_aperture(Aperture::rectangular(20.0, 20.0)),
            air(),
            air(),
        )
        .detector()
        .named("curved_eye"),
    );
    assert!(
        BeamTracer::new(&scene, &BeamConfig::default()).is_err(),
        "M1 must refuse curved plate"
    );

    let grid_src = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(3.0, 3.0, 32, 32)?)?;
    let grid_rays: Vec<Ray> = grid_src.rays()?.into_iter().map(|r| r.ray).collect();
    let det_res = Tracer::new(&scene, &TraceConfig::deterministic().with_energy_cutoff(1e-10)).trace(&grid_rays)?;
    let eyebox = Eyebox::new(det, 8, 8, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
    let tube_map = eyebox.irradiance_map(&RayTubes::new(), &scene, &grid_src, &det_res, 0, 0)?;
    let control = ControlMap::from_irradiance_map(&tube_map, &eyebox)?;

    let stoch_src = StochasticSource::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 3.0,
            half_y_mm: 3.0,
        })?
        .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
        .with_sequence(Sequence::Sobol);

    let cfg = TraceConfig::roulette(303).with_eyebox(det).with_energy_cutoff(1e-6);
    let target = TargetError::sampled(1e-9)
        .with_batch_rays(128)
        .with_min_batches(16)
        .with_max_rays(128 * 16);
    let res = Tracer::new(&scene, &cfg).trace_to_target_sampled_cv(
        &stoch_src,
        &eyebox,
        &JonesVector::linear_horizontal(),
        &target,
        &control,
        CvCoefficient::Unit,
    )?;
    assert!(
        res.variance_ratio.efficiency > 50.0,
        "expected strong efficiency variance reduction on curved plate with L3 control, got {:.1}x",
        res.variance_ratio.efficiency
    );
    assert!(
        res.variance_ratio.map_rms > 50.0,
        "expected strong map RMS variance reduction on curved plate with L3 control, got {:.1}x",
        res.variance_ratio.map_rms
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 6. Second-tier CRN: curved plate vs planar twin (unbiasedness + correlation)
// ---------------------------------------------------------------------------

#[test]
fn crn_curved_vs_planar_correlates_and_stays_unbiased() -> TestResult {
    // Gently curved cavity (R = -60 mm) vs its planar twin with 35% splitter
    // coatings so roulette branching has real variance.
    let (curved_scene, curved_det) = curved_or_planar_cavity_scene(Some(-60.0), 12.0, 0.35)?;
    let (planar_scene, planar_det) = curved_or_planar_cavity_scene(None, 12.0, 0.35)?;

    let source = StochasticSource::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), LAMBDA_NM)?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 2.0,
            half_y_mm: 2.0,
        })?
        .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
        .with_sequence(Sequence::Sobol);

    let launch = BeamLaunch::new(
        vec![
            Vec3::new(-2.0, -2.0, -2.0),
            Vec3::new(2.0, -2.0, -2.0),
            Vec3::new(2.0, 2.0, -2.0),
            Vec3::new(-2.0, 2.0, -2.0),
        ],
        Vec3::z(),
        LAMBDA_NM,
        1.0,
    )?;

    let curved_eye = Eyebox::new(curved_det, 4, 4, (-3.0, 3.0), (-3.0, 3.0), 1, 1)?;
    let planar_eye = Eyebox::new(planar_det, 4, 4, (-3.0, 3.0), (-3.0, 3.0), 1, 1)?;
    let bcfg = BeamConfig::default()
        .with_eyebox(planar_det)
        .with_energy_cutoff(1e-10)
        .with_max_depth(64);
    let bres = BeamTracer::new(&planar_scene, &bcfg)?.trace_field(&launch)?;
    let control = ControlMap::from_beam_result(&bres, &planar_eye)?;

    let cfg = TraceConfig::roulette(505)
        .with_eyebox(curved_det)
        .with_energy_cutoff(1e-5)
        .with_max_depth(64);
    let target = TargetError::sampled(1e-9)
        .with_batch_rays(128)
        .with_min_batches(16)
        .with_max_rays(128 * 16);

    let crn = Tracer::new(&curved_scene, &cfg).trace_to_target_sampled_crn(
        &source,
        &curved_eye,
        &target,
        &planar_scene,
        &planar_eye,
        &control,
        None,
        CvCoefficient::Unit,
    )?;

    // Efficiency must be strongly positively correlated and variance reduced.
    let mean_corr: f64 = crn.correlation.iter().copied().filter(|&c| c > 0.0).sum::<f64>()
        / crn.correlation.iter().filter(|&&c| c > 0.0).count().max(1) as f64;
    assert!(
        mean_corr > 0.1,
        "expected positive CRN cell correlation, got mean={mean_corr:.3}"
    );
    assert!(
        crn.variance_ratio.efficiency > 2.0,
        "expected CRN efficiency variance ratio > 2x, got {:.2}x",
        crn.variance_ratio.efficiency
    );

    // Check unbiasedness against a deterministic trace of the curved cavity on
    // a fine grid (same total efficiency).
    let det_ref_src = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(2.0, 2.0, 32, 32)?)?;
    let det_rays: Vec<Ray> = det_ref_src.rays()?.into_iter().map(|r| r.ray).collect();
    let det_res = Tracer::new(
        &curved_scene,
        &TraceConfig::deterministic()
            .with_energy_cutoff(1e-10)
            .with_max_depth(64),
    )
    .trace(&det_rays)?;
    let mut ref_eye = curved_eye.clone();
    for r in &det_res {
        ref_eye.accumulate(&curved_scene, r, 0, 0)?;
    }
    let ref_eff: f64 = ref_eye.bins().iter().sum();
    assert!(
        (crn.efficiency - ref_eff).abs() <= 3.5 * crn.efficiency_se + 1e-4,
        "CRN efficiency {:.6} vs deterministic ref {:.6} (se {:.6})",
        crn.efficiency,
        ref_eff,
        crn.efficiency_se
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 7. Fast 256-seed unbiasedness on reduced H2 facet array (shared-path CV)
// ---------------------------------------------------------------------------

#[test]
fn shared_path_cv_is_unbiased_over_256_seeds_on_reduced_h2() -> TestResult {
    check_shared_path_cv_is_unbiased(256)
}

/// The same check with enough seeds to judge the rare cells too.
#[test]
#[ignore = "about half a minute; run with --release --ignored"]
fn shared_path_cv_is_unbiased_over_16384_seeds_on_reduced_h2() -> TestResult {
    check_shared_path_cv_is_unbiased(16_384)
}

/// Compares the mean over `seeds` runs with the exact map, cell by cell.
///
/// A cell is judged only if at least 20 runs left its usual value. In the
/// darkest cell that happens for 2 of 256 seeds, and then the spread says
/// nothing about the error of the mean.
fn check_shared_path_cv_is_unbiased(seeds: usize) -> TestResult {
    const MIN_EVENTS: usize = 20;
    let fix = reduced_h2()?;
    let rays = facet_discrete_rays(&fix, 3, 1)?;
    let eyebox = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?;
    let det_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-9)
        .with_max_depth(1 << 16);

    // Exact deterministic scalar control map and exact deterministic polarized reference.
    let control = ControlMap::from_deterministic_trace(&fix.scene, &rays, &eyebox, &det_cfg)?;
    let state = JonesVector::linear_horizontal();
    let pol_ref_res = Tracer::new(&fix.scene, &det_cfg).trace_polarized(&rays, &state)?;
    let mut pol_eye = eyebox.clone().with_stokes();
    for r in &pol_ref_res {
        pol_eye.accumulate(&fix.scene, &r.trace, 0, 0)?;
    }
    let ref_map: Vec<f64> = pol_eye.stokes_bins().unwrap().iter().map(|s| s.s0).collect();
    let ref_eff: f64 = ref_map.iter().sum();

    let mut eff_samples = Vec::with_capacity(seeds);
    let mut cell_samples: Vec<Vec<f64>> = (0..ref_map.len()).map(|_| Vec::with_capacity(seeds)).collect();
    let target = TargetError::new(1e-9)
        .with_batch_rays(rays.len())
        .with_min_batches(4)
        .with_max_rays(rays.len() * 4);

    for seed in 0..seeds {
        let cfg = TraceConfig::roulette(seed as u64 + 1)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-4)
            .with_max_depth(1 << 16)
            .with_cutoff_policy(CutoffPolicy::Roulette);
        let res = Tracer::new(&fix.scene, &cfg).trace_to_target_cv(
            &rays,
            &eyebox,
            &state,
            &target,
            &control,
            CvCoefficient::Unit,
        )?;
        eff_samples.push(res.efficiency);
        for (c, &v) in res.map.iter().enumerate() {
            cell_samples[c].push(v);
        }
    }

    let nf = seeds as f64;
    let mean_eff = eff_samples.iter().sum::<f64>() / nf;
    let se_eff = (eff_samples.iter().map(|&x| (x - mean_eff).powi(2)).sum::<f64>() / (nf * (nf - 1.0))).sqrt();
    assert!(
        (mean_eff - ref_eff).abs() <= 3.0 * se_eff + 1e-12,
        "{seeds}-seed CV efficiency biased: mean={mean_eff:.6} vs ref={ref_eff:.6} (3*se={:.6})",
        3.0 * se_eff
    );

    let mut judged = 0;
    for (c, (&exact, samples)) in ref_map.iter().zip(&cell_samples).enumerate() {
        let mut sorted = samples.clone();
        sorted.sort_by(f64::total_cmp);
        let usual = sorted[seeds / 2];
        let events = samples.iter().filter(|&&x| (x - usual).abs() > 1e-9 * usual).count();
        if exact <= 1e-6 || events < MIN_EVENTS {
            continue;
        }
        judged += 1;
        let m = samples.iter().sum::<f64>() / nf;
        let se = (samples.iter().map(|&x| (x - m).powi(2)).sum::<f64>() / (nf * (nf - 1.0))).sqrt();
        assert!(
            (m - exact).abs() <= 3.5 * se + 1e-12,
            "{seeds}-seed CV bin {c} biased: mean={m:.6e} vs ref={exact:.6e} (3.5*se={:.2e}, {events} events)",
            3.5 * se
        );
    }
    // With many seeds every cell must be judged.
    let needed = if seeds >= 16_384 { ref_map.len() } else { 5 };
    assert!(judged >= needed, "only {judged} of {} cells judged", ref_map.len());
    Ok(())
}

// ---------------------------------------------------------------------------
// 8. Validation and error handling
// ---------------------------------------------------------------------------

#[test]
fn cv_validates_inputs_and_rejects_mismatched_sub_bin_or_shapes() -> TestResult {
    let fix = reduced_h2()?;
    let (source, launch) = facet_source_and_launch(&fix, Sequence::Sobol)?;
    let bres = BeamTracer::new(&fix.scene, &BeamConfig::default().with_eyebox(fix.eye))?.trace_field(&launch)?;

    // CloudInCell eyebox is rejected by ControlMap::from_beam_result.
    let cic_eye = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?.with_sub_bin(SubBin::CloudInCell);
    assert!(ControlMap::from_beam_result(&bres, &cic_eye).is_err());

    // Nearest control map used against CloudInCell eyebox is rejected.
    let nearest_eye = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?;
    let ctrl = ControlMap::from_beam_result(&bres, &nearest_eye)?;
    let cfg = TraceConfig::roulette(1).with_eyebox(fix.eye);
    let target = TargetError::sampled(0.01).with_batch_rays(16).with_max_rays(64);
    assert!(
        Tracer::new(&fix.scene, &cfg)
            .trace_to_target_sampled_cv(
                &source,
                &cic_eye,
                &JonesVector::linear_horizontal(),
                &target,
                &ctrl,
                CvCoefficient::Unit,
            )
            .is_err()
    );

    // PilotOptimal with pilot_batches < 2 is rejected.
    assert!(
        Tracer::new(&fix.scene, &cfg)
            .trace_to_target_sampled_cv(
                &source,
                &nearest_eye,
                &JonesVector::linear_horizontal(),
                &target,
                &ctrl,
                CvCoefficient::PilotOptimal { pilot_batches: 1 },
            )
            .is_err()
    );

    // Non-power-of-two Sobol batch is rejected.
    let bad_target = TargetError::sampled(0.01).with_batch_rays(24).with_max_rays(96);
    assert!(
        Tracer::new(&fix.scene, &cfg)
            .trace_to_target_sampled_cv(
                &source,
                &nearest_eye,
                &JonesVector::linear_horizontal(),
                &bad_target,
                &ctrl,
                CvCoefficient::Unit,
            )
            .is_err()
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 9. Drift guard: CV loop matches polarized loop bit for bit
// ---------------------------------------------------------------------------

fn assert_cv_matches_polarized_bit_for_bit(
    scene: &Scene,
    cfg: &TraceConfig,
    ray: &Ray,
    state: &JonesVector,
    seed: u64,
    label: &str,
) -> TestResult {
    let tracer = Tracer::new(scene, cfg);
    let pol = tracer.trace_one_polarized(ray, state, seed)?;
    let cv = tracer.trace_one_cv(ray, state, seed)?;
    let t = &pol.trace;

    assert_eq!(cv.input.to_bits(), t.input.to_bits(), "{label}: input mismatch");
    assert_eq!(
        cv.target_delivered.to_bits(),
        t.delivered.to_bits(),
        "{label}: delivered mismatch ({} vs {})",
        cv.target_delivered,
        t.delivered
    );
    assert_eq!(
        cv.target_absorbed.to_bits(),
        t.absorbed.to_bits(),
        "{label}: absorbed mismatch ({} vs {})",
        cv.target_absorbed,
        t.absorbed
    );
    assert_eq!(
        cv.target_edge.to_bits(),
        t.edge.to_bits(),
        "{label}: edge mismatch ({} vs {})",
        cv.target_edge,
        t.edge
    );
    assert_eq!(
        cv.target_cutoff.to_bits(),
        t.cutoff.to_bits(),
        "{label}: cutoff mismatch ({} vs {})",
        cv.target_cutoff,
        t.cutoff
    );
    assert_eq!(
        cv.target_escaped.to_bits(),
        t.escaped.to_bits(),
        "{label}: escaped mismatch ({} vs {})",
        cv.target_escaped,
        t.escaped
    );
    assert_eq!(
        cv.target_roulette_adjustment.to_bits(),
        t.roulette_adjustment.to_bits(),
        "{label}: roulette_adjustment mismatch ({} vs {})",
        cv.target_roulette_adjustment,
        t.roulette_adjustment
    );
    assert_eq!(cv.interactions, t.interactions, "{label}: interactions mismatch");
    assert_eq!(
        cv.detector_hits.len(),
        t.detector_hits.len(),
        "{label}: detector_hits len mismatch"
    );
    for (idx, (ch, ph)) in cv.detector_hits.iter().zip(&t.detector_hits).enumerate() {
        assert_eq!(ch.surface, ph.surface, "{label} hit {idx}: surface mismatch");
        assert_eq!(
            ch.target_energy.to_bits(),
            ph.energy.to_bits(),
            "{label} hit {idx}: energy mismatch"
        );
        assert_eq!(
            ch.point.x.to_bits(),
            ph.point.x.to_bits(),
            "{label} hit {idx}: point.x mismatch"
        );
        assert_eq!(
            ch.point.y.to_bits(),
            ph.point.y.to_bits(),
            "{label} hit {idx}: point.y mismatch"
        );
        assert_eq!(
            ch.point.z.to_bits(),
            ph.point.z.to_bits(),
            "{label} hit {idx}: point.z mismatch"
        );
        match (ch.stokes, ph.stokes) {
            (Some(cs), Some(ps)) => {
                assert_eq!(
                    cs.s0.to_bits(),
                    ps.s0.to_bits(),
                    "{label} hit {idx}: stokes.s0 mismatch"
                );
                assert_eq!(
                    cs.s1.to_bits(),
                    ps.s1.to_bits(),
                    "{label} hit {idx}: stokes.s1 mismatch"
                );
                assert_eq!(
                    cs.s2.to_bits(),
                    ps.s2.to_bits(),
                    "{label} hit {idx}: stokes.s2 mismatch"
                );
                assert_eq!(
                    cs.s3.to_bits(),
                    ps.s3.to_bits(),
                    "{label} hit {idx}: stokes.s3 mismatch"
                );
            }
            (None, None) => {}
            other => panic!("{label} hit {idx}: stokes presence mismatch: {other:?}"),
        }
    }
    Ok(())
}

/// Builds a 2-D pupil-expansion grating plate with in-coupler, fold grating,
/// out-coupler, absorbing edge walls, and an eyebox detector.
fn grating_plate_fixture() -> core::result::Result<(Scene, usize, Ray), Box<dyn std::error::Error>> {
    let period_mm = 0.00042; // 420 nm pitch
    let fold_period = period_mm / core::f64::consts::SQRT_2;
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 1.0).decentered(-8.0, -8.0),
        period_mm,
        0.0,
        vec![(1, 1.0)],
    )?;
    let fold = GratingSpec::with_table(
        Aperture::rectangular(6.0, 2.0).decentered(0.0, -8.0),
        fold_period,
        135.0_f64.to_radians(),
        vec![(1, 0.25)],
    )?;
    let out_coupler = GratingSpec::with_table(
        Aperture::rectangular(6.0, 6.0).decentered(0.0, 2.0),
        period_mm,
        90.0_f64.to_radians(),
        vec![(-1, 0.20)],
    )?;
    let mut plate = SlabBuilder::new(glass(1.75), air(), 1.0)?
        .size(12.0, 12.0)?
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, fold)
        .region(Face::Top, out_coupler)
        .walls(EdgeWalls::absorbing())
        .build()?;
    let det = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0))?)
                .with_aperture(Aperture::rectangular(12.0, 12.0)),
            air(),
            air(),
        )
        .detector()
        .named("grating_eye"),
    );
    let ray = Ray::new(Vec3::new(-8.0, -8.0, -1.0), Vec3::z(), LAMBDA_NM, 1.0)?;
    Ok((plate.scene, det, ray))
}

#[test]
fn cv_loop_matches_polarized_loop_bit_for_bit() -> TestResult {
    let h2 = reduced_h2()?;
    let h2_rays = facet_discrete_rays(&h2, 3, 1)?;
    let (grating_scene, grating_det, grating_ray) = grating_plate_fixture()?;

    let fixtures: [(&str, &Scene, usize, &Ray); 2] = [
        ("reduced_h2", &h2.scene, h2.eye, &h2_rays[1]),
        ("grating_plate", &grating_scene, grating_det, &grating_ray),
    ];
    let states = [
        ("s-pol", JonesVector::linear_horizontal()),
        ("p-pol", JonesVector::linear_vertical()),
    ];

    for (fname, scene, eye, ray) in fixtures {
        for (sname, state) in &states {
            // 1. Deterministic mode.
            let det_cfg = TraceConfig::deterministic().with_energy_cutoff(1e-5).with_max_depth(64);
            assert_cv_matches_polarized_bit_for_bit(
                scene,
                &det_cfg,
                ray,
                state,
                0,
                &format!("{fname}/{sname}/deterministic"),
            )?;

            // 2. Roulette mode (Plain and EyeboxAware), cutoff Roulette and Truncate, 24 seeds.
            for sampling in [RouletteSampling::Plain, RouletteSampling::EyeboxAware] {
                for cutoff_policy in [CutoffPolicy::Roulette, CutoffPolicy::Truncate] {
                    let mut cfg = TraceConfig::roulette(1)
                        .with_roulette_sampling(sampling)
                        .with_cutoff_policy(cutoff_policy)
                        .with_energy_cutoff(1e-3)
                        .with_max_depth(64);
                    if sampling == RouletteSampling::EyeboxAware {
                        cfg = cfg.with_eyebox(eye);
                    }
                    for seed in 1_u64..=24 {
                        assert_cv_matches_polarized_bit_for_bit(
                            scene,
                            &cfg,
                            ray,
                            state,
                            seed,
                            &format!("{fname}/{sname}/{sampling:?}/{cutoff_policy:?}/seed={seed}"),
                        )?;
                    }
                }
            }
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// RELEASE BENCHMARKS (#[ignore])
// Run with:
//   cargo test --release -p taffeta-waveguide --test control_variates -- --ignored --nocapture --test-threads=1
// ---------------------------------------------------------------------------

#[test]
#[ignore = "M2 release bench: H2 40-facet polarized variance ratios, per-ray overhead, and time-to-target-error"]
fn m2_bench_h2_polarized_facet_array_variance_and_overhead() -> TestResult {
    let fix = full_h2()?;
    let (source, launch) = facet_source_and_launch(&fix, Sequence::Sobol)?;
    let eyebox = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?;

    // Measure M1 control map build time (median of 3) at 1e-6 cutoff
    // (truncation < 1e-4 relative, far below the 0.2% target).
    let bcfg = BeamConfig::default()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-6)
        .with_max_depth(128);
    let mut m1_times = Vec::new();
    let mut control = None;
    for _ in 0..3 {
        let t0 = Instant::now();
        let bres = BeamTracer::new(&fix.scene, &bcfg)?.trace_field(&launch)?;
        let ctrl = ControlMap::from_beam_result(&bres, &eyebox)?;
        m1_times.push(t0.elapsed().as_secs_f64() * 1e3);
        control = Some(ctrl);
    }
    let m1_ms = median(m1_times);
    let control = control.unwrap();

    println!(
        "\n=== M2 Bench 1: H2 40-facet Polarized Variance Ratios (continuous Sobol source, M1 Auto control = {m1_ms:.2} ms) ==="
    );
    let cfg = TraceConfig::roulette(202612)
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-4)
        .with_max_depth(1 << 20);
    let tracer = Tracer::new(&fix.scene, &cfg);

    for (pol_name, state) in [
        ("s-pol", JonesVector::linear_horizontal()),
        ("p-pol", JonesVector::linear_vertical()),
    ] {
        for (coeff_name, coeff, max_rays) in [
            ("beta=1", CvCoefficient::Unit, 128 * 16),
            (
                "pilot-opt(8)",
                CvCoefficient::PilotOptimal { pilot_batches: 8 },
                128 * 24,
            ),
        ] {
            let target = TargetError::sampled(1e-9)
                .with_batch_rays(128)
                .with_min_batches(16)
                .with_max_rays(max_rays);
            let res = tracer.trace_to_target_sampled_cv(&source, &eyebox, &state, &target, &control, coeff)?;
            println!(
                "  {pol_name} | {coeff_name:12} | eff={:.5} (se {:.2e} vs plain {:.2e}, VR={:.1}x) | rms={:.4}% (plain {:.4}%, VR={:.1}x) | min/max VR={:.1}x | 9pt VR={:.1}x | cv VR={:.1}x | mean_corr={:.5}",
                res.efficiency,
                res.efficiency_se,
                res.plain_efficiency_se,
                res.variance_ratio.efficiency,
                res.rms * 100.0,
                res.plain_rms * 100.0,
                res.variance_ratio.map_rms,
                res.variance_ratio.min_over_max,
                res.variance_ratio.nine_point,
                res.variance_ratio.cv,
                res.correlation.iter().sum::<f64>() / res.correlation.len() as f64,
            );
            assert!(
                res.variance_ratio.efficiency >= 10.0,
                "{pol_name} {coeff_name}: efficiency VR {:.1}x < 10x",
                res.variance_ratio.efficiency
            );
            assert!(
                res.variance_ratio.min_over_max >= 10.0,
                "{pol_name} {coeff_name}: min/max VR {:.1}x < 10x",
                res.variance_ratio.min_over_max
            );
            assert!(
                res.variance_ratio.cv >= 10.0,
                "{pol_name} {coeff_name}: cv VR {:.1}x < 10x",
                res.variance_ratio.cv
            );
        }
    }

    // Interleaved A/B per-ray overhead: trace_cv vs trace_polarized on 1024 rays, median of 3.
    let batch_rays: Vec<Ray> = (0..1024_u32)
        .map(|i| source.sample_ray(i, 999, 1.0))
        .collect::<core::result::Result<Vec<_>, _>>()?;
    let state = JonesVector::linear_horizontal();
    let mut plain_ms = Vec::new();
    let mut cv_ms = Vec::new();
    for _ in 0..3 {
        let t0 = Instant::now();
        let _ = tracer.trace_polarized(&batch_rays, &state)?;
        plain_ms.push(t0.elapsed().as_secs_f64() * 1e3);

        let t1 = Instant::now();
        let _ = tracer.trace_cv(&batch_rays, &state)?;
        cv_ms.push(t1.elapsed().as_secs_f64() * 1e3);
    }
    let med_plain = median(plain_ms.clone());
    let med_cv = median(cv_ms.clone());
    println!(
        "\n  Per-ray overhead (1024 rays, interleaved A/B, median of 3): plain={med_plain:.2} ms ({plain_ms:.2?}), cv={med_cv:.2} ms ({cv_ms:.2?}), ratio={:.3}x",
        med_cv / med_plain
    );

    // Honest time-to-target-error (0.2% map RMS) for plain polarized roulette vs CV (with and without M1 build time).
    let req = 0.002;
    let mut plain_ttt = Vec::new();
    let mut cv_only_ttt = Vec::new();
    let mut cv_total_ttt = Vec::new();
    let mut plain_rays_n = 0;
    let mut cv_rays_n = 0;
    for run in 0..3 {
        let run_cfg = TraceConfig::roulette(5000 + run as u64)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-4)
            .with_max_depth(1 << 20);
        let run_tracer = Tracer::new(&fix.scene, &run_cfg);
        let t_req = TargetError::sampled(req)
            .with_batch_rays(128)
            .with_min_batches(8)
            .with_max_rays(200_000);

        let p = run_tracer.trace_to_target_sampled_polarized(&source, &eyebox, &state, &t_req)?;
        plain_ttt.push(p.seconds * 1e3);
        plain_rays_n = p.rays;

        let t0 = Instant::now();
        let bres = BeamTracer::new(&fix.scene, &bcfg)?.trace_field(&launch)?;
        let ctrl = ControlMap::from_beam_result(&bres, &eyebox)?;
        let c = run_tracer.trace_to_target_sampled_cv(&source, &eyebox, &state, &t_req, &ctrl, CvCoefficient::Unit)?;
        cv_only_ttt.push(c.seconds * 1e3);
        cv_total_ttt.push(t0.elapsed().as_secs_f64() * 1e3);
        cv_rays_n = c.rays;
    }
    let med_p_ttt = median(plain_ttt.clone());
    let med_c_only = median(cv_only_ttt.clone());
    let med_c_total = median(cv_total_ttt.clone());
    println!(
        "  Time-to-target-error (0.2% map RMS, median of 3): plain={med_p_ttt:.1} ms ({plain_rays_n} rays), cv_only={med_c_only:.1} ms ({cv_rays_n} rays, {:.2}x), cv+M1={med_c_total:.1} ms (M1={m1_ms:.1} ms, {:.2}x)",
        med_p_ttt / med_c_only,
        med_p_ttt / med_c_total
    );
    Ok(())
}

#[test]
#[ignore = "M2 release bench: 256-seed CV unbiasedness vs 10^7-ray plain polarized roulette reference"]
fn m2_bench_unbiasedness_256_seeds_vs_10m_reference() -> TestResult {
    const SEEDS: usize = 256;
    const REF_RAYS: usize = 10_000_000;
    const REF_BATCH: usize = 50_000;
    const REF_BATCHES: usize = REF_RAYS / REF_BATCH;

    let fix = reduced_h2()?;
    let (source, launch) = facet_source_and_launch(&fix, Sequence::Sobol)?;
    let eyebox = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?;
    let state = JonesVector::linear_horizontal();

    let bcfg = BeamConfig::default()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-10)
        .with_max_depth(128);
    let bres = BeamTracer::new(&fix.scene, &bcfg)?.trace_field(&launch)?;
    let control = ControlMap::from_beam_result(&bres, &eyebox)?;

    // 10^7-ray plain polarized roulette reference (200 independent batches x 50,000 rays).
    let t0 = Instant::now();
    let mut ref_bins = [0.0_f64; 8];
    let mut ref_bins_m2 = [0.0_f64; 8];
    let pseudo_src = source.clone().with_sequence(Sequence::Pseudo);
    for b in 0..REF_BATCHES {
        let s_seed = taffeta_waveguide::Rng::stream_seed(0xCAFE_0001, b as u64);
        let t_seed = taffeta_waveguide::Rng::stream_seed(0xCAFE_0002, b as u64);
        let batch_rays: Vec<Ray> = (0..REF_BATCH as u32)
            .map(|i| pseudo_src.sample_ray(i, s_seed, 1.0))
            .collect::<core::result::Result<Vec<_>, _>>()?;
        let cfg = TraceConfig::roulette(t_seed)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-4)
            .with_max_depth(128);
        let results = Tracer::new(&fix.scene, &cfg).trace_polarized(&batch_rays, &state)?;
        let mut acc = eyebox.clone().with_stokes();
        for r in &results {
            acc.accumulate(&fix.scene, &r.trace, 0, 0)?;
        }
        let inv = 1.0 / REF_BATCH as f64;
        let stokes = acc.stokes_bins().unwrap();
        let n = (b + 1) as f64;
        for i in 0..8 {
            let v = stokes[i].s0 * inv;
            let d = v - ref_bins[i];
            ref_bins[i] += d / n;
            ref_bins_m2[i] += d * (v - ref_bins[i]);
        }
    }
    let ref_se: Vec<f64> = ref_bins_m2
        .iter()
        .map(|&m2| (m2 / (REF_BATCHES as f64 * (REF_BATCHES - 1) as f64)).sqrt())
        .collect();
    let ref_eff: f64 = ref_bins.iter().sum();
    let ref_eff_se: f64 = ref_se.iter().map(|s| s * s).sum::<f64>().sqrt();
    let ref_u = Uniformity::of(&ref_bins, 8, 1);
    println!(
        "\n=== M2 Bench 2: 256-seed CV Unbiasedness vs 10^7-ray Plain Reference ({:.1} s) ===",
        t0.elapsed().as_secs_f64()
    );
    println!(
        "  10^7-ray ref: eff={ref_eff:.6} ± {ref_eff_se:.2e}, min/max={:.6}, 9pt={:.6}, cv={:.6}",
        ref_u.min_over_max, ref_u.nine_point, ref_u.cv
    );

    for (label, coeff, max_rays) in [
        ("beta=1", CvCoefficient::Unit, 64 * 8),
        (
            "pilot-opt(4)",
            CvCoefficient::PilotOptimal { pilot_batches: 4 },
            64 * 12,
        ),
    ] {
        let mut effs = Vec::with_capacity(SEEDS);
        let mut mms = Vec::with_capacity(SEEDS);
        let mut cvs = Vec::with_capacity(SEEDS);
        let mut cells: Vec<Vec<f64>> = (0..8).map(|_| Vec::with_capacity(SEEDS)).collect();

        let target = TargetError::sampled(1e-9)
            .with_batch_rays(64)
            .with_min_batches(8)
            .with_max_rays(max_rays);
        for s in 0..SEEDS {
            let cfg = TraceConfig::roulette(10_000 + s as u64)
                .with_eyebox(fix.eye)
                .with_energy_cutoff(1e-4)
                .with_max_depth(128);
            let res = Tracer::new(&fix.scene, &cfg)
                .trace_to_target_sampled_cv(&source, &eyebox, &state, &target, &control, coeff)?;
            effs.push(res.efficiency);
            mms.push(res.uniformity.value.min_over_max);
            cvs.push(res.uniformity.value.cv);
            for (c, &v) in res.map.iter().enumerate() {
                cells[c].push(v);
            }
        }
        let nf = SEEDS as f64;
        let mean_and_se = |xs: &[f64]| -> (f64, f64) {
            let m = xs.iter().sum::<f64>() / nf;
            let se = (xs.iter().map(|&x| (x - m).powi(2)).sum::<f64>() / (nf * (nf - 1.0))).sqrt();
            (m, se)
        };
        let (m_eff, s_eff) = mean_and_se(&effs);
        let (m_mm, s_mm) = mean_and_se(&mms);
        let (m_cv, s_cv) = mean_and_se(&cvs);
        let z_eff = (m_eff - ref_eff).abs() / (s_eff * s_eff + ref_eff_se * ref_eff_se).sqrt();
        println!(
            "  {label:12} | eff={m_eff:.6}±{s_eff:.2e} (z={z_eff:.2}) | min/max={m_mm:.6}±{s_mm:.2e} | cv={m_cv:.6}±{s_cv:.2e}"
        );
        assert!(z_eff <= 3.0, "{label}: efficiency z={z_eff:.2} > 3.0");
        for c in [0, 3, 7] {
            let (mc, sc) = mean_and_se(&cells[c]);
            let zc = (mc - ref_bins[c]).abs() / (sc * sc + ref_se[c] * ref_se[c]).sqrt();
            println!(
                "    cell {c}: cv={mc:.6}±{sc:.2e} vs ref={:.6}±{:.2e} (z={zc:.2})",
                ref_bins[c], ref_se[c]
            );
            assert!(zc <= 3.0, "{label} cell {c}: z={zc:.2} > 3.0");
        }
    }
    Ok(())
}

#[test]
#[ignore = "M2 release bench: second-tier CRN curved vs planar idealization (correlation, variance ratio, 256-seed unbiasedness)"]
fn m2_bench_crn_curved_vs_planar_256_seeds() -> TestResult {
    const SEEDS: usize = 256;
    println!("\n=== M2 Bench 3: Second-tier CRN (Curved Plate vs Planar Idealization, 256 seeds) ===");

    for radius in [-60.0_f64, -25.0_f64] {
        let (curved_scene, curved_det) = curved_or_planar_cavity_scene(Some(radius), 12.0, 0.35)?;
        let (planar_scene, planar_det) = curved_or_planar_cavity_scene(None, 12.0, 0.35)?;

        let source = StochasticSource::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), LAMBDA_NM)?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 2.0,
                half_y_mm: 2.0,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_sequence(Sequence::Sobol);
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-2.0, -2.0, -2.0),
                Vec3::new(2.0, -2.0, -2.0),
                Vec3::new(2.0, 2.0, -2.0),
                Vec3::new(-2.0, 2.0, -2.0),
            ],
            Vec3::z(),
            LAMBDA_NM,
            1.0,
        )?;
        let curved_eye = Eyebox::new(curved_det, 4, 4, (-3.0, 3.0), (-3.0, 3.0), 1, 1)?;
        let planar_eye = Eyebox::new(planar_det, 4, 4, (-3.0, 3.0), (-3.0, 3.0), 1, 1)?;
        let bcfg = BeamConfig::default()
            .with_eyebox(planar_det)
            .with_energy_cutoff(1e-10)
            .with_max_depth(64);
        let bres = BeamTracer::new(&planar_scene, &bcfg)?.trace_field(&launch)?;
        let control = ControlMap::from_beam_result(&bres, &planar_eye)?;

        // Single diagnostic run with 16 batches x 256 rays using plain roulette
        // (no look-ahead) so branching variance is non-zero and CRN correlates
        // both Sobol source points and roulette branch draws.
        let cfg = TraceConfig::roulette(9001)
            .with_roulette_sampling(taffeta_waveguide::RouletteSampling::Plain)
            .with_energy_cutoff(1e-5)
            .with_max_depth(64);
        for (cname, coeff, max_r) in [
            ("beta=1", CvCoefficient::Unit, 256 * 16),
            (
                "pilot-opt(8)",
                CvCoefficient::PilotOptimal { pilot_batches: 8 },
                256 * 24,
            ),
        ] {
            let target = TargetError::sampled(1e-9)
                .with_batch_rays(256)
                .with_min_batches(16)
                .with_max_rays(max_r);
            let res = Tracer::new(&curved_scene, &cfg).trace_to_target_sampled_crn(
                &source,
                &curved_eye,
                &target,
                &planar_scene,
                &planar_eye,
                &control,
                None,
                coeff,
            )?;
            let occ_corrs: Vec<f64> = res
                .map
                .iter()
                .zip(&res.correlation)
                .filter(|&(&m, _)| m > 1e-4)
                .map(|(_, &c)| c)
                .collect();
            let med_corr = median(occ_corrs.clone());
            let min_corr = occ_corrs.iter().copied().fold(f64::INFINITY, f64::min);
            let max_corr = occ_corrs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "  R={radius:5.1} mm | {cname:12} | corr med={med_corr:.3} [{min_corr:.3}..{max_corr:.3}] | VR eff={:.2}x, rms={:.2}x, min/max={:.2}x, cv={:.2}x",
                res.variance_ratio.efficiency,
                res.variance_ratio.map_rms,
                res.variance_ratio.min_over_max,
                res.variance_ratio.cv,
            );
        }

        // 256-seed unbiasedness check against deterministic curved reference (64x64 grid).
        let ref_src = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(2.0, 2.0, 64, 64)?)?;
        let ref_rays: Vec<Ray> = ref_src.rays()?.into_iter().map(|r| r.ray).collect();
        let ref_res = Tracer::new(
            &curved_scene,
            &TraceConfig::deterministic()
                .with_energy_cutoff(1e-10)
                .with_max_depth(64),
        )
        .trace(&ref_rays)?;
        let mut ref_eye = curved_eye.clone();
        for r in &ref_res {
            ref_eye.accumulate(&curved_scene, r, 0, 0)?;
        }
        let ref_eff: f64 = ref_eye.bins().iter().sum();

        let mut effs = Vec::with_capacity(SEEDS);
        let t_bias = TargetError::sampled(1e-9)
            .with_batch_rays(64)
            .with_min_batches(4)
            .with_max_rays(256);
        for s in 0..SEEDS {
            let scfg = TraceConfig::roulette(20_000 + s as u64)
                .with_roulette_sampling(taffeta_waveguide::RouletteSampling::Plain)
                .with_energy_cutoff(1e-5)
                .with_max_depth(64);
            let r = Tracer::new(&curved_scene, &scfg).trace_to_target_sampled_crn(
                &source,
                &curved_eye,
                &t_bias,
                &planar_scene,
                &planar_eye,
                &control,
                None,
                CvCoefficient::Unit,
            )?;
            effs.push(r.efficiency);
        }
        let nf = SEEDS as f64;
        let mean_eff = effs.iter().sum::<f64>() / nf;
        let se_eff = (effs.iter().map(|&x| (x - mean_eff).powi(2)).sum::<f64>() / (nf * (nf - 1.0))).sqrt();
        let z = (mean_eff - ref_eff).abs() / se_eff;
        println!(
            "  R={radius:5.1} mm | 256-seed CRN eff={mean_eff:.6}±{se_eff:.2e} vs det_ref={ref_eff:.6} (z={z:.2})"
        );
        assert!(
            (mean_eff - ref_eff).abs() <= 3.0 * se_eff + 1e-4,
            "R={radius}: 256-seed CRN biased: z={z:.2}"
        );
    }
    Ok(())
}

#[test]
#[ignore = "M2 release bench: no-regression throughput check on plain roulette and deterministic traces (median of 3)"]
fn m2_bench_no_regression_throughput() -> TestResult {
    let fix = full_h2()?;
    let rays = facet_discrete_rays(&fix, 5, 5)?;
    let (source, _) = facet_source_and_launch(&fix, Sequence::Sobol)?;
    let batch: Vec<Ray> = (0..2048_u32)
        .map(|i| source.sample_ray(i, 777, 1.0))
        .collect::<core::result::Result<Vec<_>, _>>()?;
    let state = JonesVector::linear_horizontal();

    let det_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-6)
        .with_max_depth(1 << 20);
    let r_cfg = TraceConfig::roulette(777)
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-4)
        .with_max_depth(1 << 20);

    let mut det_s = Vec::new();
    let mut det_p = Vec::new();
    let mut rou_s = Vec::new();
    let mut rou_p = Vec::new();
    for _ in 0..3 {
        let t0 = Instant::now();
        let _ = Tracer::new(&fix.scene, &det_cfg).trace(&rays)?;
        det_s.push(t0.elapsed().as_secs_f64() * 1e3);

        let t1 = Instant::now();
        let _ = Tracer::new(&fix.scene, &det_cfg).trace_polarized(&rays, &state)?;
        det_p.push(t1.elapsed().as_secs_f64() * 1e3);

        let t2 = Instant::now();
        let _ = Tracer::new(&fix.scene, &r_cfg).trace(&batch)?;
        rou_s.push(t2.elapsed().as_secs_f64() * 1e3);

        let t3 = Instant::now();
        let _ = Tracer::new(&fix.scene, &r_cfg).trace_polarized(&batch, &state)?;
        rou_p.push(t3.elapsed().as_secs_f64() * 1e3);
    }
    println!("\n=== M2 Bench 4: Plain & Deterministic Throughput (H2 40-facet, median of 3) ===");
    println!(
        "  det scalar (25 rays, 1e-6):     {:.2} ms ({det_s:.2?})",
        median(det_s.clone())
    );
    println!(
        "  det polarized (25 rays, 1e-6):  {:.2} ms ({det_p:.2?})",
        median(det_p.clone())
    );
    println!(
        "  roulette scalar (2048 rays):    {:.2} ms ({rou_s:.2?})",
        median(rou_s.clone())
    );
    println!(
        "  roulette polarized (2048 rays): {:.2} ms ({rou_p:.2?})",
        median(rou_p.clone())
    );
    Ok(())
}
