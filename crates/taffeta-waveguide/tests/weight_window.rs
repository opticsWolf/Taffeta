//! Validation tests and release benchmarks for M3: weight windows from an
//! adjoint estimate (ADRRS, Vorba & Křivánek 2016).
//!
//! Covers:
//! 1. Exact M1 [`BeamAdjointImportance`] vs brute-force ray estimate on a
//!    small planar scene, plus refusal of curved scenes (handled by
//!    [`GuideAdjointImportance`]).
//! 2. 256-seed unbiasedness (`<= 3 SE`), scalar and Stokes, on the 40-facet
//!    array and the 2-D expansion plate.
//! 3. Unbiasedness with an adversarial/wrong importance table and split-cap
//!    binding (`cap_hits > 0`).
//! 4. Bit-for-bit equality of `trace_one_cv` and `trace_one_polarized` when
//!    weight windows are enabled, plus 256-seed M3+M2 stacking unbiasedness.
//! 5. Thread-count determinism (1 vs 4 threads bit-identical with splitting).
//! 6. `#[ignore]` release benchmarks:
//!    - honest time-to-1% (eyebox efficiency and uniformity, median of 3,
//!      including importance build time) on the 40-facet array, 2-D facet
//!      array, and 2-D expansion plate;
//!    - M3 + M2 (CV) stacking on the polarized H2 40-facet array;
//!    - splitting count, cap-hit, and stack memory peak report;
//!    - no-regression throughput check on existing roulette and deterministic.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use std::sync::Arc;
use std::time::Instant;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::IdealCoating;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, OrderEfficiency, Refractive, TableEfficiency};
use taffeta_core::irradiance::SubBin;
use taffeta_core::material::Constant;
use taffeta_core::polarization::{JonesVector, Stokes};
use taffeta_core::{Aperture, Coating, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::{
    AdjointImportance, BeamAdjointImportance, BeamConfig, BeamLaunch, BeamTracer, ControlMap, CvCoefficient, Edge,
    EdgeWalls, Eyebox, Face, FacetArrayBuilder, FacetRow, FieldDomain, GradedEfficiency, GratingSpec,
    GuideAdjointImportance, GuidedBeam, ImportanceQuery, IncouplingPrism, LinearRamp, MapError, MergePolicy,
    PupilDomain, PupilGrid, RouletteSampling, Scene, SceneSurface, Sequence, SlabBuilder, SourceGrid, StochasticSource,
    StopMetric, TargetError, TraceConfig, Tracer, UniformityMetric, WavelengthDomain, WeightWindowConfig,
    out_coupling_facet, turning_normal,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;
type Boxed = Box<dyn std::error::Error>;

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
    rays: Vec<Ray>,
    launch: BeamLaunch,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    bins: (usize, usize),
    input_dir: Vec3,
}

fn build_facet_fixture(
    facets: usize,
    half_width: f64,
    first_x: f64,
    film_near_nm: f64,
    film_far_nm: f64,
    pupil: (usize, usize),
) -> core::result::Result<FacetFixture, Boxed> {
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
        .walls(EdgeWalls::absorbing())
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
    let mut rays = Vec::with_capacity(pupil.0 * pupil.1);
    let (ny, nz) = pupil;
    let y0 = -1.0_f64;
    let y1 = 1.0_f64;
    let z0 = 0.30_f64;
    let z1 = 1.20_f64;
    #[allow(clippy::cast_precision_loss)]
    let energy = 1.0 / (ny * nz) as f64;
    for iy in 0..ny {
        #[allow(clippy::cast_precision_loss)]
        let y = y0 + (iy as f64 + 0.5) / ny as f64 * (y1 - y0);
        for iz in 0..nz {
            #[allow(clippy::cast_precision_loss)]
            let z = z0 + (iz as f64 + 0.5) / nz as f64 * (z1 - z0);
            let origin = Vec3::new(-half_width, y, z) - input_dir * 0.5;
            rays.push(Ray::new(origin, input_dir, LAMBDA_NM, energy)?);
        }
    }
    let backoff = input_dir * 0.5;
    let polygon = vec![
        Vec3::new(-half_width, y0, z0) - backoff,
        Vec3::new(-half_width, y1, z0) - backoff,
        Vec3::new(-half_width, y1, z1) - backoff,
        Vec3::new(-half_width, y0, z1) - backoff,
    ];
    let launch = BeamLaunch::new(polygon, input_dir, LAMBDA_NM, 1.0)?;
    #[allow(clippy::cast_precision_loss)]
    let span = PITCH * (facets.saturating_sub(1)) as f64;
    Ok(FacetFixture {
        scene: array.scene,
        eye,
        rays,
        launch,
        extent_x: (first_x, first_x + span),
        extent_y: (-HALF_HEIGHT, HALF_HEIGHT),
        bins: (facets.min(10), 1),
        input_dir,
    })
}

fn build_2d_facet_fixture(pupil: (usize, usize)) -> core::result::Result<FacetFixture, Boxed> {
    let plate = glass(N_PLATE);
    let low: Arc<dyn Material> = Arc::new(Constant::real("SiO2", N_FILM));
    let registry = Arc::new(MaterialRegistry::new().with(low).with(plate.clone()));

    let sin_g = MOMENTUM / N_PLATE;
    let cos_g = (1.0 - sin_g * sin_g).sqrt();
    let d_in = Vec3::new(sin_g, 0.0, cos_g);
    let d_turned = Vec3::new(0.0, sin_g, cos_g);
    let n_turn = turning_normal(d_in, d_turned)?;
    let facet = out_coupling_facet(sin_g)?;
    let n_out = Vec3::new(0.0, facet.normal.x, facet.normal.z);

    let turn_facets = 6_usize;
    let out_facets = 6_usize;
    let half_w = 18.0_f64;
    let half_h = 18.0_f64;
    let turn_coatings: Vec<Arc<dyn Coating>> = (0..turn_facets)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let thick = 25.0 + 30.0 * (k as f64 / (turn_facets - 1) as f64);
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("SiO2", thick)]),
                registry.clone(),
            )) as Arc<dyn Coating>
        })
        .collect();
    let out_coatings: Vec<Arc<dyn Coating>> = (0..out_facets)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let thick = 25.0 + 30.0 * (k as f64 / (out_facets - 1) as f64);
            Arc::new(NavetteCoating::new(
                LayerStack::new(vec![LayerSpec::new("SiO2", thick)]),
                registry.clone(),
            )) as Arc<dyn Coating>
        })
        .collect();

    let row1 = FacetRow::new(
        Vec3::new(-12.0, -10.0, THICKNESS / 2.0),
        Vec3::x(),
        2.4,
        turn_facets,
        n_turn,
        3.0,
        turn_coatings,
    )?;
    let row2 = FacetRow::new(
        Vec3::new(-6.0, -2.0, THICKNESS / 2.0),
        Vec3::y(),
        2.4,
        out_facets,
        n_out,
        10.0,
        out_coatings,
    )?;
    let mut array = FacetArrayBuilder::new(plate, air(), THICKNESS)?
        .size(half_w, half_h)?
        .named("array2d")
        .row(row1)?
        .row(row2)?
        .walls(EdgeWalls::absorbing())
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
                .with_aperture(Aperture::rectangular(half_w, half_h)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let input_dir = array.input_direction.ok_or("missing input direction")?;
    let (ny, nz) = pupil;
    let y0 = -11.0_f64;
    let y1 = -9.0_f64;
    let z0 = 0.30_f64;
    let z1 = 1.20_f64;
    #[allow(clippy::cast_precision_loss)]
    let energy = 1.0 / (ny * nz) as f64;
    let mut rays = Vec::with_capacity(ny * nz);
    for iy in 0..ny {
        #[allow(clippy::cast_precision_loss)]
        let y = y0 + (iy as f64 + 0.5) / ny as f64 * (y1 - y0);
        for iz in 0..nz {
            #[allow(clippy::cast_precision_loss)]
            let z = z0 + (iz as f64 + 0.5) / nz as f64 * (z1 - z0);
            let origin = Vec3::new(-half_w, y, z) - input_dir * 0.5;
            rays.push(Ray::new(origin, input_dir, LAMBDA_NM, energy)?);
        }
    }
    let backoff = input_dir * 0.5;
    let polygon = vec![
        Vec3::new(-half_w, y0, z0) - backoff,
        Vec3::new(-half_w, y1, z0) - backoff,
        Vec3::new(-half_w, y1, z1) - backoff,
        Vec3::new(-half_w, y0, z1) - backoff,
    ];
    let launch = BeamLaunch::new(polygon, input_dir, LAMBDA_NM, 1.0)?;
    Ok(FacetFixture {
        scene: array.scene,
        eye,
        rays,
        launch,
        extent_x: (-16.0, 4.0),
        extent_y: (-4.0, 12.0),
        bins: (4, 4),
        input_dir,
    })
}

fn build_2d_plate_fixture(pupil: (usize, usize)) -> core::result::Result<FacetFixture, Boxed> {
    let n_plate = 1.8_f64;
    let thickness = 1.0_f64;
    let half_w = 45.0_f64;
    let half_h = 15.0_f64;
    let in_x = -42.0_f64;
    let period_in = 380e-6_f64;
    let period_fold = 665e-6_f64;
    let fold_from = -41.0_f64;
    let fold_to = -22.0_f64;
    let out_from = -21.0_f64;
    let out_to = 42.0_f64;

    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 3.0).decentered(in_x, 0.0),
        period_in,
        0.0,
        vec![(1, 1.0)],
    )?;
    let fold = GratingSpec::with_table(
        Aperture::rectangular((fold_to - fold_from) / 2.0, half_h).decentered((fold_to + fold_from) / 2.0, 0.0),
        period_fold,
        core::f64::consts::FRAC_PI_2,
        vec![(1, 0.005), (-1, 0.005)],
    )?;
    let base: Arc<dyn OrderEfficiency> = Arc::new(TableEfficiency {
        orders: vec![(-1, 1.0), (-2, 0.01)],
    });
    let grade = Arc::new(LinearRamp::new((out_from, 0.02), (out_to, 0.06))?);
    let out_coupler = GratingSpec::new(
        Aperture::rectangular((out_to - out_from) / 2.0, half_h).decentered((out_to + out_from) / 2.0, 0.0),
        period_in,
        0.0,
        vec![-1, -2],
        Arc::new(GradedEfficiency::scaling(grade, -1, base)),
    )?;

    let mut plate = SlabBuilder::new(glass(n_plate), air(), thickness)?
        .size(half_w, half_h)?
        .walls(EdgeWalls::absorbing())
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, fold)
        .region(Face::Top, out_coupler)
        .build()?;
    let eye = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
                .with_aperture(
                    Aperture::rectangular((out_to - out_from) / 2.0, half_h).decentered((out_to + out_from) / 2.0, 0.0),
                ),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );

    let grid = SourceGrid::new(Vec3::new(in_x, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.2, 0.2, pupil.0, pupil.1)?)?;
    let rays: Vec<Ray> = grid.rays()?.into_iter().map(|r| r.ray).collect();
    let launch = BeamLaunch::from_source_grid(&grid, 0, 0)?;

    Ok(FacetFixture {
        scene: plate.scene,
        eye,
        rays,
        launch,
        extent_x: (out_from, out_to),
        extent_y: (-half_h, half_h),
        bins: (8, 1),
        input_dir: Vec3::z(),
    })
}

fn eyebox_of(f: &FacetFixture) -> core::result::Result<Eyebox, Boxed> {
    Ok(Eyebox::new(f.eye, f.bins.0, f.bins.1, f.extent_x, f.extent_y, 1, 1)?)
}

fn run_scalar_map(
    f: &FacetFixture,
    cfg: &TraceConfig,
    ww: Option<&WeightWindowConfig>,
    rays: &[Ray],
) -> core::result::Result<Vec<f64>, Boxed> {
    let mut eye = eyebox_of(f)?;
    let mut tracer = Tracer::new(&f.scene, cfg);
    if let Some(w) = ww {
        tracer = tracer.with_weight_window(w);
    }
    for res in tracer.trace(rays)? {
        assert!(res.closes(1e-10), "scalar ledger failed to close: {res:?}");
        eye.accumulate(&f.scene, &res, 0, 0)?;
    }
    Ok(eye.bins().to_vec())
}

fn run_stokes_map(
    f: &FacetFixture,
    cfg: &TraceConfig,
    ww: Option<&WeightWindowConfig>,
    rays: &[Ray],
    state: &JonesVector,
) -> core::result::Result<Vec<Stokes>, Boxed> {
    let mut eye = eyebox_of(f)?.with_stokes();
    let mut tracer = Tracer::new(&f.scene, cfg);
    if let Some(w) = ww {
        tracer = tracer.with_weight_window(w);
    }
    for res in tracer.trace_polarized(rays, state)? {
        assert!(res.closes(1e-10), "polarized ledger failed to close: {res:?}");
        eye.accumulate(&f.scene, &res.trace, 0, 0)?;
    }
    Ok(eye.stokes_bins().ok_or("missing stokes")?.to_vec())
}

fn worst_z_score(samples: &[Vec<f64>], reference: &[f64]) -> f64 {
    let n = samples.len();
    #[allow(clippy::cast_precision_loss)]
    let nf = n as f64;
    let total_ref: f64 = reference.iter().sum();
    let threshold = 0.01 * total_ref;
    let floor = 1e-12 * total_ref;
    let mut worst = 0.0_f64;
    for (bin, &ref_val) in reference.iter().enumerate() {
        if ref_val < threshold {
            continue;
        }
        let mean = samples.iter().map(|s| s[bin]).sum::<f64>() / nf;
        let var = samples.iter().map(|s| (s[bin] - mean).powi(2)).sum::<f64>() / (nf - 1.0);
        let se = (var / nf).sqrt();
        let diff = (mean - ref_val).abs();
        if diff <= floor {
            continue;
        }
        if se > 1e-15 {
            worst = worst.max(diff / se);
        } else {
            // Zero observed sample variance across 256 seeds (e.g. a bin fed
            // deterministically by the main beam while a <1e-5 ghost never
            // fired): verify the relative gap is tiny so real bias is never
            // masked.
            assert!(
                diff / ref_val < 1e-3,
                "bin {bin} had zero variance across {n} seeds but mean={mean} != ref={ref_val} (rel={:.3e})",
                diff / ref_val
            );
        }
    }
    worst
}

/// Adversarial importance source that returns huge values on even surfaces
/// (forcing split-cap binding) and 0.0 on odd surfaces (forcing min_survival RR).
#[derive(Debug)]
struct AdversarialImportance;

impl AdjointImportance for AdversarialImportance {
    fn importance(&self, query: &ImportanceQuery) -> Option<f64> {
        if query.surface.is_multiple_of(2) {
            Some(1.0e4)
        } else {
            Some(0.0)
        }
    }

    fn launch_importance(&self) -> Option<f64> {
        Some(0.5)
    }
}

/// Exact M1 `BeamAdjointImportance` agrees with brute-force ray trace on a
/// small planar scene, and refuses curved scenes where `GuideAdjointImportance`
/// takes over.
#[test]
fn m1_adjoint_importance_matches_bruteforce_and_refuses_curved() -> TestResult {
    // Small planar scene: two parallel partial mirrors (R = 0.3, 0.5) in front
    // of a detector, illuminated at normal incidence.
    let mut scene = Scene::new();
    let mut m1 = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0))?)
        .with_aperture(Aperture::rectangular(10.0, 10.0));
    m1.coating = Some(Arc::new(IdealCoating::splitter(0.3)));
    scene.push(SceneSurface::new(m1, air(), air()));

    let mut m2 = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 3.0))?)
        .with_aperture(Aperture::rectangular(10.0, 10.0));
    m2.coating = Some(Arc::new(IdealCoating::splitter(0.5)));
    scene.push(SceneSurface::new(m2, air(), air()));

    let det = scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
                .with_aperture(Aperture::rectangular(10.0, 10.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );

    let launch = BeamLaunch::new(
        vec![
            Vec3::new(-1.0, -1.0, 0.0),
            Vec3::new(1.0, -1.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(-1.0, 1.0, 0.0),
        ],
        Vec3::z(),
        LAMBDA_NM,
        1.0,
    )?;
    let bcfg = BeamConfig::default().with_energy_cutoff(1e-12).with_max_depth(64);
    let imp = BeamAdjointImportance::from_launch(&scene, &bcfg, &launch, det)?;

    // Analytic Fabry-Perot transmission for incoherent splitters R1=0.3, R2=0.5:
    // From z=0 (+z): T_total = T1*T2 / (1 - R1*R2) = 0.7*0.5 / (1 - 0.15) = 0.35 / 0.85
    let analytic_launch = (0.7 * 0.5) / (1.0 - 0.3 * 0.5);
    let launch_imp = imp.launch_importance().ok_or("missing launch_importance")?;
    assert!(
        (launch_imp - analytic_launch).abs() < 1e-10,
        "launch importance {launch_imp} != analytic {analytic_launch}"
    );

    // Brute-force check for every recorded (surface, outgoing_front, dir) entry:
    // launch a unit-power ray just off that surface in that direction and run
    // deterministic trace to see exact delivered power.
    let det_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-12)
        .with_max_depth(64);
    let tracer = Tracer::new(&scene, &det_cfg);
    let mut checked = 0_usize;
    for surf in 0..2 {
        let z = if surf == 0 { 1.0 } else { 3.0 };
        for outgoing_front in [false, true] {
            for entry in imp.entries(surf, outgoing_front) {
                let offset = if outgoing_front { 1e-4 } else { -1e-4 };
                let ray = Ray::new(Vec3::new(0.0, 0.0, z + offset), entry.direction, LAMBDA_NM, 1.0)?;
                let brute = tracer.trace_one(&ray, 0)?.delivered;
                assert!(
                    (entry.importance - brute).abs() < 1e-9,
                    "surface {surf} front={outgoing_front} dir={:?}: M1 {} != brute {brute}",
                    entry.direction,
                    entry.importance
                );
                checked += 1;
            }
        }
    }
    assert!(checked >= 4, "expected at least 4 entries checked, got {checked}");

    // Curved scene refusal by M1, handled by GuideAdjointImportance.
    let mut curved = Scene::new();
    curved.push(SceneSurface::new(
        Surface::new(Arc::new(Conic::sphere(50.0)?), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0))?)
            .with_aperture(Aperture::circular(5.0)),
        air(),
        glass(1.5),
    ));
    curved.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
                .with_aperture(Aperture::rectangular(10.0, 10.0)),
            air(),
            air(),
        )
        .detector(),
    );
    assert!(
        BeamAdjointImportance::from_launch(&curved, &bcfg, &launch, 1).is_err(),
        "M1 must refuse curved scenes"
    );
    let curved_rays = vec![Ray::new(Vec3::new(0.0, 0.0, 0.0), Vec3::z(), LAMBDA_NM, 1.0)?; 16];
    let eye = Eyebox::new(1, 2, 2, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
    let rcfg = TraceConfig::roulette(7).with_eyebox(1);
    let guide = Tracer::new(&curved, &rcfg).train_roulette_guide(&curved_rays, Some(&eye), None, 16)?;
    let guide_imp = Arc::new(GuideAdjointImportance::new(guide));
    let ww = WeightWindowConfig::new(guide_imp);
    let res = Tracer::new(&curved, &rcfg)
        .with_weight_window(&ww)
        .trace_one(&curved_rays[0], 11)?;
    assert!(res.closes(1e-10));
    Ok(())
}

/// Unbiasedness on the 40-facet array with M1 `BeamAdjointImportance`.
/// The power checks use 256 seeds and the detector-frame polarization
/// checks use 512.
#[test]
fn unbiased_scalar_and_stokes_on_40_facet_array() -> TestResult {
    let f = build_facet_fixture(40, 32.0, -24.0, 20.0, 50.0, (1, 1))?;
    let mut det_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-9)
        .with_max_depth(256);
    det_cfg.max_interactions = 10_000_000;
    let ref_scalar = run_scalar_map(&f, &det_cfg, None, &f.rays)?;
    let state = JonesVector::new(
        taffeta_core::fresnel::Index::new(0.6, 0.0),
        taffeta_core::fresnel::Index::new(0.48, 0.64),
    );
    let ref_stokes = run_stokes_map(&f, &det_cfg, None, &f.rays, &state)?;

    let bcfg = BeamConfig::default().with_energy_cutoff(1e-3).with_max_depth(256);
    let m1_imp: Arc<dyn AdjointImportance> =
        Arc::new(BeamAdjointImportance::from_launch(&f.scene, &bcfg, &f.launch, f.eye)?);
    let ww = WeightWindowConfig::new(m1_imp);

    let base_cfg = TraceConfig::roulette(1)
        .with_energy_cutoff(1e-4)
        .with_max_depth(256)
        .with_eyebox(f.eye);

    let power_seeds = 256_u64;
    let seeds = 512_u64;
    let mut scalar_samples = Vec::with_capacity(power_seeds as usize);
    let mut s0_samples = Vec::with_capacity(power_seeds as usize);
    let mut s1_samples: Vec<Vec<f64>> = Vec::with_capacity(seeds as usize);
    let mut s2_samples: Vec<Vec<f64>> = Vec::with_capacity(seeds as usize);
    let mut s3_samples: Vec<Vec<f64>> = Vec::with_capacity(seeds as usize);

    for s in 0..seeds {
        let cfg = TraceConfig {
            seed: 5000 + s * 997,
            ..base_cfg
        };
        let st = run_stokes_map(&f, &cfg, Some(&ww), &f.rays, &state)?;
        if s < power_seeds {
            scalar_samples.push(run_scalar_map(&f, &cfg, Some(&ww), &f.rays)?);
            s0_samples.push(st.iter().map(|v| v.s0).collect());
        }
        s1_samples.push(st.iter().map(|v| v.s1).collect());
        s2_samples.push(st.iter().map(|v| v.s2).collect());
        s3_samples.push(st.iter().map(|v| v.s3).collect());
    }

    let z_scalar = worst_z_score(&scalar_samples, &ref_scalar);
    println!("UNBIASED | 40-facet | scalar | {z_scalar:.2} SE");
    assert!(z_scalar <= 3.0, "40-facet scalar M3 bias {z_scalar:.2} SE > 3.0");

    let ref_s0: Vec<f64> = ref_stokes.iter().map(|v| v.s0).collect();
    let z_s0 = worst_z_score(&s0_samples, &ref_s0);
    println!("UNBIASED | 40-facet | Stokes S0 | {z_s0:.2} SE");
    assert!(z_s0 <= 3.0, "40-facet Stokes S0 M3 bias {z_s0:.2} SE > 3.0");

    for (name, samples, ref_tot) in [
        ("S1", &s1_samples, ref_stokes.iter().map(|v| v.s1).sum::<f64>()),
        ("S2", &s2_samples, ref_stokes.iter().map(|v| v.s2).sum::<f64>()),
        ("S3", &s3_samples, ref_stokes.iter().map(|v| v.s3).sum::<f64>()),
    ] {
        let totals: Vec<f64> = samples.iter().map(|v| v.iter().sum()).collect();
        let mean = totals.iter().sum::<f64>() / f64::from(seeds as u32);
        let var = totals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / f64::from((seeds - 1) as u32);
        let se = (var / f64::from(seeds as u32)).sqrt();
        let z = if se > 1e-15 { (mean - ref_tot).abs() / se } else { 0.0 };
        println!("UNBIASED | 40-facet | Stokes {name} | {z:.2} SE");
        assert!(z <= 3.0, "40-facet Stokes {name} M3 bias {z:.2} SE > 3.0");
    }

    Ok(())
}

/// Higher-seed unbiasedness run (scalar and Stokes) on the 2-D expansion plate
/// used by both the 256-seed gate and the ignored large-seed watch bench.
fn check_2d_plate_bias(seeds: u64) -> TestResult {
    let f = build_2d_plate_fixture((2, 2))?;
    let mut det_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-9)
        .with_max_depth(256);
    det_cfg.max_interactions = 5_000_000;
    let ref_scalar = run_scalar_map(&f, &det_cfg, None, &f.rays)?;
    let state = JonesVector::new(
        taffeta_core::fresnel::Index::new(0.6, 0.0),
        taffeta_core::fresnel::Index::new(0.48, 0.64),
    );
    let ref_stokes = run_stokes_map(&f, &det_cfg, None, &f.rays, &state)?;

    let bcfg = BeamConfig::default().with_energy_cutoff(1e-4).with_max_depth(256);
    let m1_imp: Arc<dyn AdjointImportance> =
        Arc::new(BeamAdjointImportance::from_launch(&f.scene, &bcfg, &f.launch, f.eye)?);
    let ww = WeightWindowConfig::new(m1_imp);

    let base_cfg = TraceConfig::roulette(1)
        .with_energy_cutoff(1e-4)
        .with_max_depth(256)
        .with_eyebox(f.eye);

    let mut scalar_samples = Vec::with_capacity(seeds as usize);
    let mut s0_samples = Vec::with_capacity(seeds as usize);
    let mut s1_samples: Vec<Vec<f64>> = Vec::with_capacity(seeds as usize);
    let mut s2_samples: Vec<Vec<f64>> = Vec::with_capacity(seeds as usize);
    let mut s3_samples: Vec<Vec<f64>> = Vec::with_capacity(seeds as usize);
    for s in 0..seeds {
        let cfg = TraceConfig {
            seed: 9000 + s * 1009,
            ..base_cfg
        };
        scalar_samples.push(run_scalar_map(&f, &cfg, Some(&ww), &f.rays)?);
        let st = run_stokes_map(&f, &cfg, Some(&ww), &f.rays, &state)?;
        s0_samples.push(st.iter().map(|v| v.s0).collect());
        s1_samples.push(st.iter().map(|v| v.s1).collect());
        s2_samples.push(st.iter().map(|v| v.s2).collect());
        s3_samples.push(st.iter().map(|v| v.s3).collect());
    }

    let z_scalar = worst_z_score(&scalar_samples, &ref_scalar);
    println!("UNBIASED | 2-D plate | scalar | {z_scalar:.2} SE (seeds={seeds})");
    assert!(z_scalar <= 3.0, "2-D plate scalar M3 bias {z_scalar:.2} SE > 3.0");
    let ref_s0: Vec<f64> = ref_stokes.iter().map(|v| v.s0).collect();
    let z_s0 = worst_z_score(&s0_samples, &ref_s0);
    println!("UNBIASED | 2-D plate | Stokes S0 | {z_s0:.2} SE (seeds={seeds})");
    assert!(z_s0 <= 3.0, "2-D plate Stokes S0 M3 bias {z_s0:.2} SE > 3.0");
    for (name, samples, ref_tot) in [
        ("S1", &s1_samples, ref_stokes.iter().map(|v| v.s1).sum::<f64>()),
        ("S2", &s2_samples, ref_stokes.iter().map(|v| v.s2).sum::<f64>()),
        ("S3", &s3_samples, ref_stokes.iter().map(|v| v.s3).sum::<f64>()),
    ] {
        let totals: Vec<f64> = samples.iter().map(|v| v.iter().sum()).collect();
        let mean = totals.iter().sum::<f64>() / f64::from(seeds as u32);
        let var = totals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / f64::from((seeds - 1) as u32);
        let se = (var / f64::from(seeds as u32)).sqrt();
        let z = if se > 1e-15 { (mean - ref_tot).abs() / se } else { 0.0 };
        println!("UNBIASED | 2-D plate | Stokes {name} | {z:.2} SE (seeds={seeds})");
        assert!(z <= 3.0, "2-D plate Stokes {name} M3 bias {z:.2} SE > 3.0");
    }
    Ok(())
}

/// 256-seed unbiasedness (scalar and Stokes) on the 2-D expansion plate.
#[test]
fn unbiased_256_seeds_scalar_and_stokes_on_2d_plate() -> TestResult {
    check_2d_plate_bias(256)
}

/// Higher-seed M3 watch gate on the 2-D expansion plate (settles the 2.90 SE
/// 256-seed reading against the 3.0 SE gate).
#[test]
#[ignore = "release M3 watch bench: 4096-seed scalar/Stokes bias on the 2-D plate"]
fn bench_m3_4096_seed_2d_plate_bias() -> TestResult {
    check_2d_plate_bias(4096)
}

/// Adversarial importance table stays unbiased over 256 seeds, enforces
/// `max_splits`, and records `cap_hits > 0`.
#[test]
fn adversarial_importance_stays_unbiased_and_records_split_cap() -> TestResult {
    let f = build_facet_fixture(8, 9.0, -6.0, 40.0, 90.0, (1, 1))?;
    let det_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-9)
        .with_max_depth(128);
    let ref_scalar = run_scalar_map(&f, &det_cfg, None, &f.rays)?;

    let ww = WeightWindowConfig::new(Arc::new(AdversarialImportance))
        .with_max_splits(2)
        .with_min_survival(0.2)
        .with_window_size(5.0);
    let base_cfg = TraceConfig::roulette(1)
        .with_energy_cutoff(1e-4)
        .with_max_depth(64)
        .with_eyebox(f.eye);

    let seeds = 256_u64;
    let mut samples = Vec::with_capacity(seeds as usize);
    let mut total_cap_hits = 0_u32;
    let mut total_splits = 0_u32;
    let mut max_path_splits = 0_u32;
    let mut peak_pending = 0_usize;
    for s in 0..seeds {
        let cfg = TraceConfig {
            seed: 3100 + s * 613,
            ..base_cfg
        };
        let results = Tracer::new(&f.scene, &cfg).with_weight_window(&ww).trace(&f.rays)?;
        let mut eye = eyebox_of(&f)?;
        for res in &results {
            assert!(res.closes(1e-10));
            total_cap_hits += res.split_stats.cap_hits;
            total_splits += res.split_stats.split_events;
            max_path_splits = max_path_splits.max(res.split_stats.max_splits_on_path);
            peak_pending = peak_pending.max(res.split_stats.peak_pending);
            eye.accumulate(&f.scene, res, 0, 0)?;
        }
        samples.push(eye.bins().to_vec());
    }

    assert!(
        total_splits > 0,
        "expected splitting events with adversarial importance"
    );
    assert!(total_cap_hits > 0, "expected max_splits cap to bind");
    let z = worst_z_score(&samples, &ref_scalar);
    println!(
        "UNBIASED | adversarial 8-facet | scalar | {z:.2} SE (mean_splits={:.2}, max_path={max_path_splits}, cap_hits={total_cap_hits}, peak_pending={peak_pending})",
        f64::from(total_splits) / f64::from(seeds as u32)
    );
    assert!(z <= 3.0, "adversarial importance M3 bias {z:.2} SE > 3.0");
    Ok(())
}

/// `trace_one_cv` matches `trace_one_polarized` bit-for-bit with weight
/// windows active, and M3+M2 stacking is unbiased over 256 seeds.
#[test]
fn cv_loop_matches_polarized_with_weight_window_and_is_unbiased() -> TestResult {
    let f = build_facet_fixture(8, 9.0, -6.0, 40.0, 90.0, (2, 2))?;
    let bcfg = BeamConfig::default().with_energy_cutoff(1e-4).with_max_depth(128);
    let m1_imp: Arc<dyn AdjointImportance> =
        Arc::new(BeamAdjointImportance::from_launch(&f.scene, &bcfg, &f.launch, f.eye)?);
    let ww = WeightWindowConfig::new(m1_imp)
        .with_target_fraction(0.10)
        .with_window_size(3.0)
        .with_max_splits(4);
    let cfg = TraceConfig::roulette(42)
        .with_energy_cutoff(1e-4)
        .with_max_depth(128)
        .with_eyebox(f.eye);
    let state = JonesVector::new(
        taffeta_core::fresnel::Index::new(0.6, 0.0),
        taffeta_core::fresnel::Index::new(0.48, 0.64),
    );
    let tracer = Tracer::new(&f.scene, &cfg).with_weight_window(&ww);
    let mut any_splits = false;
    for (i, ray) in f.rays.iter().enumerate() {
        let seed = 100 + i as u64;
        let pol = tracer.trace_one_polarized(ray, &state, seed)?;
        let cv = tracer.trace_one_cv(ray, &state, seed)?;
        assert_eq!(cv.target_delivered.to_bits(), pol.trace.delivered.to_bits());
        assert_eq!(cv.target_absorbed.to_bits(), pol.trace.absorbed.to_bits());
        assert_eq!(cv.target_edge.to_bits(), pol.trace.edge.to_bits());
        assert_eq!(cv.target_cutoff.to_bits(), pol.trace.cutoff.to_bits());
        assert_eq!(cv.target_escaped.to_bits(), pol.trace.escaped.to_bits());
        assert_eq!(
            cv.target_roulette_adjustment.to_bits(),
            pol.trace.roulette_adjustment.to_bits()
        );
        assert_eq!(cv.interactions, pol.trace.interactions);
        assert_eq!(cv.split_stats, pol.trace.split_stats);
        assert_eq!(cv.detector_hits.len(), pol.trace.detector_hits.len());
        if cv.split_stats.split_events > 0 {
            any_splits = true;
        }
    }
    assert!(
        any_splits,
        "expected weight window to trigger splitting in CV parity test"
    );

    // 256-seed unbiasedness for M3+M2 stacked on reduced 8-facet array.
    let eye = eyebox_of(&f)?;
    let det_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-12)
        .with_max_depth(128);
    let ref_stokes = run_stokes_map(&f, &det_cfg, None, &f.rays, &state)?;
    let ref_s0: Vec<f64> = ref_stokes.iter().map(|v| v.s0).collect();
    let control = ControlMap::from_deterministic_trace(&f.scene, &f.rays, &eye, &det_cfg)?;
    let target = TargetError::new(1e-12)
        .with_batch_rays(f.rays.len())
        .with_min_batches(2)
        .with_max_rays(f.rays.len() * 2);
    let mut cv_samples = Vec::with_capacity(256);
    for s in 0..256_u64 {
        let scfg = TraceConfig {
            seed: 7700 + s * 521,
            ..cfg
        };
        let traced = Tracer::new(&f.scene, &scfg)
            .with_weight_window(&ww)
            .trace_to_target_cv(&f.rays, &eye, &state, &target, &control, CvCoefficient::Unit)?;
        cv_samples.push(traced.map);
    }
    let z = worst_z_score(&cv_samples, &ref_s0);
    println!("UNBIASED | M3+M2 CV 8-facet | Stokes S0 | {z:.2} SE");
    assert!(z <= 3.0, "M3+M2 stacked bias {z:.2} SE > 3.0");
    Ok(())
}

/// Splitting traces are bit-identical across 1 and 4 rayon threads.
#[test]
fn weight_window_splitting_is_thread_count_independent() -> TestResult {
    let f = build_facet_fixture(8, 9.0, -6.0, 40.0, 90.0, (4, 4))?;
    let bcfg = BeamConfig::default().with_energy_cutoff(1e-4).with_max_depth(128);
    let m1_imp: Arc<dyn AdjointImportance> =
        Arc::new(BeamAdjointImportance::from_launch(&f.scene, &bcfg, &f.launch, f.eye)?);
    let ww = WeightWindowConfig::new(m1_imp)
        .with_target_fraction(0.10)
        .with_window_size(3.0);
    let cfg = TraceConfig::roulette(99)
        .with_energy_cutoff(1e-4)
        .with_max_depth(128)
        .with_eyebox(f.eye);

    let pool1 = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    let pool4 = rayon::ThreadPoolBuilder::new().num_threads(4).build()?;
    let r1 = pool1.install(|| Tracer::new(&f.scene, &cfg).with_weight_window(&ww).trace(&f.rays))?;
    let r4 = pool4.install(|| Tracer::new(&f.scene, &cfg).with_weight_window(&ww).trace(&f.rays))?;
    assert_eq!(r1, r4);
    assert!(
        r1.iter().any(|r| r.split_stats.split_events > 0),
        "expected splitting during thread-count determinism test"
    );
    Ok(())
}

// ============================================================================
// Release benchmarks (#[ignore])
// ============================================================================

fn median_f64(mut v: Vec<f64>) -> (f64, f64, f64) {
    v.sort_by(f64::total_cmp);
    (v[v.len() / 2], v[0], v[v.len() - 1])
}

fn median_usize(mut v: Vec<usize>) -> (usize, usize, usize) {
    v.sort_unstable();
    (v[v.len() / 2], v[0], v[v.len() - 1])
}

/// Builds a `StochasticSource` matching `FacetFixture`'s launch polygon for
/// sampled uniformity benchmarks.
fn fixture_source(label: &str, f: &FacetFixture) -> core::result::Result<StochasticSource, Boxed> {
    if label == "40-facet array" {
        Ok(
            StochasticSource::with_axes(Vec3::new(-32.0, 0.0, 0.75), f.input_dir, Vec3::y(), LAMBDA_NM)?
                .with_pupil_axes(Vec3::y(), Vec3::z())?
                .with_pupil(PupilDomain::Rectangle {
                    half_x_mm: 1.0,
                    half_y_mm: 0.45,
                })?
                .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
                .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
                .with_backoff(0.5)?
                .with_sequence(Sequence::Sobol),
        )
    } else if label == "2-D facet array" {
        Ok(
            StochasticSource::with_axes(Vec3::new(-18.0, -10.0, 0.75), f.input_dir, Vec3::y(), LAMBDA_NM)?
                .with_pupil_axes(Vec3::y(), Vec3::z())?
                .with_pupil(PupilDomain::Rectangle {
                    half_x_mm: 1.0,
                    half_y_mm: 0.45,
                })?
                .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
                .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
                .with_backoff(0.5)?
                .with_sequence(Sequence::Sobol),
        )
    } else {
        Ok(
            StochasticSource::with_axes(Vec3::new(-42.0, 0.0, -5.0), Vec3::z(), Vec3::y(), LAMBDA_NM)?
                .with_pupil(PupilDomain::Rectangle {
                    half_x_mm: 0.2,
                    half_y_mm: 0.2,
                })?
                .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
                .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
                .with_sequence(Sequence::Sobol),
        )
    }
}

/// Honest time-to-1% (map RMS / efficiency and uniformity CV) across
/// 40-facet array, 2-D facet array, and 2-D expansion plate.
/// Run with:
/// `cargo test --release -p taffeta-waveguide --test weight_window m3_bench_speed_and_splits -- --ignored --nocapture --test-threads=1`
#[test]
#[ignore = "M3 release benchmark: honest time-to-1% (median of 3) and split/memory diagnostics"]
fn m3_bench_speed_and_splits() -> TestResult {
    let scenes: Vec<(&str, FacetFixture, f64, f64)> = vec![
        (
            "40-facet array",
            build_facet_fixture(40, 32.0, -24.0, 20.0, 50.0, (5, 5))?,
            1e-7,
            1e-3,
        ),
        ("2-D facet array", build_2d_facet_fixture((5, 5))?, 1e-7, 1e-4),
        ("2-D expansion plate", build_2d_plate_fixture((5, 5))?, 1e-6, 1e-3),
    ];

    for (label, f, det_1pct_cut, m1_cut) in &scenes {
        let eye = eyebox_of(f)?;
        let mut ref_cfg = TraceConfig::deterministic()
            .with_energy_cutoff(1e-9)
            .with_max_depth(256);
        ref_cfg.max_interactions = 5_000_000;
        let ref_map = run_scalar_map(f, &ref_cfg, None, &f.rays)?;

        // Deterministic at 1% cutoff (median of 3).
        let mut det_times = Vec::new();
        let mut det_err = 0.0;
        let det_cfg = TraceConfig::deterministic()
            .with_energy_cutoff(*det_1pct_cut)
            .with_max_depth(256);
        for _ in 0..3 {
            let t0 = Instant::now();
            let m = run_scalar_map(f, &det_cfg, None, &f.rays)?;
            det_times.push(t0.elapsed().as_secs_f64() * 1e3);
            det_err = MapError::of(&m, &ref_map).rms * 100.0;
        }
        let (det_med, det_lo, det_hi) = median_f64(det_times);

        println!(
            "\n=== Scene: {label} — 1% efficiency/map RMS (batch = {} rays) ===",
            f.rays.len()
        );
        println!(
            "| method | build ms | trace ms (med [range]) | total ms | rays (med [range]) | meas map RMS % | met |"
        );
        println!("|---|---|---|---|---|---|---|");
        println!(
            "| Deterministic ({det_1pct_cut:.0e}) | 0.00 | {det_med:.2} [{det_lo:.2}-{det_hi:.2}] | {det_med:.2} | {} | {det_err:.3} | ref |",
            f.rays.len()
        );

        let target = TargetError::new(0.01)
            .with_batch_rays(f.rays.len())
            .with_min_batches(16)
            .with_max_rays(100_000);
        let seeds = [1007_u64, 1008, 1009];

        // Existing roulette variants: Plain, EyeboxAware (Phase H look-ahead), Guided (J3).
        for (name, sampling) in [
            ("Plain", RouletteSampling::Plain),
            ("EyeboxAware (Phase H)", RouletteSampling::EyeboxAware),
            ("Guided (J3)", RouletteSampling::Guided),
        ] {
            let mut times = Vec::new();
            let mut rays_v = Vec::new();
            let mut errs = Vec::new();
            let mut met = 0_usize;
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye)
                    .with_roulette_sampling(sampling);
                let tr = Tracer::new(&f.scene, &cfg).trace_to_target(&f.rays, &eye, &target)?;
                times.push(tr.seconds * 1e3);
                rays_v.push(tr.rays);
                errs.push(MapError::of(&tr.map, &ref_map).rms * 100.0);
                met += usize::from(tr.met());
            }
            let (t_m, t_l, t_h) = median_f64(times);
            let (r_m, r_l, r_h) = median_usize(rays_v);
            let (e_m, _, _) = median_f64(errs);
            println!(
                "| {name} | 0.00 | {t_m:.2} [{t_l:.2}-{t_h:.2}] | {t_m:.2} | {r_m} [{r_l}-{r_h}] | {e_m:.3} | {met}/3 |"
            );
        }

        // M3 with exact M1 BeamAdjointImportance.
        let bcfg = BeamConfig::default().with_energy_cutoff(*m1_cut).with_max_depth(256);
        let mut build_times = Vec::new();
        let mut m1_imp_opt = None;
        for _ in 0..3 {
            let t0 = Instant::now();
            let imp = BeamAdjointImportance::from_launch(&f.scene, &bcfg, &f.launch, f.eye)?;
            build_times.push(t0.elapsed().as_secs_f64() * 1e3);
            m1_imp_opt = Some(imp);
        }
        let (m1_build_med, _, _) = median_f64(build_times);
        let m1_imp: Arc<dyn AdjointImportance> = Arc::new(m1_imp_opt.expect("built"));
        let ww_m1 = WeightWindowConfig::new(m1_imp.clone());

        {
            let mut times = Vec::new();
            let mut rays_v = Vec::new();
            let mut errs = Vec::new();
            let mut met = 0_usize;
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye);
                let tr = Tracer::new(&f.scene, &cfg)
                    .with_weight_window(&ww_m1)
                    .trace_to_target(&f.rays, &eye, &target)?;
                times.push(tr.seconds * 1e3);
                rays_v.push(tr.rays);
                errs.push(MapError::of(&tr.map, &ref_map).rms * 100.0);
                met += usize::from(tr.met());
            }
            let (t_m, t_l, t_h) = median_f64(times);
            let (r_m, r_l, r_h) = median_usize(rays_v);
            let (e_m, _, _) = median_f64(errs);
            println!(
                "| M3 BeamAdjoint | {m1_build_med:.2} | {t_m:.2} [{t_l:.2}-{t_h:.2}] | {:.2} | {r_m} [{r_l}-{r_h}] | {e_m:.3} | {met}/3 |",
                m1_build_med + t_m
            );
        }

        // M3 with learned GuideAdjointImportance (64-ray pilot).
        let mut pilot_times = Vec::new();
        let mut guide_opt = None;
        for _ in 0..3 {
            let t0 = Instant::now();
            let pcfg = TraceConfig::roulette(1007)
                .with_energy_cutoff(1e-4)
                .with_max_depth(256)
                .with_eyebox(f.eye);
            let g = Tracer::new(&f.scene, &pcfg).train_roulette_guide(&f.rays, Some(&eye), None, 64)?;
            pilot_times.push(t0.elapsed().as_secs_f64() * 1e3);
            guide_opt = Some(g);
        }
        let (pilot_med, _, _) = median_f64(pilot_times);
        let guide_imp: Arc<dyn AdjointImportance> = Arc::new(GuideAdjointImportance::new(guide_opt.expect("pilot")));
        let ww_guide = WeightWindowConfig::new(guide_imp);
        {
            let mut times = Vec::new();
            let mut rays_v = Vec::new();
            let mut errs = Vec::new();
            let mut met = 0_usize;
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye);
                let tr = Tracer::new(&f.scene, &cfg)
                    .with_weight_window(&ww_guide)
                    .trace_to_target(&f.rays, &eye, &target)?;
                times.push(tr.seconds * 1e3);
                rays_v.push(tr.rays + 64);
                errs.push(MapError::of(&tr.map, &ref_map).rms * 100.0);
                met += usize::from(tr.met());
            }
            let (t_m, t_l, t_h) = median_f64(times);
            let (r_m, r_l, r_h) = median_usize(rays_v);
            let (e_m, _, _) = median_f64(errs);
            println!(
                "| M3 GuideAdjoint (pilot=64) | {pilot_med:.2} | {t_m:.2} [{t_l:.2}-{t_h:.2}] | {:.2} | {r_m} [{r_l}-{r_h}] | {e_m:.3} | {met}/3 |",
                pilot_med + t_m
            );
        }

        // 1% Uniformity (CV) table via StochasticSource (median of 3).
        let source = fixture_source(label, f)?;
        let u_target = TargetError::sampled(0.01)
            .with_batch_rays(64)
            .with_min_batches(8)
            .with_max_rays(65_536)
            .with_stop_metric(StopMetric::UniformityRelative(UniformityMetric::Cv));
        println!("\n=== Scene: {label} — 1% uniformity CV (Sobol, batch = 64 rays) ===");
        println!("| method | build ms | trace ms (med [range]) | total ms | rays (med [range]) | unif CV SE % | met |");
        println!("|---|---|---|---|---|---|---|");
        for (name, sampling, ww_opt, build_ms, extra_rays) in [
            ("Plain", RouletteSampling::Plain, None, 0.0, 0_usize),
            ("EyeboxAware (Phase H)", RouletteSampling::EyeboxAware, None, 0.0, 0),
            ("Guided (J3)", RouletteSampling::Guided, None, 0.0, 0),
            (
                "M3 BeamAdjoint",
                RouletteSampling::EyeboxAware,
                Some(&ww_m1),
                m1_build_med,
                0,
            ),
            (
                "M3 GuideAdjoint",
                RouletteSampling::EyeboxAware,
                Some(&ww_guide),
                pilot_med,
                64,
            ),
        ] {
            let mut times = Vec::new();
            let mut rays_v = Vec::new();
            let mut ses = Vec::new();
            let mut met = 0_usize;
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye)
                    .with_roulette_sampling(sampling);
                let mut tracer = Tracer::new(&f.scene, &cfg);
                if let Some(w) = ww_opt {
                    tracer = tracer.with_weight_window(w);
                }
                let tr = tracer.trace_to_target_sampled(&source, &eye, &u_target)?;
                times.push(tr.seconds * 1e3);
                rays_v.push(tr.rays + extra_rays);
                ses.push(tr.uniformity.relative_se(UniformityMetric::Cv) * 100.0);
                met += usize::from(tr.met());
            }
            let (t_m, t_l, t_h) = median_f64(times);
            let (r_m, r_l, r_h) = median_usize(rays_v);
            let (s_m, _, _) = median_f64(ses);
            println!(
                "| {name} | {build_ms:.2} | {t_m:.2} [{t_l:.2}-{t_h:.2}] | {:.2} | {r_m} [{r_l}-{r_h}] | {s_m:.3} | {met}/3 |",
                build_ms + t_m
            );
        }

        // Splitting count and peak stack diagnostics on one batch.
        let diag_cfg = TraceConfig::roulette(1007)
            .with_energy_cutoff(1e-4)
            .with_max_depth(256)
            .with_eyebox(f.eye);
        let diag_res = Tracer::new(&f.scene, &diag_cfg)
            .with_weight_window(&ww_m1)
            .trace(&f.rays)?;
        #[allow(clippy::cast_precision_loss)]
        let mean_splits = diag_res
            .iter()
            .map(|r| f64::from(r.split_stats.split_events))
            .sum::<f64>()
            / diag_res.len() as f64;
        let max_splits_path = diag_res
            .iter()
            .map(|r| r.split_stats.max_splits_on_path)
            .max()
            .unwrap_or(0);
        let total_copies: u32 = diag_res.iter().map(|r| r.split_stats.copies_spawned).sum();
        let cap_hits: u32 = diag_res.iter().map(|r| r.split_stats.cap_hits).sum();
        let peak_pending = diag_res.iter().map(|r| r.split_stats.peak_pending).max().unwrap_or(0);
        let mean_interactions = diag_res.iter().map(|r| f64::from(r.interactions)).sum::<f64>() / diag_res.len() as f64;
        println!(
            "  splits: mean_events/ray={mean_splits:.2}, max_splits/path={max_splits_path}, copies={total_copies}, cap_hits={cap_hits}, peak_pending={peak_pending} (~{} B), mean_interactions/ray={mean_interactions:.1}",
            peak_pending * 160
        );
    }

    Ok(())
}

/// Stacking M3 with M2 (CV) on the polarized H2 40-facet array at 1% and 0.2%
/// targets (both map RMS / efficiency and uniformity CV, median of 3).
/// Run with:
/// `cargo test --release -p taffeta-waveguide --test weight_window m3_bench_stacking_with_m2 -- --ignored --nocapture --test-threads=1`
#[test]
#[ignore = "M3 release benchmark: M3 + M2 (CV) stacking on polarized H2 40-facet array (1% and 0.2%)"]
fn m3_bench_stacking_with_m2() -> TestResult {
    let f = build_facet_fixture(40, 32.0, -24.0, 20.0, 50.0, (5, 5))?;
    let eye = Eyebox::new(f.eye, 10, 1, f.extent_x, f.extent_y, 1, 1)?.with_sub_bin(SubBin::Nearest);
    let source = fixture_source("40-facet array", &f)?;
    let state = JonesVector::new(
        taffeta_core::fresnel::Index::new(0.6, 0.0),
        taffeta_core::fresnel::Index::new(0.48, 0.64),
    );

    // Build M1 ControlMap (Auto) and M1 BeamAdjointImportance (1e-3), median of 3.
    let beam_cfg_cv = BeamConfig::default()
        .with_energy_cutoff(1e-4)
        .with_max_depth(256)
        .with_merge(MergePolicy::auto_geometry());
    let mut cv_build_v = Vec::new();
    let mut control_opt = None;
    for _ in 0..3 {
        let t0 = Instant::now();
        let beam_res = BeamTracer::new(&f.scene, &beam_cfg_cv)?.trace_field(&f.launch)?;
        let ctrl = ControlMap::from_beam_result(&beam_res, &eye)?;
        cv_build_v.push(t0.elapsed().as_secs_f64() * 1e3);
        control_opt = Some(ctrl);
    }
    let (cv_build_ms, _, _) = median_f64(cv_build_v);
    let control = control_opt.expect("control map");

    let beam_cfg_imp = BeamConfig::default().with_energy_cutoff(1e-3).with_max_depth(256);
    let mut m3_build_v = Vec::new();
    let mut m1_imp_opt = None;
    for _ in 0..3 {
        let t0 = Instant::now();
        let imp = BeamAdjointImportance::from_launch(&f.scene, &beam_cfg_imp, &f.launch, f.eye)?;
        m3_build_v.push(t0.elapsed().as_secs_f64() * 1e3);
        m1_imp_opt = Some(imp);
    }
    let (m3_build_ms, _, _) = median_f64(m3_build_v);
    let m1_imp: Arc<dyn AdjointImportance> = Arc::new(m1_imp_opt.expect("m1 imp"));
    let ww = WeightWindowConfig::new(m1_imp);

    let seeds = [2026_u64, 2027, 2028];
    println!(
        "\n=== Polarized H2 40-facet stacking (median of 3; M1 ControlMap build: {cv_build_ms:.2} ms, M1 Adjoint build: {m3_build_ms:.2} ms) ==="
    );
    println!(
        "| target | mode | rays (med) | trace ms (med) | total ms | eff SE % | map RMS % | unif CV SE % | var/ray (eff) | var/ray (map) |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|");

    let targets = [
        (
            "map RMS 1%",
            TargetError::sampled(0.01)
                .with_batch_rays(64)
                .with_min_batches(8)
                .with_max_rays(65_536),
        ),
        (
            "unif CV 1%",
            TargetError::sampled(0.01)
                .with_batch_rays(64)
                .with_min_batches(8)
                .with_max_rays(65_536)
                .with_stop_metric(StopMetric::UniformityRelative(UniformityMetric::Cv)),
        ),
        (
            "map RMS 0.2%",
            TargetError::sampled(0.002)
                .with_batch_rays(64)
                .with_min_batches(8)
                .with_max_rays(65_536),
        ),
        (
            "unif CV 0.2%",
            TargetError::sampled(0.002)
                .with_batch_rays(64)
                .with_min_batches(8)
                .with_max_rays(65_536)
                .with_stop_metric(StopMetric::UniformityRelative(UniformityMetric::Cv)),
        ),
    ];

    for (metric_name, tgt) in &targets {
        // 1. EyeboxAware polarized
        {
            let mut rays_v = Vec::new();
            let mut ms_v = Vec::new();
            let mut rms_v = Vec::new();
            let mut cv_v = Vec::new();
            let mut var_v = Vec::new();
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye);
                let tr = Tracer::new(&f.scene, &cfg).trace_to_target_sampled_polarized(&source, &eye, &state, tgt)?;
                rays_v.push(tr.rays);
                ms_v.push(tr.seconds * 1e3);
                rms_v.push(tr.rms * 100.0);
                cv_v.push(tr.uniformity.relative_se(UniformityMetric::Cv) * 100.0);
                var_v.push(tr.rms * tr.rms * tr.rays as f64);
            }
            let (r_m, _, _) = median_usize(rays_v);
            let (t_m, _, _) = median_f64(ms_v);
            let (rms_m, _, _) = median_f64(rms_v);
            let (cv_m, _, _) = median_f64(cv_v);
            let (v_m, _, _) = median_f64(var_v);
            println!(
                "| {metric_name} | EyeboxAware pol | {r_m} | {t_m:.2} | {t_m:.2} | — | {rms_m:.3} | {cv_m:.3} | — | {v_m:.4e} |"
            );
        }

        // 2. Guided (J3) polarized
        {
            let mut rays_v = Vec::new();
            let mut ms_v = Vec::new();
            let mut rms_v = Vec::new();
            let mut cv_v = Vec::new();
            let mut var_v = Vec::new();
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye)
                    .with_roulette_sampling(RouletteSampling::Guided);
                let tr = Tracer::new(&f.scene, &cfg).trace_to_target_sampled_polarized(&source, &eye, &state, tgt)?;
                rays_v.push(tr.rays);
                ms_v.push(tr.seconds * 1e3);
                rms_v.push(tr.rms * 100.0);
                cv_v.push(tr.uniformity.relative_se(UniformityMetric::Cv) * 100.0);
                var_v.push(tr.rms * tr.rms * tr.rays as f64);
            }
            let (r_m, _, _) = median_usize(rays_v);
            let (t_m, _, _) = median_f64(ms_v);
            let (rms_m, _, _) = median_f64(rms_v);
            let (cv_m, _, _) = median_f64(cv_v);
            let (v_m, _, _) = median_f64(var_v);
            println!(
                "| {metric_name} | Guided (J3) pol | {r_m} | {t_m:.2} | {t_m:.2} | — | {rms_m:.3} | {cv_m:.3} | — | {v_m:.4e} |"
            );
        }

        // 3. M2 CV alone
        {
            let mut rays_v = Vec::new();
            let mut ms_v = Vec::new();
            let mut eff_se_v = Vec::new();
            let mut rms_v = Vec::new();
            let mut cv_v = Vec::new();
            let mut eff_var_v = Vec::new();
            let mut map_var_v = Vec::new();
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye);
                let tr = Tracer::new(&f.scene, &cfg).trace_to_target_sampled_cv(
                    &source,
                    &eye,
                    &state,
                    tgt,
                    &control,
                    CvCoefficient::Unit,
                )?;
                rays_v.push(tr.rays);
                ms_v.push(tr.seconds * 1e3);
                eff_se_v.push((tr.efficiency_se / tr.efficiency.max(1e-12)) * 100.0);
                rms_v.push(tr.rms * 100.0);
                cv_v.push(tr.uniformity.relative_se(UniformityMetric::Cv) * 100.0);
                eff_var_v.push(tr.efficiency_se * tr.efficiency_se * tr.rays as f64);
                map_var_v.push(tr.rms * tr.rms * tr.rays as f64);
            }
            let (r_m, _, _) = median_usize(rays_v);
            let (t_m, _, _) = median_f64(ms_v);
            let (es_m, _, _) = median_f64(eff_se_v);
            let (rms_m, _, _) = median_f64(rms_v);
            let (cv_m, _, _) = median_f64(cv_v);
            let (ev_m, _, _) = median_f64(eff_var_v);
            let (mv_m, _, _) = median_f64(map_var_v);
            println!(
                "| {metric_name} | M2 CV alone | {r_m} | {t_m:.2} | {:.2} | {es_m:.4} | {rms_m:.3} | {cv_m:.3} | {ev_m:.4e} | {mv_m:.4e} |",
                t_m + cv_build_ms
            );
        }

        // 4. M3 alone
        {
            let mut rays_v = Vec::new();
            let mut ms_v = Vec::new();
            let mut rms_v = Vec::new();
            let mut cv_v = Vec::new();
            let mut var_v = Vec::new();
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye);
                let tr = Tracer::new(&f.scene, &cfg)
                    .with_weight_window(&ww)
                    .trace_to_target_sampled_polarized(&source, &eye, &state, tgt)?;
                rays_v.push(tr.rays);
                ms_v.push(tr.seconds * 1e3);
                rms_v.push(tr.rms * 100.0);
                cv_v.push(tr.uniformity.relative_se(UniformityMetric::Cv) * 100.0);
                var_v.push(tr.rms * tr.rms * tr.rays as f64);
            }
            let (r_m, _, _) = median_usize(rays_v);
            let (t_m, _, _) = median_f64(ms_v);
            let (rms_m, _, _) = median_f64(rms_v);
            let (cv_m, _, _) = median_f64(cv_v);
            let (v_m, _, _) = median_f64(var_v);
            println!(
                "| {metric_name} | M3 alone | {r_m} | {t_m:.2} | {:.2} | — | {rms_m:.3} | {cv_m:.3} | — | {v_m:.4e} |",
                t_m + m3_build_ms
            );
        }

        // 5. M3 + M2 CV stacked
        {
            let mut rays_v = Vec::new();
            let mut ms_v = Vec::new();
            let mut eff_se_v = Vec::new();
            let mut rms_v = Vec::new();
            let mut cv_v = Vec::new();
            let mut eff_var_v = Vec::new();
            let mut map_var_v = Vec::new();
            for &seed in &seeds {
                let cfg = TraceConfig::roulette(seed)
                    .with_energy_cutoff(1e-4)
                    .with_max_depth(256)
                    .with_eyebox(f.eye);
                let tr = Tracer::new(&f.scene, &cfg)
                    .with_weight_window(&ww)
                    .trace_to_target_sampled_cv(&source, &eye, &state, tgt, &control, CvCoefficient::Unit)?;
                rays_v.push(tr.rays);
                ms_v.push(tr.seconds * 1e3);
                eff_se_v.push((tr.efficiency_se / tr.efficiency.max(1e-12)) * 100.0);
                rms_v.push(tr.rms * 100.0);
                cv_v.push(tr.uniformity.relative_se(UniformityMetric::Cv) * 100.0);
                eff_var_v.push(tr.efficiency_se * tr.efficiency_se * tr.rays as f64);
                map_var_v.push(tr.rms * tr.rms * tr.rays as f64);
            }
            let (r_m, _, _) = median_usize(rays_v);
            let (t_m, _, _) = median_f64(ms_v);
            let (es_m, _, _) = median_f64(eff_se_v);
            let (rms_m, _, _) = median_f64(rms_v);
            let (cv_m, _, _) = median_f64(cv_v);
            let (ev_m, _, _) = median_f64(eff_var_v);
            let (mv_m, _, _) = median_f64(map_var_v);
            println!(
                "| {metric_name} | M3 + M2 CV | {r_m} | {t_m:.2} | {:.2} | {es_m:.4} | {rms_m:.3} | {cv_m:.3} | {ev_m:.4e} | {mv_m:.4e} |",
                t_m + cv_build_ms + m3_build_ms
            );
        }
    }

    // Polarized H2 split stats on one batch.
    let diag_cfg = TraceConfig::roulette(2026)
        .with_energy_cutoff(1e-4)
        .with_max_depth(256)
        .with_eyebox(f.eye);
    let diag_res = Tracer::new(&f.scene, &diag_cfg)
        .with_weight_window(&ww)
        .trace_cv(&f.rays, &state)?;
    #[allow(clippy::cast_precision_loss)]
    let mean_splits = diag_res
        .iter()
        .map(|r| f64::from(r.split_stats.split_events))
        .sum::<f64>()
        / diag_res.len() as f64;
    let max_splits_path = diag_res
        .iter()
        .map(|r| r.split_stats.max_splits_on_path)
        .max()
        .unwrap_or(0);
    let cap_hits: u32 = diag_res.iter().map(|r| r.split_stats.cap_hits).sum();
    let peak_pending = diag_res.iter().map(|r| r.split_stats.peak_pending).max().unwrap_or(0);
    println!(
        "  polarized H2 splits: mean_events/ray={mean_splits:.2}, max_splits/path={max_splits_path}, cap_hits={cap_hits}, peak_pending={peak_pending} (~{} B)",
        peak_pending * 224
    );

    Ok(())
}
