//! Validation and benchmarks for M1 exact polygon beam tracing.
//!
//! Covers:
//! - Deterministic ray-grid convergence toward the exact beam result on:
//!   1. the partial-mirror cascade (`partial_mirror.rs` geometry);
//!   2. a 40-mirror cascade with absorbing edge walls (`cascade_walls.rs` geometry);
//!   3. the reflective facet array (`facet_array.rs` geometry);
//!   4. the 1-D pupil-expansion grating plate (`pupil_expansion.rs` geometry).
//! - Exact `cell_map` vs `Eyebox` (`SubBin::CloudInCell`) RMS convergence.
//! - Slab 2-D fast path vs general 3-D visibility agreement to `1e-12`.
//! - Re-weightable `PathSignature` power reconstruction to `1e-12`.
//! - Roulette agreement within the 95 % confidence interval on the facet array.
//! - Polarized Stokes totals matching `Tracer::trace_polarized` to `1e-9` relative.
//! - `#[ignore]` release-mode speed and 10⁶-ray roulette benchmarks.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::sync::Arc;
use std::time::Instant;

use support::{DETECTOR_Z, IN_X, LAMBDA_NM, N_PLATE, OUT_FROM, OUT_TO, PERIOD_MM, THICKNESS, air, n_glass, table};

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::{FresnelCoating, IdealCoating};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::material::Constant;
use taffeta_core::polarization::{JonesVector, Stokes};
use taffeta_core::{Aperture, Coating, Frame, Material, Ray, Surface, Vec3};
use taffeta_waveguide::beam::eyebox::{cell_map, pupil_sweep};
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamResult, BeamTracer, CascadeBuilder, Edge, EdgeWalls, Eyebox, FacetArrayBuilder,
    FacetRow, FieldDomain, GratingSpec, GuidedBeam, IncouplingPrism, MapError, MergePolicy, MirrorSpec,
    PolarizedTraceResult, PupilDomain, PupilGrid, Scene, SceneSurface, Sequence, SlabBuilder, SourceGrid,
    StochasticSource, SubBin, TraceConfig, Tracer, Uniformity, WavelengthDomain, equal_output_reflectances,
    out_coupling_facet,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// The unmerged M1 configuration ([`MergePolicy::None`], per-arrangement
/// cutoff). Tests that compare against unmerged beams or re-weight path
/// signatures start from this, not from [`BeamConfig::default`], whose merge
/// policy is [`MergePolicy::auto_geometry`].
fn m1_config() -> BeamConfig {
    BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
}

#[test]
fn phased_trace_preserves_ledger_and_tracks_reflected_optical_paths() -> TestResult {
    let mut scene = Scene::new();
    let glass_index = 1.5;
    for (z, front, back) in [(1.0, air(), n_glass(glass_index)), (2.0, n_glass(glass_index), air())] {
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
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 3.0))?)
                .with_aperture(Aperture::rectangular(20.0, 20.0)),
            air(),
            air(),
        )
        .detector(),
    );
    let launch = BeamLaunch::new(
        vec![
            Vec3::new(-1.0, -1.0, 0.0),
            Vec3::new(1.0, -1.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(-1.0, 1.0, 0.0),
        ],
        Vec3::new(0.1, 0.0, 1.0),
        550.0,
        1.0,
    )?
    .with_jones(JonesVector::linear_horizontal());
    let config = m1_config().with_polarized(true);
    let tracer = BeamTracer::new(&scene, &config)?;
    let traced = tracer.trace_field_with_phase(&launch)?;
    assert_eq!(traced.result(), &tracer.trace_field(&launch)?);
    assert_eq!(traced.wavelength_nm(), launch.wavelength_nm);
    let phase_at_depth = |depth| {
        traced
            .detector_beams()
            .find(|(beam, _)| beam.surface == detector && beam.depth == depth)
            .map(|(_, phase)| *phase)
            .expect("expected this path to reach the detector")
    };
    let direct = phase_at_depth(2);
    let round_trip = phase_at_depth(4);
    let position = [0.25, 0.125];
    let glass_z = (glass_index * glass_index - launch.direction.x.powi(2)).sqrt();
    let expected = 2.0 * launch.direction.z + glass_z + (position[0] + 1.0) * launch.direction.x;
    assert!((direct.optical_path_mm(position) - expected).abs() < 1e-12);
    assert!((round_trip.difference_mm(&direct, position) - 2.0 * glass_z).abs() < 1e-12);
    Ok(())
}

/// Helper: sums a batch of deterministic `TraceResult`s into
/// `(input, delivered, absorbed, edge, cutoff, escaped)`.
fn sum_ledger(results: &[taffeta_waveguide::TraceResult]) -> [f64; 6] {
    let mut s = [0.0; 6];
    for r in results {
        s[0] += r.input;
        s[1] += r.delivered;
        s[2] += r.absorbed;
        s[3] += r.edge;
        s[4] += r.cutoff;
        s[5] += r.escaped;
    }
    s
}

/// Builds a 4-mirror partial-mirror cascade with a side detector (as in
/// `tests/partial_mirror.rs`).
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

/// Builds a 40-mirror cascade with absorbing walls and a side detector (as in
/// `tests/cascade_walls.rs`).
fn cascade_40_scene() -> core::result::Result<(Scene, usize), taffeta_waveguide::Error> {
    let mirrors = 40;
    let splitter: Arc<dyn Coating> = Arc::new(IdealCoating::splitter(0.15));
    #[allow(clippy::cast_precision_loss)]
    let thickness = 4.0 * mirrors as f64 + 10.0;
    let mut builder = CascadeBuilder::new(n_glass(1.5), air(), thickness)?
        .size(20.0, 5.0)?
        .coat_faces(Arc::new(IdealCoating::splitter(0.0)))
        .walls(EdgeWalls::absorbing());
    for k in 0..mirrors {
        #[allow(clippy::cast_precision_loss)]
        let z = 2.0 + 4.0 * k as f64;
        builder = builder.mirror(MirrorSpec::new(
            Vec3::new(0.0, 0.0, z),
            2.0,
            4.0,
            (0.0, 45.0, 0.0),
            splitter.clone(),
        )?);
    }
    let mut cascade = builder.build()?;
    // Detector above the top face catches what passes through all 40 mirrors;
    // reflected light hits the absorbing -x edge wall.
    let detector = cascade.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, thickness + 5.0))?)
                .with_aperture(Aperture::rectangular(20.0, 5.0)),
            air(),
            air(),
        )
        .detector()
        .named("top_det"),
    );
    Ok((cascade.scene, detector))
}

/// Builds a reflective facet-array fixture (as in `tests/facet_array.rs`).
struct FacetFixture {
    scene: Scene,
    eye: usize,
    input_dir: Vec3,
    half_width: f64,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
}

fn facet_array_fixture(
    facets: usize,
    half_width: f64,
    first_x: f64,
    film_near_nm: f64,
    film_far_nm: f64,
) -> core::result::Result<FacetFixture, Box<dyn std::error::Error>> {
    const N_PLATE_F: f64 = 1.75;
    const N_PRISM_F: f64 = 1.70;
    const N_FILM_F: f64 = 1.46;
    const MOMENTUM_F: f64 = 1.40;
    const THICK_F: f64 = 1.5;
    const HALF_H: f64 = 8.0;
    const PITCH_F: f64 = 1.2;
    const EYE_RELIEF_F: f64 = 8.0;

    let glass: Arc<dyn Material> = Arc::new(Constant::real("plate", N_PLATE_F));
    let prism: Arc<dyn Material> = Arc::new(Constant::real("prism", N_PRISM_F));
    let low: Arc<dyn Material> = Arc::new(Constant::real("SiO2", N_FILM_F));
    let registry = Arc::new(MaterialRegistry::new().with(low).with(glass.clone()));

    let sin_guided = MOMENTUM_F / N_PLATE_F;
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
        Vec3::new(first_x, 0.0, THICK_F / 2.0),
        Vec3::x(),
        PITCH_F,
        facets,
        facet.normal,
        HALF_H,
        coatings,
    )?;
    let mut array = FacetArrayBuilder::new(glass, air(), THICK_F)?
        .size(half_width, HALF_H)?
        .named("array")
        .row(row)?
        .walls(EdgeWalls::absorbing())
        .build()?;

    array.attach(IncouplingPrism::at_face(
        Edge::MinusX,
        prism,
        GuidedBeam::Momentum(MOMENTUM_F),
        0.0,
        LAMBDA_NM,
    ))?;
    let eye = array.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, THICK_F + EYE_RELIEF_F))?)
                .with_aperture(Aperture::rectangular(half_width, HALF_H)),
            air(),
            air(),
        )
        .detector()
        .named("eye"),
    );
    let input_dir = array.input_direction.ok_or("missing input direction")?;
    #[allow(clippy::cast_precision_loss)]
    let span = PITCH_F * (facets.saturating_sub(1)) as f64;
    Ok(FacetFixture {
        scene: array.scene,
        eye,
        input_dir,
        half_width,
        extent_x: (first_x, first_x + span),
        extent_y: (-HALF_H, HALF_H),
    })
}

/// Builds the launch polygon and matching regular grid of rays on the facet
/// array's coupling face (`y ∈ [-1, 1], z ∈ [0.30, 1.20]`, backed off by 0.5 mm).
fn facet_launch_and_rays(
    fix: &FacetFixture,
    nz: usize,
    ny: usize,
) -> core::result::Result<(BeamLaunch, Vec<Ray>), Box<dyn std::error::Error>> {
    let x = -fix.half_width;
    let backoff = fix.input_dir * 0.5;
    let polygon = vec![
        Vec3::new(x, -1.0, 0.30) - backoff,
        Vec3::new(x, 1.0, 0.30) - backoff,
        Vec3::new(x, 1.0, 1.20) - backoff,
        Vec3::new(x, -1.0, 1.20) - backoff,
    ];
    let launch = BeamLaunch::new(polygon, fix.input_dir, LAMBDA_NM, 1.0)?;

    #[allow(clippy::cast_precision_loss)]
    let energy = 1.0 / (nz * ny) as f64;
    let mut rays = Vec::with_capacity(nz * ny);
    for iz in 0..nz {
        for iy in 0..ny {
            #[allow(clippy::cast_precision_loss)]
            let z = 0.30 + 0.90 * (iz as f64 + 0.5) / nz as f64;
            #[allow(clippy::cast_precision_loss)]
            let y = -1.0 + 2.0 * (iy as f64 + 0.5) / ny as f64;
            rays.push(Ray::new(
                Vec3::new(x, y, z) - backoff,
                fix.input_dir,
                LAMBDA_NM,
                energy,
            )?);
        }
    }
    Ok((launch, rays))
}

#[test]
fn partial_mirror_beam_agrees_with_deterministic_ray_grid() -> TestResult {
    let (scene, det) = partial_mirror_scene()?;
    // Launch spanning [-1.6, 1.6] x [-4, 4] partially clips mirror edges
    // (mirrors have half_width 2 at 45 deg -> projected x half-width = sqrt(2) ≈ 1.414),
    // exercising exact geometric splitting and ray-grid convergence.
    let beam_cfg = m1_config().with_eyebox(det).with_energy_cutoff(1e-12);
    let beam_tracer = BeamTracer::new(&scene, &beam_cfg)?;

    let ray_cfg = TraceConfig::deterministic().with_energy_cutoff(1e-12);
    let ray_tracer = Tracer::new(&scene, &ray_cfg);

    // A cell-centre grid resolves each mirror edge (x = ±√2) only to one
    // column, so the ledger error is a quantisation term bounded by
    // `4/n` (two edges, each moving at most one column of flux between
    // two buckets), not a monotone sequence: 16 and 64 alias to the same
    // 1-in-16 column fraction beyond the edge and give the same error.
    let mut errs = Vec::new();
    let mut rms = Vec::new();
    let mut beam_delivered = 0.0;
    for &n in &[4_usize, 8, 16, 32, 64, 128] {
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.6, 4.0, n, n)?)?;
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?;
        let bres = beam_tracer.trace_field(&launch)?;
        assert!(bres.closes(1e-12), "ledger imbalance: {}", bres.imbalance());
        beam_delivered = bres.delivered;
        let bmap = cell_map(&bres.detector_beams, (-20.0, 0.0), (-5.0, 5.0), 10, 4);

        let srays = source.rays()?;
        let rays: Vec<Ray> = srays.iter().map(|r| r.ray).collect();
        let rres = ray_tracer.trace(&rays)?;
        let rl = sum_ledger(&rres);
        let err = (rl[1] - bres.delivered).abs()
            + (rl[2] - bres.absorbed).abs()
            + (rl[3] - bres.edge).abs()
            + (rl[5] - bres.escaped).abs();

        let mut eye = Eyebox::new(det, 10, 4, (-20.0, 0.0), (-5.0, 5.0), 1, 1)?.with_sub_bin(SubBin::CloudInCell);
        eye.accumulate_batch(&scene, &srays, &rres)?;
        let map_err = MapError::of(eye.map(0, 0)?, &bmap).rms;
        #[allow(clippy::cast_precision_loss)]
        let bound = 4.0 / n as f64;
        assert!(
            err <= bound,
            "{n}x{n}: ledger error {err} above quantisation bound {bound}"
        );
        // Closed form: the beam is exact, so the whole error is the column
        // quantisation at the two edges, each moving flux between two buckets.
        let beyond_exact = (1.6 - 2.0_f64.sqrt()) / 3.2;
        #[allow(clippy::cast_precision_loss)]
        let beyond_grid = {
            let edge_col = (2.0_f64.sqrt() + 1.6) / 3.2 * n as f64;
            (0..n).filter(|&k| k as f64 + 0.5 > edge_col).count() as f64 / n as f64
        };
        let predicted = 4.0 * (beyond_grid - beyond_exact).abs();
        assert!(
            (err - predicted).abs() < 1e-9,
            "{n}x{n}: ledger error {err} differs from edge quantisation {predicted}"
        );
        errs.push(err);
        rms.push(map_err);
    }
    assert!(
        errs[5] < errs[0],
        "ledger error must fall from 4x4 to 128x128: {errs:?}"
    );
    assert!(rms[5] < rms[0], "map RMS must fall from 4x4 to 128x128: {rms:?}");
    assert!(beam_delivered > 0.5);
    Ok(())
}

#[test]
fn cascade_40_beam_agrees_with_deterministic_ray_grid() -> TestResult {
    let (scene, det) = cascade_40_scene()?;
    let beam_cfg = m1_config()
        .with_eyebox(det)
        .with_energy_cutoff(1e-12)
        .with_max_depth(128);
    let beam_tracer = BeamTracer::new(&scene, &beam_cfg)?;
    let ray_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-12)
        .with_max_depth(128);
    let ray_tracer = Tracer::new(&scene, &ray_cfg);

    let mut errs = Vec::new();
    for &n in &[4_usize, 8, 16, 64] {
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.8, 3.5, n, n)?)?;
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?;
        let bres = beam_tracer.trace_field(&launch)?;
        assert!(bres.closes(1e-12), "ledger: {bres:?}");

        let srays = source.rays()?;
        let rays: Vec<Ray> = srays.iter().map(|r| r.ray).collect();
        let rres = ray_tracer.trace(&rays)?;
        let rl = sum_ledger(&rres);
        let err = (rl[1] - bres.delivered).abs()
            + (rl[2] - bres.absorbed).abs()
            + (rl[3] - bres.edge).abs()
            + (rl[5] - bres.escaped).abs();
        errs.push(err);
    }
    assert!(errs[3] < errs[0], "40-mirror cascade error must fall: {errs:?}");
    assert!(errs[3] < 0.05, "dense grid error {errs:?}");
    Ok(())
}

#[test]
fn facet_array_beam_agrees_with_deterministic_ray_grid() -> TestResult {
    let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
    let beam_cfg = m1_config()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-6)
        .with_max_depth(256)
        .with_max_interactions(500_000);
    let beam_tracer = BeamTracer::new(&fix.scene, &beam_cfg)?;
    let ray_cfg = TraceConfig::deterministic()
        .with_energy_cutoff(1e-6)
        .with_max_depth(256);
    let ray_tracer = Tracer::new(&fix.scene, &ray_cfg);

    let (launch, _) = facet_launch_and_rays(&fix, 4, 4)?;
    let bres = beam_tracer.trace_field(&launch)?;
    assert!(bres.closes(1e-12), "facet array ledger: {}", bres.imbalance());
    let bmap = cell_map(&bres.detector_beams, fix.extent_x, fix.extent_y, 8, 1);

    let mut rms_list = Vec::new();
    let mut del_errs = Vec::new();
    for &n in &[4_usize, 8, 16] {
        let (_, rays) = facet_launch_and_rays(&fix, n, n)?;
        let rres = ray_tracer.trace(&rays)?;
        let rl = sum_ledger(&rres);
        del_errs.push((rl[1] - bres.delivered).abs());
        let mut eye = Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?.with_sub_bin(SubBin::CloudInCell);
        for r in &rres {
            eye.accumulate(&fix.scene, r, 0, 0)?;
        }
        rms_list.push(MapError::of(eye.map(0, 0)?, &bmap).rms);
    }
    assert!(
        del_errs[2] < 1e-2,
        "facet array delivered error should be small at 16x16: {del_errs:?}"
    );
    assert!(
        rms_list[2] < rms_list[0] + 0.05,
        "facet array cell map RMS: {rms_list:?}"
    );
    Ok(())
}

#[test]
fn expansion_plate_beam_agrees_with_rays_and_slab_fast_path_and_reweighting() -> TestResult {
    let eta = 0.3;
    for walls in [EdgeWalls::open(), EdgeWalls::absorbing()] {
        let (plate, det) = support::expansion_plate_with_rim(table(vec![(-1, eta)]), walls)?;
        // Pupil spanning [-0.6, 0.6] around IN_X = 1.0 slightly overhangs the
        // in-coupler [0.5, 1.5], exercising exact region splitting + slab fast path.
        let source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.6, 1.0, 16, 8)?)?;
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?;

        let fast_cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_slab_fast_path(true);
        let gen_cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_slab_fast_path(false);

        let fast_tracer = BeamTracer::new(&plate.scene, &fast_cfg)?;
        let gen_tracer = BeamTracer::new(&plate.scene, &gen_cfg)?;
        assert!(fast_tracer.uses_slab_fast_path());
        assert!(!gen_tracer.uses_slab_fast_path());

        let fast_res = fast_tracer.trace_field(&launch)?;
        let gen_res = gen_tracer.trace_field(&launch)?;

        // Ledger closure and fast-vs-general agreement to 1e-12.
        assert!(fast_res.closes(1e-12));
        assert!(gen_res.closes(1e-12));
        assert!((fast_res.delivered - gen_res.delivered).abs() < 1e-12);
        assert!((fast_res.absorbed - gen_res.absorbed).abs() < 1e-12);
        assert!((fast_res.edge - gen_res.edge).abs() < 1e-12);
        assert!((fast_res.cutoff - gen_res.cutoff).abs() < 1e-12);
        assert!((fast_res.escaped - gen_res.escaped).abs() < 1e-12);
        assert_eq!(fast_res.detector_beams.len(), gen_res.detector_beams.len());

        let fast_map = cell_map(&fast_res.detector_beams, (OUT_FROM, OUT_TO), (-3.0, 3.0), 10, 2);
        let gen_map = cell_map(&gen_res.detector_beams, (OUT_FROM, OUT_TO), (-3.0, 3.0), 10, 2);
        for (a, b) in fast_map.iter().zip(&gen_map) {
            assert!((a - b).abs() < 1e-12, "cell map mismatch: {a} vs {b}");
        }

        // Re-weightable PathSignature test: reconstruct each DetectorBeam's power
        // from its exponent vector + area_factor + observed per-EventKey weights.
        for db in &fast_res.detector_beams {
            let rebuilt = db
                .signature
                .evaluate_power(launch.power, |key| {
                    fast_res.observed_weight(key).expect("every event key was observed")
                })
                .expect("unmerged signature must be reweightable");
            assert!(
                (rebuilt - db.power).abs() < 1e-12,
                "signature re-weighting mismatch: {rebuilt} vs {} (sig: {:?})",
                db.power,
                db.signature
            );
        }

        // Ray-grid convergence on the same plate.
        let ray_cfg = TraceConfig::deterministic().with_energy_cutoff(1e-12);
        let ray_tracer = Tracer::new(&plate.scene, &ray_cfg);
        let mut prev_err = f64::INFINITY;
        for &n in &[4_usize, 16, 64] {
            let g = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
                .with_pupil(PupilGrid::square(0.6, 1.0, n, 4)?)?;
            let srays = g.rays()?;
            let rays: Vec<Ray> = srays.iter().map(|r| r.ray).collect();
            let rres = ray_tracer.trace(&rays)?;
            let rl = sum_ledger(&rres);
            let err =
                (rl[1] - fast_res.delivered).abs() + (rl[3] - fast_res.edge).abs() + (rl[5] - fast_res.escaped).abs();
            if n == 64 {
                assert!(err < prev_err, "error should decrease: {err} vs {prev_err}");
                assert!(err < 0.03, "dense ray error {err}");
            }
            prev_err = err;
        }
    }
    Ok(())
}

#[test]
fn polarized_beam_matches_polarized_ray_tracer_stokes_to_1e_9() -> TestResult {
    // Detector beams report Stokes in their incidence basis. Compare with
    // the same readout on the ray hits.
    let incidence_total = |results: &[PolarizedTraceResult]| {
        let mut total = Stokes::default();
        for stokes in results
            .iter()
            .flat_map(|r| &r.trace.detector_hits)
            .filter_map(|hit| hit.stokes)
        {
            total.add(&stokes);
        }
        total
    };
    // 1. Single Fresnel split at 30° (as in tests/polarized.rs).
    let mut scene = Scene::new();
    let face = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive { branching: true }))
        .with_coating(Arc::new(FresnelCoating))
        .with_aperture(Aperture::rectangular(20.0, 20.0))
        .with_frame(Frame::translation(Vec3::zeros())?);
    scene.push(SceneSurface::new(face, air(), n_glass(1.5)));
    let det_surf = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 3.0))?)
        .with_aperture(Aperture::rectangular(20.0, 20.0));
    let det = scene.push(SceneSurface::new(det_surf, air(), air()).detector());

    let theta = 30.0_f64.to_radians();
    let dir = Vec3::new(theta.sin(), 0.0, theta.cos());
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -1.0), dir, vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.5, 0.5, 4, 4)?)?;
    let rays: Vec<Ray> = source.rays()?.iter().map(|r| r.ray).collect();

    let ray_cfg = TraceConfig::deterministic();
    let ray_tracer = Tracer::new(&scene, &ray_cfg);
    let beam_cfg = m1_config().with_eyebox(det).with_polarized(true);
    let beam_tracer = BeamTracer::new(&scene, &beam_cfg)?;

    for state in &JonesVector::orthogonal_pair() {
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?.with_jones(*state);
        let bres = beam_tracer.trace_field(&launch)?;
        assert!(bres.closes(1e-12), "polarized ledger: {bres:?}");
        let b_stokes = bres.stokes_total().ok_or("beam stokes total")?;

        let rres = ray_tracer.trace_polarized(&rays, state)?;
        let r_stokes = incidence_total(&rres);
        let scale = r_stokes.s0.max(1e-12);
        assert!((b_stokes.s0 - r_stokes.s0).abs() / scale < 1e-9);
        assert!((b_stokes.s1 - r_stokes.s1).abs() / scale < 1e-9);
        assert!((b_stokes.s2 - r_stokes.s2).abs() / scale < 1e-9);
        assert!((b_stokes.s3 - r_stokes.s3).abs() / scale < 1e-9);
    }

    // 2. Polarized expansion plate (as in tests/polarized.rs).
    let (plate, eye_id) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let plate_source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.1, 0.1, 4, 4)?)?;
    let plate_rays: Vec<Ray> = plate_source.rays()?.iter().map(|r| r.ray).collect();
    let plate_ray_tracer = Tracer::new(&plate.scene, &ray_cfg);
    let plate_beam_cfg = m1_config().with_eyebox(eye_id).with_polarized(true);
    let plate_beam_tracer = BeamTracer::new(&plate.scene, &plate_beam_cfg)?;

    for state in &JonesVector::orthogonal_pair() {
        let launch = BeamLaunch::from_source_grid(&plate_source, 0, 0)?.with_jones(*state);
        let bres = plate_beam_tracer.trace_field(&launch)?;
        assert!(bres.closes(1e-12));
        let b_stokes = bres.stokes_total().ok_or("plate beam stokes")?;

        let rres = plate_ray_tracer.trace_polarized(&plate_rays, state)?;
        let r_stokes = incidence_total(&rres);
        let scale = r_stokes.s0.max(1e-12);
        assert!(
            (b_stokes.s0 - r_stokes.s0).abs() / scale < 1e-9,
            "s0: {} vs {}",
            b_stokes.s0,
            r_stokes.s0
        );
        assert!(
            (b_stokes.s1 - r_stokes.s1).abs() / scale < 1e-9,
            "s1: {} vs {}",
            b_stokes.s1,
            r_stokes.s1
        );
        assert!(
            (b_stokes.s2 - r_stokes.s2).abs() / scale < 1e-9,
            "s2: {} vs {}",
            b_stokes.s2,
            r_stokes.s2
        );
        assert!(
            (b_stokes.s3 - r_stokes.s3).abs() / scale < 1e-9,
            "s3: {} vs {}",
            b_stokes.s3,
            r_stokes.s3
        );
    }
    Ok(())
}

#[test]
fn facet_array_roulette_agrees_within_95_percent_ci() -> TestResult {
    let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
    let beam_cfg = m1_config()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-9)
        .with_max_depth(256)
        .with_max_interactions(500_000);
    let beam_tracer = BeamTracer::new(&fix.scene, &beam_cfg)?;
    let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
    let bres = beam_tracer.trace_field(&launch)?;
    assert!(bres.closes(1e-12));
    let beam_eff = bres.delivered;

    // Continuous stochastic source matching the exact rectangular launch aperture
    // on the coupling face: y in [-1, 1], z in [0.30, 1.20], backoff 0.5 mm.
    let source = StochasticSource::new(Vec3::new(-fix.half_width, 0.0, 0.75), fix.input_dir, LAMBDA_NM)?
        .with_pupil_axes(Vec3::y(), Vec3::z())?
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 1.0,
            half_y_mm: 0.45,
        })?
        .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
        .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
        .with_backoff(0.5)?
        .with_sequence(Sequence::Sobol);

    let eye = Eyebox::new(fix.eye, 1, 1, (-fix.half_width, fix.half_width), fix.extent_y, 1, 1)?;
    let roulette_cfg = TraceConfig::roulette(42)
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-6)
        .with_max_depth(256);
    let tracer = Tracer::new(&fix.scene, &roulette_cfg);

    let batches = 16;
    let batch_rays = 256;
    let sampled = tracer.trace_sampled_positions(&source, &[eye], batch_rays, batches)?;
    let pos = &sampled[0];
    let mean = pos.efficiency;
    let se = pos.error[0];
    let ci95 = 1.96 * se;
    assert!(
        (mean - beam_eff).abs() <= ci95.max(1e-4),
        "roulette efficiency {mean:.6} ± {ci95:.6} (95% CI) vs beam {beam_eff:.6}"
    );
    Ok(())
}

/// Builds a 2-D pupil-expansion grating plate: in-coupler on bottom, 45° fold
/// grating on top, out-coupler on top, and parallel detector above.
fn plate_2d_expansion() -> core::result::Result<(taffeta_waveguide::Plate, usize), Box<dyn std::error::Error>> {
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 1.0).decentered(-8.0, -8.0),
        PERIOD_MM,
        0.0,
        vec![(1, 1.0)],
    )?;
    // Fold grating with grating vector at 135° (turns +x guided wave to +y).
    let fold_period = PERIOD_MM / core::f64::consts::SQRT_2;
    let fold = GratingSpec::with_table(
        Aperture::rectangular(6.0, 2.0).decentered(0.0, -8.0),
        fold_period,
        135.0_f64.to_radians(),
        vec![(1, 0.25)],
    )?;
    // Out-coupler along y (grating vector at 90°).
    let out_coupler = GratingSpec::with_table(
        Aperture::rectangular(6.0, 6.0).decentered(0.0, 2.0),
        PERIOD_MM,
        90.0_f64.to_radians(),
        vec![(-1, 0.20)],
    )?;
    let mut plate = SlabBuilder::new(n_glass(N_PLATE), air(), THICKNESS)?
        .size(12.0, 12.0)?
        .region(taffeta_waveguide::Face::Bottom, in_coupler)
        .region(taffeta_waveguide::Face::Top, fold)
        .region(taffeta_waveguide::Face::Top, out_coupler)
        .walls(EdgeWalls::absorbing())
        .build()?;
    let det = plate.scene.push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::translation(Vec3::new(0.0, 0.0, DETECTOR_Z))?)
                .with_aperture(Aperture::rectangular(12.0, 12.0)),
            air(),
            air(),
        )
        .detector()
        .named("eye_2d"),
    );
    Ok((plate, det))
}

#[test]
#[ignore = "release validation & timing tables; run with --release --ignored --nocapture --test-threads=1"]
fn m1_validation_and_speed_tables() -> TestResult {
    println!("=== 1. RAY-GRID CONVERGENCE TABLES ===");

    // Case A: Partial-mirror cascade
    {
        let (scene, det) = partial_mirror_scene()?;
        let bcfg = m1_config().with_eyebox(det).with_energy_cutoff(1e-12);
        let btracer = BeamTracer::new(&scene, &bcfg)?;
        let rcfg = TraceConfig::deterministic().with_energy_cutoff(1e-12);
        let rtracer = Tracer::new(&scene, &rcfg);
        let s0 = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.6, 4.0, 4, 4)?)?;
        let bres = btracer.trace_field(&BeamLaunch::from_source_grid(&s0, 0, 0)?)?;
        let bmap = cell_map(&bres.detector_beams, (-20.0, 0.0), (-5.0, 5.0), 10, 4);
        println!(
            "\n[Partial-mirror cascade] beam: del={:.9} abs={:.9} edge={:.9} esc={:.9} imbal={:.2e}",
            bres.delivered,
            bres.absorbed,
            bres.edge,
            bres.escaped,
            bres.imbalance().abs()
        );
        for &n in &[4_usize, 8, 16, 32, 64] {
            let s = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
                .with_pupil(PupilGrid::square(1.6, 4.0, n, n)?)?;
            let sr = s.rays()?;
            let rays: Vec<Ray> = sr.iter().map(|r| r.ray).collect();
            let rr = rtracer.trace(&rays)?;
            let rl = sum_ledger(&rr);
            let mut eye = Eyebox::new(det, 10, 4, (-20.0, 0.0), (-5.0, 5.0), 1, 1)?.with_sub_bin(SubBin::CloudInCell);
            eye.accumulate_batch(&scene, &sr, &rr)?;
            let rms = MapError::of(eye.map(0, 0)?, &bmap).rms;
            println!(
                "  grid {:>2}x{:<2} ({:>4} rays): |Δdel|={:.3e} |Δesc|={:.3e} cell_RMS={:.3e}",
                n,
                n,
                rays.len(),
                (rl[1] - bres.delivered).abs(),
                (rl[5] - bres.escaped).abs(),
                rms
            );
        }
    }

    // Case B: 40-mirror cascade
    {
        let (scene, det) = cascade_40_scene()?;
        let bcfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let btracer = BeamTracer::new(&scene, &bcfg)?;
        let rcfg = TraceConfig::deterministic()
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let rtracer = Tracer::new(&scene, &rcfg);
        let s0 = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.8, 3.5, 4, 4)?)?;
        let bres = btracer.trace_field(&BeamLaunch::from_source_grid(&s0, 0, 0)?)?;
        let bmap = cell_map(&bres.detector_beams, (-4.0, 4.0), (-4.0, 4.0), 8, 4);
        println!(
            "\n[40-mirror cascade] beam: del={:.9} edge={:.9} esc={:.9} imbal={:.2e}",
            bres.delivered,
            bres.edge,
            bres.escaped,
            bres.imbalance().abs()
        );
        for &n in &[4_usize, 8, 16, 32, 64] {
            let s = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
                .with_pupil(PupilGrid::square(1.8, 3.5, n, n)?)?;
            let sr = s.rays()?;
            let rays: Vec<Ray> = sr.iter().map(|r| r.ray).collect();
            let rr = rtracer.trace(&rays)?;
            let rl = sum_ledger(&rr);
            let mut eye = Eyebox::new(det, 8, 4, (-4.0, 4.0), (-4.0, 4.0), 1, 1)?.with_sub_bin(SubBin::CloudInCell);
            eye.accumulate_batch(&scene, &sr, &rr)?;
            let rms = MapError::of(eye.map(0, 0)?, &bmap).rms;
            println!(
                "  grid {:>2}x{:<2} ({:>4} rays): |Δdel|={:.3e} |Δedge|={:.3e} cell_RMS={:.3e}",
                n,
                n,
                rays.len(),
                (rl[1] - bres.delivered).abs(),
                (rl[3] - bres.edge).abs(),
                rms
            );
        }
    }

    // Case C: 8-facet reflective array
    {
        let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
        let bcfg = m1_config()
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-7)
            .with_max_depth(256)
            .with_max_interactions(500_000);
        let btracer = BeamTracer::new(&fix.scene, &bcfg)?;
        let rcfg = TraceConfig::deterministic()
            .with_energy_cutoff(1e-7)
            .with_max_depth(256);
        let rtracer = Tracer::new(&fix.scene, &rcfg);
        let (launch, _) = facet_launch_and_rays(&fix, 4, 4)?;
        let bres = btracer.trace_field(&launch)?;
        let bmap = cell_map(&bres.detector_beams, fix.extent_x, fix.extent_y, 8, 1);
        println!(
            "\n[8-facet array] beam: del={:.9} abs={:.9} edge={:.9} esc={:.9} cut={:.3e} imbal={:.2e}",
            bres.delivered,
            bres.absorbed,
            bres.edge,
            bres.escaped,
            bres.cutoff,
            bres.imbalance().abs()
        );
        for &n in &[4_usize, 8, 16, 64] {
            let (_, rays) = facet_launch_and_rays(&fix, n, n)?;
            let rr = rtracer.trace(&rays)?;
            let rl = sum_ledger(&rr);
            let mut eye =
                Eyebox::new(fix.eye, 8, 1, fix.extent_x, fix.extent_y, 1, 1)?.with_sub_bin(SubBin::CloudInCell);
            for r in &rr {
                eye.accumulate(&fix.scene, r, 0, 0)?;
            }
            let rms = MapError::of(eye.map(0, 0)?, &bmap).rms;
            println!(
                "  grid {:>2}x{:<2} ({:>4} rays): |Δdel|={:.3e} |Δedge|={:.3e} cell_RMS={:.3e}",
                n,
                n,
                rays.len(),
                (rl[1] - bres.delivered).abs(),
                (rl[3] - bres.edge).abs(),
                rms
            );
        }
    }

    // Case D: 1-D pupil-expansion grating plate
    {
        let (plate, det) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
        let bcfg = m1_config().with_eyebox(det).with_energy_cutoff(1e-12);
        let btracer = BeamTracer::new(&plate.scene, &bcfg)?;
        let rcfg = TraceConfig::deterministic().with_energy_cutoff(1e-12);
        let rtracer = Tracer::new(&plate.scene, &rcfg);
        let s0 = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.6, 1.0, 4, 4)?)?;
        let bres = btracer.trace_field(&BeamLaunch::from_source_grid(&s0, 0, 0)?)?;
        let bmap = cell_map(&bres.detector_beams, (OUT_FROM, OUT_TO), (-3.0, 3.0), 10, 2);
        println!(
            "\n[1-D expansion plate] beam: del={:.9} edge={:.9} esc={:.9} imbal={:.2e}",
            bres.delivered,
            bres.edge,
            bres.escaped,
            bres.imbalance().abs()
        );
        for &n in &[4_usize, 8, 16, 32, 64] {
            let s = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
                .with_pupil(PupilGrid::square(0.6, 1.0, n, n)?)?;
            let sr = s.rays()?;
            let rays: Vec<Ray> = sr.iter().map(|r| r.ray).collect();
            let rr = rtracer.trace(&rays)?;
            let rl = sum_ledger(&rr);
            let mut eye =
                Eyebox::new(det, 10, 2, (OUT_FROM, OUT_TO), (-3.0, 3.0), 1, 1)?.with_sub_bin(SubBin::CloudInCell);
            eye.accumulate_batch(&plate.scene, &sr, &rr)?;
            let rms = MapError::of(eye.map(0, 0)?, &bmap).rms;
            println!(
                "  grid {:>2}x{:<2} ({:>4} rays): |Δdel|={:.3e} |Δedge|={:.3e} cell_RMS={:.3e}",
                n,
                n,
                rays.len(),
                (rl[1] - bres.delivered).abs(),
                (rl[3] - bres.edge).abs(),
                rms
            );
        }
    }

    println!("\n=== 2. 10^6-RAY ROULETTE CI ON 8-FACET ARRAY ===");
    {
        let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
        let bcfg = m1_config()
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-9)
            .with_max_depth(256)
            .with_max_interactions(500_000);
        let btracer = BeamTracer::new(&fix.scene, &bcfg)?;
        let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
        let bres = btracer.trace_field(&launch)?;
        let source = StochasticSource::new(Vec3::new(-fix.half_width, 0.0, 0.75), fix.input_dir, LAMBDA_NM)?
            .with_pupil_axes(Vec3::y(), Vec3::z())?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.0,
                half_y_mm: 0.45,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_backoff(0.5)?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(fix.eye, 1, 1, (-fix.half_width, fix.half_width), fix.extent_y, 1, 1)?;
        let rcfg = TraceConfig::roulette(101)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-6)
            .with_max_depth(256);
        let rtracer = Tracer::new(&fix.scene, &rcfg);
        // 16 batches * 65536 rays = 1,048,576 rays.
        let t0 = Instant::now();
        let sampled = rtracer.trace_sampled_positions(&source, &[eye], 65_536, 16)?;
        let dt = t0.elapsed().as_secs_f64();
        let pos = &sampled[0];
        let ci95 = 1.96 * pos.error[0];
        let diff = (pos.efficiency - bres.delivered).abs();
        println!(
            "  1,048,576 rays in {dt:.3} s: roulette={:.7} ± {:.7} (95% CI), beam={:.7}, |diff|={:.3e} ({:.2}σ)",
            pos.efficiency,
            ci95,
            bres.delivered,
            diff,
            diff / pos.error[0].max(1e-15)
        );
        assert!(diff <= ci95, "10^6-ray roulette must agree within 95% CI");
    }

    println!("\n=== 3. SPEED COMPARISON: BEAM vs ROULETTE (< 0.1% REL SE ON EFFICIENCY) ===");

    // Speed 1: 8-facet array
    {
        let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
        let bcfg = m1_config()
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-6)
            .with_max_depth(256)
            .with_max_interactions(500_000);
        let btracer = BeamTracer::new(&fix.scene, &bcfg)?;
        let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
        let t0 = Instant::now();
        let bres = btracer.trace_field(&launch)?;
        let bmap = cell_map(&bres.detector_beams, fix.extent_x, fix.extent_y, 8, 1);
        let bu = Uniformity::of(&bmap, 8, 1);
        let b_ms = t0.elapsed().as_secs_f64() * 1e3;

        let source = StochasticSource::new(Vec3::new(-fix.half_width, 0.0, 0.75), fix.input_dir, LAMBDA_NM)?
            .with_pupil_axes(Vec3::y(), Vec3::z())?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.0,
                half_y_mm: 0.45,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_backoff(0.5)?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(fix.eye, 1, 1, (-fix.half_width, fix.half_width), fix.extent_y, 1, 1)?;
        let rcfg = TraceConfig::roulette(7)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-6)
            .with_max_depth(256);
        let rtracer = Tracer::new(&fix.scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t1 = Instant::now();
        let rres = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t1.elapsed().as_secs_f64() * 1e3;
        println!(
            "  [8-facet array] beam: {b_ms:.2} ms (traced={}, split={}, culled={}, det={}, min/max={:.4}) | roulette (<0.1%): {r_ms:.2} ms ({} rays, rms={:.4}%) | speedup={:.1}x",
            bres.beams_traced,
            bres.beams_split,
            bres.beams_culled,
            bres.detector_beams.len(),
            bu.min_over_max,
            rres.rays,
            rres.rms * 100.0,
            r_ms / b_ms
        );
    }

    // Speed 2: 40-facet array (cutoff 1e-4, matching facet_array.rs design cutoff)
    {
        let fix = facet_array_fixture(40, 32.0, -24.0, 20.0, 50.0)?;
        let bcfg = m1_config()
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-4)
            .with_max_depth(256)
            .with_max_interactions(500_000);
        let btracer = BeamTracer::new(&fix.scene, &bcfg)?;
        let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
        let t0 = Instant::now();
        let bres = btracer.trace_field(&launch)?;
        let bmap = cell_map(&bres.detector_beams, fix.extent_x, fix.extent_y, 8, 1);
        let bu = Uniformity::of(&bmap, 8, 1);
        let b_ms = t0.elapsed().as_secs_f64() * 1e3;

        let source = StochasticSource::new(Vec3::new(-fix.half_width, 0.0, 0.75), fix.input_dir, LAMBDA_NM)?
            .with_pupil_axes(Vec3::y(), Vec3::z())?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.0,
                half_y_mm: 0.45,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_backoff(0.5)?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(fix.eye, 1, 1, (-fix.half_width, fix.half_width), fix.extent_y, 1, 1)?;
        let rcfg = TraceConfig::roulette(7)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-4)
            .with_max_depth(256);
        let rtracer = Tracer::new(&fix.scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t1 = Instant::now();
        let rres = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t1.elapsed().as_secs_f64() * 1e3;
        println!(
            "  [40-facet array, cut 1e-4] beam: {b_ms:.2} ms (traced={}, split={}, culled={}, det={}, cut_E={:.4}, min/max={:.4}) | roulette (<0.1%): {r_ms:.2} ms ({} rays, rms={:.4}%) | speedup={:.1}x",
            bres.beams_traced,
            bres.beams_split,
            bres.beams_culled,
            bres.detector_beams.len(),
            bres.cutoff,
            bu.min_over_max,
            rres.rays,
            rres.rms * 100.0,
            r_ms / b_ms
        );
    }

    // Speed 3: 1-D expansion plate (slab fast path vs general 3-D path vs roulette)
    {
        let (plate, det) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
        let s = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.6, 1.0, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&s, 0, 0)?;

        let fast_cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_slab_fast_path(true);
        let gen_cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_slab_fast_path(false);
        let fast_tracer = BeamTracer::new(&plate.scene, &fast_cfg)?;
        let gen_tracer = BeamTracer::new(&plate.scene, &gen_cfg)?;

        let iters = 200;
        let t0 = Instant::now();
        let mut last_fast = None;
        for _ in 0..iters {
            let r = fast_tracer.trace_field(&launch)?;
            let m = cell_map(&r.detector_beams, (OUT_FROM, OUT_TO), (-3.0, 3.0), 10, 2);
            let _ = Uniformity::of(&m, 10, 2);
            last_fast = Some(r);
        }
        let fast_ms = t0.elapsed().as_secs_f64() * 1e3 / f64::from(iters);

        let t1 = Instant::now();
        for _ in 0..iters {
            let r = gen_tracer.trace_field(&launch)?;
            let m = cell_map(&r.detector_beams, (OUT_FROM, OUT_TO), (-3.0, 3.0), 10, 2);
            let _ = Uniformity::of(&m, 10, 2);
        }
        let gen_ms = t1.elapsed().as_secs_f64() * 1e3 / f64::from(iters);

        let bres = last_fast.unwrap();
        println!(
            "  [1-D expansion plate] slab-fast: {fast_ms:.4} ms | general-3d: {gen_ms:.4} ms (fast-path speedup {:.2}x) | traced={}, det={}",
            gen_ms / fast_ms,
            bres.beams_traced,
            bres.detector_beams.len()
        );
    }

    // Speed 4: 2-D expansion grating plate (slab fast path vs general 3-D vs roulette)
    {
        let (plate, det) = plate_2d_expansion()?;
        let s = SourceGrid::new(Vec3::new(-8.0, -8.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.8, 0.8, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&s, 0, 0)?;

        let fast_cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-6)
            .with_max_depth(128)
            .with_slab_fast_path(true);
        let gen_cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-6)
            .with_max_depth(128)
            .with_slab_fast_path(false);
        let fast_tracer = BeamTracer::new(&plate.scene, &fast_cfg)?;
        let gen_tracer = BeamTracer::new(&plate.scene, &gen_cfg)?;

        let t0 = Instant::now();
        let bres_fast = fast_tracer.trace_field(&launch)?;
        let bmap = cell_map(&bres_fast.detector_beams, (-6.0, 6.0), (-4.0, 8.0), 8, 8);
        let bu = Uniformity::of(&bmap, 8, 8);
        let fast_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t1 = Instant::now();
        let bres_gen = gen_tracer.trace_field(&launch)?;
        let gen_ms = t1.elapsed().as_secs_f64() * 1e3;
        assert!((bres_fast.delivered - bres_gen.delivered).abs() < 1e-12);
        assert!(bres_fast.closes(1e-12));

        let source = StochasticSource::new(Vec3::new(-8.0, -8.0, -5.0), Vec3::z(), LAMBDA_NM)?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 0.8,
                half_y_mm: 0.8,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(det, 1, 1, (-12.0, 12.0), (-12.0, 12.0), 1, 1)?;
        let rcfg = TraceConfig::roulette(17)
            .with_eyebox(det)
            .with_energy_cutoff(1e-6)
            .with_max_depth(128);
        let rtracer = Tracer::new(&plate.scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t2 = Instant::now();
        let rres = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t2.elapsed().as_secs_f64() * 1e3;

        println!(
            "  [2-D expansion plate] slab-fast: {fast_ms:.2} ms | general-3d: {gen_ms:.2} ms (fast-path {:.2}x) | traced={}, split={}, culled={}, det={}, del={:.4}, min/max={:.4} | roulette (<0.1%): {r_ms:.2} ms ({} rays, rms={:.4}%) | speedup={:.1}x",
            gen_ms / fast_ms,
            bres_fast.beams_traced,
            bres_fast.beams_split,
            bres_fast.beams_culled,
            bres_fast.detector_beams.len(),
            bres_fast.delivered,
            bu.min_over_max,
            rres.rays,
            rres.rms * 100.0,
            r_ms / fast_ms
        );
    }

    // Speed 5: 40-mirror cascade
    {
        let (scene, det) = cascade_40_scene()?;
        let bcfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let btracer = BeamTracer::new(&scene, &bcfg)?;
        let s = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.8, 3.5, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&s, 0, 0)?;

        let t0 = Instant::now();
        let bres = btracer.trace_field(&launch)?;
        let bmap = cell_map(&bres.detector_beams, (-4.0, 4.0), (-4.0, 4.0), 8, 4);
        let _ = Uniformity::of(&bmap, 8, 4);
        let b_ms = t0.elapsed().as_secs_f64() * 1e3;

        let source = StochasticSource::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), LAMBDA_NM)?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.8,
                half_y_mm: 3.5,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(det, 1, 1, (-20.0, 20.0), (-5.0, 5.0), 1, 1)?;
        let rcfg = TraceConfig::roulette(23)
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let rtracer = Tracer::new(&scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t1 = Instant::now();
        let rres = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t1.elapsed().as_secs_f64() * 1e3;
        println!(
            "  [40-mirror cascade] beam: {b_ms:.2} ms (traced={}, split={}, culled={}, det={}) | roulette (<0.1%): {r_ms:.2} ms ({} rays, rms={:.4}%) | speedup={:.1}x",
            bres.beams_traced,
            bres.beams_split,
            bres.beams_culled,
            bres.detector_beams.len(),
            rres.rays,
            rres.rms * 100.0,
            r_ms / b_ms
        );
    }

    Ok(())
}

/// Asserts that `merged` agrees with `unmerged` on ledger buckets, `cell_map`,
/// and `pupil_sweep` to `tol` relative, and that both ledgers close to `1e-12`.
#[allow(clippy::too_many_arguments)]
fn assert_merged_agrees(
    label: &str,
    policy: MergePolicy,
    unmerged: &BeamResult,
    merged: &BeamResult,
    extent_x: (f64, f64),
    extent_y: (f64, f64),
    nx: usize,
    ny: usize,
    pupil_radius: f64,
    tol: f64,
) {
    assert!(
        unmerged.closes(1e-12),
        "{label} unmerged imbalance: {:.3e}",
        unmerged.imbalance()
    );
    assert!(
        merged.closes(1e-12),
        "{label} ({policy:?}) merged imbalance: {:.3e}",
        merged.imbalance()
    );

    let scale = unmerged.input.max(1e-12);
    for (bucket, a, b) in [
        ("delivered", unmerged.delivered, merged.delivered),
        ("absorbed", unmerged.absorbed, merged.absorbed),
        ("edge", unmerged.edge, merged.edge),
        ("escaped", unmerged.escaped, merged.escaped),
    ] {
        let denom = a.abs().max(b.abs()).max(scale);
        let rel = (a - b).abs() / denom;
        assert!(
            rel <= tol,
            "{label} ({policy:?}) {bucket} mismatch: unmerged={a:.15} merged={b:.15} rel={rel:.3e}"
        );
    }

    let umap = cell_map(&unmerged.detector_beams, extent_x, extent_y, nx, ny);
    let mmap = cell_map(&merged.detector_beams, extent_x, extent_y, nx, ny);
    let map_scale = umap.iter().copied().fold(0.0_f64, f64::max).max(scale);
    for (idx, (&a, &b)) in umap.iter().zip(&mmap).enumerate() {
        let rel = (a - b).abs() / map_scale;
        assert!(
            rel <= tol,
            "{label} ({policy:?}) cell_map[{idx}] mismatch: unmerged={a:.15} merged={b:.15} rel={rel:.3e}"
        );
    }

    // 3x3 eyebox pupil sweep across the extent.
    let mut positions = Vec::with_capacity(9);
    for iy in 0..3 {
        #[allow(clippy::cast_precision_loss)]
        let fy = (iy as f64 + 0.5) / 3.0;
        let y = extent_y.0 + (extent_y.1 - extent_y.0) * fy;
        for ix in 0..3 {
            #[allow(clippy::cast_precision_loss)]
            let fx = (ix as f64 + 0.5) / 3.0;
            let x = extent_x.0 + (extent_x.1 - extent_x.0) * fx;
            positions.push((x, y));
        }
    }
    let usweep = pupil_sweep(&unmerged.detector_beams, &positions, pupil_radius);
    let msweep = pupil_sweep(&merged.detector_beams, &positions, pupil_radius);
    let sweep_scale = usweep.iter().copied().fold(0.0_f64, f64::max).max(scale);
    for (idx, (&a, &b)) in usweep.iter().zip(&msweep).enumerate() {
        let rel = (a - b).abs() / sweep_scale;
        assert!(
            rel <= tol,
            "{label} ({policy:?}) pupil_sweep[{idx}] mismatch: unmerged={a:.15} merged={b:.15} rel={rel:.3e}"
        );
    }

    // Verify non-signature-tracking policies mark every detector beam signature
    // as empty and non-reweightable.
    if !policy.tracks_signature() {
        for db in &merged.detector_beams {
            assert!(db.signature.exponents.is_empty());
            assert!(!db.signature.is_reweightable());
            assert!(db.signature.evaluate_power(merged.input, |_| 1.0).is_none());
        }
    }
}

#[test]
fn merge_policies_agree_with_unmerged_to_1e_10_on_all_scenes() -> TestResult {
    // Whole-arrangement cutoff (`piece_cutoff = false`) for Signature/Geometry,
    // and per-piece cutoff (`piece_cutoff = true`, matching None's per-beam rule)
    // for Auto{false} and Auto{true}.
    let cases: &[(MergePolicy, bool)] = &[
        (MergePolicy::Signature, false),
        (MergePolicy::Geometry, false),
        (MergePolicy::auto_signature(), true),
        (MergePolicy::auto_geometry(), true),
    ];

    // 1. 1-D expansion plate (absorbing rim).
    {
        let (plate, det) = support::expansion_plate_with_rim(table(vec![(-1, 0.3)]), EdgeWalls::absorbing())?;
        let source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.6, 1.0, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?;

        let ucfg = m1_config().with_eyebox(det).with_energy_cutoff(1e-12);
        let unmerged = BeamTracer::new(&plate.scene, &ucfg)?.trace_field(&launch)?;

        for &(policy, piece_cut) in cases {
            let mcfg = ucfg.clone().with_merge(policy).with_piece_cutoff(piece_cut);
            let merged = BeamTracer::new(&plate.scene, &mcfg)?.trace_field(&launch)?;
            assert_merged_agrees(
                "1-D expansion plate",
                policy,
                &unmerged,
                &merged,
                (OUT_FROM, OUT_TO),
                (-3.0, 3.0),
                10,
                2,
                1.0,
                1e-10,
            );
            if policy.tracks_signature() {
                for db in &merged.detector_beams {
                    let rebuilt = db
                        .signature
                        .evaluate_power(launch.power, |k| merged.observed_weight(k).expect("observed"))
                        .expect("signature-tracking policy must be reweightable");
                    assert!(
                        (rebuilt - db.power).abs() < 1e-12,
                        "1-D plate signature reweight mismatch ({policy:?}): {rebuilt} vs {}",
                        db.power
                    );
                }
            }
        }
    }

    // 2. Partial-mirror cascade.
    {
        let (scene, det) = partial_mirror_scene()?;
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.6, 4.0, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?;

        let ucfg = m1_config().with_eyebox(det).with_energy_cutoff(1e-12);
        let unmerged = BeamTracer::new(&scene, &ucfg)?.trace_field(&launch)?;

        for &(policy, piece_cut) in cases {
            let mcfg = ucfg.clone().with_merge(policy).with_piece_cutoff(piece_cut);
            let merged = BeamTracer::new(&scene, &mcfg)?.trace_field(&launch)?;
            assert_merged_agrees(
                "partial-mirror cascade",
                policy,
                &unmerged,
                &merged,
                (-20.0, 0.0),
                (-5.0, 5.0),
                10,
                4,
                2.0,
                1e-10,
            );
            if policy.tracks_signature() {
                for db in &merged.detector_beams {
                    let rebuilt = db
                        .signature
                        .evaluate_power(launch.power, |k| merged.observed_weight(k).expect("observed"))
                        .expect("signature-tracking policy must be reweightable");
                    assert!(
                        (rebuilt - db.power).abs() < 1e-12,
                        "partial-mirror signature reweight mismatch ({policy:?}): {rebuilt} vs {}",
                        db.power
                    );
                }
            }
        }
    }

    // 3. 40-mirror cascade.
    {
        let (scene, det) = cascade_40_scene()?;
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.8, 3.5, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?;

        let ucfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let unmerged = BeamTracer::new(&scene, &ucfg)?.trace_field(&launch)?;

        for &(policy, piece_cut) in cases {
            let mcfg = ucfg.clone().with_merge(policy).with_piece_cutoff(piece_cut);
            let merged = BeamTracer::new(&scene, &mcfg)?.trace_field(&launch)?;
            assert_merged_agrees(
                "40-mirror cascade",
                policy,
                &unmerged,
                &merged,
                (-4.0, 4.0),
                (-4.0, 4.0),
                8,
                4,
                1.5,
                1e-10,
            );
            if policy.tracks_signature() {
                for db in &merged.detector_beams {
                    let rebuilt = db
                        .signature
                        .evaluate_power(launch.power, |k| merged.observed_weight(k).expect("observed"))
                        .expect("signature-tracking policy must be reweightable");
                    assert!(
                        (rebuilt - db.power).abs() < 1e-12,
                        "40-mirror signature reweight mismatch ({policy:?}): {rebuilt} vs {}",
                        db.power
                    );
                }
            }
        }
    }

    // 4. 2-D-expansion grating plate.
    {
        let (plate, det) = plate_2d_expansion()?;
        let source = SourceGrid::new(Vec3::new(-8.0, -8.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.8, 0.8, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&source, 0, 0)?;

        let ucfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let unmerged = BeamTracer::new(&plate.scene, &ucfg)?.trace_field(&launch)?;

        for &(policy, piece_cut) in cases {
            let mcfg = ucfg.clone().with_merge(policy).with_piece_cutoff(piece_cut);
            let merged = BeamTracer::new(&plate.scene, &mcfg)?.trace_field(&launch)?;
            assert_merged_agrees(
                "2-D expansion plate",
                policy,
                &unmerged,
                &merged,
                (-6.0, 6.0),
                (-4.0, 8.0),
                8,
                8,
                1.5,
                1e-10,
            );
        }
    }

    // 5. 8-facet reflective array: use max_depth(256) so energy_cutoff (not
    //    depth truncation) governs culling; per-piece cutoff matches None's
    //    per-beam cutoff rule.
    {
        let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
        let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
        let ucfg = m1_config()
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-11)
            .with_max_depth(256)
            .with_max_interactions(500_000);
        let unmerged = BeamTracer::new(&fix.scene, &ucfg)?.trace_field(&launch)?;

        for &(policy, piece_cut) in cases {
            let mcfg = ucfg.clone().with_merge(policy).with_piece_cutoff(piece_cut);
            let merged = BeamTracer::new(&fix.scene, &mcfg)?.trace_field(&launch)?;
            // Per-piece cutoff matches None's per-beam cutoff rule; any small
            // residual from merged pieces surviving above cutoff is bounded by
            // `unmerged.cutoff` (which is ~1e-8 at 1e-11 cutoff on 8 facets).
            let tol = 1e-10_f64.max(10.0 * unmerged.cutoff);
            assert_merged_agrees(
                "8-facet array",
                policy,
                &unmerged,
                &merged,
                fix.extent_x,
                fix.extent_y,
                8,
                1,
                1.0,
                tol,
            );
            if policy.is_auto() && piece_cut {
                assert!(
                    merged.merged_pieces_popped <= unmerged.beams_traced,
                    "Auto ({policy:?}) produced {} pieces > {} unmerged beams",
                    merged.merged_pieces_popped,
                    unmerged.beams_traced
                );
            }
        }
    }

    Ok(())
}

#[test]
fn merged_polarized_stokes_agrees_with_unmerged_to_1e_9() -> TestResult {
    // 1. Polarized 1-D expansion plate.
    let (plate, eye_id) = support::expansion_plate(table(vec![(-1, 0.3)]))?;
    let plate_source = SourceGrid::new(Vec3::new(IN_X, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.1, 0.1, 4, 4)?)?;
    for state in &JonesVector::orthogonal_pair() {
        let launch = BeamLaunch::from_source_grid(&plate_source, 0, 0)?.with_jones(*state);
        let ucfg = m1_config().with_eyebox(eye_id).with_polarized(true);
        let unmerged = BeamTracer::new(&plate.scene, &ucfg)?.trace_field(&launch)?;
        let u_stokes = unmerged.stokes_total().ok_or("unmerged plate stokes")?;

        for policy in [
            MergePolicy::Signature,
            MergePolicy::Geometry,
            MergePolicy::auto_signature(),
            MergePolicy::auto_geometry(),
        ] {
            let mcfg = ucfg.clone().with_merge(policy).with_piece_cutoff(policy.is_auto());
            let merged = BeamTracer::new(&plate.scene, &mcfg)?.trace_field(&launch)?;
            assert!(merged.closes(1e-12));
            for db in &merged.detector_beams {
                assert!(db.field.is_none(), "merged polarized DetectorBeam::field must be None");
            }
            let m_stokes = merged.stokes_total().ok_or("merged plate stokes")?;
            let scale = u_stokes.s0.max(1e-12);
            assert!((m_stokes.s0 - u_stokes.s0).abs() / scale < 1e-9);
            assert!((m_stokes.s1 - u_stokes.s1).abs() / scale < 1e-9);
            assert!((m_stokes.s2 - u_stokes.s2).abs() / scale < 1e-9);
            assert!((m_stokes.s3 - u_stokes.s3).abs() / scale < 1e-9);
        }
    }

    // 2. Polarized reflective facet array with NavetteCoating thin films.
    // Test linear_45 and circular_right so all four Stokes components (s0..s3)
    // are non-zero and checked to 1e-9 relative.
    let fix = facet_array_fixture(4, 7.0, -4.0, 40.0, 90.0)?;
    let (base_launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
    for state in [JonesVector::linear_45(), JonesVector::circular_right()] {
        let launch = base_launch.clone().with_jones(state);
        let ucfg = m1_config()
            .with_eyebox(fix.eye)
            .with_polarized(true)
            .with_energy_cutoff(1e-13)
            .with_max_depth(40)
            .with_max_interactions(500_000);
        let unmerged = BeamTracer::new(&fix.scene, &ucfg)?.trace_field(&launch)?;
        let u_stokes = unmerged.stokes_total().ok_or("unmerged facet stokes")?;

        for policy in [
            MergePolicy::Signature,
            MergePolicy::Geometry,
            MergePolicy::auto_signature(),
            MergePolicy::auto_geometry(),
        ] {
            let mcfg = ucfg.clone().with_merge(policy).with_piece_cutoff(policy.is_auto());
            let merged = BeamTracer::new(&fix.scene, &mcfg)?.trace_field(&launch)?;
            assert!(
                merged.closes(1e-12),
                "merged polarized facet ledger: {}",
                merged.imbalance()
            );
            for db in &merged.detector_beams {
                assert!(db.field.is_none(), "merged polarized DetectorBeam::field must be None");
            }
            let m_stokes = merged.stokes_total().ok_or("merged facet stokes")?;
            let scale = u_stokes.s0.max(1e-12);
            assert!(
                (m_stokes.s0 - u_stokes.s0).abs() / scale < 1e-9,
                "{policy:?} s0: {} vs {}",
                m_stokes.s0,
                u_stokes.s0
            );
            assert!(
                (m_stokes.s1 - u_stokes.s1).abs() / scale < 1e-9,
                "{policy:?} s1: {} vs {}",
                m_stokes.s1,
                u_stokes.s1
            );
            assert!(
                (m_stokes.s2 - u_stokes.s2).abs() / scale < 1e-9,
                "{policy:?} s2: {} vs {}",
                m_stokes.s2,
                u_stokes.s2
            );
            assert!(
                (m_stokes.s3 - u_stokes.s3).abs() / scale < 1e-9,
                "{policy:?} s3: {} vs {}",
                m_stokes.s3,
                u_stokes.s3
            );
        }
    }

    Ok(())
}

#[test]
#[ignore = "M1b release merge benchmark & depth table; run with --release --ignored --nocapture --test-threads=1"]
fn m1b_merge_bench_and_profile() -> TestResult {
    fn median3(mut f: impl FnMut() -> (f64, BeamResult)) -> (f64, [f64; 3], BeamResult) {
        let mut times = [0.0_f64; 3];
        let mut last = None;
        for t in &mut times {
            let (ms, res) = f();
            *t = ms;
            last = Some(res);
        }
        let mut sorted = times;
        sorted.sort_by(f64::total_cmp);
        (sorted[1], times, last.unwrap())
    }

    println!("=== M1b MERGE BENCHMARK (release, median of 3) ===");
    println!(
        "{:<24} | {:>8} | {:>7} | {:>7} | {:>7} | {:>8} | {:>8} | {:>8} | {:>8} | {:>8} | {:>6} | {:>6} | {:>6}",
        "Scene",
        "Unmerged",
        "SigPcs",
        "GeomPcs",
        "AutoPcs",
        "None(ms)",
        "Sig(ms)",
        "Geom(ms)",
        "Auto(ms)",
        "Roul(ms)",
        "Exact",
        "AccOv",
        "RejOv"
    );

    // Helper to run one scene across None / Signature / Geometry / Auto (with piece_cutoff) + roulette.
    #[allow(clippy::too_many_arguments)]
    fn bench_scene(
        name: &str,
        scene: &Scene,
        launch: &BeamLaunch,
        base_cfg: &BeamConfig,
        roulette_ms: f64,
        iters: u32,
        print_depth: bool,
    ) -> TestResult {
        let cfg_none = base_cfg.clone().with_merge(MergePolicy::None);
        let cfg_sig = base_cfg.clone().with_merge(MergePolicy::Signature);
        let cfg_geom = base_cfg.clone().with_merge(MergePolicy::Geometry);
        let cfg_auto = base_cfg
            .clone()
            .with_merge(MergePolicy::auto_geometry())
            .with_piece_cutoff(true);
        let t_none = BeamTracer::new(scene, &cfg_none)?;
        let t_sig = BeamTracer::new(scene, &cfg_sig)?;
        let t_geom = BeamTracer::new(scene, &cfg_geom)?;
        let t_auto = BeamTracer::new(scene, &cfg_auto)?;

        let run_batch = |tracer: &BeamTracer<'_>| -> (f64, BeamResult) {
            let t0 = Instant::now();
            let mut last = None;
            for _ in 0..iters {
                last = Some(tracer.trace_field(launch).unwrap());
            }
            (t0.elapsed().as_secs_f64() * 1e3 / f64::from(iters), last.unwrap())
        };

        let (ms_none, r_none_all, res_none) = median3(|| run_batch(&t_none));
        let (ms_sig, _, res_sig) = median3(|| run_batch(&t_sig));
        let (ms_geom, _, res_geom) = median3(|| run_batch(&t_geom));
        let (ms_auto, r_auto_all, res_auto) = median3(|| run_batch(&t_auto));

        let auto_vs_none = ms_auto / ms_none;
        let auto_speedup = if roulette_ms > 0.0 { roulette_ms / ms_auto } else { 0.0 };
        println!(
            "{:<24} | {:>8} | {:>7} | {:>7} | {:>7} | {:>8.3} | {:>8.3} | {:>8.3} | {:>8.3} | {:>8.2} | {:>6} | {:>6} | {:>6}",
            name,
            res_none.beams_traced,
            res_sig.merged_pieces_popped,
            res_geom.merged_pieces_popped,
            res_auto.merged_pieces_popped,
            ms_none,
            ms_sig,
            ms_geom,
            ms_auto,
            roulette_ms,
            res_auto.exact_coincidence_merges,
            res_auto.overlays_accepted,
            res_auto.overlays_rejected
        );
        println!(
            "  auto/none={:.2}x auto/geom={:.2}x auto/roul={:.1}x | ranges: none={:.3}..{:.3} auto={:.3}..{:.3} | peak(g={}, a={}) unsav(g={}, a={}) | profile(auto ms): ov={:.2} vis={:.2} hits={:.2} | del(none={:.6}, auto={:.6}) imbal(a={:.2e})",
            auto_vs_none,
            ms_auto / ms_geom,
            auto_speedup,
            r_none_all.iter().copied().fold(f64::INFINITY, f64::min),
            r_none_all.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            r_auto_all.iter().copied().fold(f64::INFINITY, f64::min),
            r_auto_all.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            res_geom.peak_pending_arrangement,
            res_auto.peak_pending_arrangement,
            res_geom.union_pieces_saved,
            res_auto.union_pieces_saved,
            res_auto.overlay_ns as f64 * 1e-6,
            res_auto.visibility_ns as f64 * 1e-6,
            res_auto.interact_ns as f64 * 1e-6,
            res_none.delivered,
            res_auto.delivered,
            res_auto.imbalance().abs()
        );
        if print_depth {
            println!("  [pieces_by_depth (Auto)]: {:?}", res_auto.pieces_by_depth);
        }
        Ok(())
    }

    // 1. 2-D expansion grating plate
    {
        let (plate, det) = plate_2d_expansion()?;
        let s = SourceGrid::new(Vec3::new(-8.0, -8.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.8, 0.8, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&s, 0, 0)?;
        let cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-6)
            .with_max_depth(128);
        let source = StochasticSource::new(Vec3::new(-8.0, -8.0, -5.0), Vec3::z(), LAMBDA_NM)?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 0.8,
                half_y_mm: 0.8,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(det, 1, 1, (-12.0, 12.0), (-12.0, 12.0), 1, 1)?;
        let rcfg = TraceConfig::roulette(17)
            .with_eyebox(det)
            .with_energy_cutoff(1e-6)
            .with_max_depth(128);
        let rtracer = Tracer::new(&plate.scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t0 = Instant::now();
        let _ = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t0.elapsed().as_secs_f64() * 1e3;
        bench_scene("2-D expansion plate", &plate.scene, &launch, &cfg, r_ms, 20, false)?;
    }

    // 2. Partial-mirror cascade (batch 100 iters per sample so sub-50µs noise averages out).
    {
        let (scene, det) = partial_mirror_scene()?;
        let s = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.6, 4.0, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&s, 0, 0)?;
        let cfg = m1_config().with_eyebox(det).with_energy_cutoff(1e-12);
        bench_scene("Partial-mirror cascade", &scene, &launch, &cfg, 0.0, 200, false)?;
    }

    // 3. 40-mirror cascade
    {
        let (scene, det) = cascade_40_scene()?;
        let s = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(1.8, 3.5, 4, 4)?)?;
        let launch = BeamLaunch::from_source_grid(&s, 0, 0)?;
        let cfg = m1_config()
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let source = StochasticSource::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), LAMBDA_NM)?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.8,
                half_y_mm: 3.5,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(det, 1, 1, (-20.0, 20.0), (-5.0, 5.0), 1, 1)?;
        let rcfg = TraceConfig::roulette(23)
            .with_eyebox(det)
            .with_energy_cutoff(1e-12)
            .with_max_depth(128);
        let rtracer = Tracer::new(&scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t0 = Instant::now();
        let _ = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t0.elapsed().as_secs_f64() * 1e3;
        bench_scene("40-mirror cascade", &scene, &launch, &cfg, r_ms, 10, false)?;
    }

    // 4. 8-facet array
    {
        let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
        let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
        let cfg = m1_config()
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-6)
            .with_max_depth(256)
            .with_max_interactions(500_000);
        let source = StochasticSource::new(Vec3::new(-fix.half_width, 0.0, 0.75), fix.input_dir, LAMBDA_NM)?
            .with_pupil_axes(Vec3::y(), Vec3::z())?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.0,
                half_y_mm: 0.45,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_backoff(0.5)?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(fix.eye, 1, 1, (-fix.half_width, fix.half_width), fix.extent_y, 1, 1)?;
        let rcfg = TraceConfig::roulette(7)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-6)
            .with_max_depth(256);
        let rtracer = Tracer::new(&fix.scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t0 = Instant::now();
        let _ = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t0.elapsed().as_secs_f64() * 1e3;
        bench_scene("8-facet array", &fix.scene, &launch, &cfg, r_ms, 1, false)?;
    }

    // 5. 40-facet array (cut 1e-4)
    {
        let fix = facet_array_fixture(40, 32.0, -24.0, 20.0, 50.0)?;
        let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
        let cfg = m1_config()
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-4)
            .with_max_depth(256)
            .with_max_interactions(500_000);
        let source = StochasticSource::new(Vec3::new(-fix.half_width, 0.0, 0.75), fix.input_dir, LAMBDA_NM)?
            .with_pupil_axes(Vec3::y(), Vec3::z())?
            .with_pupil(PupilDomain::Rectangle {
                half_x_mm: 1.0,
                half_y_mm: 0.45,
            })?
            .with_field(FieldDomain::Cone { half_angle_rad: 0.0 })?
            .with_wavelength(WavelengthDomain::Fixed(LAMBDA_NM))?
            .with_backoff(0.5)?
            .with_sequence(Sequence::Sobol);
        let eye = Eyebox::new(fix.eye, 1, 1, (-fix.half_width, fix.half_width), fix.extent_y, 1, 1)?;
        let rcfg = TraceConfig::roulette(7)
            .with_eyebox(fix.eye)
            .with_energy_cutoff(1e-4)
            .with_max_depth(256);
        let rtracer = Tracer::new(&fix.scene, &rcfg);
        let target = taffeta_waveguide::TargetError::sampled(0.001)
            .with_batch_rays(1024)
            .with_min_batches(8)
            .with_max_rays(2_000_000);
        let t0 = Instant::now();
        let _ = rtracer.trace_to_target_sampled(&source, &eye, &target)?;
        let r_ms = t0.elapsed().as_secs_f64() * 1e3;
        bench_scene("40-facet array (1e-4)", &fix.scene, &launch, &cfg, r_ms, 1, true)?;
    }

    Ok(())
}

#[test]
fn default_config_is_auto_geometry_with_piece_cutoff_and_agrees_with_m1() -> TestResult {
    let d = BeamConfig::default();
    assert_eq!(d.merge, MergePolicy::auto_geometry());
    assert!(d.piece_cutoff);
    let fix = facet_array_fixture(8, 9.0, -6.0, 40.0, 90.0)?;
    let (launch, _) = facet_launch_and_rays(&fix, 2, 2)?;
    let base = m1_config()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-11)
        .with_max_depth(256)
        .with_max_interactions(500_000);
    let dflt = BeamConfig::default()
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-11)
        .with_max_depth(256)
        .with_max_interactions(500_000);
    let unmerged = BeamTracer::new(&fix.scene, &base)?.trace_field(&launch)?;
    let merged = BeamTracer::new(&fix.scene, &dflt)?.trace_field(&launch)?;
    assert!(merged.closes(1e-12), "default ledger: {}", merged.imbalance());
    let tol = 1e-10_f64.max(10.0 * unmerged.cutoff);
    assert!(
        (merged.delivered - unmerged.delivered).abs() <= tol,
        "default delivered {} vs M1 {}",
        merged.delivered,
        unmerged.delivered
    );
    assert!(merged.merged_pieces_popped <= unmerged.beams_traced);
    Ok(())
}
