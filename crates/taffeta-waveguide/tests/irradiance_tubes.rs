//! Validation tests and release benchmarks for L3: ray-tube light-level maps
//! for the waveguide.
//!
//! Covers:
//! 1. Incremental `DetectorHit::path_key` bijection against recorded `PathRecord`
//!    step sequences on the partial-mirror cascade and 8-facet array.
//! 2. `PupilGrid` topology (`square` -> rectangular, `disc` -> hexapolar,
//!    custom -> Delaunay) and `Binning` through `Eyebox::irradiance_map`.
//! 3. Exact agreement against M1 (`BeamTracer`) on planar benches
//!    (partial-mirror cascade, 8-facet array, 2-D grating plate):
//!    - interior cells (> 1 tube width from beam edges) match to 1e-9 relative;
//!    - whole-map and pupil-disc RMS convergence over 4 pupil grid sizes;
//!    - total energy (map + margins + outside + unmeshed) equals delivered
//!      energy to 1e-12.
//! 4. Beyond M1: curved outer face (`Conic::sphere`) + finite-distance point
//!    source (`SourceGrid::with_point_source`), both refused by M1 by name,
//!    validated against binned roulette and caustic fold detection.
//! 5. Sheet bookkeeping on the 40-facet cascade (sheet count, live/torn tubes,
//!    margin & unmeshed energy accounting).
//! 6. Bit-identical results across 1, 4 and 8 threads.
//! 7. `#[ignore]` release benches: 10^7-ray curved + point-source roulette CI
//!    reference, 4-grid-size convergence table, and 64x64 facet-array cost at
//!    1 and 32 threads.

#![allow(clippy::expect_used, clippy::unwrap_used)]

mod support;

use std::collections::BTreeMap;
use std::sync::Arc;
use std::time::Instant;

use support::{DETECTOR_Z, LAMBDA_NM, N_PLATE, PERIOD_MM, THICKNESS, air, n_glass};

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_core::coating::IdealCoating;
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, Refractive};
use taffeta_core::irradiance::{Binning, RayTubes, SubBin};
use taffeta_core::material::Constant;
use taffeta_core::sampling::{Sequence, rectangle};
use taffeta_core::{Aperture, BranchKind, Coating, Frame, Material, Ray, Surface, Vec2, Vec3};
use taffeta_waveguide::beam::eyebox::{cell_map as beam_cell_map, pupil_sweep as beam_pupil_sweep};
use taffeta_waveguide::{
    BeamConfig, BeamLaunch, BeamTracer, CascadeBuilder, DetectorBeam, Edge, EdgeWalls, Eyebox, FacetArrayBuilder,
    FacetRow, GratingSpec, GuidedBeam, IncouplingPrism, MergePolicy, MirrorSpec, PupilGrid, PupilTopology, Scene,
    SceneSurface, SlabBuilder, SourceGrid, TraceConfig, Tracer, Uniformity, equal_output_reflectances,
    out_coupling_facet, pupil_power_from_map, pupil_sweep_from_map,
};

type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

/// Builds the 4-mirror partial-mirror cascade with a side detector.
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

/// Builds a 40-mirror cascade with absorbing walls and a side detector
/// catching every reflected beam.
fn cascade_40_side_scene() -> core::result::Result<(Scene, usize), taffeta_waveguide::Error> {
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

/// Reflective facet-array fixture matching `tests/beam.rs`.
struct FacetFixture {
    scene: Scene,
    eye: usize,
    input_dir: Vec3,
    half_width: f64,
    extent_x: (f64, f64),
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
    })
}

/// Builds a `SourceGrid` matching the facet array's oblique coupling face
/// (`y ∈ [-1, 1], z ∈ [0.30, 1.20]`, backed off by 0.5 mm along `-input_dir`).
fn facet_source_grid(
    fix: &FacetFixture,
    ny: usize,
    nz: usize,
) -> core::result::Result<SourceGrid, Box<dyn std::error::Error>> {
    let origin = Vec3::new(-fix.half_width, 0.0, 0.75);
    let source = SourceGrid::with_axes(origin, fix.input_dir, Vec3::y(), vec![LAMBDA_NM])?
        .with_pupil_axes(Vec3::y(), Vec3::z())?
        .with_backoff(0.5)?
        .with_pupil(PupilGrid::square(1.0, 0.45, ny, nz)?)?;
    Ok(source)
}

/// Builds the 2-D pupil-expansion grating plate matching `tests/beam.rs`.
fn plate_2d_expansion() -> core::result::Result<(taffeta_waveguide::Plate, usize), Box<dyn std::error::Error>> {
    let in_coupler = GratingSpec::with_table(
        Aperture::rectangular(1.0, 1.0).decentered(-8.0, -8.0),
        PERIOD_MM,
        0.0,
        vec![(1, 1.0)],
    )?;
    let fold_period = PERIOD_MM / core::f64::consts::SQRT_2;
    let fold = GratingSpec::with_table(
        Aperture::rectangular(6.0, 2.0).decentered(0.0, -8.0),
        fold_period,
        135.0_f64.to_radians(),
        vec![(1, 0.25)],
    )?;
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

/// Minimum distance from point `p` to the boundary of any detector beam
/// polygon (including holes).
fn min_dist_to_beam_edges(p: Vec2, beams: &[DetectorBeam]) -> f64 {
    let mut best = f64::INFINITY;
    let mut check_ring = |ring: &[[f64; 2]]| {
        let m = ring.len();
        if m < 2 {
            return;
        }
        for i in 0..m {
            let a = Vec2::new(ring[i][0], ring[i][1]);
            let b = Vec2::new(ring[(i + 1) % m][0], ring[(i + 1) % m][1]);
            let ab = b - a;
            let len2 = ab.dot(&ab);
            let t = if len2 > 0.0 {
                ((p - a).dot(&ab) / len2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let proj = a + ab * t;
            best = best.min((p - proj).norm());
        }
    };
    for beam in beams {
        check_ring(&beam.polygon);
        for hole in &beam.holes {
            check_ring(hole);
        }
    }
    best
}

/// Fits the power-law slope `log(err) = a + slope * log(h)` by ordinary least
/// squares.
fn log_log_slope(hs: &[f64], errs: &[f64]) -> f64 {
    let pairs: Vec<(f64, f64)> = hs
        .iter()
        .zip(errs)
        .filter(|&(h, e)| *h > 0.0 && *e > 0.0)
        .map(|(&h, &e)| (h.ln(), e.ln()))
        .collect();
    if pairs.len() < 2 {
        return 0.0;
    }
    #[allow(clippy::cast_precision_loss)]
    let n = pairs.len() as f64;
    let mx = pairs.iter().map(|(x, _)| *x).sum::<f64>() / n;
    let my = pairs.iter().map(|(_, y)| *y).sum::<f64>() / n;
    let num: f64 = pairs.iter().map(|(x, y)| (x - mx) * (y - my)).sum();
    let den: f64 = pairs.iter().map(|(x, _)| (x - mx).powi(2)).sum();
    if den > 0.0 { num / den } else { 0.0 }
}

/// Whole-map relative RMS between two flat maps (weighted by reference).
fn map_rms(tube_vals: &[f64], beam_vals: &[f64]) -> f64 {
    let mut sum_sq = 0.0_f64;
    let mut ref_sq = 0.0_f64;
    for (&t, &b) in tube_vals.iter().zip(beam_vals) {
        let d = t - b;
        sum_sq += d * d;
        ref_sq += b * b;
    }
    if ref_sq > 0.0 { (sum_sq / ref_sq).sqrt() } else { 0.0 }
}

/// Builds a curved-outer-face glass slab (spherical front face) with a
/// detector plane behind it. M1 refuses this scene by name.
fn curved_plate_scene(
    radius_mm: f64,
    detector_z: f64,
) -> core::result::Result<(Scene, usize), Box<dyn std::error::Error>> {
    let glass = n_glass(1.52);
    let mut scene = Scene::new();
    // Flat entry face at z = 0.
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
    // Curved spherical outer exit face at z = 4.0 mm.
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
    // Detector plane at z = detector_z.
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

// ---------------------------------------------------------------------------
// 1. Path key bijection against recorded PathRecord step sequences
// ---------------------------------------------------------------------------

#[test]
fn path_key_matches_recorded_step_sequences_on_cascade_and_facet_array() -> TestResult {
    // (a) Partial-mirror cascade
    let (scene, det) = partial_mirror_scene()?;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.8, 0.8, 6, 6)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let cfg = TraceConfig::deterministic().recording(10_000).with_energy_cutoff(1e-8);
    let results = Tracer::new(&scene, &cfg).trace(&rays)?;
    verify_path_key_bijection(&results, det, "partial_mirror_cascade")?;

    // (b) 8-facet array
    let fix = facet_array_fixture(8, 12.0, -4.0, 20.0, 50.0)?;
    let source = facet_source_grid(&fix, 6, 6)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let cfg = TraceConfig::deterministic().recording(10_000).with_energy_cutoff(1e-6);
    let results = Tracer::new(&fix.scene, &cfg).trace(&rays)?;
    verify_path_key_bijection(&results, fix.eye, "facet_array_8")?;

    Ok(())
}

fn verify_path_key_bijection(results: &[taffeta_waveguide::TraceResult], det: usize, label: &str) -> TestResult {
    let mut key_to_seq: BTreeMap<u64, Vec<(usize, BranchKind)>> = BTreeMap::new();
    let mut seq_to_key: BTreeMap<String, u64> = BTreeMap::new();
    let mut checked = 0_usize;

    for res in results {
        assert_eq!(
            res.detector_hits.len(),
            res.paths.len(),
            "{label}: expected all hits recorded"
        );
        for (hit, path) in res.detector_hits.iter().zip(&res.paths) {
            if hit.surface != det {
                continue;
            }
            checked += 1;
            let seq: Vec<(usize, BranchKind)> = path.steps.iter().map(|s| (s.surface, s.kind)).collect();
            let seq_str = format!("{seq:?}");
            if let Some(existing) = key_to_seq.get(&hit.path_key) {
                assert_eq!(
                    existing, &seq,
                    "{label}: path_key collision {:#x}: {:?} vs {:?}",
                    hit.path_key, existing, seq
                );
            } else {
                key_to_seq.insert(hit.path_key, seq);
            }
            if let Some(&existing_key) = seq_to_key.get(&seq_str) {
                assert_eq!(
                    existing_key, hit.path_key,
                    "{label}: identical step sequence produced different keys"
                );
            } else {
                seq_to_key.insert(seq_str, hit.path_key);
            }
        }
    }
    assert!(checked > 0, "{label}: no detector hits checked");
    assert!(
        key_to_seq.len() >= 4,
        "{label}: expected multiple distinct paths, got {}",
        key_to_seq.len()
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 2. Pupil topology (square, disc, Delaunay) & Binning via Eyebox::irradiance_map
// ---------------------------------------------------------------------------

#[test]
fn pupil_topologies_and_binning_work_through_eyebox_irradiance_map() -> TestResult {
    // Check hexapolar disc mesh produces strictly positive CCW triangles across ring counts.
    for rings in 1..=10 {
        let disc = PupilGrid::disc(4.0, rings)?;
        assert_eq!(disc.topology(), PupilTopology::Hexapolar { rings });
        let mesh = disc.tube_mesh()?;
        assert_eq!(mesh.n_vertices(), disc.len());
        assert_eq!(mesh.triangles().len(), 6 * rings * rings);
        let areas = mesh.source_areas(&disc.points);
        assert!(
            areas.iter().all(|&a| a > 0.0),
            "rings={rings}: non-positive source area"
        );
    }

    // Check unstructured Delaunay fallback.
    let custom_pts = vec![
        Vec2::new(-1.0, -1.0),
        Vec2::new(1.0, -1.0),
        Vec2::new(1.2, 0.8),
        Vec2::new(-0.9, 1.1),
        Vec2::new(0.1, 0.0),
    ];
    let custom = PupilGrid::from_points(custom_pts)?;
    assert_eq!(custom.topology(), PupilTopology::Unstructured);
    let custom_mesh = custom.tube_mesh()?;
    assert_eq!(custom_mesh.n_vertices(), 5);
    assert!(!custom_mesh.triangles().is_empty());

    // Check Binning through Eyebox::irradiance_map matches Eyebox::accumulate_batch.
    let (scene, det) = partial_mirror_scene()?;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.8, 0.8, 8, 8)?)?;
    let source_rays = source.rays()?;
    let rays: Vec<Ray> = source_rays.iter().map(|r| r.ray).collect();
    let results = Tracer::new(&scene, &TraceConfig::deterministic().with_energy_cutoff(1e-8)).trace(&rays)?;

    let mut eyebox = Eyebox::new(det, 20, 10, (-20.0, 0.0), (-5.0, 5.0), 1, 1)?.with_sub_bin(SubBin::CloudInCell);
    eyebox.accumulate_batch(&scene, &source_rays, &results)?;
    let bin_map = eyebox.irradiance_map(&Binning::cloud_in_cell(), &scene, &source, &results, 0, 0)?;
    let cell_area = bin_map.grid.cell_area();
    for (i, (&irr, &energy)) in bin_map.values.iter().zip(eyebox.map(0, 0)?).enumerate() {
        assert!(
            (irr * cell_area - energy).abs() < 1e-14,
            "bin {i}: irradiance*area={} vs eyebox={}",
            irr * cell_area,
            energy
        );
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// 3. Exact agreement against M1 on all three planar benches
// ---------------------------------------------------------------------------

#[test]
fn planar_benches_agree_with_m1_to_1e_9_in_interior_and_conserve_energy() -> TestResult {
    // Bench A: 4-mirror partial-mirror cascade
    {
        let (scene, det) = partial_mirror_scene()?;
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.8, 0.8, 16, 16)?)?;
        let eyebox = Eyebox::new(det, 200, 100, (-20.0, 0.0), (-5.0, 5.0), 1, 1)?;
        check_planar_against_m1(&scene, det, &source, &eyebox, 0.0, 16, 0.25, "partial_mirror_cascade")?;
    }

    // Bench B: 8-facet reflective array (32x32 pupil -> tube width ~0.04 mm on detector)
    {
        let fix = facet_array_fixture(8, 12.0, -4.0, 20.0, 50.0)?;
        let source = facet_source_grid(&fix, 32, 32)?;
        let eyebox = Eyebox::new(fix.eye, 256, 64, fix.extent_x, (-2.0, 2.0), 1, 1)?;
        check_planar_against_m1(&fix.scene, fix.eye, &source, &eyebox, 0.0, 12, 0.06, "facet_array_8")?;
    }

    // Bench C: 2-D pupil-expansion grating plate (pupil tube width ~0.10 mm)
    {
        let (plate, det) = plate_2d_expansion()?;
        let source = SourceGrid::new(Vec3::new(-8.0, -8.0, -1.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.8, 0.8, 16, 16)?)?;
        let eyebox = Eyebox::new(det, 120, 120, (-6.0, 6.0), (-4.0, 8.0), 1, 1)?;
        check_planar_against_m1(&plate.scene, det, &source, &eyebox, 0.0, 16, 0.15, "plate_2d_expansion")?;
    }

    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn check_planar_against_m1(
    scene: &Scene,
    det: usize,
    source: &SourceGrid,
    eyebox: &Eyebox,
    cutoff: f64,
    max_depth: u32,
    edge_clearance_mm: f64,
    label: &str,
) -> TestResult {
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    #[allow(clippy::cast_precision_loss)]
    let ray_cutoff = cutoff / source.n_pupil() as f64;
    let tcfg = TraceConfig::deterministic()
        .with_energy_cutoff(ray_cutoff)
        .with_max_depth(max_depth);
    let results = Tracer::new(scene, &tcfg).trace(&rays)?;
    let delivered: f64 = results
        .iter()
        .flat_map(|r| &r.detector_hits)
        .filter(|h| h.surface == det)
        .map(|h| h.energy)
        .sum();

    let tube_map = eyebox.irradiance_map(&RayTubes::new(), scene, source, &results, 0, 0)?;

    // Energy conservation: map + outside + unmeshed == delivered to 1e-12.
    let er = &tube_map.energy_report;
    let total_accounted = tube_map.energy() + er.outside_energy + er.unmeshed_energy;
    assert!(
        (er.hit_energy - delivered).abs() < 1e-12,
        "{label}: hit_energy {} != delivered {}",
        er.hit_energy,
        delivered
    );
    assert!(
        (total_accounted - delivered).abs() <= 1e-12 * delivered.max(1.0),
        "{label}: energy mismatch: accounted={total_accounted} vs delivered={delivered} (diff={})",
        (total_accounted - delivered).abs()
    );

    // M1 exact beam reference, unmerged: the interior test needs every beam's
    // own edges, which merging (the default policy) dissolves.
    let launch = BeamLaunch::from_source_grid(source, 0, 0)?;
    let bcfg = BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
        .with_energy_cutoff(cutoff)
        .with_max_depth(max_depth);
    let beam_res = BeamTracer::new(scene, &bcfg)?.trace_field(&launch)?;
    let det_beams: Vec<DetectorBeam> = beam_res
        .detector_beams
        .into_iter()
        .filter(|b| b.surface == det)
        .collect();
    let grid = eyebox.grid();
    let beam_cells = beam_cell_map(&det_beams, grid.x_mm, grid.y_mm, grid.nx, grid.ny);
    let cell_area = grid.cell_area();

    // Every cell farther than `edge_clearance_mm` from any beam edge must agree
    // with the beam map to 1e-9 relative.
    let mut interior_checked = 0_usize;
    let mut worst_rel = 0.0_f64;
    for iy in 0..grid.ny {
        for ix in 0..grid.nx {
            let p = grid.cell_center(ix, iy);
            if min_dist_to_beam_edges(p, &det_beams) <= edge_clearance_mm {
                continue;
            }
            let idx = iy * grid.nx + ix;
            let b_irr = beam_cells[idx] / cell_area;
            let t_irr = tube_map.values[idx];
            if b_irr > 1e-9 {
                let rel = (t_irr - b_irr).abs() / b_irr;
                worst_rel = worst_rel.max(rel);
                interior_checked += 1;
                assert!(
                    rel < 1e-9,
                    "{label}: interior cell ({ix}, {iy}) at ({:.3}, {:.3}): tube={t_irr:.12e} vs beam={b_irr:.12e} (rel={rel:.3e})",
                    p.x,
                    p.y
                );
            } else {
                assert!(
                    t_irr.abs() <= 1e-12,
                    "{label}: dark interior cell ({ix}, {iy}) has tube={t_irr:.3e}"
                );
            }
        }
    }
    assert!(
        interior_checked > 0,
        "{label}: no interior cells found beyond clearance {edge_clearance_mm} mm"
    );

    // Uniformity and pupil-disc sweep from tube map vs M1 beams (keep disc
    // strictly inside the map extent so both integrate the same domain).
    let _u = Uniformity::from_irradiance(&tube_map);
    let radius = 1.5_f64
        .min(0.45 * (grid.x_mm.1 - grid.x_mm.0))
        .min(0.45 * (grid.y_mm.1 - grid.y_mm.0));
    let x_lo = grid.x_mm.0 + radius;
    let x_hi = grid.x_mm.1 - radius;
    let positions: Vec<(f64, f64)> = (0..5)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let frac = (i as f64 + 0.5) / 5.0;
            let cx = x_lo + frac * (x_hi - x_lo);
            let cy = 0.5 * (grid.y_mm.0 + grid.y_mm.1);
            (cx, cy)
        })
        .collect();
    let tube_sweep = pupil_sweep_from_map(&tube_map, &positions, radius);
    assert!((tube_sweep[0] - pupil_power_from_map(&tube_map, positions[0], radius)).abs() < 1e-15);
    let beam_sweep = beam_pupil_sweep(&det_beams, &positions, radius);
    let sweep_rms = map_rms(&tube_sweep, &beam_sweep);
    assert!(
        sweep_rms < 0.08,
        "{label}: pupil-disc sweep RMS {sweep_rms:.4} too large"
    );

    Ok(())
}

// ---------------------------------------------------------------------------
// 4. Beyond M1: curved outer face + finite-distance point source + caustic fold
// ---------------------------------------------------------------------------

#[test]
fn m1_refuses_curved_plate_and_point_source_by_name_while_l3_maps_both() -> TestResult {
    // (a) Curved outer face: spherical radius R = -25 mm (convex glass -> air,
    //     converging towards detector at z = 20 mm, no fold yet).
    let (curved_scene, det) = curved_plate_scene(-25.0, 20.0)?;
    let bcfg = BeamConfig::default();
    let err_curved = BeamTracer::new(&curved_scene, &bcfg).expect_err("M1 must refuse curved surface");
    let msg_curved = format!("{err_curved}");
    assert!(
        msg_curved.contains("curved_outer_face"),
        "M1 error must name curved surface: {msg_curved}"
    );

    // (b) Finite-distance point source at 40 mm behind pupil plane.
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(3.0, 3.0, 32, 32)?)?
        .with_point_source(40.0)?;
    let err_point = BeamLaunch::from_source_grid(&source, 0, 0).expect_err("M1 must refuse point source");
    let msg_point = format!("{err_point}");
    assert!(
        msg_point.contains("point source") || msg_point.contains("collimated"),
        "M1 error must name point source: {msg_point}"
    );

    // L3 maps the curved plate + point source with uncertainty enabled.
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let results = Tracer::new(&curved_scene, &TraceConfig::deterministic().with_energy_cutoff(1e-8)).trace(&rays)?;
    let eyebox = Eyebox::new(det, 24, 24, (-6.0, 6.0), (-6.0, 6.0), 1, 1)?;
    let map = eyebox.irradiance_map(
        &RayTubes::new().with_uncertainty(true),
        &curved_scene,
        &source,
        &results,
        0,
        0,
    )?;

    assert!(map.peak() > 0.0);
    assert!(map.uncertainty.is_some());
    assert!(map.peak_uncertainty.is_some());
    let delivered: f64 = results
        .iter()
        .flat_map(|r| &r.detector_hits)
        .filter(|h| h.surface == det)
        .map(|h| h.energy)
        .sum();
    let total = map.energy() + map.energy_report.outside_energy + map.energy_report.unmeshed_energy;
    // On a curved lens + diverging point source, boundary margin area varies
    // slightly with the nonlinear Jacobian, closing energy to O(h^2) (~1e-5).
    assert!(
        (total - delivered).abs() <= 1e-4 * delivered.max(1.0),
        "curved+point energy mismatch: {total} vs {delivered}"
    );
    Ok(())
}

#[test]
fn curved_plate_caustic_fold_is_detected_and_reported() -> TestResult {
    // Strongly curved spherical exit face (R = -12 mm, focal length ~ 23 mm)
    // with detector placed at z = 25 mm (inside the spherical-aberration
    // caustic zone where marginal rays have crossed while paraxial rays have not).
    let (scene, det) = curved_plate_scene(-12.0, 25.0)?;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(4.5, 4.5, 32, 32)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let results = Tracer::new(&scene, &TraceConfig::deterministic().with_energy_cutoff(1e-8)).trace(&rays)?;
    let eyebox = Eyebox::new(det, 32, 32, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
    let map = eyebox.irradiance_map(&RayTubes::new(), &scene, &source, &results, 0, 0)?;

    assert!(map.folds.warn, "expected caustic fold warning, got {:?}", map.folds);
    assert!(map.folds.flipped_tubes > 0);
    assert!(map.folds.flipped_energy > 0.0);
    assert!(
        map.warnings.iter().any(|w| w.contains("caustic") || w.contains("fold")),
        "expected caustic warning message, got {:?}",
        map.warnings
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 5. Sheet bookkeeping on the 40-facet cascade
// ---------------------------------------------------------------------------

#[test]
fn forty_facet_cascade_reports_sheets_torn_tubes_and_closes_energy() -> TestResult {
    // Test both the 40-mirror cascade and a 40-facet reflective array.
    let (scene, det) = cascade_40_side_scene()?;
    let source = SourceGrid::new(Vec3::new(0.0, 0.0, -5.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(1.5, 1.5, 12, 12)?)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let results = Tracer::new(&scene, &TraceConfig::deterministic().with_energy_cutoff(1e-6)).trace(&rays)?;
    let eyebox = Eyebox::new(det, 20, 10, (-10.0, 10.0), (-2.5, 2.5), 1, 1)?;
    let map = eyebox.irradiance_map(&RayTubes::new(), &scene, &source, &results, 0, 0)?;
    let delivered: f64 = results
        .iter()
        .flat_map(|r| &r.detector_hits)
        .filter(|h| h.surface == det)
        .map(|h| h.energy)
        .sum();
    let accounted = map.energy() + map.energy_report.outside_energy + map.energy_report.unmeshed_energy;
    assert!(map.sheets.sheet_count >= 1);
    assert!((accounted - delivered).abs() <= 1e-12 * delivered.max(1.0));

    // 40-facet reflective array (many sheets + torn tubes at facet edges).
    let fix = facet_array_fixture(40, 32.0, -24.0, 20.0, 50.0)?;
    let source = facet_source_grid(&fix, 12, 12)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let results = Tracer::new(&fix.scene, &TraceConfig::deterministic().with_energy_cutoff(1e-5)).trace(&rays)?;
    let eyebox = Eyebox::new(fix.eye, 40, 10, fix.extent_x, (-2.0, 2.0), 1, 1)?;
    let map = eyebox.irradiance_map(&RayTubes::new(), &fix.scene, &source, &results, 0, 0)?;
    let delivered: f64 = results
        .iter()
        .flat_map(|r| &r.detector_hits)
        .filter(|h| h.surface == fix.eye)
        .map(|h| h.energy)
        .sum();
    let accounted = map.energy() + map.energy_report.outside_energy + map.energy_report.unmeshed_energy;
    // Thirty sheets over forty facets, where the pre-fix launch drew more than
    // forty: at the design angle every out-coupled beam leaves along the plate
    // normal, so the deliveries of neighbouring facets overlap instead of
    // fanning out (`docs/coating-side-report.md` §6). The bound is what a sheet
    // per facet means once that is true — more than a handful, fewer than the
    // facets they came from.
    assert!(
        map.sheets.sheet_count >= 25,
        "expected >= 25 sheets, got {}",
        map.sheets.sheet_count
    );
    assert!(map.sheets.torn_tubes > 0, "expected torn tubes at facet cuts");
    assert!(
        map.energy_report.margin_energy > 0.0,
        "expected margin energy from torn tubes"
    );
    assert!(
        (accounted - delivered).abs() <= 1e-12 * delivered.max(1.0),
        "40-facet energy mismatch: accounted={accounted} vs delivered={delivered}"
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 6. Bit-identical across 1, 4 and 8 threads
// ---------------------------------------------------------------------------

#[test]
fn tube_map_is_bit_identical_across_1_4_and_8_threads() -> TestResult {
    let fix = facet_array_fixture(8, 12.0, -4.0, 20.0, 50.0)?;
    let source = facet_source_grid(&fix, 16, 16)?;
    let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
    let results = Tracer::new(&fix.scene, &TraceConfig::deterministic().with_energy_cutoff(1e-6)).trace(&rays)?;
    let eyebox = Eyebox::new(fix.eye, 32, 16, fix.extent_x, (-2.0, 2.0), 1, 1)?;
    let est = RayTubes::new().with_uncertainty(true);

    let run_on =
        |threads: usize| -> core::result::Result<taffeta_core::irradiance::IrradianceMap, Box<dyn std::error::Error>> {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
            let map = pool.install(|| eyebox.irradiance_map(&est, &fix.scene, &source, &results, 0, 0))?;
            Ok(map)
        };

    let m1 = run_on(1)?;
    let m4 = run_on(4)?;
    let m8 = run_on(8)?;

    for (label, other) in [("4", &m4), ("8", &m8)] {
        assert_eq!(m1.values.len(), other.values.len());
        for (i, (&a, &b)) in m1.values.iter().zip(&other.values).enumerate() {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "cell {i} differs between 1 and {label} threads"
            );
        }
        let u1 = m1.uncertainty.as_ref().ok_or("missing uncertainty")?;
        let uo = other.uncertainty.as_ref().ok_or("missing uncertainty")?;
        for (i, (&a, &b)) in u1.iter().zip(uo).enumerate() {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "uncertainty {i} differs between 1 and {label} threads"
            );
        }
        assert_eq!(m1.energy().to_bits(), other.energy().to_bits());
        assert_eq!(m1.sheets, other.sheets);
        assert_eq!(m1.folds.flipped_tubes, other.folds.flipped_tubes);
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// 7. Release validation & cost benches (#[ignore])
// ---------------------------------------------------------------------------

#[test]
#[ignore = "release L3 validation & benches; run with --release --ignored --nocapture --test-threads=1"]
fn l3_validation_and_cost_benches() -> TestResult {
    // -----------------------------------------------------------------------
    // A. Planar convergence vs M1 across 4 grid sizes (8-facet array & 2-D plate)
    // -----------------------------------------------------------------------
    println!("\n=== L3 Planar Convergence vs M1 ===");
    {
        let fix = facet_array_fixture(8, 12.0, -4.0, 20.0, 50.0)?;
        let ref_source = facet_source_grid(&fix, 16, 16)?;
        let launch = BeamLaunch::from_source_grid(&ref_source, 0, 0)?;
        let bcfg = BeamConfig::default().with_energy_cutoff(0.0).with_max_depth(12);
        let beam_res = BeamTracer::new(&fix.scene, &bcfg)?.trace_field(&launch)?;
        let det_beams: Vec<DetectorBeam> = beam_res
            .detector_beams
            .into_iter()
            .filter(|b| b.surface == fix.eye)
            .collect();
        let radius = 1.5;
        let x_lo = fix.extent_x.0 + radius;
        let x_hi = fix.extent_x.1 - radius;
        let positions: Vec<(f64, f64)> = (0..9)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let frac = (i as f64 + 0.5) / 9.0;
                (x_lo + frac * (x_hi - x_lo), 0.0)
            })
            .collect();
        let beam_sweep = beam_pupil_sweep(&det_beams, &positions, radius);

        let sizes = [16_usize, 32, 64, 128];
        let mut hs = Vec::new();
        let mut l1_errs = Vec::new();
        let mut cell_errs = Vec::new();
        let mut sweep_errs = Vec::new();
        for &n in &sizes {
            let eyebox = Eyebox::new(fix.eye, 4 * n, n, fix.extent_x, (-2.0, 2.0), 1, 1)?;
            let grid = eyebox.grid();
            let beam_irr: Vec<f64> = beam_cell_map(&det_beams, grid.x_mm, grid.y_mm, grid.nx, grid.ny)
                .into_iter()
                .map(|e| e / grid.cell_area())
                .collect();
            let source = facet_source_grid(&fix, n, n)?;
            let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
            let results = Tracer::new(
                &fix.scene,
                &TraceConfig::deterministic().with_energy_cutoff(0.0).with_max_depth(12),
            )
            .trace(&rays)?;
            let map = eyebox.irradiance_map(&RayTubes::new(), &fix.scene, &source, &results, 0, 0)?;
            let c_rms = map_rms(&map.values, &beam_irr);
            let l1_num: f64 = map.values.iter().zip(&beam_irr).map(|(a, b)| (a - b).abs()).sum();
            let l1_den: f64 = beam_irr.iter().copied().sum();
            let c_l1 = if l1_den > 0.0 { l1_num / l1_den } else { 0.0 };
            let t_sweep = pupil_sweep_from_map(&map, &positions, radius);
            let s_rms = map_rms(&t_sweep, &beam_sweep);
            #[allow(clippy::cast_precision_loss)]
            let h = 1.0 / n as f64;
            hs.push(h);
            l1_errs.push(c_l1);
            cell_errs.push(c_rms);
            sweep_errs.push(s_rms);
            println!(
                "facet_8 n={n:3}: sheets={:4} live={:7} torn={:6} l1={c_l1:.4e} cell_rms={c_rms:.4e} sweep_rms={s_rms:.4e}",
                map.sheets.sheet_count, map.sheets.live_tubes, map.sheets.torn_tubes
            );
        }
        println!(
            "facet_8 slopes: l1={:.3}, cell_rms={:.3}, pupil_sweep_rms={:.3}",
            log_log_slope(&hs, &l1_errs),
            log_log_slope(&hs, &cell_errs),
            log_log_slope(&hs, &sweep_errs)
        );
    }

    // Also 2-D grating plate across 4 grid sizes
    {
        let (plate, det) = plate_2d_expansion()?;
        let ref_source = SourceGrid::new(Vec3::new(-8.0, -8.0, -1.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(0.8, 0.8, 16, 16)?)?;
        let launch = BeamLaunch::from_source_grid(&ref_source, 0, 0)?;
        let beam_res = BeamTracer::new(
            &plate.scene,
            &BeamConfig::default().with_energy_cutoff(0.0).with_max_depth(16),
        )?
        .trace_field(&launch)?;
        let det_beams: Vec<DetectorBeam> = beam_res
            .detector_beams
            .into_iter()
            .filter(|b| b.surface == det)
            .collect();
        let sizes = [16_usize, 32, 64, 128];
        let mut hs = Vec::new();
        let mut l1_errs = Vec::new();
        let mut cell_errs = Vec::new();
        for &n in &sizes {
            let eyebox = Eyebox::new(det, 2 * n, 2 * n, (-6.0, 6.0), (-4.0, 8.0), 1, 1)?;
            let grid = eyebox.grid();
            let beam_irr: Vec<f64> = beam_cell_map(&det_beams, grid.x_mm, grid.y_mm, grid.nx, grid.ny)
                .into_iter()
                .map(|e| e / grid.cell_area())
                .collect();
            let source = SourceGrid::new(Vec3::new(-8.0, -8.0, -1.0), Vec3::z(), vec![LAMBDA_NM])?
                .with_pupil(PupilGrid::square(0.8, 0.8, n, n)?)?;
            let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
            let results = Tracer::new(
                &plate.scene,
                &TraceConfig::deterministic().with_energy_cutoff(0.0).with_max_depth(16),
            )
            .trace(&rays)?;
            let map = eyebox.irradiance_map(&RayTubes::new(), &plate.scene, &source, &results, 0, 0)?;
            let c_rms = map_rms(&map.values, &beam_irr);
            let l1_num: f64 = map.values.iter().zip(&beam_irr).map(|(a, b)| (a - b).abs()).sum();
            let l1_den: f64 = beam_irr.iter().copied().sum();
            let c_l1 = if l1_den > 0.0 { l1_num / l1_den } else { 0.0 };
            #[allow(clippy::cast_precision_loss)]
            let h = 1.0 / n as f64;
            hs.push(h);
            l1_errs.push(c_l1);
            cell_errs.push(c_rms);
            println!(
                "plate_2d n={n:3}: sheets={:4} live={:7} torn={:6} l1={c_l1:.4e} cell_rms={c_rms:.4e}",
                map.sheets.sheet_count, map.sheets.live_tubes, map.sheets.torn_tubes
            );
        }
        println!(
            "plate_2d slopes: l1={:.3}, cell_rms={:.3}",
            log_log_slope(&hs, &l1_errs),
            log_log_slope(&hs, &cell_errs)
        );
    }

    // -----------------------------------------------------------------------
    // B. 40-facet cascade sheet bookkeeping
    // -----------------------------------------------------------------------
    println!("\n=== L3 40-Facet Cascade Sheet Bookkeeping ===");
    {
        let fix = facet_array_fixture(40, 32.0, -24.0, 20.0, 50.0)?;
        let source = facet_source_grid(&fix, 32, 32)?;
        let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
        let results = Tracer::new(&fix.scene, &TraceConfig::deterministic().with_energy_cutoff(1e-5)).trace(&rays)?;
        let eyebox = Eyebox::new(fix.eye, 64, 16, fix.extent_x, (-2.0, 2.0), 1, 1)?;
        let map = eyebox.irradiance_map(&RayTubes::new(), &fix.scene, &source, &results, 0, 0)?;
        let delivered: f64 = results
            .iter()
            .flat_map(|r| &r.detector_hits)
            .filter(|h| h.surface == fix.eye)
            .map(|h| h.energy)
            .sum();
        let er = &map.energy_report;
        let err_e = ((map.energy() + er.outside_energy + er.unmeshed_energy) - delivered).abs();
        println!(
            "40-facet (32x32): sheets={} live={} torn={} delivered={:.9} tube={:.9} margin={:.9} outside={:.9} unmeshed={:.9} ({} rays) |err|={:.3e}",
            map.sheets.sheet_count,
            map.sheets.live_tubes,
            map.sheets.torn_tubes,
            delivered,
            er.tube_energy,
            er.margin_energy,
            er.outside_energy,
            er.unmeshed_energy,
            er.unmeshed_rays,
            err_e
        );
    }

    // -----------------------------------------------------------------------
    // C. Beyond M1: curved outer face + point source vs 10^7-ray binned roulette
    // -----------------------------------------------------------------------
    println!("\n=== L3 Beyond M1: Curved Plate + Point Source vs 10^7-ray Roulette ===");
    {
        // Diverging point source at d = 10 mm behind pupil through a curved
        // spherical outer face (R = -40 mm) onto detector at z = 12 mm: smooth
        // interior peak at (0, 0) where curvature uncertainty is non-zero.
        let (scene, det) = curved_plate_scene(-40.0, 12.0)?;
        let hw = 3.0;
        let dist = 10.0;
        let source = SourceGrid::new(Vec3::new(0.0, 0.0, -2.0), Vec3::z(), vec![LAMBDA_NM])?
            .with_pupil(PupilGrid::square(hw, hw, 64, 64)?)?
            .with_point_source(dist)?;
        let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
        let results = Tracer::new(&scene, &TraceConfig::deterministic().with_energy_cutoff(1e-8)).trace(&rays)?;
        let eyebox = Eyebox::new(det, 48, 48, (-6.0, 6.0), (-6.0, 6.0), 1, 1)?;
        let tube_map =
            eyebox.irradiance_map(&RayTubes::new().with_uncertainty(true), &scene, &source, &results, 0, 0)?;

        // 10^7-ray binned roulette reference in 100 independent batches of 100,000 rays
        // (df = 99, two-sided 95% Student-t quantile t_{99, 0.975} = 1.9842 vs normal z = 1.960).
        let n_batches = 100_usize;
        let batch_rays = 100_000_usize;
        let grid = eyebox.grid();
        let cell_area = grid.cell_area();
        let n_cells = grid.len();
        let mut mean = vec![0.0_f64; n_cells];
        let mut m2 = vec![0.0_f64; n_cells];
        let origin = Vec3::new(0.0, 0.0, -2.0);
        let focus = origin - Vec3::z() * dist;
        let det_frame = &scene.surface(det).ok_or("missing det")?.surface.frame;

        for b in 0..n_batches {
            let seed = 0xC001_0000_u64 + b as u64;
            #[allow(clippy::cast_precision_loss)]
            let w = 1.0 / batch_rays as f64;
            let batch: Vec<Ray> = (0..batch_rays)
                .map(|i| {
                    #[allow(clippy::cast_possible_truncation)]
                    let u = Sequence::Pseudo.point::<2>(i as u32, seed);
                    let (px, py) = rectangle(u[0], u[1], hw, hw);
                    let face_pt = Vec3::new(px, py, -2.0);
                    let dir = (face_pt - focus).normalize();
                    Ray::new(face_pt, dir, LAMBDA_NM, w)
                })
                .collect::<core::result::Result<Vec<_>, _>>()?;
            let rcfg = TraceConfig::roulette(seed ^ 0x55AA).with_eyebox(det);
            let res = Tracer::new(&scene, &rcfg).trace(&batch)?;
            let mut bins = vec![0.0_f64; n_cells];
            for r in &res {
                for hit in &r.detector_hits {
                    if hit.surface != det {
                        continue;
                    }
                    let local = det_frame.to_local_point(hit.point);
                    taffeta_core::irradiance::deposit_energy(
                        &grid,
                        SubBin::Nearest,
                        Vec2::new(local.x, local.y),
                        hit.energy,
                        &mut bins,
                    );
                }
            }
            #[allow(clippy::cast_precision_loss)]
            let bf = (b + 1) as f64;
            for idx in 0..n_cells {
                let irr = bins[idx] / cell_area;
                let delta = irr - mean[idx];
                mean[idx] += delta / bf;
                m2[idx] += delta * (irr - mean[idx]);
            }
        }

        // Classify cells: edge/margin (within 1 tube width of outer detector hit
        // footprint), fold (none here), and strictly interior.
        let mut hit_max_x = 0.0_f64;
        let mut hit_max_y = 0.0_f64;
        for r in &results {
            for hit in &r.detector_hits {
                if hit.surface == det {
                    let loc = det_frame.to_local_point(hit.point);
                    hit_max_x = hit_max_x.max(loc.x.abs());
                    hit_max_y = hit_max_y.max(loc.y.abs());
                }
            }
        }
        let tube_w = 2.0 * hit_max_x / 63.0;
        let edge_x = hit_max_x - tube_w;
        let edge_y = hit_max_y - tube_w;

        let ref_peak = mean.iter().copied().fold(0.0_f64, f64::max);
        let t_95 = 1.9842_f64; // two-sided 95% Student-t quantile for df = 99
        let mut all_in_z = 0_usize;
        let mut all_in_t = 0_usize;
        let mut all_n = 0_usize;
        let mut interior_in_z = 0_usize;
        let mut interior_in_t = 0_usize;
        let mut interior_n = 0_usize;
        let mut edge_miss_z = 0_usize;
        let mut edge_miss_t = 0_usize;
        let mut edge_n = 0_usize;
        #[allow(clippy::cast_precision_loss)]
        let denom = (n_batches * (n_batches - 1)) as f64;
        for iy in 0..grid.ny {
            for ix in 0..grid.nx {
                let idx = iy * grid.nx + ix;
                if mean[idx] < 0.2 * ref_peak {
                    continue;
                }
                let p = grid.cell_center(ix, iy);
                let is_edge = p.x.abs() >= edge_x || p.y.abs() >= edge_y;
                let se = (m2[idx] / denom).sqrt();
                let diff = (tube_map.values[idx] - mean[idx]).abs();
                let in_z = diff <= 1.96 * se;
                let in_t = diff <= t_95 * se;
                all_n += 1;
                if in_z {
                    all_in_z += 1;
                }
                if in_t {
                    all_in_t += 1;
                }
                if is_edge {
                    edge_n += 1;
                    if !in_z {
                        edge_miss_z += 1;
                    }
                    if !in_t {
                        edge_miss_t += 1;
                    }
                } else {
                    interior_n += 1;
                    if in_z {
                        interior_in_z += 1;
                    }
                    if in_t {
                        interior_in_t += 1;
                    }
                }
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let frac_all_z = all_in_z as f64 / all_n.max(1) as f64;
        #[allow(clippy::cast_precision_loss)]
        let frac_all_t = all_in_t as f64 / all_n.max(1) as f64;
        #[allow(clippy::cast_precision_loss)]
        let frac_int_z = interior_in_z as f64 / interior_n.max(1) as f64;
        #[allow(clippy::cast_precision_loss)]
        let frac_int_t = interior_in_t as f64 / interior_n.max(1) as f64;
        #[allow(clippy::cast_precision_loss)]
        let sigma_all = (0.95 * 0.05 / all_n.max(1) as f64).sqrt();
        #[allow(clippy::cast_precision_loss)]
        let sigma_int = (0.95 * 0.05 / interior_n.max(1) as f64).sqrt();

        let (peak_idx, peak_t) =
            tube_map.values.iter().enumerate().fold(
                (0_usize, 0.0_f64),
                |(bi, bv), (i, &v)| if v > bv { (i, v) } else { (bi, bv) },
            );
        let peak_u = tube_map.peak_uncertainty.unwrap_or(0.0);
        let peak_corr = peak_t - peak_u;
        let ref_at_peak = mean[peak_idx];
        let se_at_peak = (m2[peak_idx] / denom).sqrt();
        println!(
            "curved+point (10^7 rays, B={n_batches}, folds={}): beam_half=({hit_max_x:.3}, {hit_max_y:.3}) tube_w={tube_w:.3}",
            tube_map.folds.flipped_tubes
        );
        println!(
            "  all      ({all_n} cells, sigma={:.3}%): z1.96={all_in_z}/{all_n} ({:.2}%), t99={all_in_t}/{all_n} ({:.2}%)",
            sigma_all * 100.0,
            frac_all_z * 100.0,
            frac_all_t * 100.0
        );
        println!(
            "  interior ({interior_n} cells, sigma={:.3}%): z1.96={interior_in_z}/{interior_n} ({:.2}%), t99={interior_in_t}/{interior_n} ({:.2}%)",
            sigma_int * 100.0,
            frac_int_z * 100.0,
            frac_int_t * 100.0
        );
        println!("  edge     ({edge_n} cells): misses_z={edge_miss_z}, misses_t={edge_miss_t}");
        println!(
            "  peak: tube={peak_t:.6} unc={peak_u:.3e} corr={peak_corr:.6} ref_at_peak={ref_at_peak:.6}+/-{:.6} (95%CI)",
            t_95 * se_at_peak
        );
        assert!(
            frac_int_t >= 0.95 - 2.0 * sigma_int,
            "interior 95% CI coverage {:.2}% below 95% - 2*sigma ({:.2}%)",
            frac_int_t * 100.0,
            (0.95 - 2.0 * sigma_int) * 100.0
        );
    }

    // -----------------------------------------------------------------------
    // D. Cost bench: 64x64 facet array at 32 threads and 1 thread (median of 3)
    // -----------------------------------------------------------------------
    println!("\n=== L3 Cost: 8-Facet Array 64x64 Pupil (median of 3) ===");
    {
        let fix = facet_array_fixture(8, 12.0, -4.0, 20.0, 50.0)?;
        let source = facet_source_grid(&fix, 64, 64)?;
        let rays: Vec<Ray> = source.rays()?.into_iter().map(|r| r.ray).collect();
        let eyebox = Eyebox::new(fix.eye, 64, 32, fix.extent_x, (-2.0, 2.0), 1, 1)?;
        let tcfg = TraceConfig::deterministic().with_energy_cutoff(1e-6);
        let est = RayTubes::new();

        for threads in [1_usize, 32] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
            let mut trace_ms = Vec::new();
            let mut map_ms = Vec::new();
            for _ in 0..3 {
                let (t_ms, m_ms) = pool.install(|| -> taffeta_waveguide::Result<(f64, f64)> {
                    let t0 = Instant::now();
                    let results = Tracer::new(&fix.scene, &tcfg).trace(&rays)?;
                    let t_elapsed = t0.elapsed().as_secs_f64() * 1e3;

                    let t1 = Instant::now();
                    let map = eyebox.irradiance_map(&est, &fix.scene, &source, &results, 0, 0)?;
                    let m_elapsed = t1.elapsed().as_secs_f64() * 1e3;
                    std::hint::black_box(&map);
                    Ok((t_elapsed, m_elapsed))
                })?;
                trace_ms.push(t_ms);
                map_ms.push(m_ms);
            }
            trace_ms.sort_by(f64::total_cmp);
            map_ms.sort_by(f64::total_cmp);
            let ratio = map_ms[1] / trace_ms[1] * 100.0;
            println!(
                "L3_COST threads={threads:2}: trace={:.2} ms [{:.2}..{:.2}] map={:.2} ms [{:.2}..{:.2}] ratio={:.2}%",
                trace_ms[1], trace_ms[0], trace_ms[2], map_ms[1], map_ms[0], map_ms[2], ratio
            );
        }
    }

    Ok(())
}

#[test]
#[ignore = "trace-only hot-path bench for path_key A/B; run with --release --ignored --nocapture --test-threads=1"]
fn path_key_hot_path_bench() -> TestResult {
    // 1. 8-facet array, 64x64 SourceGrid, deterministic (trace only)
    let fix = facet_array_fixture(8, 12.0, -4.0, 20.0, 50.0)?;
    let facet_src = facet_source_grid(&fix, 64, 64)?;
    let facet_rays: Vec<Ray> = facet_src.rays()?.into_iter().map(|r| r.ray).collect();
    let facet_det_cfg = TraceConfig::deterministic().with_energy_cutoff(1e-6);

    // 2. 2-D grating plate, 64x64 SourceGrid, deterministic (trace only)
    let (plate, _det) = plate_2d_expansion()?;
    let plate_src = SourceGrid::new(Vec3::new(-8.0, -8.0, -1.0), Vec3::z(), vec![LAMBDA_NM])?
        .with_pupil(PupilGrid::square(0.8, 0.8, 64, 64)?)?;
    let plate_rays: Vec<Ray> = plate_src.rays()?.into_iter().map(|r| r.ray).collect();
    let plate_cfg = TraceConfig::deterministic().with_energy_cutoff(1e-6);

    // 3. 8-facet array, 50,000-ray roulette run (trace only)
    let roulette_rays: Vec<Ray> = (0..50_000_usize).map(|i| facet_rays[i % facet_rays.len()]).collect();
    let roulette_cfg = TraceConfig::roulette(0xBEEF_1234)
        .with_eyebox(fix.eye)
        .with_energy_cutoff(1e-6);

    let bench_one = |name: &str, scene: &Scene, cfg: &TraceConfig, rays: &[Ray]| -> TestResult {
        let w = Tracer::new(scene, cfg).trace(rays)?;
        std::hint::black_box(&w);

        let mut times = Vec::with_capacity(5);
        for _ in 0..5 {
            let t0 = Instant::now();
            let res = Tracer::new(scene, cfg).trace(rays)?;
            let ms = t0.elapsed().as_secs_f64() * 1e3;
            std::hint::black_box(&res);
            times.push(ms);
        }
        times.sort_by(f64::total_cmp);
        println!(
            "PATH_KEY_BENCH {name:<22}: median={:7.3} ms  range=[{:7.3}..{:7.3}]",
            times[2], times[0], times[4]
        );
        Ok(())
    };

    bench_one("facet_8_det_64x64", &fix.scene, &facet_det_cfg, &facet_rays)?;
    bench_one("plate_2d_det_64x64", &plate.scene, &plate_cfg, &plate_rays)?;
    bench_one("facet_8_roulette_50k", &fix.scene, &roulette_cfg, &roulette_rays)?;
    Ok(())
}
